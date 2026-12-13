"""a26. Paso 6: sustituciones de linaje polarizadas con los grupos externos (matriz de 33 taxones).

Adaptado de ../../scripts/09_sustituciones_linaje.py (matriz de 23 taxones; no se modifica). Linajes: Camelidae,
Lamini, Bovidae y Bovini, sobre alineamientos/<GEN>.prot.filt.fasta (ya con la correccion de a24).

Dos criterios:
  1. Estricto (el del 09): todos los miembros del linaje comparten X y todos los demas taxones comparten Y != X; una
     columna con hueco o X (enmascarado) en cualquier taxon no cuenta. En Lamini, "los demas" excluye Camelus y
     ningun Camelus puede tener X; en Bovini, igual con Caprinae. Con 33 taxones es mucho mas exigente que con 23:
     basta un grupo externo con otro residuo para perder la columna.
  2. Reconstruccion ancestral (ASR) marginal de IQ-TREE 3.1.4 sobre T1 (a26_asr_wsl.sh): cambio en la rama troncal
     del linaje si el estado mas probable del nodo del linaje (X) difiere del de su nodo padre (Y). Se da la
     probabilidad posterior de ambos y se clasifica:
       - "firme": PP >= 0.90 en los dos nodos;
       - fijado: todos los miembros del linaje con residuo tienen X;
       - homoplasia: taxones de fuera del linaje que tambien tienen X (el criterio 1 los excluye).
     La columna debe tener residuo en al menos la mitad del linaje.
Seguimiento de las sustituciones del 09 (Camelidae 75, Lamini 13, Bovidae 88, Bovini 14): su posicion (contada
sobre la fila de referencia del alineamiento filtrado de 23) se lleva al residuo de la proteina y de ahi a la
columna de la matriz de 33.
Dominios: caracteristicas de UniProt (entrada humana revisada) sobre el residuo humano de la columna.

Uso:  python a26_sustituciones_linaje.py preparar  -> sustituciones/asr/<GEN>.T1.nwk (T1 podado a los taxones del gen)
      (WSL) a26_asr_wsl.sh                         -> sustituciones/asr/<GEN>.{state,treefile,iqtree,log}
      python a26_sustituciones_linaje.py uniprot   -> sustituciones/uniprot/<GEN>.json
      python a26_sustituciones_linaje.py leer      -> sustituciones/*.csv
      (los .state se guardan como .state.gz: gzip sustituciones/asr/*.state)
"""
import csv, json, math, sys, time, urllib.parse, urllib.request
from collections import Counter, defaultdict
from comun import R, BOV, GENES, fasta

S = R / "sustituciones"
ASR, UNI = S / "asr", S / "uniprot"
VIEJO = BOV / "alineamientos"                       # matriz de 23 taxones (ampliacion de bovidos)
CAM = {"Vicugna_pacos", "Vicugna_vicugna", "Lama_glama", "Lama_guanicoe", "Camelus_ferus", "Camelus_bactrianus",
       "Camelus_dromedarius"}
SAM = {"Vicugna_pacos", "Vicugna_vicugna", "Lama_glama", "Lama_guanicoe"}
BOVI = {"Bos_taurus", "Bos_indicus", "Bos_grunniens", "Bison_bison", "Bison_bonasus", "Bubalus_bubalis",
        "Ovis_aries", "Capra_hircus"}
BOVINI = BOVI - {"Ovis_aries", "Capra_hircus"}
LIN = {"Camelidae": CAM, "Lamini": SAM, "Bovidae": BOVI, "Bovini": BOVINI}
REF = {"Camelidae": "Vicugna_pacos", "Lamini": "Vicugna_pacos", "Bovidae": "Bos_taurus", "Bovini": "Bos_taurus"}
NOM09 = {"Camelidae": "Camelidae", "Lamini (sudamericanos)": "Lamini", "Bovidae": "Bovidae", "Bovini": "Bovini"}
FALTA = set("-X")
AA = "ARNDCQEGHILKMFPSTWYV"

# ------------------------------------------------------------------ arboles
def parse(s):
    """Newick -> nodo {'n': nombre, 'l': longitud, 'h': hijos}."""
    s = s.strip().rstrip(";"); i = 0
    def nodo():
        nonlocal i
        h = []
        if s[i] == "(":
            i += 1
            while True:
                h.append(nodo())
                if s[i] == ",": i += 1; continue
                i += 1; break                                    # ")"
        j = i
        while i < len(s) and s[i] not in ",():": i += 1
        nom, l = s[j:i], None
        if i < len(s) and s[i] == ":":
            i += 1; j = i
            while i < len(s) and s[i] not in ",()": i += 1
            l = float(s[j:i])
        return {"n": nom, "l": l, "h": h}
    return nodo()

def escribir_nwk(t):
    if not t["h"]: x = t["n"]
    else: x = "(" + ",".join(escribir_nwk(c) for c in t["h"]) + ")"
    return x + (f":{t['l']:.10f}" if t["l"] is not None else "")

def podar(t, quedan):
    if not t["h"]:
        return t if t["n"] in quedan else None
    h = [c for c in (podar(c, quedan) for c in t["h"]) if c is not None]
    if not h: return None
    if len(h) == 1 and t["l"] is not None:                       # nodo de un hijo: se funde con la rama
        c = h[0]; c["l"] = (c["l"] or 0) + t["l"]; return c
    return {"n": "", "l": t["l"], "h": h}

def hojas(t):
    return {t["n"]} if not t["h"] else set().union(*(hojas(c) for c in t["h"]))

def troncal(t, grupo):
    """(nodo del linaje, nodo padre) con los nombres de IQ-TREE; el linaje es un clado con la raiz de T1."""
    out = None
    def rec(v, padre):
        nonlocal out
        if v["h"] and hojas(v) == grupo: out = (v["n"], padre["n"])
        for c in v["h"]: rec(c, v)
    rec(t, None)
    return out

paso = sys.argv[1]
if paso == "preparar":
    ASR.mkdir(parents=True, exist_ok=True)
    T1 = parse(open(R / "arboles/concat/concat.treefile").read())
    for g in GENES:
        tx = set(fasta(R / f"alineamientos/{g}.prot.filt.fasta"))
        t = podar(json.loads(json.dumps(T1)), tx)
        assert hojas(t) == tx, g
        open(ASR / f"{g}.T1.nwk", "w", newline="\n").write(escribir_nwk(t) + ";\n")
        if len(tx) < 33: print(g, "sin", sorted(hojas(T1) - tx))
    sys.exit()

if paso == "uniprot":
    UNI.mkdir(parents=True, exist_ok=True)
    for g in GENES:
        q = urllib.parse.quote(f"gene_exact:{g} AND organism_id:9606 AND reviewed:true")
        url = f"https://rest.uniprot.org/uniprotkb/search?query={q}&format=json&size=5"
        for k in range(4):
            try:
                d = json.loads(urllib.request.urlopen(url, timeout=120).read()); break
            except Exception as e:
                print("  reintento", g, e); time.sleep(3 * (k + 1))
        res = d["results"]
        assert len(res) == 1, (g, [r["primaryAccession"] for r in res])
        json.dump(res[0], open(UNI / f"{g}.json", "w"), indent=1)
        print(g, res[0]["primaryAccession"], res[0]["sequence"]["length"])
        time.sleep(0.3)
    sys.exit()

# ------------------------------------------------------------------ leer
B62txt = """A 4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
R -1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
N -2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
D -2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
C 0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
E -1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
G 0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
H -2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
L -1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
K -1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
M -1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
F -2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
S 1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
T 0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
V 0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4"""
_aa = [l.split()[0] for l in B62txt.splitlines()]
B62 = {(a, b): int(v) for l in B62txt.splitlines() for a, (b, v) in [(l.split()[0], x) for x in zip(_aa, l.split()[1:])]}
tipo = lambda y, x: "radical" if B62.get((y, x), 0) < 0 else "conservativa"

def nw(a, b, gap=-4):
    n, m = len(a), len(b)
    S_ = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1): S_[i][0] = i * gap
    for j in range(m + 1): S_[0][j] = j * gap
    for i in range(1, n + 1):
        ai, Si, Sp = a[i - 1], S_[i], S_[i - 1]
        for j in range(1, m + 1):
            Si[j] = max(Sp[j - 1] + (1 if ai == b[j - 1] else -1), Sp[j] + gap, Si[j - 1] + gap)
    i, j, mapa = n, m, {}
    while i and j:
        if S_[i][j] == S_[i - 1][j - 1] + (1 if a[i - 1] == b[j - 1] else -1):
            mapa[i] = j; i -= 1; j -= 1
        elif S_[i][j] == S_[i - 1][j] + gap: i -= 1
        else: j -= 1
    return mapa

def columnas_filtradas(al):
    """Columnas del prot.aln que conserva el filtro de a09 (>= ceil(n*12/14) taxones con residuo)."""
    n, L = len(al), len(next(iter(al.values())))
    u = math.ceil(n * 12 / 14)
    return [j for j in range(L) if sum(al[k][j] != "-" for k in al) >= u]

def residuo_en_col(fila, j):
    """Indice (base 1) del residuo de la fila en la columna j, o None si es hueco."""
    return None if fila[j] == "-" else len(fila[:j + 1].replace("-", ""))

def col_de_residuo(fila, r):
    k = 0
    for j, a in enumerate(fila):
        if a != "-":
            k += 1
            if k == r: return j
    return None

def leer_state(p):
    """.state de IQ-TREE; si no esta, el .state.gz (se guardan comprimidos: 89 MB sin comprimir)."""
    import gzip
    out = defaultdict(list)
    f = open(p) if p.exists() else gzip.open(str(p) + ".gz", "rt")
    for l in f:
        if l.startswith("#") or l.startswith("Node\t"): continue
        f = l.rstrip("\n").split("\t")
        out[f[0]].append(dict(zip(AA, map(float, f[3:23]))))
    return out

# dominios (UniProt humano)
TIPOS = {"Domain", "Repeat", "Motif", "Transmembrane", "Intramembrane", "Topological domain", "Zinc finger",
         "Coiled coil", "Region", "Binding site", "Active site", "Site", "Calcium binding", "DNA binding"}
def dominios(g, hum_full):
    u = json.load(open(UNI / f"{g}.json"))
    seq = u["sequence"]["value"]
    if hum_full == seq: mapa = {i: i for i in range(1, len(seq) + 1)}; igual = True
    else: mapa = nw(hum_full, seq); igual = False
    fs = []
    for f in u.get("features", []):
        if f["type"] not in TIPOS: continue
        a, b = f["location"]["start"].get("value"), f["location"]["end"].get("value")
        if a is None or b is None: continue
        d = f.get("description") or ""
        if f["type"] == "Binding site":
            lig = f.get("ligand", {}).get("name", ""); d = f"union {lig}".strip()
        fs.append((a, b, f"{f['type']}: {d}" if d else f["type"]))
    return u["primaryAccession"], igual, mapa, fs

filas, viejas = [], []
resumen = defaultdict(Counter)
for g in GENES:
    F = fasta(R / f"alineamientos/{g}.prot.filt.fasta")
    al = fasta(R / f"alineamientos/{g}.prot.aln.fasta")
    keep = columnas_filtradas(al)
    L = len(next(iter(F.values())))
    assert len(keep) == L, (g, len(keep), L)
    tx = list(F)
    st = leer_state(ASR / f"{g}.state")
    arbol = parse(open(ASR / f"{g}.treefile").read())
    acc, igual, mapa_h, feats = dominios(g, al["Homo_sapiens"].replace("-", ""))
    def anota(jf):
        j = keep[jf]
        rh = residuo_en_col(al["Homo_sapiens"], j)
        ru = mapa_h.get(rh) if rh else None
        dom = sorted({d for a, b, d in feats if ru and a <= ru <= b})
        return rh, al["Homo_sapiens"][j], ru, "; ".join(dom)
    for lin, grp in LIN.items():
        grp = grp & set(tx)
        v, p = troncal(arbol, grp)
        fuera_estr = [k for k in tx if k not in (CAM if lin == "Lamini" else BOVI if lin == "Bovini" else grp)]
        hermanos = (CAM - SAM) if lin == "Lamini" else ({"Ovis_aries", "Capra_hircus"} if lin == "Bovini" else set())
        resumen[lin]["columnas"] += L
        for jf in range(L):
            col = {k: F[k][jf] for k in tx}
            den = [col[k] for k in grp if col[k] not in FALTA]
            # criterio 1 (estricto)
            estricto = False
            if all(col[k] not in FALTA for k in tx):
                dentro = {col[k] for k in grp}
                fuera = {col[k] for k in fuera_estr}
                if len(dentro) == 1 and len(fuera) == 1 and dentro != fuera and \
                        not any(col[k] in dentro for k in hermanos):
                    estricto = True; xe, ye = dentro.pop(), fuera.pop()
            # criterio 2 (ASR)
            pv, pp = st[v][jf], st[p][jf]
            xa, ya = max(pv, key=pv.get), max(pp, key=pp.get)
            asr = xa != ya and len(den) >= math.ceil(len(grp) / 2)
            if not (estricto or asr): continue
            if estricto and asr: assert (xa, ya) == (xe, ye), (g, lin, jf, xa, ya, xe, ye)
            x, y = (xa, ya) if asr else (xe, ye)
            homo = sorted(k for k in tx if k not in grp and col[k] == x)
            fijado = all(a == x for a in den)
            firme = asr and pv[xa] >= 0.9 and pp[ya] >= 0.9
            rref = residuo_en_col(al[REF[lin]], keep[jf])
            rh, ah, ru, dom = anota(jf)
            filas.append([lin, g, jf + 1, rref, y, x, tipo(y, x), "si" if estricto else "no",
                          "si" if asr else "no", f"{pv[xa]:.3f}" if asr else "", f"{pp[ya]:.3f}" if asr else "",
                          "si" if firme else "no", "si" if fijado else "no", len(homo), " ".join(homo),
                          f"{len(den)}/{len(grp)}", rh or "", ah, ru or "", acc, dom])
            resumen[lin]["estricto"] += estricto
            resumen[lin]["asr"] += asr
            resumen[lin]["asr_firme"] += firme
            resumen[lin]["asr_firme_fijado_exclusivo"] += firme and fijado and not homo
            resumen[lin]["estricto_y_asr_firme"] += estricto and firme

    # seguimiento de las sustituciones del 09 (23 taxones)
    Fv, Av = fasta(VIEJO / f"{g}.prot.filt.fasta"), fasta(VIEJO / f"{g}.prot.aln.fasta")
    # columna filtrada vieja -> columna del alineamiento completo viejo (todas las filas deben coincidir)
    m_v, i = [], 0
    Lv = len(next(iter(Fv.values())))
    for jf in range(Lv):
        while not all(Fv[k][jf] in ("X", Av[k][i].upper()) for k in Fv): i += 1
        m_v.append(i); i += 1
    por_col = {(r[0], r[2]): r for r in filas if r[1] == g}
    for r in csv.DictReader(open(BOV / "arboles/sustituciones_linaje.csv")):
        if r["gen"] != g: continue
        lin = NOM09[r["linaje"]]; ref = REF[lin]
        jfv = next(j for j in range(Lv) if len(Fv[ref][:j + 1].replace("-", "")) == int(r["posicion_en_referencia"])
                   and Fv[ref][j] != "-")
        res = residuo_en_col(Av[ref], m_v[jfv])                   # residuo de la proteina de referencia
        assert Av[ref].replace("-", "")[res - 1] == r["derivado"], (g, r)
        j33 = col_de_residuo(al[ref], res)
        assert al[ref].replace("-", "") == Av[ref].replace("-", "") or ref == "Bos_taurus", (g, ref)
        jf33 = keep.index(j33) + 1 if j33 in keep else None
        x = por_col.get((lin, jf33))
        if jf33 is None:
            estado, det = "columna fuera del filtro de 33", ""
        elif x is None:
            col = {k: F[k][jf33 - 1] for k in tx}
            grp = LIN[lin] & set(tx)
            otros = Counter(col[k] for k in tx if k not in grp)
            estado = "no es de linaje con 33"
            det = "fuera: " + " ".join(f"{a}x{n}" for a, n in otros.most_common())
        else:
            estado = ("estricta con 33" if x[7] == "si" else "solo ASR") + \
                     (" (firme)" if x[11] == "si" else " (PP < 0.9)" if x[8] == "si" else "")
            det = f"{x[4]}>{x[5]}; homoplasia en {x[13]}: {x[14]}" if x[13] else f"{x[4]}>{x[5]}; sin homoplasia"
        viejas.append([r["linaje"], g, r["posicion_en_referencia"], res, r["ancestral"], r["derivado"], r["tipo"],
                       jf33 or "", estado, det])

S.mkdir(exist_ok=True)
cab = ["linaje", "gen", "columna_filt", "residuo_referencia", "ancestral", "derivado", "tipo", "estricto", "asr",
       "pp_nodo_linaje", "pp_nodo_padre", "asr_firme", "fijado_en_linaje", "n_fuera_con_derivado",
       "fuera_con_derivado", "linaje_con_residuo", "residuo_humano", "aa_humano", "residuo_uniprot", "uniprot",
       "dominios_uniprot"]
with open(S / "sustituciones_33.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(cab); w.writerows(filas)
with open(S / "seguimiento_23_a_33.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["linaje_09", "gen", "posicion_09 (fila filtrada de la referencia)", "residuo_referencia", "ancestral_09",
                "derivado_09", "tipo_09", "columna_filt_33", "estado_con_33", "detalle"])
    w.writerows(viejas)
for lin, c in resumen.items(): print(f"{lin:10s}", dict(c))
cv = Counter((v[0], v[8]) for v in viejas)
for k in sorted(cv): print("  09", k, cv[k])
