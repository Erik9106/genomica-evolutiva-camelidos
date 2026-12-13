"""a07. Lee miniprot sobre las regiones de a06 y reconstruye proteina y CDS.

Para cada caso se toma el alineamiento de la consulta designada (el pariente mas cercano con el gen en la
base o entre los elegidos) y se comprueba: cobertura, cambios de marco, codones de parada internos y
control de parálogo (identidad de la reconstruccion con el gen buscado frente al parálogo vecino).
ACTL7A de Sus: ademas, encadenado exacto del CDS del OE1 (KAO0126703.1) sobre el ensamblaje nuevo.
Salida: reconstruccion/reconstrucciones.csv y reconstruccion/<caso>.{prot,cds}.fasta
"""
import csv, re
from comun import R, fasta, escribir, tr, rc, OE1_FINAL
from encadenar import encadenar

O = R / "reconstruccion"
CONSULTA = {"FBXO43__Equus_caballus": "FBXO43|Ceratotherium_simum",
            "ACTL7A__Ceratotherium_simum": "ACTL7A|Equus_caballus",
            "ACTL7A__Sus_scrofa": "ACTL7A|Sus_scrofa"}

def ident(a, b):
    """identidad global (Needleman-Wunsch, +1/-1, hueco -2) sobre columnas alineadas sin hueco"""
    n, m = len(a), len(b)
    prev = [-2 * j for j in range(m + 1)]
    P = [[0] * (m + 1) for _ in range(n + 1)]; P[0] = prev[:]
    for i in range(1, n + 1):
        P[i][0] = -2 * i
        for j in range(1, m + 1):
            P[i][j] = max(P[i-1][j-1] + (1 if a[i-1] == b[j-1] else -1), P[i-1][j] - 2, P[i][j-1] - 2)
    i, j, iguales, cols = n, m, 0, 0
    while i and j:
        if P[i][j] == P[i-1][j-1] + (1 if a[i-1] == b[j-1] else -1):
            iguales += a[i-1] == b[j-1]; cols += 1; i -= 1; j -= 1
        elif P[i][j] == P[i-1][j] - 2: i -= 1
        else: j -= 1
    return iguales / cols

filas = []
for caso, q in CONSULTA.items():
    (ctg, reg), = fasta(O / f"{caso}.region.fna").items()
    reg = reg.upper()
    alns, cur = [], None
    for l in open(O / f"{caso}.gff"):
        if l.startswith("##PAF"):
            f = l.split("\t"); cur = {"q": f[1], "qlen": int(f[2]), "qs": int(f[3]), "qe": int(f[4]), "strand": f[5], "cds": []}
            alns.append(cur)
        elif "\tmRNA\t" in l:
            cur["fs"] = int(re.search(r"Frameshift=(\d+)", l).group(1)) if "Frameshift=" in l else 0
            cur["id"] = float(re.search(r"Identity=([\d.]+)", l).group(1))
        elif "\tCDS\t" in l:
            f = l.split("\t"); cur["cds"].append((int(f[3]), int(f[4])))
        elif "\tstop_codon\t" in l:
            f = l.split("\t"); cur["stop"] = (int(f[3]), int(f[4]))
    a = [x for x in alns if x["q"] == q][0]
    segs = sorted(a["cds"])            # el CDS de miniprot ya incluye el codon de parada
    nt = "".join(reg[s - 1:e] for s, e in segs)
    if a["strand"] == "-": nt = rc(nt)
    p = tr(nt); p = p[:-1] if p.endswith("*") else p
    gen = caso.split("__")[0]
    base = fasta(R / f"base/{gen}.prot.fasta")
    i_gen = ident(p, base["Bos_taurus"])
    par = {k: s for k, s in fasta(O / f"{caso}.q.faa").items() if k.startswith("PARALOGO")}
    i_par = max((ident(p, s) for s in par.values()), default=float("nan"))
    nota = ""
    if caso == "ACTL7A__Sus_scrofa":
        oe1 = fasta(OE1_FINAL / "ACTL7A.cds.fasta")["Sus_scrofa"]
        ex, d = encadenar(oe1, reg if a["strand"] == "+" else rc(reg))
        nota = f"CDS del OE1 (KAO0126703.1) frente al ensamblaje nuevo: {len(d)} diferencias; proteina identica: {p == fasta(OE1_FINAL / 'ACTL7A.prot.fasta')['Sus_scrofa']}"
    ok = a["fs"] == 0 and "*" not in p and len(nt) % 3 == 0 and p.startswith("M") and (a["qe"] - a["qs"]) / a["qlen"] >= 0.95
    filas.append([caso, ctg, a["strand"], ";".join(f"{s}-{e}" for s, e in segs), len(segs), q, f"{a['id']:.4f}",
                  f"{(a['qe'] - a['qs']) / a['qlen']:.4f}", a["fs"], p.count("*"), len(p), f"{i_gen:.3f}", f"{i_par:.3f}",
                  "OK" if ok else "REVISAR", nota])
    escribir(O / f"{caso}.prot.fasta", {caso.split("__")[1]: p})
    escribir(O / f"{caso}.cds.fasta", {caso.split("__")[1]: nt.upper()})
    print(*filas[-1], sep=" | ")

with open(O / "reconstrucciones.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["caso", "region", "hebra", "exones_en_region", "n_exones", "consulta", "identidad_miniprot", "cobertura",
                "cambios_marco", "paradas_internas", "aa", "identidad_con_Bos_mismo_gen", "identidad_con_paralogo", "estado", "nota"])
    w.writerows(filas)
