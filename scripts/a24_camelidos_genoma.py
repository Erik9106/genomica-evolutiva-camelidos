"""a24. Contraste de las 147 secuencias de camelidos (7 especies x 21 genes) con su genoma.

Las secuencias de camelidos de la matriz vienen de rehacer/final del OE1 (solo lectura) y no pasaron por el
contraste de a05. Procedencia (tablas/OE1_procedencia_294.csv del OE1):
  - 83 de RefSeq (XP_): C. ferus 21, C. bactrianus 20, C. dromedarius 21 (STIMATE = XP_010983437.2, LOC105093287,
    anadido en el paso 8 del LOG del OE1 y ausente de seleccion_final_isoformas.csv), V. pacos 21. Entre ellas, 6
    con exon restituido y 1 con reinicio N-terminal.
  - 64 reconstrucciones propias: V. vicugna, L. guanicoe y L. glama (21 cada una; ensamblajes sin anotacion) y
    WBP2NL de C. bactrianus (exon 7 espurio de RefSeq retirado, paso 9 del LOG).
  83 + 64 = 147. El cuadre 82 + 63 del traspaso no contaba STIMATE de dromedario ni WBP2NL de C. bactrianus.

RefSeq: locus del gen (FASTA_GENE de NCBI Datasets, buscado por la accesion de proteina), miniprot de la
proteina del OE1 sobre el locus y encadenado exacto del CDS del OE1 sobre el locus (encadenar.py), como a05.
Ademas se compara la proteina del OE1 con la XP_ vigente en RefSeq.
WBP2NL de C. bactrianus: el mismo encadenado sobre el locus del OE1 (rehacer/taxones_ausentes, gen +-5 kb;
el de NCBI acaba antes del ultimo exon real).
Estado: COINCIDE si el encadenado no deja ninguna diferencia (criterio de a05). La cobertura del encadenado no
cuenta los microexones (el "ATG" de CALM1), por eso se da aparte.
Reconstrucciones de Lamini: blastn del CDS contra el ensamblaje (datos_genomicos/bases_blast del OE1), region del
mejor bloque colineal (identidad >= 95 %, +-10 kb), extraida del .fna.gz y encadenado del CDS sobre ella. En
L. glama se prueban los dos ensamblajes (Fan 2020 y el cromosomico HiC), porque el OE1 uso uno u otro segun el gen.

Uso:  python a24_camelidos_genoma.py descargar   -> locus_camelidos/ncbi/
      python a24_camelidos_genoma.py preparar    -> locus_camelidos/pares/*.{locus.fna,q.faa}, recons/*.cds.fna
      (WSL) a24_camelidos_wsl.sh                 -> pares/*.gff, recons/*.<ensamblaje>.blast.tsv
      python a24_camelidos_genoma.py regiones    -> recons/*.<ensamblaje>.region.fna
      python a24_camelidos_genoma.py leer        -> locus_camelidos/contraste_camelidos.csv, diferencias_camelidos.csv
      python a24_camelidos_genoma.py corregir    -> parchea final/, alineamientos/ y seleccion/ (solo la matriz del curso)

Correcciones (reglas de a08; el OE1 no se toca):
  (a) cambio de marco frente al locus (XP_ con "frameshifts :: corrected N indel(s)" en RefSeq, o exon restituido
      por el OE1 sin una base del genoma): se enmascara el codon del sitio y sus dos vecinos (NNN / X).
  (b) indel en marco donde el genoma tiene un codon que el CDS no (PLCZ1 de C. ferus y C. dromedarius: la
      restitucion del OE1 tomo el GT de GTA por un donante): se instala el codon del genoma. El CDS corregido debe
      encadenarse sin diferencias.
  Ambas conservan las posiciones del alineamiento (el codon instalado ocupa la columna de hueco que ya tenian, frente
  a la Val de los demas camelidos), asi que se parchean prot.aln, in/ y los filtrados sin realinear; se comprueba que
  el hilado y el filtro de a09 sobre el alineamiento parcheado reproducen los filtrados parcheados.
"""
import csv, gzip, json, sys, time, urllib.request, zipfile
from collections import defaultdict
from comun import R, OE1, GENES, fasta, fasta_lista, escribir, tr, rc, gid
from encadenar import encadenar, CORTO

API = "https://api.ncbi.nlm.nih.gov/datasets/v2"
L = R / "locus_camelidos"
NC, PAR, REC = L / "ncbi", L / "pares", L / "recons"
OE1_FINAL = OE1 / "rehacer/final"
GENOMAS = OE1 / "datos_genomicos/genomas_comprimidos"
CAM = ["Camelus_ferus", "Camelus_bactrianus", "Camelus_dromedarius", "Vicugna_pacos",
       "Vicugna_vicugna", "Lama_guanicoe", "Lama_glama"]
ENS = {"Vicugna_vicugna": ["V.vicugna"], "Lama_guanicoe": ["L.guanicoe"],
       "Lama_glama": ["L.glama_Fan2020", "L.glama_chrom"]}
WBP2NL_BAC = "105073191"
proc = [r for r in csv.DictReader(open(OE1 / "tablas/OE1_procedencia_294.csv")) if r["taxon"] in CAM]
assert len(proc) == 147, len(proc)
refseq = [r for r in proc if r["acc"].startswith("XP_")]
recons = [r for r in proc if not r["acc"].startswith("XP_")]
assert len(refseq) == 83 and len(recons) == 64, (len(refseq), len(recons))

def get(url, data=None):
    for k in range(5):
        try:
            req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"} if data else {})
            with urllib.request.urlopen(req, timeout=300) as f:
                return f.read()
        except Exception as e:
            print("  reintento", k, e); time.sleep(3 * (k + 1))
    raise SystemExit("fallo " + url)

def seq_oe1(g, t):
    return fasta(OE1_FINAL / f"{g}.prot.fasta")[t], fasta(OE1_FINAL / f"{g}.cds.fasta")[t]

paso = sys.argv[1]

if paso == "descargar":
    NC.mkdir(parents=True, exist_ok=True)
    genes = {}
    accs = [r["acc"] for r in refseq]
    for k in range(0, len(accs), 20):
        d = json.loads(get(f"{API}/gene/accession/{','.join(accs[k:k + 20])}"))
        for rep in d["reports"]:
            x = rep["gene"]
            for q in rep.get("query", []):
                genes[q] = {"gene_id": x["gene_id"], "simbolo": x["symbol"], "taxon": x["taxname"],
                            "anotaciones": [(a.get("assembly_accession"), a.get("annotation_name"),
                                             [l.get("genomic_accession_version") for l in a.get("genomic_locations", [])])
                                            for a in x.get("annotations", [])]}
        time.sleep(0.4)
    falt = [a for a in accs if a not in genes]
    assert not falt, falt
    json.dump(genes, open(NC / "genes_camelidos.json", "w"), indent=1)
    ids = sorted({v["gene_id"] for v in genes.values()} | {WBP2NL_BAC}, key=int)
    print("accesiones", len(genes), " GeneID", len(ids))
    body = json.dumps({"gene_ids": [int(i) for i in ids],
                       "include_annotation_type": ["FASTA_PROTEIN", "FASTA_CDS", "FASTA_GENE"]}).encode()
    (NC / "paquete.zip").write_bytes(get(f"{API}/gene/download", body))
    with zipfile.ZipFile(NC / "paquete.zip") as z:
        z.extractall(NC)
    sys.exit()

D = NC / "ncbi_dataset/data"
genes = json.load(open(NC / "genes_camelidos.json")) if (NC / "genes_camelidos.json").exists() else {}

def loci_por_gid():
    out = defaultdict(list)
    for h, s in fasta_lista(D / "gene.fna"):
        out[gid(h)].append((h, s))
    return out

def pares_refseq():
    """(gen, taxon, accesion o GeneID, gene_id, procedencia)"""
    out = [(r["gene"], r["taxon"], r["acc"], genes[r["acc"]]["gene_id"], r["procedencia"]) for r in refseq]
    out.append(("WBP2NL", "Camelus_bactrianus", "reconstruccion OE1", WBP2NL_BAC, "reconstruccion propia"))
    return out

if paso == "preparar":
    PAR.mkdir(parents=True, exist_ok=True); REC.mkdir(parents=True, exist_ok=True)
    loci = loci_por_gid()
    for g, t, acc, gi, _ in pares_refseq():
        assert len(loci[gi]) == 1, (g, t, gi, [h for h, _ in loci[gi]])
        (h, s), = loci[gi]
        if gi == WBP2NL_BAC:
            # el locus de NCBI acaba con el exon 7 espurio de RefSeq: el ultimo exon real (30766-31160 del locus
            # del OE1) queda fuera. Se usa el locus del OE1 (gen +-5 kb, NC_133550.1:64337511-64373491)
            (h, s), = fasta(OE1 / "rehacer/taxones_ausentes/WBP2NL__Camelus_bactrianus_locus.fna",
                            clave=lambda x: x).items()
        p, _ = seq_oe1(g, t)
        with open(PAR / f"{g}__{t}.locus.fna", "w", newline="\n") as f:
            f.write(f">{h.split()[0]}\n{s}\n")
        with open(PAR / f"{g}__{t}.q.faa", "w", newline="\n") as f:
            f.write(f">{acc.replace(' ', '_')}\n{p}\n")
    n = 0
    for r in recons:
        if r["taxon"] not in ENS: continue
        _, c = seq_oe1(r["gene"], r["taxon"])
        with open(REC / f"{r['gene']}__{r['taxon']}.cds.fna", "w", newline="\n") as f:
            f.write(f">{r['gene']}__{r['taxon']}\n{c}\n")
        n += 1
    print("pares RefSeq", len(pares_refseq()), " reconstrucciones Lamini", n)
    sys.exit()

def bloque(tsv):
    """Mejor bloque colineal: HSP con identidad >= 95 %, agrupados por secuencia y hebra y cortados en saltos
    > 300 kb; gana el que cubre mas CDS (desempate: bits). Devuelve (secuencia, ini, fin, hebra, cobertura, bits,
    cobertura del segundo bloque)."""
    hs = defaultdict(list)
    for l in open(tsv):
        f = l.split("\t")
        qs, qe, ss, se, pid, bits = int(f[1]), int(f[2]), int(f[3]), int(f[4]), float(f[5]), float(f[7])
        if pid < 95: continue
        hs[(f[0], "+" if se > ss else "-")].append((min(ss, se), max(ss, se), qs, qe, bits))
    cand = []
    for (sq, hb), v in hs.items():
        v.sort(); grupo = [v[0]]
        for x in v[1:] + [None]:
            if x is not None and x[0] - grupo[-1][1] <= 300_000:
                grupo.append(x); continue
            cub = set()
            for _, _, a, b, _ in grupo: cub.update(range(a, b + 1))
            cand.append((len(cub), sum(x[4] for x in grupo), sq, min(x[0] for x in grupo),
                         max(x[1] for x in grupo), hb))
            if x is not None: grupo = [x]
    cand.sort(reverse=True)
    if not cand: return None
    c = cand[0]
    return c[2], c[3], c[4], c[5], c[0], c[1], cand[1][0] if len(cand) > 1 else 0

if paso == "regiones":
    pedir = defaultdict(list)          # ensamblaje -> [(secuencia, ini, fin, salida)]
    for r in recons:
        for e in ENS.get(r["taxon"], []):
            b = bloque(REC / f"{r['gene']}__{r['taxon']}.{e}.blast.tsv")
            if b is None: print("sin bloque", r["gene"], r["taxon"], e); continue
            sq, a, z, hb, *_ = b
            pedir[e].append((sq, max(1, a - 10_000), z + 10_000, hb, REC / f"{r['gene']}__{r['taxon']}.{e}.region.fna"))
    for e, v in pedir.items():
        por_sq = defaultdict(list)
        for x in v: por_sq[x[0]].append(x)
        t0 = time.time(); hechos = 0
        with gzip.open(GENOMAS / f"{e}.fna.gz", "rt") as f:
            nombre, trozos = None, []
            def volcar():
                global hechos
                if nombre in por_sq:
                    s = "".join(trozos)
                    for sq, a, z, hb, out in por_sq[nombre]:
                        reg = s[a - 1:z]
                        if hb == "-": reg = rc(reg)
                        open(out, "w", newline="\n").write(f">{sq}:{a}-{min(z, len(s))}({hb})\n{reg.upper()}\n")
                        hechos += 1
            for l in f:
                if l.startswith(">"):
                    volcar(); nombre, trozos = l[1:].split()[0], []
                elif nombre in por_sq:
                    trozos.append(l.strip())
            volcar()
        print(e, "regiones", hechos, "de", len(v), f"{time.time() - t0:.0f} s")
    sys.exit()

if paso == "corregir":
    import math
    A = R / "alineamientos"
    acciones = defaultdict(list)                     # (gen, taxon) -> [("mascara", [codones]) | ("insertar", i0, nt)]
    for d in csv.DictReader(open(L / "diferencias_camelidos.csv")):
        if d["tipo"] != "exon": raise SystemExit(f"diferencia no prevista: {d}")
        if "cambio de marco" in d["efecto"]:
            c = int(d["efecto"].split("@codon")[1].split()[0])
            acciones[(d["gen"], d["taxon"])].append(("mascara", [c - 1, c, c + 1]))
        elif d["cds"] == "" and len(d["locus"]) % 3 == 0 and (int(d["nt_cds"]) - 1) % 3 == 0:
            acciones[(d["gen"], d["taxon"])].append(("insertar", int(d["nt_cds"]) - 1, d["locus"]))
        else:
            raise SystemExit(f"diferencia no prevista: {d}")
    corr = []
    for (g, t), acc in sorted(acciones.items()):
        Pf, Cf = fasta(R / f"final/{g}.prot.fasta"), fasta(R / f"final/{g}.cds.fasta")
        Pi, Ci = fasta(A / f"in/{g}.faa"), fasta(A / f"in/{g}.cds.fna")
        al = fasta(A / f"{g}.prot.aln.fasta")
        assert Pf == Pi and Cf == Ci, (g, "final/ e in/ ya no coinciden")
        assert Cf[t].upper() == seq_oe1(g, t)[1].upper(), (g, t, "ya corregido: no se aplica dos veces")
        assert len({a[0] for a in acc}) == 1, (g, t, "mascara e insercion en la misma secuencia: no previsto")
        n = len(al); umbral = math.ceil(n * 12 / 14); Lc = len(al[t])
        keep0 = [j for j in range(Lc) if sum(al[k][j] != "-" for k in al) >= umbral]
        cds, fila = list(Cf[t].upper()), list(al[t])
        col = [j for j, a in enumerate(fila) if a != "-"]          # columna de cada residuo (base 0)
        cambios = []
        for a in sorted(acc, key=lambda x: -x[1] if x[0] == "insertar" else 0):   # inserciones de 3' a 5'
            if a[0] == "mascara":
                for c in a[1]:
                    cds[3 * (c - 1):3 * c] = list("NNN"); fila[col[c - 1]] = "X"
                cambios.append(("enmascarar", " ".join(map(str, a[1]))))
            else:
                _, i0, ntg = a
                r = i0 // 3                                          # residuos previos
                huecos = list(range(col[r - 1] + 1, col[r]))
                assert len(huecos) == len(ntg) // 3, (g, t, huecos)
                for k, j in enumerate(huecos):
                    otros = [al[x][j] for x in al if x.split("_")[0] in ("Camelus", "Vicugna", "Lama") and x != t]
                    assert fila[j] == "-" and tr(ntg[3 * k:3 * k + 3]) in otros, (g, t, j, otros)
                    fila[j] = tr(ntg[3 * k:3 * k + 3])
                cds[i0:i0] = list(ntg)
                cambios.append(("instalar genoma", f"+{tr(ntg)}{r + 1} ({ntg}, columna {huecos[0] + 1} de prot.aln)"))
        cds, fila = "".join(cds), "".join(fila)
        prot = tr(cds)
        assert fila.replace("-", "") == prot and len(fila) == Lc
        if any(x[0] == "insertar" for x in acc):                   # el CDS corregido se encadena sin diferencias
            (_, loc), = fasta(PAR / f"{g}__{t}.locus.fna").items()
            assert not encadenar(cds, loc)[1], (g, t, "el CDS corregido no se encadena sin diferencias")
        al[t] = fila
        keep1 = [j for j in range(Lc) if sum(al[k][j] != "-" for k in al) >= umbral]
        assert keep1 == keep0, (g, t, "el filtro de columnas cambiaria: hay que rehilar")
        # filtrados (y, si existen, los sin enmascarar de a10): mismas columnas
        codfila = []; i = 0
        for a_ in fila:
            if a_ == "-": codfila.append("---")
            else: codfila.append(cds[i:i + 3]); i += 3
        for suf in ("", ".sin_enmascarar"):
            fp, fc = A / f"{g}.prot.filt{suf}.fasta", A / f"{g}.codon.filt{suf}.fasta"
            if not fp.exists(): continue
            PF, CF = fasta(fp), fasta(fc)
            pf, cf = list(PF[t]), list(CF[t])
            for jj, j in enumerate(keep0):
                nuevo = fila[j].upper()
                if pf[jj] == nuevo: continue
                if suf == "" and pf[jj] == "X" and cf[3 * jj:3 * jj + 3] == list("NNN"): continue   # ya enmascarado por a10
                pf[jj] = nuevo; cf[3 * jj:3 * jj + 3] = list(codfila[j])
            PF[t], CF[t] = "".join(pf), "".join(cf)
            escribir(fp, PF); escribir(fc, CF)
        Pf[t] = Pi[t] = prot; Cf[t] = Ci[t] = cds
        escribir(R / f"final/{g}.prot.fasta", Pf); escribir(R / f"final/{g}.cds.fasta", Cf)
        escribir(A / f"in/{g}.faa", Pi); escribir(A / f"in/{g}.cds.fna", Ci)
        with open(A / f"{g}.prot.aln.fasta", "w", newline="\n") as f:      # formato de MAFFT: lineas de 60
            for k, v in al.items():
                f.write(f">{k}\n" + "".join(v[i:i + 60] + "\n" for i in range(0, len(v), 60)))
        accn = next(r["acc"] for r in proc if r["gene"] == g and r["taxon"] == t)
        for ac, cam in cambios:
            corr.append([g, t, accn, ac, cam])
            print(g, t, accn, ac, cam)
    # comprobacion: el hilado y el filtro de a09 sobre lo parcheado reproducen los filtrados (sin enmascarar de a10)
    for g in sorted({g for g, _ in acciones}):
        al, C = fasta(A / f"{g}.prot.aln.fasta"), fasta(A / f"in/{g}.cds.fna")
        n, Lc = len(al), len(next(iter(al.values()))); umbral = math.ceil(n * 12 / 14)
        keep = [j for j in range(Lc) if sum(al[k][j] != "-" for k in al) >= umbral]
        suf = ".sin_enmascarar" if (A / f"{g}.prot.filt.sin_enmascarar.fasta").exists() else ""
        PF, CF = fasta(A / f"{g}.prot.filt{suf}.fasta"), fasta(A / f"{g}.codon.filt{suf}.fasta")
        for k, ap in al.items():
            nt, out, i = C[k].upper(), [], 0
            for a_ in ap:
                if a_ == "-": out.append("---")
                else: out.append(nt[i:i + 3]); i += 3
            assert i == len(nt)
            assert "".join(ap[j] for j in keep).upper() == PF[k], (g, k, "prot")
            assert "".join(out[j] for j in keep) == CF[k], (g, k, "codon")
            assert tr(CF[k].replace("---", "")) == PF[k].replace("-", ""), (g, k, "traduccion")
        if suf:          # el enmascarado de a10 solo difiere en sus taxones; las secuencias corregidas, iguales
            M = fasta(A / f"{g}.prot.filt.fasta")
            for t in {t for g_, t in acciones if g_ == g}:
                assert M[t] == PF[t], (g, t, "filtrado de a10")
        print("comprobado", g, "filtrado" + suf)
    with open(R / "seleccion/correcciones_camelidos.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["gen", "taxon", "proteina_OE1", "accion", "codones / cambio"]); w.writerows(corr)
    # procedencia_33: nota en las secuencias corregidas
    filas = list(csv.reader(open(R / "seleccion/procedencia_33.csv")))
    for x in filas[1:]:
        if (x[0], x[1]) in acciones:
            cs = [c for g_, t_, _, a_, c in corr if (g_, t_) == (x[0], x[1])]
            x[2] = str(len(fasta(R / f"final/{x[0]}.prot.fasta")[x[1]]))
            if "a24" not in x[3]: x[3] += "; contraste con el genoma (a24): " + " | ".join(cs)
    with open(R / "seleccion/procedencia_33.csv", "w", newline="") as f:
        csv.writer(f).writerows(filas)
    sys.exit()

# ---------------------------------------------------------------- leer
# leer_gff y efecto: copiadas de a05_locus.py (importarlo ejecutaria su lectura y reescribiria sus CSV)
import re

def leer_gff(p):
    alns, cur = [], None
    for l in open(p):
        if l.startswith("##PAF"):
            f = l.rstrip("\n").split("\t")
            cur = {"qlen": int(f[2]), "qs": int(f[3]), "qe": int(f[4]), "strand": f[5], "ctg": f[6],
                   "AS": int(re.search(r"AS:i:(-?\d+)", l).group(1)), "cds": []}
            alns.append(cur)
        elif not l.startswith("#") and "\tmRNA\t" in l:
            at = dict(kv.split("=", 1) for kv in l.rstrip("\n").split("\t")[8].split(";") if "=" in kv)
            cur.update(ident=float(at.get("Identity", 0)), fs=int(at.get("Frameshift", 0)), stop=int(at.get("StopCodon", 0)))
        elif not l.startswith("#") and "\tCDS\t" in l:
            f = l.split("\t"); cur["cds"].append((int(f[3]), int(f[4])))
    return alns

def efecto(cds, tipo, i, gc, gl, *_):
    if tipo != "exon":
        return f"{tipo}@nt{i + 1}"
    if len(gc) == len(gl):
        out = []
        for k, (x, y) in enumerate(zip(gc, gl)):
            if x == y: continue
            q = i + k; c0 = q - q % 3
            cod_p = cds[c0:c0 + 3]; cod_g = cod_p[:q % 3] + y + cod_p[q % 3 + 1:]
            a, b = tr(cod_p), tr(cod_g)
            out.append(f"{a}{c0 // 3 + 1}{b}" if a != b else f"sinonima@codon{c0 // 3 + 1}")
        return ";".join(out)
    d = len(gc) - len(gl)
    return f"indel {'+' if d > 0 else ''}{d} nt en el CDS @codon{i // 3 + 1}" + (" (cambio de marco)" if d % 3 else "")

def contraste_cds(cds, loc):
    ex, dd = encadenar(cds, loc)
    cub = lambda e: sum(b - a for a, b, _ in e)
    if cub(ex) < 0.5 * len(cds):
        ex2, dd2 = encadenar(cds, rc(loc))
        if cub(ex2) > cub(ex): ex, dd = ex2, dd2
    n_ex = 1 + sum(1 for (a1, b1, p1), (a2, b2, p2) in zip(ex, ex[1:]) if p2 - (p1 + b1 - a1) > CORTO)
    return ex, dd, n_ex, cub(ex)

refseq_prot = {h.split()[0]: s for h, s in fasta_lista(D / "protein.faa")}
filas, difs = [], []
for g, t, acc, gi, pr in pares_refseq():
    p, cds = seq_oe1(g, t)
    (ctg, loc), = fasta(PAR / f"{g}__{t}.locus.fna").items()
    alns = sorted(leer_gff(PAR / f"{g}__{t}.gff"), key=lambda a: -a["AS"])
    a = alns[0] if alns else None
    ex, dd, n_ex, cub = contraste_cds(cds, loc)
    ef = [efecto(cds.upper(), *x) for x in dd]
    for x, e in zip(dd, ef): difs.append([g, t, acc, ctg, x[0], x[1] + 1, x[2], x[3], e])
    xp = refseq_prot.get(acc)
    if acc.startswith("XP_"):
        vs = ("igual" if xp == p else "ausente del paquete" if xp is None else
              f"distinta ({len(xp)} aa frente a {len(p)})")
    else:
        vs = "no aplica"
    filas.append([g, t, pr, acc, gi, ctg, len(p), f"{a['ident']:.4f}" if a else "", a["fs"] if a else "",
                  len(a["cds"]) if a else "", n_ex, f"{cub / len(cds):.4f}", len(dd), " | ".join(ef), vs,
                  "COINCIDE" if not dd else "DIFIERE"])

for r in recons:
    g, t = r["gene"], r["taxon"]
    if t not in ENS: continue
    p, cds = seq_oe1(g, t)
    mejor = None
    for e in ENS[t]:
        rf = REC / f"{g}__{t}.{e}.region.fna"
        if not rf.exists(): continue
        b = bloque(REC / f"{g}__{t}.{e}.blast.tsv")
        (ctg, loc), = fasta(rf).items()
        ex, dd, n_ex, cub = contraste_cds(cds, loc)
        res = (len(dd), e, ctg, ex, dd, n_ex, cub, b)
        if mejor is None or res[0] < mejor[0]: mejor = res
        if not dd: break
    _, e, ctg, ex, dd, n_ex, cub, b = mejor
    ef = [efecto(cds.upper(), *x) for x in dd]
    for x, z in zip(dd, ef): difs.append([g, t, f"reconstruccion OE1 ({e})", ctg, x[0], x[1] + 1, x[2], x[3], z])
    filas.append([g, t, r["procedencia"], f"reconstruccion OE1 ({e})", "", ctg, len(p), "", "", "", n_ex,
                  f"{cub / len(cds):.4f}", len(dd), " | ".join(ef),
                  f"bloque blastn: {b[4]} nt de CDS a >= 95 %; segundo bloque {b[6]} nt",
                  "COINCIDE" if not dd else "DIFIERE"])

cab = ["gen", "taxon", "procedencia_OE1", "proteina", "gene_id", "secuencia_genomica", "aa", "identidad_miniprot",
       "cambios_marco_miniprot", "exones_miniprot", "exones_encadenado", "cds_encadenado", "diferencias_cds_locus",
       "efecto (proteina-codon-genoma)", "XP_ vigente en RefSeq / bloque blastn", "estado"]
with open(L / "contraste_camelidos.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(cab); w.writerows(sorted(filas, key=lambda x: (x[0], CAM.index(x[1]))))
with open(L / "diferencias_camelidos.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gen", "taxon", "origen", "secuencia_genomica", "tipo", "nt_cds", "cds", "locus", "efecto"])
    w.writerows(difs)
rev = [x for x in filas if x[-1] != "COINCIDE"]
print("secuencias", len(filas), " coinciden", len(filas) - len(rev), " revisar", len(rev))
for x in rev: print("  ", x[0], x[1], x[2], x[3], x[5], "cub", x[11], "difs", x[12], x[13][:200], "|", x[14])
for x in filas:
    if x[14] not in ("igual", "no aplica") and not x[14].startswith("bloque"): print("  XP_:", x[0], x[1], x[3], x[14])
