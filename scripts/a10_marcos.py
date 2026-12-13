"""a10. ¿Los tramos marcados por el barrido (a09) son lecturas en otro marco o divergencia real?

Para cada (gen, taxon) marcado, se toma su CDS en el tramo (union de ventanas, columnas filtradas, +-10) y se
traduce en los tres marcos; cada traduccion se compara (identidad global) con el tramo del pariente de
referencia. Si otro marco se parece claramente mas que el marco leido (>= 0.15 de identidad por encima), el
tramo del modelo esta en otro marco que el resto de mamiferos: un cambio de marco real del genoma (los modelos
coinciden con su locus, a05) o un error de ensamblaje en una region repetitiva. Esos tramos no son homologos y
se enmascaran (codones -> NNN) en los alineamientos filtrados; los divergentes en el marco correcto se conservan
(como los de Mus del bloque anterior).
Salida: alineamientos/tramos_marco.csv; reescribe <GEN>.{codon,prot}.filt.fasta con el enmascarado y guarda los
alineamientos sin enmascarar como <GEN>.*.filt.sin_enmascarar.fasta
"""
import csv, collections, shutil
from comun import R, fasta, escribir, tr

A = R / "alineamientos"
REF = {"Canis_lupus_familiaris": "Felis_catus", "Felis_catus": "Canis_lupus_familiaris",
       "Phacochoerus_africanus": "Sus_scrofa", "Myotis_myotis": "Equus_caballus", "Manis_javanica": "Felis_catus",
       "Mus_musculus": "Homo_sapiens"}

def ident(a, b):
    n, m = len(a), len(b)
    if not n or not m: return 0.0
    P = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1): P[i][0] = -2 * i
    for j in range(m + 1): P[0][j] = -2 * j
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            P[i][j] = max(P[i-1][j-1] + (1 if a[i-1] == b[j-1] else -1), P[i-1][j] - 2, P[i][j-1] - 2)
    i, j, ig = n, m, 0
    while i and j:
        if P[i][j] == P[i-1][j-1] + (1 if a[i-1] == b[j-1] else -1): ig += a[i-1] == b[j-1]; i -= 1; j -= 1
        elif P[i][j] == P[i-1][j] - 2: i -= 1
        else: j -= 1
    return ig / max(n, m)

ven = collections.defaultdict(list)
for r in csv.DictReader(open(A / "tramos_aberrantes.csv")):
    ven[(r["gen"], r["taxon"])].append((int(r["ini"]), int(r["fin"])))

filas, mascara = [], collections.defaultdict(list)
for (g, t), w in sorted(ven.items()):
    orig = lambda suf: A / f"{g}.{suf}.filt.sin_enmascarar.fasta" if (A / f"{g}.{suf}.filt.sin_enmascarar.fasta").exists() \
        else A / f"{g}.{suf}.filt.fasta"                          # releer siempre sin enmascarar
    pf, cf = fasta(orig("prot")), fasta(orig("codon"))
    a, b = max(0, min(x for x, _ in w) - 10), min(len(pf[t]), max(y for _, y in w) + 10)
    nt = cf[t][3 * a:3 * b].replace("-", "")
    rt = REF[t] if (g, REF[t]) not in ven else "Homo_sapiens"     # la referencia no puede estar marcada ella misma
    ref = pf[rt][a:b].replace("-", "")
    ids = [ident(tr(nt[k:]), ref) for k in range(3)]
    otro = max(ids[1:])
    veredicto = "otro marco: enmascarar" if otro >= ids[0] + 0.15 else "mismo marco: divergencia, se conserva"
    filas.append([g, t, a, b, rt, f"{ids[0]:.2f}", f"{ids[1]:.2f}", f"{ids[2]:.2f}", veredicto])
    if veredicto.startswith("otro"):
        mascara[g].append((t, min(x for x, _ in w), max(y for _, y in w)))
    print(*filas[-1], sep=" | ")

with open(A / "tramos_marco.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["gen", "taxon", "col_ini", "col_fin", "referencia", "id_marco_leido", "id_marco+1", "id_marco+2", "veredicto"])
    w.writerows(filas)

for g, lst in mascara.items():
    for suf in ("codon", "prot"):
        src = A / f"{g}.{suf}.filt.fasta"
        bak = A / f"{g}.{suf}.filt.sin_enmascarar.fasta"
        if not bak.exists(): shutil.copy(src, bak)
    pf, cf = fasta(A / f"{g}.prot.filt.sin_enmascarar.fasta"), fasta(A / f"{g}.codon.filt.sin_enmascarar.fasta")
    for t, a, b in lst:
        p, c = list(pf[t]), list(cf[t])
        for j in range(a, b):
            if p[j] != "-": p[j] = "X"; c[3 * j:3 * j + 3] = "NNN"
        pf[t], cf[t] = "".join(p), "".join(c)
        print("enmascarado", g, t, f"columnas {a}-{b}")
    escribir(A / f"{g}.prot.filt.fasta", pf); escribir(A / f"{g}.codon.filt.fasta", cf)
