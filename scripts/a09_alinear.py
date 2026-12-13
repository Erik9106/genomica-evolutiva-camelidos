"""a09. Alineamientos de la matriz de 33 taxones (receta de ../scripts/05_alinear.py y del OE1, pasos 4-6).

  python a09_alinear.py preparar  -> alineamientos/in/<GEN>.{faa,cds.fna}
  (WSL) a09_mafft_wsl.sh          -> alineamientos/<GEN>.prot.aln.fasta  (L-INS-i: --localpair --maxiterate 1000)
  python a09_alinear.py hilar     -> <GEN>.codon.filt.fasta, <GEN>.prot.filt.fasta, resumen y tramos aberrantes

Hilado de codones con verificacion de traduccion; los codones enmascarados (NNN, X) se conservan como datos
ausentes. Filtro de bloques: columna conservada si tiene residuo en >= ceil(n*12/14) taxones (n = taxones del
gen). Barrido de tramos: ventanas de 15 columnas; se marca un taxon cuya identidad con el consenso de los demas
es < 0.40 donde los demas tienen >= 0.80 de identidad media con ese consenso.
"""
import sys, csv, math, collections
from comun import R, GENES, fasta, escribir, tr

A = R / "alineamientos"

if sys.argv[1] == "preparar":
    (A / "in").mkdir(parents=True, exist_ok=True)
    for g in GENES:
        P, C = fasta(R / f"final/{g}.prot.fasta"), fasta(R / f"final/{g}.cds.fasta")
        for k in P:
            assert tr(C[k]) == P[k], (g, k)
        escribir(A / f"in/{g}.faa", P); escribir(A / f"in/{g}.cds.fna", C)
    print("preparados", len(GENES))

elif sys.argv[1] == "hilar":
    filas, avisos = [], []
    for g in GENES:
        al = fasta(A / f"{g}.prot.aln.fasta")
        C = fasta(A / f"in/{g}.cds.fna")
        cod = {}
        for k, ap in al.items():
            nt, out, i = C[k].upper(), [], 0
            for a in ap:
                if a == "-": out.append("---")
                else: out.append(nt[i:i + 3]); i += 3
            assert i == len(nt), (g, k)
            cod[k] = "".join(out)
            assert tr(cod[k].replace("---", "")) == ap.replace("-", "").upper(), (g, k)
        n, L = len(al), len(next(iter(al.values())))
        umbral = math.ceil(n * 12 / 14)
        keep = [j for j in range(L) if sum(al[k][j] != "-" for k in al) >= umbral]
        alf = {k: "".join(v[j] for j in keep).upper() for k, v in al.items()}
        codf = {k: "".join(v[3 * j:3 * j + 3] for j in keep) for k, v in cod.items()}
        escribir(A / f"{g}.prot.filt.fasta", alf)
        escribir(A / f"{g}.codon.filt.fasta", codf)
        Lf, W = len(keep), 15
        for k in alf:
            otros = [v for kk, v in alf.items() if kk != k]
            for s in range(0, max(1, Lf - W + 1)):
                cols = range(s, s + W)
                cons = [collections.Counter(o[j] for o in otros if o[j] not in "-X").most_common(1) for j in cols]
                cons = [c[0][0] if c else "-" for c in cons]
                mine = [alf[k][j] for j in cols]
                pares = [(a, c) for a, c in zip(mine, cons) if a not in "-X" and c != "-"]
                if len(pares) < 10: continue
                idk = sum(a == c for a, c in pares) / len(pares)
                ido = sum(sum(o[j] == cons[t] for t, j in enumerate(cols) if o[j] != "-")
                          / max(1, sum(o[j] != "-" for j in cols)) for o in otros) / len(otros)
                if idk < 0.40 and ido >= 0.80:
                    avisos.append([g, k, s, s + W, f"{idk:.2f}", f"{ido:.2f}"])
        gaps = sum(v.count("-") for v in alf.values()) / (n * max(1, Lf))
        filas.append([g, n, L, Lf, f"{gaps:.4f}"])
        print(g, n, L, "->", Lf, f"huecos {gaps:.4f}")
    with open(A / "resumen_alineamientos.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["gen", "taxones", "columnas", "columnas_filtradas", "frac_huecos"]); w.writerows(filas)
    with open(A / "tramos_aberrantes.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["gen", "taxon", "ini", "fin", "id_taxon", "id_resto"]); w.writerows(avisos)
    print("ventanas marcadas:", len(avisos))
    tramos = collections.Counter((a[0], a[1]) for a in avisos)
    for (g, k), nv in sorted(tramos.items()): print("  ", g, k, "ventanas:", nv)
