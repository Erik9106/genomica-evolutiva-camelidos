"""a03. Base fija de 19 taxones: los 14 del OE1 con Bos taurus corregida + 5 bovidos de la ampliacion.

- 14 del OE1: bioinformatica_OE1/rehacer/final (solo lectura). Bos taurus de los 8 genes corregidos se toma de
  ampliacion_bovidos/correccion_bos_taurus/estado_corregido/rehacer/final (se comprueba que los otros 13
  taxones de esos ficheros son identicos a los del OE1, es decir, que solo cambia Bos).
- 5 bovidos: ampliacion_bovidos/alineamientos/in (entradas sin alinear de la matriz de 23; Bison con los
  recortes N-terminales de CALM1 y PLCZ1 ya aplicados). Bos_grunniens no tiene WBP2NL.
Salida: base/<GEN>.{prot,cds}.fasta y seleccion/base_procedencia.csv
"""
import csv
from comun import R, BOV, OE1_FINAL, BOS_CORR, GENES, BOVIDOS, fasta, escribir, tr

(R / "base").mkdir(exist_ok=True)
filas = []
for g in GENES:
    P, C = fasta(OE1_FINAL / f"{g}.prot.fasta"), fasta(OE1_FINAL / f"{g}.cds.fasta")
    orig = {k: "OE1 rehacer/final" for k in P}
    if (BOS_CORR / f"{g}.prot.fasta").exists():
        Pc, Cc = fasta(BOS_CORR / f"{g}.prot.fasta"), fasta(BOS_CORR / f"{g}.cds.fasta")
        assert set(Pc) == set(P)
        for k in P:
            if k != "Bos_taurus":
                assert Pc[k] == P[k] and Cc[k] == C[k], (g, k)
        dif = sum(a != b for a, b in zip(P["Bos_taurus"], Pc["Bos_taurus"])) + abs(len(P["Bos_taurus"]) - len(Pc["Bos_taurus"]))
        P["Bos_taurus"], C["Bos_taurus"] = Pc["Bos_taurus"], Cc["Bos_taurus"]
        orig["Bos_taurus"] = f"correccion_bos_taurus/estado_corregido ({dif} residuos distintos del OE1)"
    Pb, Cb = fasta(BOV / f"alineamientos/in/{g}.faa"), fasta(BOV / f"alineamientos/in/{g}.cds.fna")
    for k in BOVIDOS:
        if k in Pb:
            P[k], C[k] = Pb[k], Cb[k]; orig[k] = "ampliacion_bovidos/alineamientos/in"
    for k in P:
        t = tr(C[k]); t = t[:-1] if t.endswith("*") else t
        assert t == P[k], (g, k)
        filas.append([g, k, len(P[k]), orig[k]])
    escribir(R / f"base/{g}.prot.fasta", P)
    escribir(R / f"base/{g}.cds.fasta", C)
    print(g, len(P))

with open(R / "seleccion/base_procedencia.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gen", "taxon", "aa", "procedencia"]); w.writerows(filas)
