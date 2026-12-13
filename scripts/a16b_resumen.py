"""a16b. Tabla de las pruebas de topologia (a16_pruebas_wsl.sh): lnL y p-AU / p-SH / c-ELW del concatenado con
21 genes y sin ITPR, y puntuacion de cuartetos ASTRAL (absoluta y normalizada por el total de cuartetos de los
21 arboles por gen). Salida: arboles/contrastes/pruebas_topologia.csv
"""
import csv, re
from math import comb
from comun import R

C = R / "arboles/contrastes"
NOMBRES = {1: "T1 concatenado ((CET,Myotis),ZOO)", 2: "T2 ASTRAL (CET,(ZOO,Myotis))",
           3: "T3 concat. sin ITPR (CET,(PER,(FER,Myotis)))", 4: "T4 Foley 2023 (Myotis,(CET,ZOO))"}

def au(f):
    out, dentro = {}, False
    for l in open(f):
        if l.startswith("Tree      logL"): dentro = True; continue
        if dentro and re.match(r"\s+\d+ ", l):
            c = l.split(); k = int(c[0])
            # columnas: arbol logL deltaL bp-RELL s p-KH s p-SH s p-WKH s p-WSH s c-ELW s p-AU s
            out[k] = {"logL": c[1], "deltaL": c[2], "p_SH": c[7], "c_ELW": c[13], "p_AU": c[15]}
        elif dentro and l.startswith("deltaL"): break
    return out

if __name__ == "__main__":
    total = 0
    for l in open(R / "arboles/gene_trees.cds.nwk"):
        if l.strip(): total += comb(len(re.findall(r"[(,]([A-Za-z_]+):", l)), 4)
    a21, asi = au(C / "au_21genes.iqtree"), au(C / "au_sin_ITPR.iqtree")
    filas = []
    for k in range(1, 5):
        sc = float(re.findall(r"^Score: (\S+)", open(C / f"astral_puntua_T{k}.log").read(), re.M)[-1])
        filas.append([NOMBRES[k], a21[k]["logL"], a21[k]["deltaL"], a21[k]["p_AU"], a21[k]["p_SH"], a21[k]["c_ELW"],
                      asi[k]["logL"], asi[k]["deltaL"], asi[k]["p_AU"], asi[k]["p_SH"], asi[k]["c_ELW"],
                      int(sc), f"{sc / total:.5f}"])
    with open(C / "pruebas_topologia.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["topologia", "lnL_21genes", "deltaL_21", "pAU_21", "pSH_21", "cELW_21", "lnL_sin_ITPR", "deltaL_sinITPR",
                    "pAU_sinITPR", "pSH_sinITPR", "cELW_sinITPR", "cuartetos_ASTRAL", "cuartetos_normalizado"])
        w.writerows(filas)
    print(f"cuartetos totales en los 21 arboles: {total}")
    for fl in filas: print(fl)
