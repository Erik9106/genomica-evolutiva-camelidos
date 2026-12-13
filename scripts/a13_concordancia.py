"""a13. Concordancia en el arbol concatenado: UFBoot, gCF (21 arboles de gen) y sCF (--scfl 100) por nodo.

Los nodos se nombran con los clados de a12 (mas Bovini, Camelus sin dromedario y alpaca + Lama).
Salida: arboles/concordancia_nodos.csv
"""
import csv
from comun import R
from a12_clados import particiones, CLADOS

C = R / "arboles/concat"
EXTRA = {"Bovini": {"Bos_taurus", "Bos_indicus", "Bos_grunniens", "Bison_bison", "Bison_bonasus", "Bubalus_bubalis"},
         "C. ferus + C. bactrianus": {"Camelus_ferus", "Camelus_bactrianus"},
         "alpaca + Lama": {"Vicugna_pacos", "Lama_guanicoe", "Lama_glama"},
         "Moschus + Bovidae": CLADOS["Bovidae"] | {"Moschus_berezovskii"},
         "Perissodactyla + Ferae": CLADOS["Perissodactyla"] | CLADOS["Ferae"],
         "Fereuungulata (sin Myotis)": CLADOS["Cetartiodactyla"] | CLADOS["Perissodactyla"] | CLADOS["Ferae"]}
NOMBRES = {**CLADOS, **EXTRA}

def tabla(p):
    out = {}
    for l in open(p):
        if l.startswith("#") or not l.strip(): continue
        f = l.split()
        if f[0] == "ID": cab = f; continue
        out[f[0]] = dict(zip(cab, f))
    return out

ids, todas = particiones(open(C / "concord_gcf.cf.branch").read())
gcf, scf = tabla(C / "concord_gcf.cf.stat"), tabla(C / "concord_scfl.cf.stat")
ufb, _ = particiones(open(C / "concat.treefile").read())
ufb = {s: lab for s, lab in ufb}
filas = []
for s, lab in ids:
    if not lab or lab not in gcf: continue
    comp = frozenset(todas - s)
    nombre = next((n for n, c in NOMBRES.items() if frozenset(c & todas) in (s, comp)), "")
    if not nombre: continue
    filas.append([nombre, ufb.get(s, ufb.get(comp, "")), gcf[lab]["gCF"], gcf[lab].get("gDF1", ""), gcf[lab].get("gDF2", ""),
                  scf.get(lab, {}).get("sCF", ""), scf.get(lab, {}).get("sDF1", ""), scf.get(lab, {}).get("sDF2", "")])
filas.sort(key=lambda r: list(NOMBRES).index(r[0]))
with open(R / "arboles/concordancia_nodos.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["nodo", "UFBoot", "gCF", "gDF1", "gDF2", "sCF", "sDF1", "sDF2"]); w.writerows(filas)
for r in filas: print(f"{r[0]:28s}", *r[1:], sep="  ")
