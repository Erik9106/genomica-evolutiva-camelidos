"""a12. Control de los arboles por gen: ¿recuperan los clados conocidos de Laurasiatheria y Cetartiodactyla?

Para cada arbol (arboles/genes/<GEN>.cds.treefile) y cada clado esperado se comprueba si su biparticion
existe (arbol sin raiz) y con que UFBoot. Sirve de control de ortologia (los ORAI1 anotados como LOC, las
reconstrucciones desde el genoma) y de la senal de cada gen. Los clados se restringen a los taxones presentes.
Salida: arboles/clados_por_gen.csv (UFBoot o "no") y arboles/clados_resumen.csv
"""
import csv, re
from comun import R, GENES

LAM = {"Vicugna_pacos", "Vicugna_vicugna", "Lama_guanicoe", "Lama_glama"}
CAM = LAM | {"Camelus_ferus", "Camelus_bactrianus", "Camelus_dromedarius"}
BOV = {"Bos_taurus", "Capra_hircus", "Ovis_aries", "Bos_indicus", "Bos_grunniens", "Bubalus_bubalis", "Bison_bison", "Bison_bonasus"}
CER = {"Cervus_elaphus", "Odocoileus_virginianus"}
RUM = BOV | CER | {"Giraffa_tippelskirchi", "Moschus_berezovskii"}
CET = {"Tursiops_truncatus", "Delphinapterus_leucas", "Balaenoptera_musculus"}
WHI = CET | {"Hippopotamus_amphibius"}
SUI = {"Sus_scrofa", "Phacochoerus_africanus"}
ART = CAM | SUI | WHI | RUM
PER = {"Equus_caballus", "Ceratotherium_simum"}
CAR = {"Canis_lupus_familiaris", "Felis_catus"}
CLADOS = {"Lamini": LAM, "Camelus": CAM - LAM, "Camelidae": CAM, "Suina": SUI, "Odontoceti": {"Tursiops_truncatus", "Delphinapterus_leucas"},
          "Cetacea": CET, "Whippomorpha": WHI, "Bovidae": BOV, "Cervidae": CER, "Ruminantia": RUM, "Cetruminantia": WHI | RUM,
          "Artiofabula": SUI | WHI | RUM, "Cetartiodactyla": ART, "Perissodactyla": PER, "Carnivora": CAR,
          "Ferae": CAR | {"Manis_javanica"}, "Laurasiatheria": ART | PER | CAR | {"Manis_javanica", "Myotis_myotis"}}

def particiones(nwk):
    """lista de (conjunto de hojas bajo el nodo, soporte) de cada nodo interno"""
    pila, out, hojas, i = [], [], [], 0
    toks = re.findall(r"\(|\)[^,();]*|[^,();]+|,|;", nwk.strip())
    for t in toks:
        if t == "(":
            pila.append(set())
        elif t.startswith(")"):
            s = pila.pop()
            lab = t[1:].split(":")[0]
            out.append((frozenset(s), lab))
            if pila: pila[-1] |= s
        elif t in (",", ";"):
            continue
        else:
            n = t.split(":")[0]
            hojas.append(n)
            if pila: pila[-1].add(n)
    return out, set(hojas)

if __name__ == "__main__":
    filas, resumen = [], {c: [0, 0] for c in CLADOS}
    for g in GENES:
        parts, todas = particiones(open(R / f"arboles/genes/{g}.cds.treefile").read())
        fila = [g]
        for c, s in CLADOS.items():
            s = frozenset(s & todas)
            comp = frozenset(todas - s)
            if len(s) < 2 or len(comp) < 2:
                fila.append("n.a."); continue
            sop = [lab for p, lab in parts if p == s or p == comp]
            fila.append(sop[0] if sop and sop[0] else ("si" if sop else "no"))
            resumen[c][1] += 1
            resumen[c][0] += bool(sop)
        filas.append(fila)
        print(" ".join(f"{x:>6s}" if i else f"{x:8s}" for i, x in enumerate(fila)))
    with open(R / "arboles/clados_por_gen.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["gen"] + list(CLADOS)); w.writerows(filas)
    with open(R / "arboles/clados_resumen.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["clado", "genes_que_lo_recuperan", "genes_evaluables"])
        for c, (a, b) in resumen.items():
            w.writerow([c, a, b]); print(f"{c:16s} {a:2d}/{b}")
