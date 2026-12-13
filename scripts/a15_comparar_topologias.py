"""a15. Compara el arbol de especies del concatenado particionado (arboles/concat/concat.treefile) con sus
contrastes (a14): ASTRAL-IV con arboles ML (A) y colapsados a UFBoot <= 10 (B), wASTRAL hibrido (C) y el
concatenado particionado sin ITPR1-3 (D). Biparticiones sin raiz; distancia RF; soporte de cada nodo en cada
arbol (UFBoot en concatenados, probabilidad posterior local en ASTRAL) y, para los nodos del concatenado, las
frecuencias de cuarteto q1/q2/q3 de los 21 arboles por gen (astral4 -C puntuando la topologia del concatenado).
Salidas en arboles/contrastes/: comparacion_topologias.csv (por nodo) y resumen_rf.csv.
"""
import csv, re
from comun import R
from a12_clados import CLADOS

C = R / "arboles/contrastes"
ARBOLES = {
    "concat": R / "arboles/concat/concat.treefile",
    "concat_sin_ITPR": C / "concat_sin_ITPR/concat_sin_ITPR.treefile",
    "ASTRAL_A_ml": C / "astral_A_ml.tre",
    "ASTRAL_B_colaps10": C / "astral_B_colapsados10.tre",
    "wASTRAL_C": C / "wastral_C_hibrido.tre",
}
EXTRA = {
    "Bovini": {"Bos_taurus", "Bos_indicus", "Bos_grunniens", "Bison_bison", "Bison_bonasus"},
    "alpaca+Lama": {"Vicugna_pacos", "Lama_guanicoe", "Lama_glama"},
    "Lama": {"Lama_guanicoe", "Lama_glama"},
    "Moschus+Bovidae": CLADOS["Bovidae"] | {"Moschus_berezovskii"},
    "Pecora_sin_Giraffa": CLADOS["Bovidae"] | {"Moschus_berezovskii"} | CLADOS["Cervidae"],
    "Perissodactyla+Ferae": CLADOS["Perissodactyla"] | CLADOS["Ferae"],
    "Cetartiodactyla+Myotis": CLADOS["Cetartiodactyla"] | {"Myotis_myotis"},
    "Scrotifera(sin_Myotis)": CLADOS["Cetartiodactyla"] | CLADOS["Perissodactyla"] | CLADOS["Ferae"],
    "Perissodactyla+Ferae+Myotis": CLADOS["Perissodactyla"] | CLADOS["Ferae"] | {"Myotis_myotis"},
    "Ferae+Myotis": CLADOS["Ferae"] | {"Myotis_myotis"},
}
NOMBRES = {**{k: set(v) for k, v in CLADOS.items()}, **EXTRA}

def leer(texto):
    """devuelve (hojas, [(conjunto de hojas, etiqueta)]) para cada nodo interno; admite etiquetas '...' con ; y ="""
    s, i, pila, nodos, hojas = texto.strip(), 0, [], [], []
    def etiqueta(i):
        lab = ""
        if i < len(s) and s[i] == "'":
            j = s.index("'", i + 1); lab = s[i + 1:j]; i = j + 1
        else:
            j = i
            while j < len(s) and s[j] not in ":,);": j += 1
            lab = s[i:j]; i = j
        if i < len(s) and s[i] == ":":
            j = i + 1
            while j < len(s) and s[j] not in ",);": j += 1
            i = j
        return lab, i
    while i < len(s):
        c = s[i]
        if c == "(":
            pila.append(set()); i += 1
        elif c == ")":
            conj = pila.pop(); lab, i = etiqueta(i + 1)
            nodos.append((frozenset(conj), lab))
            if pila: pila[-1] |= conj
        elif c in ",;":
            i += 1
        else:
            lab, i = etiqueta(i)
            hojas.append(lab); pila[-1].add(lab)
    return set(hojas), nodos

def biparticiones(texto):
    hojas, nodos = leer(texto)
    out = {}
    for conj, lab in nodos:
        lado = conj if "Homo_sapiens" not in conj else frozenset(hojas - conj)
        if 2 <= len(lado) <= len(hojas) - 2:
            out[lado] = lab
    return hojas, out

def soporte(lab):
    """UFBoot (numero) o localPP de ASTRAL; devuelve texto"""
    if lab.startswith("["):
        d = dict(x.split("=") for x in lab.strip("[]").split(";"))
        return f"{float(d['localPP']):.2f}"
    return lab

def cuartetos(lab):
    d = dict(x.split("=") for x in lab.strip("[]").split(";"))
    return f"{abs(float(d['q1'])):.2f}", f"{abs(float(d['q2'])):.2f}", f"{abs(float(d['q3'])):.2f}", f"{float(d['localPP']):.2f}"

def nombre(lado, hojas):
    for n, v in NOMBRES.items():
        if lado == v or lado == hojas - v: return n
    lado = sorted(lado)
    return "+".join(lado) if len(lado) <= 4 else f"{len(lado)} taxones: " + "+".join(lado[:3]) + "..."

if __name__ == "__main__":
    bip = {k: biparticiones(open(v).read()) for k, v in ARBOLES.items()}
    hojas = bip["concat"][0]
    assert all(h == hojas for h, _ in bip.values()), "los arboles no tienen los mismos taxones"
    _, punt = biparticiones(open(C / "astral_puntua_concat.tre").read())
    todas = []
    for k in ARBOLES:
        for lado in bip[k][1]:
            if lado not in todas: todas.append(lado)
    filas = []
    for lado in todas:
        en = {k: (soporte(bip[k][1][lado]) if lado in bip[k][1] else "ausente") for k in ARBOLES}
        q = cuartetos(punt[lado]) if lado in punt else ("", "", "", "")
        filas.append([nombre(lado, hojas), len(lado)] + [en[k] for k in ARBOLES] + list(q))
    filas.sort(key=lambda f: (all(x != "ausente" for x in f[2:7]), -f[1]))
    with open(C / "comparacion_topologias.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["nodo", "n_taxones_lado_sin_Homo"] + list(ARBOLES) + ["q1_concat_en_arboles_gen", "q2", "q3", "localPP_concat"])
        w.writerows(filas)
    for fl in filas:
        print(f"{fl[0][:34]:34s}", " ".join(f"{x:>8s}" for x in fl[2:7]), " q:", " ".join(fl[7:]))
    with open(C / "resumen_rf.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["arbol", "RF_vs_concat", "biparticiones_ausentes_respecto_al_concat"])
        for k in ARBOLES:
            a, b = set(bip["concat"][1]), set(bip[k][1])
            aus = [nombre(x, hojas) for x in a - b]
            w.writerow([k, len(a ^ b), "; ".join(aus)]); print(f"RF {k:18s} {len(a ^ b):2d}  {'; '.join(aus)}")
