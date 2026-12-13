"""a14. Prepara los arboles por gen para ASTRAL: colapsa las ramas internas con UFBoot <= 10 o sin soporte
(las de longitud cero que IQ-TREE deja sin etiqueta, p. ej. secuencias identicas). ASTRAL-III (Zhang et al.
2018, BMC Bioinformatics 19:153) muestra que contraer ramas de soporte muy bajo (~10 %) mejora la precision y
que un filtro agresivo empeora. Entrada: arboles/genes/<GEN>.cds.treefile. Salida:
arboles/contrastes/gene_trees.cds.colapsados10.nwk y el recuento de ramas colapsadas por gen.
"""
import csv, re
from comun import R, GENES

UMBRAL = 10

def leer(nwk):
    """arbol como listas anidadas: nodo = [hijos, nombre, soporte, longitud]"""
    toks = re.findall(r"\(|\)|,|;|[^(),;]+", nwk.strip())
    pila, raiz, ultimo = [], None, None
    for t in toks:
        if t == "(":
            n = [[], "", "", ""]
            if pila: pila[-1][0].append(n)
            pila.append(n)
        elif t == ")":
            ultimo = pila.pop(); raiz = ultimo
        elif t in (",", ";"):
            ultimo = None
        else:
            lab, _, lon = t.partition(":")
            if ultimo is not None:            # etiqueta y longitud del nodo interno recien cerrado
                ultimo[2], ultimo[3] = lab, lon
            else:
                pila[-1][0].append([[], lab, "", lon])
    return raiz

def colapsar(n, cont, es_raiz=True):
    hijos = []
    for h in n[0]:
        if h[0]:
            colapsar(h, cont, False)
            sop = float(h[2]) if h[2] else None
            if sop is None or sop <= UMBRAL:
                cont[0] += 1
                hijos.extend(h[0])            # sus hijos suben al padre (la rama desaparece)
                continue
        hijos.append(h)
    n[0] = hijos

def escribir(n):
    if not n[0]:
        return n[1] + (f":{n[3]}" if n[3] else "")
    return "(" + ",".join(escribir(h) for h in n[0]) + ")" + n[2] + (f":{n[3]}" if n[3] else "")

if __name__ == "__main__":
    sal = R / "arboles/contrastes"; sal.mkdir(parents=True, exist_ok=True)
    lineas, filas = [], []
    for g in GENES:
        nwk = open(R / f"arboles/genes/{g}.cds.treefile").read()
        t = leer(nwk)
        total = nwk.count(")") - 1                    # nodos internos sin la raiz
        cont = [0]
        colapsar(t, cont)
        lineas.append(escribir(t) + ";")
        filas.append([g, total, cont[0]])
        print(f"{g:8s} ramas internas {total:2d}  colapsadas {cont[0]:2d}")
    (sal / "gene_trees.cds.colapsados10.nwk").write_text("\n".join(lineas) + "\n")
    with open(sal / "ramas_colapsadas.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["gen", "ramas_internas", f"colapsadas_UFBoot_le{UMBRAL}_o_sin_soporte"]); w.writerows(filas)
