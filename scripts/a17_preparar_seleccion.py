"""a17. Prepara el piloto de seleccion (codeml de PAML 4.10.10 y RELAX de HyPhy 2.5.103) sobre la matriz de 33.

Entradas: alineamientos/<GEN>.codon.filt.fasta (21 genes) y arboles/contrastes/topologias_candidatas.nwk
(linea 1 = T1, arbol del concatenado; linea 4 = T4, Foley et al. 2023). Las topologias se podan a los taxones de
cada gen (ACTL9 sin caballo, WBP2NL sin yak) y se dejan sin raiz (codeml).

Analisis de codeml (mismos ajustes que el OE1: CodonFreq = 2 [F3x4], cleandata = 0, sin gamma):
  M0          model 0, NSsites 0                       un omega para todo el arbol
  ramas_T1    model 2, NSsites 0, arbol T1 con #1 en la rama troncal de Camelidae y #2 en la de Bovidae
  CmC         model 3, NSsites 2 (modelo C de clados; Bielawski y Yang 2004) con $1 = clado Camelidae y
              $2 = clado Bovidae (cada clado incluye su rama troncal)
  M2a_rel     model 0, NSsites 22: nulo de CmC (Weadick y Chang 2012); LRT CmC frente a M2a_rel, 2 g. l.
  ramas_T4    como ramas_T1 sobre T4 (sensibilidad a la posicion de Myotis; a16)
Replicas con omega inicial distinto (optimos locales): M0 y ramas_T4 una (0.2); ramas_T1 dos (0.2, 1.0);
CmC y M2a_rel dos (0.4, 1.5). Se conserva la de mayor lnL.

RELAX (Wertheim et al. 2015): Test = todas las ramas de Camelidae (troncal incluida), Reference = todas las de
Bovidae (troncal incluida); el resto sin etiqueta. MH+SRV (--multiple-hits Double+Triple, --srv Yes),
20 puntos de partida, --models Minimal (solo el nulo y la alternativa).

Salidas en piloto_seleccion/: entradas/ (PHYLIP, FASTA y arboles), codeml/<GEN>/<analisis>_r<k>/codeml.ctl,
tareas_codeml.txt y tareas_relax.txt (en orden de prioridad) y entradas/sha256.txt.
"""
import hashlib
from comun import R, GENES, fasta
from a12_clados import CAM, BOV

P = R / "piloto_seleccion"
ENT = P / "entradas"

CTL = """seqfile = {seq}
treefile = {tree}
outfile = salida.txt
noisy = 0
verbose = 0
runmode = 0
seqtype = 1
CodonFreq = 2
clock = 0
aaDist = 0
model = {model}
NSsites = {nssites}
icode = 0
fix_kappa = 0
kappa = 2
fix_omega = 0
omega = {omega}
fix_alpha = 1
alpha = 0
Malpha = 0
ncatG = 3
getSE = 0
RateAncestor = 0
Small_Diff = .5e-6
cleandata = 0
method = 0
"""
# analisis: (model, NSsites, arbol, omegas iniciales)
ANALISIS = {
    "M0": (0, 0, "T1", [0.2]),
    "ramas_T1": (2, 0, "T1.ramas", [0.2, 1.0]),
    "CmC": (3, 2, "T1.clados", [0.4, 1.5]),
    "M2a_rel": (0, 22, "T1", [0.4, 1.5]),
    "ramas_T4": (2, 0, "T4.ramas", [0.2]),
}
BLOQUES = [["M0", "ramas_T1"], ["CmC", "M2a_rel"], ["ramas_T4"]]


def leer(nwk):
    """nodo = [hijos, nombre]; solo topologia"""
    pila, raiz, nombre = [], None, ""
    for c in nwk.strip().rstrip(";"):
        if c == "(":
            n = [[], ""]
            if pila: pila[-1][0].append(n)
            pila.append(n)
        elif c in ",)":
            if nombre: pila[-1][0].append([[], nombre]); nombre = ""
            if c == ")": raiz = pila.pop()
        else:
            nombre += c
    return raiz


def hojas(n):
    return {n[1]} if not n[0] else set().union(*(hojas(h) for h in n[0]))


def podar(n, quedan):
    if not n[0]:
        return n if n[1] in quedan else None
    hijos = [h for h in (podar(h, quedan) for h in n[0]) if h is not None]
    if not hijos: return None
    if len(hijos) == 1: return hijos[0]
    return [hijos, ""]


def sin_raiz(n):
    """codeml quiere la raiz como politomia de 3 o mas"""
    while len(n[0]) == 2:
        a, b = n[0]
        interno = a if a[0] else b
        otro = b if interno is a else a
        n = [interno[0] + [otro], ""]
    return n


def escribir(n, etiqueta=lambda nodo: ""):
    def rec(m, raiz=False):
        s = m[1] if not m[0] else "(" + ",".join(rec(h) for h in m[0]) + ")"
        return s if raiz else s + etiqueta(m)
    return rec(n, True) + ";"


def clado(n, conj):
    """el nodo cuyas hojas son exactamente conj (en el arbol sin raiz ya orientado)"""
    if hojas(n) == conj: return n
    for h in n[0]:
        r = clado(h, conj)
        if r is not None: return r
    return None


def arboles(base, taxones):
    t = sin_raiz(podar(base, taxones))
    cam, bov = CAM & taxones, BOV & taxones
    nc, nb = clado(t, cam), clado(t, bov)
    assert nc is not None and nb is not None, "Camelidae o Bovidae no son clados en el arbol"
    def ramas(m): return " #1" if m is nc else (" #2" if m is nb else "")
    def clados(m): return " $1" if m is nc else (" $2" if m is nb else "")
    def relax(m):
        h = hojas(m)
        return "{Test}" if h <= cam else ("{Reference}" if h <= bov else "")
    return {"": escribir(t), "ramas": escribir(t, ramas), "clados": escribir(t, clados), "relax": escribir(t, relax)}


if __name__ == "__main__":
    lineas = (R / "arboles/contrastes/topologias_candidatas.nwk").read_text().split("\n")
    T = {"T1": leer(lineas[0]), "T4": leer(lineas[3])}
    ENT.mkdir(parents=True, exist_ok=True)
    tam, sha = {}, []
    for g in GENES:
        aln = fasta(R / f"alineamientos/{g}.codon.filt.fasta")
        tax = set(aln)
        L = {len(s) for s in aln.values()}.pop()
        tam[g] = L
        phy = [f"{len(aln)} {L}"] + [f"{k}  {v.upper()}" for k, v in aln.items()]
        (ENT / f"{g}.phy").write_text("\n".join(phy) + "\n", newline="\n")
        (ENT / f"{g}.fasta").write_text("".join(f">{k}\n{v.upper()}\n" for k, v in aln.items()), newline="\n")
        for nom, base in T.items():
            for tipo, nwk in arboles(base, tax).items():
                if nom == "T4" and tipo not in ("ramas",): continue
                (ENT / f"{g}.{nom}{'.' + tipo if tipo else ''}.nwk").write_text(f"{len(aln)} 1\n{nwk}\n" if tipo != "relax" else nwk + "\n", newline="\n")
        for an, (model, ns, arbol, omegas) in ANALISIS.items():
            for k, w in enumerate(omegas):
                d = P / "codeml" / g / f"{an}_r{k}"
                d.mkdir(parents=True, exist_ok=True)
                (d / "codeml.ctl").write_text(CTL.format(seq=f"../../../entradas/{g}.phy", tree=f"../../../entradas/{g}.{arbol}.nwk",
                                                         model=model, nssites=ns, omega=w), newline="\n")
    # comprobaciones de las etiquetas
    for g in GENES:
        r = (ENT / f"{g}.T1.ramas.nwk").read_text(); c = (ENT / f"{g}.T1.clados.nwk").read_text()
        x = (ENT / f"{g}.T1.relax.nwk").read_text(); r4 = (ENT / f"{g}.T4.ramas.nwk").read_text()
        assert r.count("#1") == r.count("#2") == c.count("$1") == c.count("$2") == r4.count("#1") == r4.count("#2") == 1, g
        n_cam, n_bov = len(CAM), len(BOV & set(fasta(R / f"alineamientos/{g}.codon.filt.fasta")))
        assert x.count("{Test}") == 2 * n_cam - 1 and x.count("{Reference}") == 2 * n_bov - 1, g   # hojas + internos
    orden = sorted(GENES, key=lambda g: -tam[g])                     # mayor primero: los largos no quedan al final
    with open(P / "tareas_codeml.txt", "w", newline="\n") as f:
        for bloque in BLOQUES:
            for g in orden:
                for an in bloque:
                    for k in range(len(ANALISIS[an][3])):
                        f.write(f"{g}\t{an}\tr{k}\n")
    rel = ["WBP2NL"] + sorted((g for g in GENES if g != "WBP2NL"), key=lambda g: tam[g])
    (P / "tareas_relax.txt").write_text("".join(f"{g}\n" for g in rel), newline="\n")
    for f in sorted(ENT.iterdir()):
        if f.name != "sha256.txt":
            sha.append(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  entradas/{f.name}")
    (ENT / "sha256.txt").write_text("\n".join(sha) + "\n", newline="\n")
    n = sum(1 for _ in open(P / "tareas_codeml.txt"))
    print(f"{n} analisis de codeml, {len(rel)} de RELAX; ejemplo de arbol RELAX:\n{(ENT / 'CDK1.T1.relax.nwk').read_text()[:400]}")
    print((ENT / "CDK1.T1.ramas.nwk").read_text()[:600])
