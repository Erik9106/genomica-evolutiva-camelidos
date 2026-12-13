"""a19. Prepara la corrida completa de seleccion despues del piloto de 7 h (a17, a18).

codeml: el piloto dejo 22 pares de replicas con lnL distinta, casi todas de CmC y M2a_rel. Se agregan 3 replicas
mas de esos dos modelos en los 21 genes (r2-r4), con omega inicial 0.05 (clase divergente pequena), 0.8 y 3.0. Con
las del piloto (0.4 y 1.5) son 5 puntos de partida por modelo; a18 conserva la de mayor lnL.
RELAX: los genes sin JSON (8 sin empezar, 2 cortados a la hora limite y MARCKS, que fallo por un error numerico de
HyPhy en el ajuste GTR inicial y se repite con ENV=TOLERATE_NUMERICAL_ERRORS=1), del mas largo al mas corto.

Usa las mismas entradas (piloto_seleccion/entradas/, sin cambios: se comprueba su sha256) y la misma plantilla de
codeml.ctl que a17. Escribe:
  piloto_seleccion/codeml/<GEN>/{CmC,M2a_rel}_r{2,3,4}/codeml.ctl
  piloto_seleccion/tareas_codeml.txt         se le anaden las tareas nuevas (a18 resume todo lo que figura ahi)
  piloto_seleccion/tareas_codeml_completo.txt  cola de esta corrida (mayor gen primero)
  piloto_seleccion/tareas_relax_completo.txt   cola de RELAX de esta corrida (mayor gen primero)
y renombra relax/MARCKS.relax.log del piloto a relax/MARCKS.relax.piloto_fallo.log para conservarlo.
"""
import hashlib
from comun import GENES
from a17_preparar_seleccion import P, ENT, CTL, ANALISIS

NUEVAS = {"CmC": [0.05, 0.8, 3.0], "M2a_rel": [0.05, 0.8, 3.0]}

if __name__ == "__main__":
    for l in (ENT / "sha256.txt").read_text().split("\n"):
        if l:
            h, f = l.split("  ")
            assert hashlib.sha256((P / f).read_bytes()).hexdigest() == h, f"entrada cambiada: {f}"
    tam = {g: int((ENT / f"{g}.phy").read_text().split("\n")[0].split()[1]) for g in GENES}
    orden = sorted(GENES, key=lambda g: -tam[g])
    nuevas = []
    for g in orden:
        for an, omegas in NUEVAS.items():
            model, ns, arbol, previas = ANALISIS[an]
            for i, w in enumerate(omegas):
                k = len(previas) + i
                d = P / "codeml" / g / f"{an}_r{k}"
                d.mkdir(parents=True, exist_ok=True)
                (d / "codeml.ctl").write_text(CTL.format(seq=f"../../../entradas/{g}.phy", tree=f"../../../entradas/{g}.{arbol}.nwk",
                                                         model=model, nssites=ns, omega=w), newline="\n")
                nuevas.append(f"{g}\t{an}\tr{k}")
    tareas = P / "tareas_codeml.txt"
    previas = [l for l in tareas.read_text().split("\n") if l]
    with open(tareas, "a", newline="\n") as f:
        for t in nuevas:
            if t not in previas:
                f.write(t + "\n")
    (P / "tareas_codeml_completo.txt").write_text("".join(t + "\n" for t in nuevas), newline="\n")

    pendientes = [g for g in orden if not (P / "relax" / f"{g}.relax.json").exists()]
    (P / "tareas_relax_completo.txt").write_text("".join(g + "\n" for g in pendientes), newline="\n")
    viejo, nuevo = P / "relax/MARCKS.relax.log", P / "relax/MARCKS.relax.piloto_fallo.log"
    if viejo.exists() and not nuevo.exists() and "Internal error" in viejo.read_text(errors="replace"):
        viejo.rename(nuevo)
    print(f"codeml: {len(nuevas)} replicas nuevas; RELAX: {len(pendientes)} genes ({', '.join(pendientes)})")
