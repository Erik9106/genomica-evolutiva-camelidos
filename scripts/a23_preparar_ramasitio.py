"""a23. Prepara el modelo A de rama-sitio de codeml (Zhang et al. 2005) en la troncal de Bovidae de WEE2.

Comprueba la senal de aBSREL en esa rama (a21/a22; LEEME, seccion 6d): 7 cambios no sinonimos y ninguno sinonimo,
con un LRT de 40 que parece inflado. El modelo A no tiene variacion de la tasa sinonima entre sitios (SRV) ni
cambios multiples, asi que es una comprobacion con supuestos distintos.
  - rama de primer plano (#1): la troncal de Bovidae; el resto del arbol T1 (sin raiz) es el fondo;
  - alternativa: model = 2, NSsites = 2, omega2 libre; nula: la misma con omega2 = 1 fijo (fix_omega = 1);
  - 3 replicas de cada una, con kappa inicial 2, 1 y 4 y, en la alternativa, omega inicial 1.5, 3.0 y 0.5;
  - LRT = 2 (lnL alternativa - lnL nula), comparado con chi2 de 1 g. l. (conservador; la nula esta en el borde).
Mismo alineamiento que a21 (sensibilidad/entradas/WEE2.phy, se comprueba su sha256) y misma plantilla de a17.
Salidas en piloto_seleccion/sensibilidad/: entradas/WEE2.T1.ramasitio_bovidae.nwk, codeml/WEE2_ramasitio/<modelo>_r<k>/
y tareas_ramasitio.txt. Se lanza con scripts/a23_ramasitio_wsl.sh.
"""
import hashlib
from comun import R
from a12_clados import BOV
from a17_preparar_seleccion import CTL, leer, podar, sin_raiz, escribir, clado

S = R / "piloto_seleccion/sensibilidad"
ENT = S / "entradas"
CASO = "WEE2_ramasitio"
REPLICAS = {"A": [(1.5, 2), (3.0, 1), (0.5, 4)], "A_nula": [(1.0, 2), (1.0, 1), (1.0, 4)]}

if __name__ == "__main__":
    sha = dict(l.split("  ")[::-1] for l in (ENT / "sha256.txt").read_text().split("\n") if l.strip())
    assert hashlib.sha256((ENT / "WEE2.phy").read_bytes()).hexdigest() == sha["entradas/WEE2.phy"]
    taxones = {l.split()[0] for l in (ENT / "WEE2.phy").read_text().split("\n")[1:] if l.strip()}
    T1 = leer((R / "arboles/contrastes/topologias_candidatas.nwk").read_text().split("\n")[0])
    t = sin_raiz(podar(T1, taxones))
    nb = clado(t, BOV & taxones)
    assert nb is not None
    nwk = escribir(t, lambda m: " #1" if m is nb else "")
    assert nwk.count("#1") == 1
    (ENT / "WEE2.T1.ramasitio_bovidae.nwk").write_text(f"{len(taxones)} 1\n{nwk}\n", newline="\n")
    tareas = []
    for mod, reps in REPLICAS.items():
        for k, (w, kappa) in enumerate(reps):
            d = S / "codeml" / CASO / f"{mod}_r{k}"
            d.mkdir(parents=True, exist_ok=True)
            ctl = CTL.format(seq="../../../entradas/WEE2.phy", tree="../../../entradas/WEE2.T1.ramasitio_bovidae.nwk",
                             model=2, nssites=2, omega=w).replace("kappa = 2", f"kappa = {kappa}")
            if mod == "A_nula":
                ctl = ctl.replace("fix_omega = 0", "fix_omega = 1")
            assert f"kappa = {kappa}" in ctl and ("fix_omega = 1" in ctl) == (mod == "A_nula")
            (d / "codeml.ctl").write_text(ctl, newline="\n")
            tareas.append(f"{CASO}\t{mod}\tr{k}")
    (S / "tareas_ramasitio.txt").write_text("".join(t + "\n" for t in tareas), newline="\n")
    lineas = [l for l in (ENT / "sha256.txt").read_text().split("\n") if l.strip() and "ramasitio" not in l]
    f = ENT / "WEE2.T1.ramasitio_bovidae.nwk"
    lineas.append(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  entradas/{f.name}")
    (ENT / "sha256.txt").write_text("\n".join(sorted(lineas, key=lambda l: l.split("  ")[1])) + "\n", newline="\n")
    print(len(tareas), "analisis;", nwk[:400])
