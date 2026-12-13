"""a21. Prepara dos pruebas de sensibilidad propuestas en la revision de sitios (a20; LEEME, seccion 6c).

1. STIM1 sin Vicugna pacos. Los dos sitios con mas peso en CmC y RELAX (441 y 604) los comparten solo la alpaca y la
   llama, patron de la introgresion de llama en la alpaca. Se quita la alpaca del alineamiento y del arbol T1 y se
   repiten CmC y M2a_rel (5 replicas, omega inicial 0.4, 1.5, 0.05, 0.8 y 3.0) y RELAX (Camelidae frente a Bovidae).
2. WEE2 con Bovidae como grupo de prueba. La senal de WEE2 la producen los cambios de aminoacido de Bovidae (a20):
   - RELAX con Test = todas las ramas de Bovidae (troncal incluida) y Reference = las de los demas rumiantes
     (Cervus, Odocoileus, Giraffa, Moschus y la troncal de Cervidae); el resto sin etiqueta;
   - aBSREL (Smith et al. 2015) sobre las 15 ramas de Bovidae, para ver en cuales hay seleccion episodica.
Mismos ajustes que la corrida principal: codeml con la plantilla de a17; HyPhy con MH+SRV (--multiple-hits
Double+Triple, --srv Yes) y, en RELAX, 20 puntos de partida y --models Minimal.

Salidas en piloto_seleccion/sensibilidad/: entradas/ (con sha256.txt), codeml/<caso>/<modelo>_r<k>/codeml.ctl,
tareas_codeml.txt y tareas_hyphy.txt. Se lanzan con scripts/a21_sensibilidad_wsl.sh.
"""
import hashlib
from comun import R, fasta
from a12_clados import CAM, BOV, RUM
from a17_preparar_seleccion import CTL, ANALISIS, leer, podar, sin_raiz, escribir, hojas, arboles
from a19_preparar_completo import NUEVAS

S = R / "piloto_seleccion/sensibilidad"
ENT = S / "entradas"


def escribir_aln(nombre, aln):
    L = {len(s) for s in aln.values()}.pop()
    (ENT / f"{nombre}.phy").write_text("\n".join([f"{len(aln)} {L}"] + [f"{k}  {v.upper()}" for k, v in aln.items()]) + "\n", newline="\n")
    (ENT / f"{nombre}.fasta").write_text("".join(f">{k}\n{v.upper()}\n" for k, v in aln.items()), newline="\n")


if __name__ == "__main__":
    ENT.mkdir(parents=True, exist_ok=True)
    T1 = leer((R / "arboles/contrastes/topologias_candidatas.nwk").read_text().split("\n")[0])

    # 1. STIM1 sin alpaca
    caso = "STIM1_sin_alpaca"
    aln = {k: v for k, v in fasta(R / "alineamientos/STIM1.codon.filt.fasta").items() if k != "Vicugna_pacos"}
    assert len(aln) == 32
    escribir_aln(caso, aln)
    ar = arboles(T1, set(aln))
    (ENT / f"{caso}.T1.nwk").write_text(f"{len(aln)} 1\n{ar['']}\n", newline="\n")
    (ENT / f"{caso}.T1.clados.nwk").write_text(f"{len(aln)} 1\n{ar['clados']}\n", newline="\n")
    (ENT / f"{caso}.T1.relax.nwk").write_text(ar["relax"] + "\n", newline="\n")
    assert ar["clados"].count("$1") == ar["clados"].count("$2") == 1
    assert ar["relax"].count("{Test}") == 2 * 6 - 1 and ar["relax"].count("{Reference}") == 2 * 8 - 1
    tareas = []
    for an in ("CmC", "M2a_rel"):
        model, ns, arbol, previas = ANALISIS[an]
        for k, w in enumerate(previas + NUEVAS[an]):
            d = S / "codeml" / caso / f"{an}_r{k}"
            d.mkdir(parents=True, exist_ok=True)
            (d / "codeml.ctl").write_text(CTL.format(seq=f"../../../entradas/{caso}.phy", tree=f"../../../entradas/{caso}.{arbol}.nwk",
                                                     model=model, nssites=ns, omega=w), newline="\n")
            tareas.append(f"{caso}\t{an}\tr{k}")
    (S / "tareas_codeml.txt").write_text("".join(t + "\n" for t in tareas), newline="\n")

    # 2. WEE2: Bovidae frente a los demas rumiantes (RELAX) y aBSREL en las ramas de Bovidae
    aln = fasta(R / "alineamientos/WEE2.codon.filt.fasta")
    escribir_aln("WEE2", aln)
    t = sin_raiz(podar(T1, set(aln)))
    bov, ref = BOV & set(aln), (RUM - BOV) & set(aln)
    relax = escribir(t, lambda m: "{Test}" if hojas(m) <= bov else ("{Reference}" if hojas(m) <= ref else ""))
    absrel = escribir(t, lambda m: "{Test}" if hojas(m) <= bov else "")
    assert relax.count("{Test}") == 2 * len(bov) - 1 == 15, relax
    assert relax.count("{Reference}") == 5, relax      # Cervus, Odocoileus, troncal de Cervidae, Giraffa, Moschus
    (ENT / "WEE2.T1.relax_bovidae.nwk").write_text(relax + "\n", newline="\n")
    (ENT / "WEE2.T1.absrel_bovidae.nwk").write_text(absrel + "\n", newline="\n")
    hy = [f"STIM1_sin_alpaca\trelax\t{caso}.fasta\t{caso}.T1.relax.nwk",
          "WEE2_bovidae\trelax\tWEE2.fasta\tWEE2.T1.relax_bovidae.nwk",
          "WEE2_bovidae\tabsrel\tWEE2.fasta\tWEE2.T1.absrel_bovidae.nwk"]
    (S / "tareas_hyphy.txt").write_text("".join(h + "\n" for h in hy), newline="\n")

    sha = [f"{hashlib.sha256(f.read_bytes()).hexdigest()}  entradas/{f.name}" for f in sorted(ENT.iterdir()) if f.name != "sha256.txt"]
    (ENT / "sha256.txt").write_text("\n".join(sha) + "\n", newline="\n")
    print(f"codeml: {len(tareas)} analisis; HyPhy: {len(hy)}")
    print("RELAX WEE2:", relax[:300])
    print("RELAX STIM1 sin alpaca, camelidos:", [x for x in ar["relax"].replace("(", " ").replace(")", " ").replace(",", " ").split() if "Test" in x and "_" in x])
