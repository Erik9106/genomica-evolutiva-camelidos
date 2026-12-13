"""a16. Topologias candidatas para la prueba AU y la puntuacion ASTRAL. Las cinco estimaciones de a14/a15 son
identicas dentro de Cetartiodactyla y Euarchontoglires; solo difieren en la posicion de Myotis respecto de
Cetartiodactyla (CET), Perissodactyla + Ferae (ZOO, Zooamata) y Ferae. Se generan las cuatro alternativas sobre
el esqueleto del concatenado (sin longitudes de rama):
  T1 concatenado             ((CET, Myotis), ZOO)
  T2 ASTRAL A/B/C            (CET, (ZOO, Myotis))
  T3 concatenado sin ITPR    (CET, (Perissodactyla, (Ferae, Myotis)))
  T4 Foley et al. 2023       (Myotis, (CET, ZOO))  Scrotifera, Fereuungulata y Zooamata (Science 380:eabl8189)
Salida: arboles/contrastes/topologias_candidatas.nwk (una por linea, en ese orden).
"""
import re
from comun import R
from a15_comparar_topologias import biparticiones

def topologia(nwk):
    nwk = re.sub(r"\)[0-9.]+", ")", nwk.strip())          # soportes
    return re.sub(r":[0-9.eE-]+", "", nwk)               # longitudes

def subarbol(s, hoja_ancla, n_hojas):
    """el subarbol minimo entre parentesis que contiene la hoja ancla y tiene n_hojas hojas"""
    i = s.index(hoja_ancla)
    for ini in range(i, -1, -1):
        if s[ini] != "(": continue
        prof, j = 0, ini
        while True:
            prof += {"(": 1, ")": -1}.get(s[j], 0)
            if prof == 0: break
            j += 1
        sub = s[ini:j + 1]
        if sub.count(",") + 1 >= n_hojas:
            return sub

if __name__ == "__main__":
    t1 = topologia(open(R / "arboles/concat/concat.treefile").read())
    cet = subarbol(t1, "Bos_taurus", 25)       # 25 cetartiodactilos
    per = subarbol(t1, "Equus_caballus", 2)
    fer = subarbol(t1, "Manis_javanica", 3)
    assert cet.count(",") == 24 and "Myotis" not in cet and per.count(",") == 1 and fer.count(",") == 2
    zoo, myo = f"({per},{fer})", "Myotis_myotis"
    lau = {"T1": f"(({cet},{myo}),{zoo})", "T2": f"({cet},({zoo},{myo}))",
           "T3": f"({cet},({per},({fer},{myo})))", "T4": f"({myo},({cet},{zoo}))"}
    arboles = {k: f"(Homo_sapiens,Mus_musculus,{v});" for k, v in lau.items()}
    # comprobaciones: T1 = concatenado, T2 = ASTRAL A, T3 = concatenado sin ITPR (mismas biparticiones)
    ref = {"T1": R / "arboles/concat/concat.treefile", "T2": R / "arboles/contrastes/astral_A_ml.tre",
           "T3": R / "arboles/contrastes/concat_sin_ITPR/concat_sin_ITPR.treefile"}
    for k, f in ref.items():
        assert set(biparticiones(arboles[k])[1]) == set(biparticiones(open(f).read())[1]), k
    (R / "arboles/contrastes/topologias_candidatas.nwk").write_text("\n".join(arboles.values()) + "\n")
    for k, v in arboles.items(): print(k, lau[k][:0] or "", v[:60], "...", v[-120:])
