"""Funciones y rutas comunes del bloque de ampliacion de taxones (curso)."""
import re
from pathlib import Path

R = Path(__file__).resolve().parents[1]            # ampliacion_bovidos/ampliacion_taxones
BOV = R.parent                                       # ampliacion_bovidos
OE1 = BOV.parent                                     # bioinformatica_OE1 (solo lectura)
OE1_FINAL = OE1 / "rehacer/final"                    # 14 taxones; Bos taurus con NP_ falsos en 8 genes
BOS_CORR = BOV / "correccion_bos_taurus/estado_corregido/rehacer/final"   # 8 genes con Bos corregida
GENES = ["ACTL7A", "ACTL9", "ATP2A2", "ATP2B1", "CALM1", "CAMK2G", "CCNB1", "CDC20", "CDK1", "FBXO43",
         "ITPR1", "ITPR2", "ITPR3", "MARCKS", "ORAI1", "PLCZ1", "PLK1", "STIM1", "STIMATE", "WBP2NL", "WEE2"]

# Taxones nuevos: especie NCBI -> (etiqueta en la matriz, ensamblaje RefSeq verificado)
NUEVOS = {
    "Phacochoerus africanus": ("Phacochoerus_africanus", "GCF_016906955.1"),
    "Hippopotamus amphibius": ("Hippopotamus_amphibius", "GCF_030028045.1"),
    "Orcinus orca": ("Orcinus_orca", "GCF_937001465.1"),
    "Delphinapterus leucas": ("Delphinapterus_leucas", "GCF_059928025.1"),
    "Balaenoptera musculus": ("Balaenoptera_musculus", "GCF_009873245.2"),
    "Cervus elaphus": ("Cervus_elaphus", "GCF_910594005.1"),
    "Odocoileus virginianus": ("Odocoileus_virginianus", "GCF_023699985.2"),
    "Giraffa tippelskirchi": ("Giraffa_tippelskirchi", "GCF_054371585.1"),
    "Moschus berezovskii": ("Moschus_berezovskii", "GCF_049115385.1"),
    "Equus caballus": ("Equus_caballus", "GCF_041296265.1"),
    "Ceratotherium simum": ("Ceratotherium_simum", "GCF_057802395.1"),
    "Canis lupus familiaris": ("Canis_lupus_familiaris", "GCF_011100685.1"),
    "Felis catus": ("Felis_catus", "GCF_018350175.1"),
    "Manis javanica": ("Manis_javanica", "GCF_040802235.1"),
    "Myotis myotis": ("Myotis_myotis", "GCF_014108235.1"),
}
SUS = ("Sus scrofa", "Sus_scrofa", "GCF_054392235.1")
# 5 bovidos que se conservan de la ampliacion de 23 taxones (ampliacion_bovidos/alineamientos/in)
BOVIDOS = ["Bos_indicus", "Bos_grunniens", "Bubalus_bubalis", "Bison_bison", "Bison_bonasus"]

CODON = {}
_b, _aa, _i = "TCAG", "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", 0
for _x in _b:
    for _y in _b:
        for _z in _b:
            CODON[_x + _y + _z] = _aa[_i]; _i += 1

def tr(s):
    s = s.upper()
    return "".join(CODON.get(s[k:k + 3], "X") for k in range(0, len(s) - 2, 3))

def rc(s):
    return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))

def fasta(p, clave=lambda h: h.split()[0]):
    out, h = {}, None
    for l in open(p):
        l = l.rstrip("\r\n")
        if l.startswith(">"):
            h = clave(l[1:]); out[h] = []
        elif h is not None:
            out[h].append(l.strip())
    return {k: "".join(v) for k, v in out.items()}

def fasta_lista(p):
    out, h = [], None
    for l in open(p):
        l = l.rstrip("\r\n")
        if l.startswith(">"):
            if h is not None: out.append((h, "".join(s)))
            h, s = l[1:], []
        elif h is not None:
            s.append(l.strip())
    if h is not None: out.append((h, "".join(s)))
    return out

def escribir(p, d):
    with open(p, "w", newline="\n") as f:
        for k, v in d.items():
            f.write(f">{k}\n{v}\n")

gid = lambda h: re.search(r"GeneID=(\d+)", h).group(1)
