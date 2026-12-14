"""a30c. ACTL9: instala la copia B1 del caballo y saca al rinoceronte (decision del usuario, 13 de diciembre de 2026).

  - Equus_caballus: LOC100064420, XM_014741620.3 / XP_014597106.3 (416 aa), gen sin intrones en NC_091690.1 (TB-T2T,
    GCF_041296265.1). Elegida por el usuario: se expresa en testiculo en los 3 caballos (a28) y tiene ORF intacto
    (a27). Comprobaciones: CDS encadenado sin diferencias sobre el locus, una sola pieza, traduccion identica a la
    proteina RefSeq y parada final.
  - Ceratotherium_simum: fuera de ACTL9 (hueco). Ninguna copia de rinoceronte tiene el marco completo; la de la
    matriz comparte su cambio de marco con el rinoceronte negro (a29, a30, a30b).
Uso:  python a30c_actl9_instalar.py
      despues: python a09_alinear.py preparar ; borrar alineamientos/ACTL9.prot.aln.fasta y correr a09_mafft_wsl.sh
      (solo realinea ACTL9) ; python a09_alinear.py hilar ; python a10_marcos.py ;
      python a25_huecos_genoma.py marco_gato (a10 rehace WBP2NL: ver a25)
Salida: final/ACTL9.{prot,cds}.fasta, seleccion/procedencia_33.csv, huecos/actl9_B1/ (CDS, proteina y locus)
"""
import csv
import time
import urllib.request

from comun import R, fasta, escribir, tr
from encadenar import encadenar

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
O = R / "huecos/actl9_B1"
XM, XP, LOC = "XM_014741620.3", "XP_014597106.3", ("NC_091690.1", 54994500, 54997500)


def get(q):
    time.sleep(0.4)
    return urllib.request.urlopen(f"{E}/efetch.fcgi?{q}&tool=curso_filogenia").read().decode()


def seq(texto):
    return "".join(texto.split("\n", 1)[1].split()).upper()


O.mkdir(parents=True, exist_ok=True)
t_cds = get(f"db=nuccore&id={XM}&rettype=fasta_cds_na")
t_pr = get(f"db=protein&id={XP}&rettype=fasta")
t_loc = get(f"db=nuccore&id={LOC[0]}&rettype=fasta&seq_start={LOC[1]}&seq_stop={LOC[2]}")
for n, t in [("cds.fna", t_cds), ("proteina.faa", t_pr), ("locus.fna", t_loc)]:
    open(O / n, "w", newline="\n").write(t)
cds, prot, loc = seq(t_cds), seq(t_pr), seq(t_loc)
exones, difs = encadenar(cds, loc)
assert not difs and len(exones) == 1, (exones, difs)
inicio = LOC[1] + exones[0][2]
assert cds[-3:] in ("TAA", "TAG", "TGA") and len(cds) == 3 * len(prot) + 3
nt = cds[:-3]
assert tr(nt) == prot and "*" not in prot and len(prot) == 416
print(f"B1: CDS de {len(cds)} nt encadenado sin diferencias sobre {LOC[0]} desde {inicio:,}; {len(prot)} aa")

P, C = fasta(R / "final/ACTL9.prot.fasta"), fasta(R / "final/ACTL9.cds.fasta")
orden = [k for k in P if k != "Ceratotherium_simum"]
if "Equus_caballus" not in orden:
    orden.insert(orden.index("Moschus_berezovskii") + 1, "Equus_caballus")   # mismo orden que en los otros genes
P["Equus_caballus"], C["Equus_caballus"] = prot, nt
escribir(R / "final/ACTL9.prot.fasta", {k: P[k] for k in orden})
escribir(R / "final/ACTL9.cds.fasta", {k: C[k] for k in orden})

filas = list(csv.reader(open(R / "seleccion/procedencia_33.csv", encoding="utf-8")))
for x in filas:
    if x[:2] == ["ACTL9", "Equus_caballus"]:
        x[2:] = ["416", f"RefSeq {XP} (LOC100064420, copia B1; GCF_041296265.1), elegida por el usuario: ORF intacto "
                        f"y expresada en testiculo (a27, a28); CDS encadenado sin diferencias sobre {LOC[0]} (a30c)"]
    elif x[:2] == ["ACTL9", "Ceratotherium_simum"]:
        x[2:] = ["0", "AUSENTE: ninguna copia de rinoceronte tiene el marco completo; la de la matriz (XP_087281418.1) "
                      "comparte su cambio de marco con el rinoceronte negro (a29, a30, a30b); excluida por decision "
                      "del usuario (a30c)"]
with open(R / "seleccion/procedencia_33.csv", "w", newline="", encoding="utf-8") as f:
    csv.writer(f, lineterminator="\n").writerows(filas)
print("ACTL9:", len(orden), "taxones; Equus_caballus instalado, Ceratotherium_simum fuera")
