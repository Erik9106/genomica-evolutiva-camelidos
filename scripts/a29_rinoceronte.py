"""a29 (3). ACTL9 del rinoceronte: regiones de las 4 copias anotadas (RefSeq, GCF_057802395.1) y resumen por copia
(ORF mas largo, identidad y cambios de marco de miniprot frente al ACTL9 B1 del caballo) en los dos ensamblajes.
Uso:  python a29_rinoceronte.py regiones ; bash a29_rinoceronte_wsl.sh (WSL) ; python a29_rinoceronte.py orf
Salida: auditoria/actl9_perisodactilos/copias_rinoceronte.csv
"""
import csv
import re
import sys
import time
import urllib.request
from pathlib import Path

R = Path(__file__).resolve().parents[1]
A = R / "auditoria/actl9_perisodactilos"
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
# GeneID 147912185 (ACTL9), 147911387, 147911405, 147912160; locus +-2 kb (Datasets, GCF_057802395.1)
REG = [("ACTL9", "NC_141938.1", 11139477, 11169565), ("LOC147911387", "NW_028261259.1", 2602846, 2608493),
       ("LOC147911405", "NW_028261259.1", 3126861, 3132491), ("LOC147912160", "NC_141938.1", 9763926, 9769200)]
COD = {a + b + c: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[i * 16 + j * 4 + k]
       for i, a in enumerate("TCAG") for j, b in enumerate("TCAG") for k, c in enumerate("TCAG")}


def fasta(p, entero=False):
    d, k = {}, None
    for l in open(p, encoding="utf-8"):
        l = l.strip()
        if l.startswith(">"):
            k = l[1:] if entero else l[1:].split()[0]; d[k] = ""
        elif k:
            d[k] += l.upper()
    return d


def regiones():
    A.mkdir(parents=True, exist_ok=True)
    with open(A / "rino_regiones.fna", "w", newline="\n") as f:
        for n, ac, a, b in REG:
            t = urllib.request.urlopen(f"{E}/efetch.fcgi?db=nuccore&id={ac}&rettype=fasta&seq_start={a}&seq_stop={b}"
                                       "&tool=curso_filogenia").read().decode().split("\n", 1)[1]
            f.write(f">{n} {ac}:{a}-{b}\n{t}"); time.sleep(0.4)
    q = fasta(R / "huecos/copias/todas.faa")
    with open(A / "consultas.faa", "w", newline="\n") as f:
        for k in ["Homo_sapiens", "Canis_lupus_familiaris", "Felis_catus", "Bos_taurus", "XP_014597106.3"]:
            f.write(f">{k}\n{q[k]}\n")
    open(A / "caballo_B1.faa", "w", newline="\n").write(">B1\n" + q["XP_014597106.3"] + "\n")


def orf_mas_largo(s):
    rc = s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
    best = ""
    for x in (s, rc):
        for fr in range(3):
            p = "".join(COD.get(x[i:i + 3], "X") for i in range(fr, len(x) - 2, 3))
            for m in re.finditer(r"M[^*]*\*", p):
                if len(m.group()) > len(best):
                    best = m.group()
    return best


def gff_mejor(p, objetivo=None):
    mp = {}
    for l in open(p):
        c = l.rstrip("\n").split("\t")
        if len(c) > 8 and c[2] == "mRNA":
            a = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
            if objetivo and not a.get("Target", "").startswith(objetivo):
                continue
            if c[0] not in mp or float(a["Identity"]) > mp[c[0]][0]:
                mp[c[0]] = (float(a["Identity"]), a.get("Frameshift", "0"), a.get("StopCodon", "0"))
    return mp


def orf():
    filas = []
    for fna, gff, ens in [("rino_regiones.fna", "rino.gff", "GCF_057802395.1 (Nanopore)"),
                          ("rino_regiones_HiFi.fna", "rino_HiFi.gff", "GCA_023653735.1 (HiFi)"),
                          ("rino_HiFi_todas_copias.fna", "todas.gff", "GCA_023653735.1 (HiFi), todas las copias")]:
        seqs = fasta(A / fna)
        mp = gff_mejor(A / gff, None if "todas" in gff else "XP_014597106.3")
        vistos = set()
        for k, s in seqs.items():
            if "|" in k:   # copias: quitar HSP repetidos del mismo locus
                acc, rng = k.split("|")[1].split(":"); a = int(rng.split("-")[0])
                if (acc, round(a / 3000)) in vistos:
                    continue
                vistos.add((acc, round(a / 3000)))
            o = orf_mas_largo(s); m = mp.get(k, ("", "", ""))
            filas.append([ens, k, len(o) - 1, m[0], m[1], m[2]])
    with open(A / "copias_rinoceronte.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["ensamblaje", "copia", "orf_mas_largo_aa", "identidad_con_caballo_B1", "cambios_de_marco", "paradas"])
        w.writerows(filas)
    print(open(A / "copias_rinoceronte.csv", encoding="utf-8").read())


if __name__ == "__main__":
    {"regiones": regiones, "orf": orf}[sys.argv[1]]()
