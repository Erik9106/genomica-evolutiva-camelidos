"""a28. Recuento de lecturas de RNA-seq de testiculo por copia de ACTL9 en el caballo (tras a28_actl9_rnaseq_wsl.sh).

Copias (genes de NCBI sobre NC_091690.1, TB-T2T; coordenadas en la region 54,900,001-55,400,000):
  B1  LOC100064420  XP_014597106.3  ORF intacto
  B2  LOC111774307  XP_023501301.2  ORF intacto (difiere de B1 en 23 de 1251 nt)
  A   LOC100064595  XP_005614791.2  copia degradada (2 paradas, 5 cambios de marco)
Criterios por lectura (primaria, alineada >= 80 nt dentro del gen, NM <= 4):
  - unica: AS - XS >= 4 (al menos un desajuste mejor que en cualquier otro sitio de la region) o sin XS
  - ambigua: el resto (encaja igual de bien en otra copia)
Salida: huecos/rnaseq/recuento_copias.csv (con la cobertura del gen por lecturas unicas) y
huecos/rnaseq/orf_por_muestra.csv: mpileup (MAPQ >= 20) de cada copia, indels y cambios en >= 50 % de las lecturas,
aplicados a la referencia y vuelto a traducir (ORF mas largo) por muestra.
Los BAM (solo lecturas mapeadas, ~250 MB) quedan fuera de git.
Uso:  python a28_actl9_rnaseq.py
"""
import csv
import re
import subprocess
from pathlib import Path

R = Path(__file__).resolve().parents[1]
O = R / "huecos" / "rnaseq"
WO = "/mnt/c/Users/ErikJ/Proyecto_ejecutar/bioinformatica_OE1/ampliacion_bovidos/ampliacion_taxones/huecos/rnaseq"
A0 = 54_900_000
COPIAS = {"B1 LOC100064420": (54_995_540, 54_996_959), "B2 LOC111774307": (55_137_093, 55_138_539),
          "A LOC100064595": (55_190_637, 55_192_064)}
MUESTRAS = {"SRR29640975": "PRJNA1129498 Adult testis 4", "SRR29640978": "PRJNA1129498 Adult testis 13",
            "SRR25740279": "PRJNA1005486 poni Debao, testiculo adulto"}


def sam(run):
    cmd = f"~/micromamba/envs/busco/bin/samtools view -F 0x904 {WO}/{run}.bam"
    out = subprocess.run(["wsl", "-e", "bash", "-lc", cmd], capture_output=True, text=True,
                         env={"MSYS_NO_PATHCONV": "1", **__import__("os").environ}).stdout
    for l in out.splitlines():
        c = l.split("\t")
        tags = dict((t[:2], t[5:]) for t in c[11:])
        yield int(c[3]), c[5], tags


def largo_ref(cigar):
    return sum(int(n) for n, op in re.findall(r"(\d+)([MDN=X])", cigar))


COD = {a + b + c: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[i * 16 + j * 4 + k]
       for i, a in enumerate("TCAG") for j, b in enumerate("TCAG") for k, c in enumerate("TCAG")}


def orf(s):
    best = ""
    for f in range(3):
        p = "".join(COD.get(s[i:i + 3], "X") for i in range(f, len(s) - 2, 3))
        for m in re.finditer(r"M[^*]*\*", p):
            if len(m.group()) > len(best):
                best = m.group()
    return len(best) - 1


def consenso():
    from collections import Counter
    reg = "".join(l.strip() for l in open(R / "huecos/copias/ACTL9__Equus_caballus.region.fna")
                  if not l.startswith(">")).upper()
    filas = [["referencia T2T", k, 0, 0, 0, orf(reg[a - A0 - 1:b - A0])] for k, (a, b) in COPIAS.items()]
    for run in MUESTRAS:
        cmd = (f"~/micromamba/envs/busco/bin/samtools mpileup -B -q 20 -Q 13 -d 100000 -f {WO}/region.fa "
               f"{WO}/{run}.bam 2>/dev/null")
        out = subprocess.run(["wsl", "-e", "bash", "-lc", cmd], capture_output=True, text=True,
                             env={**__import__("os").environ, "MSYS_NO_PATHCONV": "1"}).stdout
        s = list(reg)
        sitios, indels, cambios = Counter(), Counter(), Counter()
        for l in out.splitlines():
            c = l.split("\t"); pos = int(c[1]) + A0; dp = int(c[3])
            k = [k for k, (a, b) in COPIAS.items() if a <= pos <= b]
            if not k or dp < 8:
                continue
            sitios[k[0]] += 1
            b = re.sub(r"\^.", "", c[4])
            n_indel = len(re.findall(r"[+-]\d+", b))
            if n_indel / dp >= 0.2:
                indels[k[0]] += 1
            b = re.sub(r"[+-](\d+)", lambda m: "", b)   # quita la marca; los nt del indel quedan, pero se ignoran abajo
            cnt = Counter(ch.upper() for ch in b if ch.upper() in "ACGT")
            if cnt and cnt.most_common(1)[0][1] / dp >= 0.5:
                s[int(c[1]) - 1] = cnt.most_common(1)[0][0]; cambios[k[0]] += 1
        s = "".join(s)
        for k, (a, b) in COPIAS.items():
            filas.append([run, k, sitios[k], indels[k], cambios[k], orf(s[a - A0 - 1:b - A0])])
    with open(O / "orf_por_muestra.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["muestra", "copia", "sitios_con_profundidad_8", "sitios_con_indel_20pc", "cambios_mayoritarios",
                    "orf_mas_largo_aa"])
        w.writerows(filas)
    print(open(O / "orf_por_muestra.csv", encoding="utf-8").read())


def main():
    tot = dict(l.split("\t") for l in open(O / "lecturas_totales.tsv").read().split("\n") if l.strip())
    filas = []
    for run, desc in MUESTRAS.items():
        if not (O / f"{run}.bam").exists():
            continue
        n_tot = int(tot[run])
        cuenta = {k: [0, 0] for k in COPIAS}
        cob = {k: set() for k in COPIAS}
        for pos, cigar, tags in sam(run):
            ini = pos + A0
            fin = ini + largo_ref(cigar) - 1
            for k, (a, b) in COPIAS.items():
                solape = min(fin, b) - max(ini, a) + 1
                if solape < 80 or int(tags.get("NM", 99)) > 4:
                    continue
                AS, XS = int(tags["AS"]), int(tags.get("XS", -999))
                if AS - XS >= 4:
                    cuenta[k][0] += 1
                    cob[k].update(range(max(ini, a), min(fin, b) + 1))
                else:
                    cuenta[k][1] += 1
        for k, (u, amb) in cuenta.items():
            a, b = COPIAS[k]
            filas.append([run, desc, n_tot, k, u, amb, round(u / n_tot * 1e6, 3),
                          round(len(cob[k]) / (b - a + 1), 3)])
    with open(O / "recuento_copias.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["muestra", "descripcion", "lecturas_totales", "copia", "lecturas_unicas", "lecturas_ambiguas",
                    "unicas_por_millon", "fraccion_del_gen_cubierta_por_unicas"])
        w.writerows(filas)
    print(open(O / "recuento_copias.csv", encoding="utf-8").read())


if __name__ == "__main__":
    main()
    consenso()
