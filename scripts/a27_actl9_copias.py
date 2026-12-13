"""a27. Las copias de ACTL9 en Equus: corrige la conclusion de a25.

a25 busco ACTL9 de caballo con miniprot -N 1 (solo el mejor alineamiento) sobre el locus de LOC100064595
(XP_005614791.2, modelo RefSeq corregido: 5 indels y 2 paradas) y sobre ventanas de 160-200 kb en
E. przewalskii y E. asinus. Con eso concluyo «pseudogen en Equus». Es falso: Equus tiene ACTL9 amplificado en
tandem y LOC100064595 es solo la copia degradada.

Pasos:
  descargar : region NC_091690.1:54,900,001-55,400,000 (caballo TB-T2T), informe de productos de NCBI Datasets
              de los 16 genes «actin-like protein 9» de Equus, sus proteinas RefSeq y las tablas de TOGA
              (Kirilenko et al. 2023, referencia hg38) de los 18 perisodactilos
  miniprot  : (WSL) miniprot -N 20 sobre la region del caballo -> huecos/copias/ACTL9__Equus_caballus.N20.gff
  analizar  : ORF mas largo de cada copia del caballo, identidad de cada proteina con rinoceronte, perro, vaca
              y humano (MAFFT L-INS-i, en WSL), clasificacion de TOGA -> huecos/copias/*.csv

Uso:  python a27_actl9_copias.py descargar
      (WSL) miniprot -N 20 --gff --trans --outs=0.3 -P 0 ACTL9__Equus_caballus.region.fna ../miniprot/ACTL9__equidos.q.faa
      (WSL) mafft --localpair --maxiterate 1000 todas.faa > todas.aln
      python a27_actl9_copias.py analizar
"""
import csv
import gzip
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

R = Path(__file__).resolve().parents[1]
H = R / "huecos"
C = H / "copias"
T = H / "toga"
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOGA = "https://genome.senckenberg.de/download/TOGA/human_hg38_reference/Perissodactyla"
HORSE = ("NC_091690.1", 54_900_001, 55_400_000)
GENES = [100064420, 111774307, 100064595, 111774306, 103543096, 103540907, 103545412, 139041091, 139041090,
         139041089, 139041088, 139039715, 106844479, 106831147, 124252068, 124232270]
REFS = ["Ceratotherium_simum", "Canis_lupus_familiaris", "Bos_taurus", "Homo_sapiens"]
ACTL9_HUMANO = "ENST00000324436"


def get(url):
    for i in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception:
            time.sleep(2 + 3 * i)
    raise RuntimeError(url)


def fasta(p):
    d, k = {}, None
    for l in open(p, encoding="utf-8"):
        l = l.strip()
        if l.startswith(">"):
            k = l[1:].split()[0]; d[k] = ""
        elif k:
            d[k] += l
    return d


def descargar():
    C.mkdir(parents=True, exist_ok=True); T.mkdir(parents=True, exist_ok=True)
    ac, a, b = HORSE
    (C / "ACTL9__Equus_caballus.region.fna").write_bytes(
        get(f"{E}/efetch.fcgi?db=nuccore&id={ac}&rettype=fasta&seq_start={a}&seq_stop={b}&tool=curso_filogenia"))
    ids = ",".join(map(str, GENES))
    (C / "productos.json").write_bytes(get(f"https://api.ncbi.nlm.nih.gov/datasets/v2/gene/id/{ids}/product_report"))
    prots = []
    for r in json.load(open(C / "productos.json"))["reports"]:
        for t in r["product"].get("transcripts", []):
            if t.get("protein"):
                prots.append(t["protein"]["accession_version"])
    (C / "equidos_ACTL9.faa").write_bytes(get(f"{E}/efetch.fcgi?db=protein&id={','.join(prots)}&rettype=fasta&tool=curso_filogenia"))
    (C / "equidos_ACTL9.gp").write_bytes(get(f"{E}/efetch.fcgi?db=protein&id={','.join(prots)}&rettype=gp&tool=curso_filogenia"))
    m = fasta(R / "final/ACTL9.prot.fasta")
    with open(C / "todas.faa", "w", newline="\n") as f:
        for k in REFS + ["Felis_catus"]:
            f.write(f">{k}\n{m[k].replace('-', '')}\n")
        for k, v in fasta(C / "equidos_ACTL9.faa").items():
            f.write(f">{k}\n{v}\n")
    html = get(f"{TOGA}/").decode()
    for d in sorted(set(re.findall(r'href="([A-Z][^"/]+)/"', html))):
        (T / d).mkdir(exist_ok=True)
        fs = ["loss_summ_data.tsv.gz", "orthologsClassification.tsv.gz"]
        if d.startswith("Equus"):
            fs += ["geneAnnotation.bed.gz", "geneInactivatingMutations.tsv.gz"]
        for f in fs:
            if not (T / d / f).exists():   # archivos crudos de TOGA: fuera de git (.gitignore)
                (T / d / f).write_bytes(get(f"{TOGA}/{d}/{f}"))
    print("descargado")


COD = {a + b + c: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[i * 16 + j * 4 + k]
       for i, a in enumerate("TCAG") for j, b in enumerate("TCAG") for k, c in enumerate("TCAG")}


def orf_mas_largo(s):
    best = ""
    for f in range(3):
        p = "".join(COD.get(s[i:i + 3], "X") for i in range(f, len(s) - 2, 3))
        for m in re.finditer(r"M[^*]*\*", p):
            if len(m.group()) > len(best):
                best = m.group()
    return best


def analizar():
    ac, a0, _ = HORSE
    reg = "".join(fasta(C / "ACTL9__Equus_caballus.region.fna").values()).upper()
    # genes de NCBI: posicion, proteina, modelo corregido o no
    gp = (C / "equidos_ACTL9.gp").read_text()
    corregidos = {m.group(1) for m in re.finditer(r"VERSION\s+(\S+)[\s\S]*?(?=//)", gp)
                  if "corrected model" in m.group(0)}
    prod = {}
    for r in json.load(open(C / "productos.json"))["reports"]:
        p = r["product"]
        pr = [t["protein"]["accession_version"] for t in p.get("transcripts", []) if t.get("protein")]
        prod[p["gene_id"]] = (p["taxname"], p.get("symbol"), pr[0] if pr else "")
    aln = {}
    k = None
    for l in open(C / "todas.aln"):
        l = l.strip()
        if l.startswith(">"):
            k = l[1:].split()[0]; aln[k] = ""
        else:
            aln[k] += l.upper()

    def ident(x, y):
        p = [(u, v) for u, v in zip(aln[x], aln[y]) if u != "-" and v != "-"]
        return round(sum(u == v for u, v in p) / len(p), 3)

    # ORF del caballo en la region T2T, para las copias del caballo
    gff = [l.split("\t") for l in open(C / "ACTL9__Equus_caballus.N20.gff") if "\tmRNA\t" in l]
    orfs = {}
    for g in gff:
        ini, fin = int(g[3]), int(g[4])
        clave = (ini // 1000)
        if clave in orfs:
            continue
        orf = orf_mas_largo(reg[ini - 61:fin + 60])
        if g[6] == "-":
            rc = reg[ini - 61:fin + 60][::-1].translate(str.maketrans("ACGT", "TGCA"))
            orf = max(orf, orf_mas_largo(rc), key=len)
        orfs[clave] = (a0 + ini - 1, len(orf) - 1)
    filas = []
    for gid in GENES:
        tax, sym, pr = prod.get(str(gid), ("", "", ""))
        fila = [gid, tax, sym, pr, "si" if pr in corregidos else "no"]
        if pr and pr in aln:
            fila += [ident(pr, r) for r in REFS]
            fila.append("A (degradada)" if ident(pr, "Ceratotherium_simum") < 0.75 else "B (conservada)")
        else:
            fila += [""] * 4 + ["sin proteina RefSeq"]
        filas.append(fila)
    with open(C / "copias_actl9.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["gene_id", "especie", "simbolo", "proteina", "modelo_corregido"] +
                   [f"ident_{r}" for r in REFS] + ["clase"])
        w.writerows(filas)
    with open(C / "orf_caballo_T2T.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["inicio_NC_091690.1", "orf_mas_largo_aa"])
        for _, v in sorted(orfs.items()):
            w.writerow(v)
    # TOGA
    tf = []
    for d in sorted(p for p in T.iterdir() if p.is_dir()):
        gen = [l.split("\t")[2].strip() for l in gzip.open(d / "loss_summ_data.tsv.gz", "rt")
               if l.startswith("GENE") and "ENSG00000181786" in l]
        proy = {}
        for l in gzip.open(d / "loss_summ_data.tsv.gz", "rt"):
            c = l.rstrip("\n").split("\t")
            if c[0] == "PROJECTION" and c[1].startswith(ACTL9_HUMANO + ".ACTL9."):
                proy[c[1]] = c[2]
        fila = [d.name, gen[0] if gen else "", len(proy), ";".join(sorted(set(proy.values())))]
        if (d / "orthologsClassification.tsv.gz").exists():
            oc = [l.split("\t") for l in gzip.open(d / "orthologsClassification.tsv.gz", "rt") if ACTL9_HUMANO in l]
            fila.append(";".join(f"{c[3].split('.')[-1]}:{c[4].strip()}:{proy.get(c[3], '')}" for c in oc))
        else:
            fila.append("")
        tf.append(fila)
    with open(C / "toga_actl9.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["ensamblaje_TOGA", "clase_gen", "n_proyecciones", "clases_proyecciones",
                    "ortologas(cadena:clase:estado)"])
        w.writerows(tf)
    for f in ["copias_actl9.csv", "orf_caballo_T2T.csv", "toga_actl9.csv"]:
        print("==", f); print(open(C / f, encoding="utf-8").read())


if __name__ == "__main__":
    {"descargar": descargar, "analizar": analizar}[sys.argv[1]]()
