"""a30. ACTL9 del rinoceronte negro (Diceros bicornis minor, GCF_020826845.1, VGP: PacBio HiFi + Bionano + Hi-C) como
contraste del rinoceronte blanco: si el cambio de marco de la copia de la matriz es compartido por los dos generos.
Uso:  python a30_actl9_rinoceronte_negro.py regiones ; bash a30_actl9_rinoceronte_negro_wsl.sh (WSL) ;
      python a30_actl9_rinoceronte_negro.py resumen
Salida: auditoria/actl9_perisodactilos/rinoceronte_negro/ (dicbic_regiones.fna, modelos_refseq.csv, b1.paf,
        b1_aln.txt, cambios_de_marco.csv)
"""
import csv
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

R = Path(__file__).resolve().parents[1]
A = R / "auditoria/actl9_perisodactilos"
N = A / "rinoceronte_negro"
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
D = "https://api.ncbi.nlm.nih.gov/datasets/v2"
# Los 2 genes codificantes de ACTL9 del rinoceronte negro (los otros 27 son PSEUDO); locus +-2 kb
REG = [("ACTL9_131403613", "NW_026691615.1", 92506, 97779), ("LOC131394634", "NC_080769.1", 12409529, 12414802)]
# Modelos RefSeq de ACTL9 en los dos rinocerontes (GeneID)
GENES = {"Diceros bicornis minor": [131403613, 131394634],
         "Ceratotherium simum simum": [147912185, 147912160, 147911387, 147911405]}


def get(url):
    time.sleep(0.4)
    return urllib.request.urlopen(url + ("&" if "?" in url else "?") + "tool=curso_filogenia").read().decode()


def regiones():
    N.mkdir(parents=True, exist_ok=True)
    with open(N / "dicbic_regiones.fna", "w", newline="\n") as f:
        for n, ac, a, b in REG:
            t = get(f"{E}/efetch.fcgi?db=nuccore&id={ac}&rettype=fasta&seq_start={a}&seq_stop={b}").split("\n", 1)[1]
            f.write(f">{n} {ac}:{a}-{b}\n{t}")
    filas = []
    for sp, ids in GENES.items():
        rep = json.loads(get(f"{D}/gene/id/{','.join(map(str, ids))}/product_report?page_size=100"))
        for r in rep.get("reports", []):
            p = r["product"]
            for t in p.get("transcripts", []):
                pr = t.get("protein") or {}
                gp = get(f"{E}/efetch.fcgi?db=protein&id={pr.get('accession_version')}&rettype=gp")
                fs = re.search(r"frameshifts\s*::\s*(.+)", gp)
                filas.append({"especie": sp, "gene_id": p["gene_id"], "simbolo": p.get("symbol"),
                              "proteina": pr.get("accession_version"), "aa": pr.get("length"),
                              "low_quality": "LOW QUALITY PROTEIN" in gp,
                              "indels_corregidos": fs.group(1).strip() if fs else ""})
    with open(N / "modelos_refseq.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0]))
        w.writeheader(); w.writerows(filas)
    for x in filas:
        print(x)


def eventos(cs):
    """Cambios de marco y paradas de una cadena cs de miniprot, en coordenadas de la consulta (B1 del caballo).
    En cs, -nnn son bases del genoma sin residuo en la consulta (inserciones en el genoma) y un codon de 1-2 nt es
    una delecion en el genoma."""
    q, ev = 0, []
    for op, val in re.findall(r"([:*+\-~])([A-Za-z0-9]+)", cs):
        if op == ":":
            q += int(val)
        elif op == "*":
            nt = re.match(r"[a-z]*", val).group()
            if len(nt) != 3:
                ev.append(f"falta {3 - len(nt)} nt en el codón {q + 1}")
            if val[len(nt):] == "*":
                ev.append(f"parada en el codón {q + 1}")
            q += 1
        elif op == "+":
            q += len(val)
        elif op == "-" and len(val) % 3:
            ev.append(f"+{len(val)} nt tras el residuo {q}")
    return ev


def resumen():
    filas = []
    for l in open(N / "b1.paf", encoding="utf-8"):
        c = l.rstrip("\n").split("\t")
        if l.startswith("##") or len(c) < 12:
            continue
        ens, copia = c[5].split("|", 1)
        cs = next(x for x in c if x.startswith("cs:Z:"))[5:]
        filas.append({"ensamblaje": ens, "copia": copia, "identidad": f"{int(c[9]) / int(c[10]):.4f}",
                      "cambios": "; ".join(eventos(cs)) or "ninguno"})
    with open(N / "cambios_de_marco.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0]))
        w.writeheader(); w.writerows(filas)
    for x in filas:
        print(x)
    # Contexto de nucleotidos hacia el residuo 31-48 de B1 (el cambio de marco de la copia de la matriz, codón ~37)
    blq, cur = [], None
    for l in open(N / "b1_aln.txt", encoding="utf-8"):
        l = l.rstrip("\n")
        if not l.startswith("##"):
            c = l.split("\t"); cur = {"n": c[5]}; blq.append(cur)
        elif l[:5] in ("##ATN", "##ATA", "##AQA") and cur is not None:
            cur[l[2:5]] = l[6:]
    for b in blq:
        k = 0
        for i, ch in enumerate(b["AQA"]):
            k += ch.isalpha()
            if k == 31:
                break
        s = max(0, i - 3)
        print(f"\n{b['n']}\n  genoma {b['ATN'][s:s + 54]}\n  trad.  {b['ATA'][s:s + 54]}\n  B1     {b['AQA'][s:s + 54]}")


if __name__ == "__main__":
    {"regiones": regiones, "resumen": resumen}[sys.argv[1]]()
