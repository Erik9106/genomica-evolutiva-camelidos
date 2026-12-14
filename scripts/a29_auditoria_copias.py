"""a29. Revision de copias: busca en NCBI todos los genes con el mismo nombre que cada uno de los 21 genes en las
30 especies con anotacion RefSeq de la matriz (copias en tandem, LOC, pseudogenes), para detectar casos como ACTL9
de caballo (a27), donde la secuencia elegida era una copia degradada habiendo otra intacta.

Pasos:
  nombres   : descripciones NCBI de los genes elegidos (elegidas.json, 14 taxones nuevos x 21) y del gen humano
              -> auditoria/nombres.json
  buscar    : esearch en Gene por nombre (o simbolo) y taxon; informe de productos de NCBI Datasets de cada gen
              encontrado -> auditoria/genes.json, auditoria/candidatas/<GEN>.faa (proteina mas larga por gen)
  (WSL)     : mafft --add candidatas --keeplength sobre alineamientos/<GEN>.prot.aln.fasta (a29_auditoria_wsl.sh)
  analizar  : por gen y taxon, que copia es la de la matriz (identidad con la secuencia de la matriz) y la
              identidad media de cada copia con los otros taxones de la matriz -> auditoria/auditoria_copias.csv
Uso:  python a29_auditoria_copias.py nombres|buscar|analizar
"""
import csv
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

R = Path(__file__).resolve().parents[1]
A = R / "auditoria"
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
D = "https://api.ncbi.nlm.nih.gov/datasets/v2"
SIN_ANOTACION = {"Vicugna_vicugna", "Lama_guanicoe", "Lama_glama"}   # reconstrucciones del OE1, sin RefSeq


def get(url, data=None):
    for i in range(5):
        try:
            req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"} if data else {})
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.read()
        except Exception:
            time.sleep(2 + 4 * i)
    raise RuntimeError(url)


def fasta(p):
    d, k = {}, None
    for l in open(p, encoding="utf-8"):
        l = l.rstrip()
        if l.startswith(">"):
            k = l[1:].split()[0]; d[k] = ""
        elif k:
            d[k] += l
    return d


def genes_de_la_matriz():
    return sorted(p.name.split(".")[0] for p in (R / "final").glob("*.prot.fasta"))


def taxones():
    return list(fasta(R / "final/ACTL7A.prot.fasta"))


def nombres():
    A.mkdir(exist_ok=True)
    el = json.load(open(R / "seleccion/elegidas.json", encoding="utf-8"))
    ids = sorted({v["gene_id"] for g in el for v in el[g].values() if v.get("gene_id")})
    desc = {}
    for i in range(0, len(ids), 100):
        r = json.loads(get(f"{D}/gene/id/{','.join(ids[i:i + 100])}?page_size=1000"))
        for x in r.get("reports", []):
            desc[x["gene"]["gene_id"]] = (x["gene"].get("symbol", ""), x["gene"].get("description", ""))
    out = {}
    for g in el:
        s = {desc[v["gene_id"]][1].lower() for v in el[g].values() if v.get("gene_id") in desc}
        h = json.loads(get(f"{D}/gene/symbol/{g}/taxon/9606"))["reports"][0]["gene"]
        s.add(h["description"].lower())
        # nombre de UniProt (el que usan los genes LOC de RefSeq), recomendado y alternativos completos
        u = get("https://rest.uniprot.org/uniprotkb/search?format=json&fields=protein_name&query="
                + urllib.parse.quote(f"gene_exact:{g} AND organism_id:9606 AND reviewed:true")).decode()
        for e in json.loads(u).get("results", [])[:1]:
            pd = e.get("proteinDescription", {})
            for n in [pd.get("recommendedName", {})] + pd.get("alternativeNames", []):
                if n.get("fullName"):
                    s.add(n["fullName"]["value"].lower())
        out[g] = {"simbolo": g, "nombres": sorted(s)}
    tax = {}
    for t in taxones():
        if t in SIN_ANOTACION:
            continue
        r = json.loads(get(f"{D}/taxonomy/taxon/{urllib.parse.quote(t.replace('_', ' '))}"))
        tax[t] = r["taxonomy_nodes"][0]["taxonomy"]["tax_id"]
    json.dump({"genes": out, "taxid": tax}, open(A / "nombres.json", "w", encoding="utf-8"), indent=1,
              ensure_ascii=False)
    for g, v in out.items():
        print(g, v["nombres"])
    print(len(tax), "taxones")


def buscar():
    N = json.load(open(A / "nombres.json", encoding="utf-8"))
    tax = N["taxid"]
    org = " OR ".join(f"txid{t}[orgn]" for t in tax.values())
    todos = {}
    (A / "candidatas").mkdir(exist_ok=True)
    for g, v in N["genes"].items():
        q = " OR ".join([f'"{n}"[All Fields]' for n in v["nombres"]] + [f"{g}[sym]"])
        ids = []
        r = json.loads(get(f"{E}/esearch.fcgi?db=gene&retmode=json&retmax=2000&tool=curso_filogenia&term="
                           + urllib.parse.quote(f"({q}) AND ({org})")))
        ids = r["esearchresult"]["idlist"]
        keep = []
        for i in range(0, len(ids), 200):
            s = json.loads(get(f"{E}/esummary.fcgi?db=gene&retmode=json&tool=curso_filogenia&id=" + ",".join(ids[i:i + 200])))["result"]
            for u in s["uids"]:
                x = s[u]
                de = x["description"].lower()
                base = re.sub(r"\s*(pseudogene|-like)\s*\d*$", "", de)
                if x["name"].upper() == g or de in v["nombres"] or base in v["nombres"]:
                    keep.append(u)
            time.sleep(0.4)
        info = {}
        for i in range(0, len(keep), 100):
            r = json.loads(get(f"{D}/gene/id/{','.join(keep[i:i + 100])}/product_report?page_size=1000"))
            for x in r.get("reports", []):
                if "product" not in x:      # genes retirados o sin informe
                    continue
                p = x["product"]
                prots = [(t["protein"]["accession_version"], t["protein"].get("length", 0))
                         for t in p.get("transcripts", []) if t.get("protein")]
                info[p["gene_id"]] = {"taxon": p.get("taxname", ""), "simbolo": p.get("symbol", ""),
                                      "descripcion": p.get("description", ""), "tipo": p.get("type", ""),
                                      "prot_larga": max(prots, key=lambda z: z[1])[0] if prots else "",
                                      "n_prot": len(prots)}
        todos[g] = info
        accs = sorted({i["prot_larga"] for i in info.values() if i["prot_larga"]})
        seqs = b""
        for j in range(0, len(accs), 150):
            seqs += get(f"{E}/efetch.fcgi?db=protein&rettype=fasta&tool=curso_filogenia&id=" + ",".join(accs[j:j + 150]))
        (A / "candidatas" / f"{g}.faa").write_bytes(seqs)
        print(g, len(ids), "->", len(keep), "genes,", len(accs), "proteinas")
    json.dump(todos, open(A / "genes.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)


def analizar():
    N = json.load(open(A / "nombres.json", encoding="utf-8"))
    G = json.load(open(A / "genes.json", encoding="utf-8"))
    nom = {t.replace("_", " "): t for t in N["taxid"]}
    filas = []
    for g in genes_de_la_matriz():
        p = A / "candidatas" / f"{g}.add.aln"
        if not p.exists():
            continue
        al = {k.split("|")[0] if "|" in k else k: v.upper() for k, v in fasta(p).items()}
        mat = {t: al[t] for t in taxones() if t in al}

        def ident(a, b):
            par = [(x, y) for x, y in zip(a, b) if x not in "-X" and y not in "-X"]
            return (sum(x == y for x, y in par) / len(par), len(par)) if par else (0, 0)

        por_tax = defaultdict(list)
        for gid, i in G[g].items():
            t = nom.get(i["taxon"]) or nom.get(" ".join(i["taxon"].split()[:2]))   # subespecies (p. ej. C. simum simum)
            if " x " in i["taxon"]:                       # hibridos (Bos indicus x Bos taurus)
                t = None
            if t and i["prot_larga"]:
                por_tax[t].append((gid, i))
        for t in N["taxid"]:
            cands = por_tax.get(t, [])
            if len(cands) < 2 and t != "Equus_caballus":
                continue
            otros = [k for k in mat if k != t]
            for gid, i in cands:
                s = al.get(i["prot_larga"])
                if s is None:
                    continue
                en_matriz = ident(s, mat[t])[0] if t in mat and set(mat[t]) - set("-X") else None
                ids = [ident(s, mat[o])[0] for o in otros]
                cub = sum(c not in "-X" for c in s) / max(1, len(s.replace("-", "")))
                filas.append([g, t, len(cands), gid, i["simbolo"], i["descripcion"], i["tipo"], i["prot_larga"],
                              len(s.replace("-", "")), round(en_matriz, 3) if en_matriz is not None else "",
                              round(sum(ids) / len(ids), 3), round(max(ids), 3)])
    with open(A / "auditoria_copias.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["gen", "taxon", "n_copias", "gene_id", "simbolo", "descripcion", "tipo", "proteina", "aa",
                    "identidad_con_la_matriz", "identidad_media_otros_taxones", "identidad_max_otros_taxones"])
        w.writerows(filas)
    print(len(filas), "filas")


if __name__ == "__main__":
    {"nombres": nombres, "buscar": buscar, "analizar": analizar}[sys.argv[1]]()
