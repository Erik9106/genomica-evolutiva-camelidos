"""a01. Descarga los ortologos RefSeq de los 21 genes en los taxones nuevos y en Sus scrofa.

API REST de NCBI Datasets v2 (no hay CLI instalada):
  1. /gene/id/<GeneID de Bos taurus>/orthologs, filtrado por taxon -> GeneID de cada especie (NCBI Ortholog).
  2. /gene/download con proteina, CDS y locus genomico (FASTA_GENE) de esos GeneID.
Comprueba que cada gen esta anotado sobre el ensamblaje verificado en la seccion 3b del traspaso.
Salida: datos_ncbi/{ortologos.json, genes_nuevos.csv, paquete.zip, ncbi_dataset/}
"""
import json, csv, time, zipfile, urllib.request
from pathlib import Path

R = Path(__file__).resolve().parents[1]
API = "https://api.ncbi.nlm.nih.gov/datasets/v2"

# Taxones nuevos (seccion 3b de ../../TRASPASO_bos_taurus_y_bovidos.md) y Sus scrofa (ensamblaje nuevo)
TAXONES = {
    "Phacochoerus africanus": (41426, "GCF_016906955.1"),
    "Hippopotamus amphibius": (9833, "GCF_030028045.1"),
    "Orcinus orca": (9733, "GCF_937001465.1"),
    "Delphinapterus leucas": (9749, "GCF_059928025.1"),
    "Balaenoptera musculus": (9771, "GCF_009873245.2"),
    "Cervus elaphus": (9860, "GCF_910594005.1"),
    "Odocoileus virginianus": (9874, "GCF_023699985.2"),
    "Giraffa tippelskirchi": (439328, "GCF_054371585.1"),
    "Moschus berezovskii": (68408, "GCF_049115385.1"),
    "Equus caballus": (9796, "GCF_041296265.1"),
    "Ceratotherium simum": (9807, "GCF_057802395.1"),
    "Canis lupus familiaris": (9615, "GCF_011100685.1"),
    "Felis catus": (9685, "GCF_018350175.1"),
    "Manis javanica": (9974, "GCF_040802235.1"),
    "Myotis myotis": (51298, "GCF_014108235.1"),
    "Sus scrofa": (9823, "GCF_054392235.1"),
}

def get(url, data=None):
    for intento in range(5):
        try:
            req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"} if data else {})
            with urllib.request.urlopen(req, timeout=300) as r:
                return r.read()
        except Exception as e:
            print("  reintento", intento, e); time.sleep(3 * (intento + 1))
    raise SystemExit("fallo " + url)

bt = {g: [x[2] for x in v if x[0] == "Bos taurus"][0]
      for g, v in json.load(open(R.parent / "datos_ncbi/orthologs.json")).items() if any(x[0] == "Bos taurus" for x in v)}
bt["ORAI1"] = "517688"           # ausente de orthologs.json; /gene/symbol/ORAI1/taxon/9913
assert len(bt) == 21

# Genes sin grupo NCBI Ortholog desde el GeneID de Bos (ORAI1 entero, FBXO43 de caballo, STIMATE de ciervo y
# perro): buscados por simbolo (/gene/symbol/<SIM>/taxon/<taxid>) y, si no, en Entrez Gene por nombre
# ("calcium release-activated calcium channel protein 1", "store-operated calcium entry regulator STIMATE").
# Varios son LOC: su ortologia se comprueba despues (estructura de exones en el locus y arbol del gen).
# FBXO43 de caballo (GeneID 100055861) no tiene anotacion en GCF_041296265.1: se reconstruye aparte (a03).
EXTRA = {"ORAI1": {"Phacochoerus africanus": "125116447", "Hippopotamus amphibius": "130858046",
                   "Orcinus orca": "101279655", "Delphinapterus leucas": "111186877",
                   "Balaenoptera musculus": "118880243", "Cervus elaphus": "122693925",
                   "Odocoileus virginianus": "110130503", "Giraffa tippelskirchi": "145525929",
                   "Moschus berezovskii": "129542715", "Equus caballus": "100059726",
                   "Ceratotherium simum": "101404971", "Canis lupus familiaris": "486261",
                   "Felis catus": "101096922", "Manis javanica": "108390400",
                   "Myotis myotis": "118678320", "Sus scrofa": "100154923"},
         "STIMATE": {"Cervus elaphus": "122682863", "Canis lupus familiaris": "608110"}}

def fila(g, sp, x):
    anns = x.get("annotations", [])
    ann = next((a for a in anns if a.get("assembly_accession") == TAXONES[sp][1]), anns[0] if anns else {})
    loc = ann.get("genomic_locations", [{}])[0]
    return [g, sp, x["taxname"], x["gene_id"], x["symbol"], ann.get("assembly_accession", ""),
            ann.get("annotation_name", ""), loc.get("genomic_accession_version", ""), loc.get("sequence_name", ""),
            ann.get("assembly_accession", "") == TAXONES[sp][1], x.get("description", "")]

filtro = "&".join(f"taxon_filter={t}" for t, _ in TAXONES.values())
orto, filas = {}, []
for g, gid in sorted(bt.items()):
    d = json.loads(get(f"{API}/gene/id/{gid}/orthologs?{filtro}&page_size=100"))
    orto[g] = d
    vistos = {}
    for rep in d.get("reports", []):
        x = rep["gene"]
        sp = next((s for s, (t, _) in TAXONES.items() if x["taxname"].startswith(s) or str(t) == x["tax_id"]), x["taxname"])
        if sp not in TAXONES: continue
        filas.append(fila(g, sp, x))
        vistos[sp] = vistos.get(sp, 0) + 1
    falt = [s for s in TAXONES if s not in vistos]
    dup = [s for s, n in vistos.items() if n > 1]
    print(f"{g:8s} {gid:>9s} ortologos {sum(vistos.values()):2d}  faltan {falt}  duplicados {dup}")
    time.sleep(0.4)

for g, d in EXTRA.items():
    rep = json.loads(get(f"{API}/gene/id/{','.join(d.values())}"))["reports"]
    por_id = {r["gene"]["gene_id"]: r["gene"] for r in rep}
    for sp, i in d.items():
        filas.append(fila(g, sp, por_id[i]))
    orto[g + "_complemento"] = rep
filas.sort(key=lambda r: (r[0], r[1]))
print("genes x taxon tras el complemento:", len(filas))

json.dump(orto, open(R / "datos_ncbi/ortologos.json", "w"), indent=1)
with open(R / "datos_ncbi/genes_nuevos.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["gene", "especie", "taxname", "gene_id", "simbolo", "ensamblaje", "anotacion", "secuencia", "cromosoma", "ensamblaje_verificado", "descripcion"])
    w.writerows(filas)
malos = [r for r in filas if not r[9]]
print("genes:", len(filas), " en ensamblaje distinto del verificado:", len(malos))
for r in malos: print("  ", r)

ids = sorted({r[3] for r in filas})
body = json.dumps({"gene_ids": [int(i) for i in ids],
                   "include_annotation_type": ["FASTA_PROTEIN", "FASTA_CDS", "FASTA_GENE"]}).encode()
z = get(f"{API}/gene/download", body)
(R / "datos_ncbi/paquete.zip").write_bytes(z)
with zipfile.ZipFile(R / "datos_ncbi/paquete.zip") as zf:
    zf.extractall(R / "datos_ncbi")
    print(zf.namelist())
