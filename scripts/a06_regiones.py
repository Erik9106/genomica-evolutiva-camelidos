"""a06. Regiones genomicas para los tres genes sin modelo RefSeq utilizable.

  - FBXO43 de Equus caballus: el GeneID 100055861 no tiene anotacion en GCF_041296265.1. Region sintenica
    entre COX6C y SPAG1 (NC_091692.1), que contiene RGS22 y POLR2K, los vecinos de FBXO43 en perro y humano.
  - ACTL7A de Ceratotherium simum: sin modelo. Region de ELP1-ACTL7B (NC_141928.1).
  - ACTL7A de Sus scrofa: sin modelo RefSeq ni en RS_2026_06; el OE1 usa la GenBank KAO0126703.1 (Sscrofa11.1).
    Region de ACTL7B-ELP1 del ensamblaje nuevo (NC_139383.1).
Consultas de miniprot: el gen buscado de varios taxones de la base y su parálogo vecino como control
(ACTL7B de caballo y de cerdo, de RefSeq).
Salida: reconstruccion/<caso>.region.fna y reconstruccion/<caso>.q.faa
"""
import json, time, urllib.request
from comun import R, fasta, escribir

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text"
API = "https://api.ncbi.nlm.nih.gov/datasets/v2"
CASOS = {
    "FBXO43__Equus_caballus": ("NC_091692.1", 60_960_000, 61_265_000, "FBXO43", [], ["Ceratotherium_simum", "Canis_lupus_familiaris"]),
    "ACTL7A__Ceratotherium_simum": ("NC_141928.1", 26_300_000, 26_450_000, "ACTL7A", ["100059349", "100154383"], ["Equus_caballus"]),
    "ACTL7A__Sus_scrofa": ("NC_139383.1", 260_700_000, 260_900_000, "ACTL7A", ["100154383", "100059349"], ["Phacochoerus_africanus"]),
}
O = R / "reconstruccion"; O.mkdir(exist_ok=True)
eleg = json.load(open(R / "seleccion/elegidas.json"))

def get(url, data=None):
    for k in range(5):
        try:
            req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"} if data else {})
            return urllib.request.urlopen(req, timeout=300).read()
        except Exception as e:
            print("reintento", e); time.sleep(3 * (k + 1))
    raise SystemExit(url)

for caso, (acc, a, b, gen, paralogos, rel) in CASOS.items():
    fa = get(f"{E}&id={acc}&seq_start={a}&seq_stop={b}").decode()
    (O / f"{caso}.region.fna").write_text(fa, newline="\n")
    q = {}
    base = fasta(R / f"base/{gen}.prot.fasta")
    for k in ["Bos_taurus", "Homo_sapiens", "Sus_scrofa"]:
        if k in base: q[f"{gen}|{k}"] = base[k]
    for t in rel:
        if t in eleg.get(gen, {}): q[f"{gen}|{t}"] = eleg[gen][t]["seq"]
    for gi in paralogos:                     # parálogo vecino (control), proteina RefSeq mas larga
        import zipfile, io
        z = get(f"{API}/gene/download", json.dumps({"gene_ids": [int(gi)], "include_annotation_type": ["FASTA_PROTEIN"]}).encode())
        with zipfile.ZipFile(io.BytesIO(z)) as zf:
            txt = zf.read("ncbi_dataset/data/protein.faa").decode()
        prots = {}
        for bloque in txt.split(">")[1:]:
            h, *s = bloque.splitlines(); prots[h.split()[0] + "|" + h.split()[1]] = "".join(s)
        k, s = max(prots.items(), key=lambda x: len(x[1]))
        q[f"PARALOGO|{k}|GeneID{gi}"] = s
    escribir(O / f"{caso}.q.faa", q)
    print(caso, len(fa), "consultas:", list(q))
