"""a02. Empareja proteina y CDS de cada isoforma RefSeq por traduccion exacta (receta de ../scripts/01_emparejar.py).

El paquete de NCBI Datasets no trae la correspondencia transcrito-proteina: una pareja vale solo si
translate(CDS) == proteina, dentro del mismo GeneID. Incluye Sus scrofa (anotacion RS_2026_06).
Salida: seleccion/isoformas_pareadas.tsv y seleccion/isoformas.json  {gen: {etiqueta: [isoformas]}}
"""
import csv, json
from comun import R, NUEVOS, SUS, fasta_lista, gid, tr

D = R / "datos_ncbi/ncbi_dataset/data"
ETQ = {sp: e for sp, (e, _) in NUEVOS.items()}
ETQ[SUS[0]] = SUS[1]
tab = {r["gene_id"]: (r["gene"], ETQ[r["especie"]]) for r in csv.DictReader(open(R / "datos_ncbi/genes_nuevos.csv"))}

prots, cdss = {}, {}
for h, s in fasta_lista(D / "protein.faa"):
    prots.setdefault(gid(h), []).append((h.split()[0], s))
for h, s in fasta_lista(D / "cds.fna"):
    cdss.setdefault(gid(h), []).append((h.split()[0], s))

res, filas, fallos = {}, [], []
for g, (gene, et) in sorted(tab.items(), key=lambda x: x[1]):
    usados = set()
    for pacc, pseq in prots.get(g, []):
        p = pseq.rstrip("*")
        hit = None
        for cacc, cseq in cdss.get(g, []):
            if cacc in usados: continue
            t = tr(cseq)
            if t.endswith("*"): t = t[:-1]
            if t == p:
                hit = (cacc, cseq); break
        if hit is None:
            fallos.append((gene, et, pacc)); continue
        usados.add(hit[0])
        res.setdefault(gene, {}).setdefault(et, []).append(
            {"prot": pacc, "cds": hit[0], "gene_id": g, "aa": len(p), "seq": p, "nt": hit[1].upper()})
        filas.append([gene, et, g, pacc, hit[0], len(p)])

with open(R / "seleccion/isoformas_pareadas.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["gene", "taxon", "gene_id", "proteina", "cds", "aa"]); w.writerows(filas)
json.dump(res, open(R / "seleccion/isoformas.json", "w"))
print(f"isoformas pareadas {len(filas)}  sin pareja {len(fallos)}")
for x in fallos: print("  SIN PAREJA", *x)
sin = [(gn, et) for gn, et in tab.values() if et not in res.get(gn, {})]
print("gen x taxon sin ninguna isoforma pareada:", sin)
