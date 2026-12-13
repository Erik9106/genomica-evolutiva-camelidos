"""a05b. Perro: los modelos de la Release 106 frente a los cinco ensamblajes que anota.

Con el locus de UU_Cfam_GSD_1.0 (el verificado) difieren 16 de 21 modelos, casi siempre en cambios sinonimos.
Aqui cada CDS elegido se encadena sobre el locus de su gen en los cinco ensamblajes de gene.fna.
Salida: locus/perro_cinco_ensamblajes.csv (diferencias por ensamblaje y minimo)
"""
import csv, json, collections
from comun import R, GENES, fasta_lista, gid
from encadenar import encadenar

ENS = {"NC_0518": "ROS_Cfam_1.0 (GCF_014441545.1)", "NC_0065": "Dog10K_Boxer_Tasha (GCF_000002285.5)",
       "NC_0066": "Dog10K_Boxer_Tasha (GCF_000002285.5)", "NC_0058": "Dog10K_Boxer_Tasha (GCF_000002285.5)",
       "NC_0492": None, "NC_0497": "UNSW_CanFamBas_1.0 (GCF_013276365.1)"}
def ensamblaje(acc):
    n = int(acc[3:9])
    if 51800 <= n < 51900: return "ROS_Cfam_1.0"
    if 6500 <= n < 6700: return "Dog10K_Boxer_Tasha"
    if 49220 <= n < 49260: return "UU_Cfam_GSD_1.0"
    if 49260 <= n < 49300: return "UMICH_Zoey_3.1"
    if 49740 <= n < 49780: return "UNSW_CanFamBas_1.0"
    return acc

e = json.load(open(R / "seleccion/elegidas.json"))
loci = collections.defaultdict(list)
for h, s in fasta_lista(R / "datos_ncbi/ncbi_dataset/data/gene.fna"):
    if "Canis" in h: loci[gid(h)].append((h.split(":")[0], s))
orden = ["UU_Cfam_GSD_1.0", "ROS_Cfam_1.0", "Dog10K_Boxer_Tasha", "UMICH_Zoey_3.1", "UNSW_CanFamBas_1.0"]
filas = []
for g in GENES:
    c = e.get(g, {}).get("Canis_lupus_familiaris")
    if not c: continue
    n = {}
    for acc, s in loci[c["gene_id"]]:
        n[ensamblaje(acc)] = len(encadenar(c["nt"], s)[1])
    filas.append([g, c["prot"]] + [n.get(k, "") for k in orden] + [min(n.values()),
                 ",".join(k for k in orden if n.get(k) == 0)])
    print(*filas[-1])
with open(R / "locus/perro_cinco_ensamblajes.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gen", "proteina"] + orden + ["minimo", "ensamblajes_identicos"]); w.writerows(filas)
