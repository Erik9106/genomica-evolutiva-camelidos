"""a31. Contraste con su genoma de los 10 taxones que nunca se contrastaron (laguna de a29): 210 secuencias.

  - RefSeq (168): Homo, Mus, Capra, Ovis y Tursiops (del OE1; accesiones en tablas/OE1_procedencia_294.csv del OE1,
    solo lectura) y Bos indicus, Bos grunniens y Bubalus bubalis (ampliacion previa; accesiones en
    ampliacion_bovidos/seleccion/seleccion_isoformas.csv). Como a24: locus del gen (FASTA_GENE de NCBI Datasets,
    buscado por la accesion de proteina), encadenado exacto del CDS de la matriz (final/) sobre el locus
    (encadenar.py) y comparacion de la proteina de la matriz con la vigente en RefSeq.
  - Reconstrucciones (42): Bison bison (haplotipo de bisonte del F1, GCA_018282365.1) y Bison bonasus
    (GCA_963879515.1), hechas con miniprot sobre esos ensamblajes (ampliacion_bovidos/miniprot/). Se encadena el CDS
    de la matriz sobre la region de su alineamiento de miniprot (+-5 kb), leida del .fna local con su .fai.
Estado: COINCIDE si el encadenado no deja ninguna diferencia (criterio de a05 y a24).
Uso:  python a31_genoma_restantes.py descargar  -> locus_restantes/ncbi/
      python a31_genoma_restantes.py leer       -> locus_restantes/contraste_restantes.csv, diferencias_restantes.csv
Si alguna secuencia difiere, se corrige solo la matriz del curso, con las reglas de a08/a24, en un paso aparte.
"""
import csv
import json
import re
import sys
import time
import urllib.request
import zipfile
from collections import defaultdict

from comun import R, BOV, OE1, GENES, fasta, fasta_lista, escribir, tr, rc, gid
from encadenar import encadenar, CORTO

API = "https://api.ncbi.nlm.nih.gov/datasets/v2"
L = R / "locus_restantes"
NC = L / "ncbi"
OE1_TAX = ["Homo_sapiens", "Mus_musculus", "Capra_hircus", "Ovis_aries", "Tursiops_truncatus"]
BOV_TAX = {"Bos indicus": "Bos_indicus", "Bos grunniens": "Bos_grunniens", "Bubalus bubalis": "Bubalus_bubalis"}
BISON = {"Bison_bison": ("Bison_bison_F1hap", "GCA_018282365.1_ARS-UCSC_bison1.0"),
         "Bison_bonasus": ("Bison_bonasus", "GCA_963879515.1_ETH_BisBon1")}
MARGEN = 5000


def get(url, data=None):
    for k in range(5):
        try:
            req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"} if data else {})
            with urllib.request.urlopen(req, timeout=300) as f:
                return f.read()
        except Exception as e:
            print("  reintento", k, e); time.sleep(3 * (k + 1))
    raise SystemExit("fallo " + url)


def pares_refseq():
    """[(gen, taxon, accesion de proteina, procedencia)] de los 8 taxones con RefSeq."""
    out = []
    for r in csv.DictReader(open(OE1 / "tablas/OE1_procedencia_294.csv")):
        if r["taxon"] in OE1_TAX:
            out.append((r["gene"], r["taxon"], r["acc"], r["procedencia"]))
    for r in csv.DictReader(open(BOV / "seleccion/seleccion_isoformas.csv")):
        if r["especie"] in BOV_TAX:
            if not r["proteina"]:              # WBP2NL del yak: sin modelo en la ampliacion previa; lo instalo a25
                assert (r["gene"], r["especie"]) == ("WBP2NL", "Bos grunniens")
                out.append((r["gene"], "Bos_grunniens", "XP_086260487.1", "RefSeq, instalado por a25")); continue
            out.append((r["gene"], BOV_TAX[r["especie"]], r["proteina"], "RefSeq (ampliacion de bovidos)"))
    assert len(out) == 168, len(out)
    return out


paso = sys.argv[1]

if paso == "descargar":
    NC.mkdir(parents=True, exist_ok=True)
    accs = sorted({p[2] for p in pares_refseq()})
    genes = {}
    for k in range(0, len(accs), 20):
        d = json.loads(get(f"{API}/gene/accession/{','.join(accs[k:k + 20])}?page_size=1000"))
        for rep in d["reports"]:
            x = rep["gene"]
            for q in rep.get("query", []):
                genes[q] = {"gene_id": x["gene_id"], "simbolo": x.get("symbol"), "taxon": x.get("taxname")}
        time.sleep(0.4)
    falt = [a for a in accs if a not in genes]
    print("accesiones", len(accs), " con gen", len(genes), " sin gen", falt)
    json.dump(genes, open(NC / "genes_restantes.json", "w"), indent=1)
    ids = sorted({v["gene_id"] for v in genes.values()}, key=int)
    body = json.dumps({"gene_ids": [int(i) for i in ids],
                       "include_annotation_type": ["FASTA_PROTEIN", "FASTA_CDS", "FASTA_GENE"]}).encode()
    (NC / "paquete.zip").write_bytes(get(f"{API}/gene/download", body))
    with zipfile.ZipFile(NC / "paquete.zip") as z:
        z.extractall(NC)
    print("GeneID", len(ids))
    sys.exit()

if paso == "corregir":
    # Reglas de a08/a24, solo en la matriz del curso. Las dos conservan las posiciones del alineamiento: se parchean
    # final/, in/, prot.aln y los filtrados sin realinear, y se comprueba que el hilado y el filtro de a09 los
    # reproducen.
    import math
    A = R / "alineamientos"
    ACC = {
        # FBXO43 de cabra: XP_017913572.1 es LOW QUALITY PROTEIN ("frameshifts :: corrected 1 indel"; anotacion de
        # 2016 sobre ARS1, la unica del gen). El encadenado no resuelve nt 595-600 (ACTGAT; el genoma tiene TACTGATG
        # antes del donante): se enmascaran los codones 199-200 del sitio y sus vecinos 198 y 201 (regla (a)).
        ("FBXO43", "Capra_hircus"): ("mascara", [198, 199, 200, 201]),
        # CDK1 de oveja: NP_001135980.1 viene del cDNA FJ422554.1; 2 bases distintas del genoma, sinonimas: se
        # instalan las del genoma (como en Bos y Sus, a08).
        ("CDK1", "Ovis_aries"): ("bases", {385: ("C", "T"), 477: ("A", "G")}),
    }
    corr = []
    for (g, t), (tipo, val) in ACC.items():
        Pf, Cf = fasta(R / f"final/{g}.prot.fasta"), fasta(R / f"final/{g}.cds.fasta")
        Pi, Ci = fasta(A / f"in/{g}.faa"), fasta(A / f"in/{g}.cds.fna")
        al = fasta(A / f"{g}.prot.aln.fasta")
        assert Pf == Pi and Cf == Ci, (g, "final/ e in/ ya no coinciden")
        n = len(al); umbral = math.ceil(n * 12 / 14); Lc = len(al[t])
        keep = [j for j in range(Lc) if sum(al[k][j] != "-" for k in al) >= umbral]
        cds, fila = list(Cf[t].upper()), list(al[t])
        col = [j for j, a in enumerate(fila) if a != "-"]
        if tipo == "mascara":
            assert "N" not in "".join(cds[3 * (val[0] - 1):3 * val[-1]]), (g, t, "ya enmascarado")
            for c in val:
                cds[3 * (c - 1):3 * c] = list("NNN"); fila[col[c - 1]] = "X"
            cambio = "codones " + " ".join(map(str, val)) + " enmascarados (NNN / X)"
        else:
            for nt, (de, a) in val.items():
                assert cds[nt - 1] == de, (g, t, nt, "ya corregido")
                cds[nt - 1] = a
            cambio = "bases del genoma: " + ", ".join(f"{de}{nt}{a}" for nt, (de, a) in val.items())
        cds, fila = "".join(cds), "".join(fila)
        prot = tr(cds)
        assert fila.replace("-", "") == prot and len(fila) == Lc
        if tipo == "bases":
            assert prot == Pf[t], (g, t, "las bases instaladas no son sinonimas")
            loc = next(s for h, s in fasta_lista(NC / "ncbi_dataset/data/gene.fna")
                       if gid(h) == json.load(open(NC / "genes_restantes.json"))["NP_001135980.1"]["gene_id"])
            assert not encadenar(cds, loc.upper())[1], (g, t, "el CDS corregido no se encadena sin diferencias")
        al_viejo = al[t]
        al[t] = fila
        assert [j for j in range(Lc) if sum(al[k][j] != "-" for k in al) >= umbral] == keep, (g, t, "filtro")
        codfila, i = [], 0
        for a_ in fila:
            if a_ == "-": codfila.append("---")
            else: codfila.append(cds[i:i + 3]); i += 3
        for suf in ("", ".sin_enmascarar"):
            fp, fc = A / f"{g}.prot.filt{suf}.fasta", A / f"{g}.codon.filt{suf}.fasta"
            if not fp.exists():
                continue
            PF, CF = fasta(fp), fasta(fc)
            assert PF[t] == "".join(al_viejo[j].upper() for j in keep), (g, t, suf, "fila con enmascarado de a10")
            PF[t] = "".join(fila[j].upper() for j in keep)
            CF[t] = "".join(codfila[j] for j in keep)
            escribir(fp, PF); escribir(fc, CF)
        Pf[t] = Pi[t] = prot; Cf[t] = Ci[t] = cds
        escribir(R / f"final/{g}.prot.fasta", Pf); escribir(R / f"final/{g}.cds.fasta", Cf)
        escribir(A / f"in/{g}.faa", Pi); escribir(A / f"in/{g}.cds.fna", Ci)
        with open(A / f"{g}.prot.aln.fasta", "w", newline="\n") as f:      # formato de MAFFT: lineas de 60
            for k, v in al.items():
                f.write(f">{k}\n" + "".join(v[i:i + 60] + "\n" for i in range(0, len(v), 60)))
        corr.append([g, t, cambio])
        print(g, t, cambio)
    # comprobacion: el hilado y el filtro de a09 sobre lo parcheado reproducen los filtrados
    for g in sorted({g for g, _ in ACC}):
        al, C = fasta(A / f"{g}.prot.aln.fasta"), fasta(A / f"in/{g}.cds.fna")
        n, Lc = len(al), len(next(iter(al.values()))); umbral = math.ceil(n * 12 / 14)
        keep = [j for j in range(Lc) if sum(al[k][j] != "-" for k in al) >= umbral]
        PF, CF = fasta(A / f"{g}.prot.filt.fasta"), fasta(A / f"{g}.codon.filt.fasta")
        for k, ap in al.items():
            nt, out, i = C[k].upper(), [], 0
            for a_ in ap:
                if a_ == "-": out.append("---")
                else: out.append(nt[i:i + 3]); i += 3
            assert i == len(nt)
            assert "".join(ap[j] for j in keep).upper() == PF[k], (g, k, "prot")
            assert "".join(out[j] for j in keep) == CF[k], (g, k, "codon")
        print("comprobado", g)
    with open(R / "seleccion/correcciones_restantes.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(["gen", "taxon", "cambio"]); w.writerows(corr)
    filas = list(csv.reader(open(R / "seleccion/procedencia_33.csv", encoding="utf-8")))
    for x in filas[1:]:
        for g, t, c in corr:
            if (x[0], x[1]) == (g, t) and "a31" not in x[3]:
                x[3] += f"; contraste con el genoma (a31): {c}"
    with open(R / "seleccion/procedencia_33.csv", "w", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(filas)
    sys.exit()


# ---------------------------------------------------------------- leer
def efecto(cds, tipo, i, gc, gl, *_):          # copiada de a24 (y a05)
    if tipo != "exon":
        return f"{tipo}@nt{i + 1}"
    if len(gc) == len(gl):
        out = []
        for k, (x, y) in enumerate(zip(gc, gl)):
            if x == y:
                continue
            q = i + k; c0 = q - q % 3
            cod_p = cds[c0:c0 + 3]; cod_g = cod_p[:q % 3] + y + cod_p[q % 3 + 1:]
            a, b = tr(cod_p), tr(cod_g)
            out.append(f"{a}{c0 // 3 + 1}{b}" if a != b else f"sinonima@codon{c0 // 3 + 1}")
        return ";".join(out)
    d = len(gc) - len(gl)
    return f"indel {'+' if d > 0 else ''}{d} nt en el CDS @codon{i // 3 + 1}" + (" (cambio de marco)" if d % 3 else "")


def contraste_cds(cds, loc):                     # copiada de a24
    ex, dd = encadenar(cds, loc)
    cub = lambda e: sum(b - a for a, b, _ in e)
    if cub(ex) < 0.5 * len(cds):
        ex2, dd2 = encadenar(cds, rc(loc))
        if cub(ex2) > cub(ex):
            ex, dd = ex2, dd2
    n_ex = 1 + sum(1 for (a1, b1, p1), (a2, b2, p2) in zip(ex, ex[1:]) if p2 - (p1 + b1 - a1) > CORTO)
    return ex, dd, n_ex, cub(ex)


def leer_fai(fna):
    fai = {}
    for l in open(str(fna) + ".fai"):
        n, ln, off, lb, lby = l.split("\t")[:5]
        fai[n] = (int(ln), int(off), int(lb), int(lby))
    return fai


def region(fh, fai, sq, a, b):
    """Subsecuencia 1-based [a, b] de un .fna con .fai."""
    ln, off, lb, lby = fai[sq]
    a, b = max(1, a), min(ln, b)
    p0 = off + (a - 1) // lb * lby + (a - 1) % lb
    p1 = off + (b - 1) // lb * lby + (b - 1) % lb
    fh.seek(p0)
    return re.sub(r"\s", "", fh.read(p1 - p0 + 1).decode()).upper(), a, b


D = NC / "ncbi_dataset/data"
genes = json.load(open(NC / "genes_restantes.json"))
loci = defaultdict(list)
for h, s in fasta_lista(D / "gene.fna"):
    loci[gid(h)].append((h, s.upper()))
refseq_prot = {h.split()[0]: s for h, s in fasta_lista(D / "protein.faa")}
MAT = {g: (fasta(R / f"final/{g}.prot.fasta"), fasta(R / f"final/{g}.cds.fasta")) for g in GENES}

filas, difs = [], []
for g, t, acc, pr in pares_refseq():
    p, cds = MAT[g][0][t], MAT[g][1][t].upper()
    if acc not in genes:
        filas.append([g, t, pr, acc, "", "", len(p), "", "", "", "accesion sin gen en Datasets", "SIN LOCUS"]); continue
    gi = genes[acc]["gene_id"]
    mejor = None
    for h, loc in loci[gi]:                      # varios loci (parches, haplotipos): el de menos diferencias
        ex, dd, n_ex, cub = contraste_cds(cds, loc)
        res = (len(dd), -cub, h.split()[0], ex, dd, n_ex, cub)
        if mejor is None or res[:2] < mejor[:2]:
            mejor = res
    if mejor is None:
        filas.append([g, t, pr, acc, gi, "", len(p), "", "", "", "gen sin locus en el paquete", "SIN LOCUS"]); continue
    _, _, ctg, ex, dd, n_ex, cub = mejor
    ef = [efecto(cds, *x) for x in dd]
    for x, e in zip(dd, ef):
        difs.append([g, t, acc, ctg, x[0], x[1] + 1, x[2], x[3], e])
    xp = refseq_prot.get(acc)
    if xp is None:
        vigente = [k for k in refseq_prot if k.split(".")[0] == acc.split(".")[0]]
        vs = f"version retirada; vigente {vigente[0]}" + (" (igual)" if vigente and refseq_prot[vigente[0]] == p
                                                           else " (distinta)") if vigente else "ausente del paquete"
    elif xp == p:
        vs = "igual"
    elif xp.startswith(p):
        vs = f"matriz = prefijo de {len(p)} aa de la RefSeq ({len(xp)} aa)"
    else:
        vs = f"distinta ({len(xp)} aa frente a {len(p)})"
    filas.append([g, t, pr, acc, gi, ctg, len(p), n_ex, f"{cub / len(cds):.4f}", len(dd),
                  " | ".join(ef) + ("; " if ef else "") + "RefSeq: " + vs, "COINCIDE" if not dd else "DIFIERE"])

# Bisontes: region del alineamiento de miniprot sobre su ensamblaje
rec = {(r["taxon"], r["gen"]): r for r in csv.DictReader(open(BOV / "miniprot/reconstrucciones.csv"))}
for t, (etq, ens) in BISON.items():
    fna = BOV / f"genomas/{ens}/{ens}_genomic.fna"
    fai = leer_fai(fna)
    paf = defaultdict(list)
    for l in open(BOV / f"miniprot/{ens}.gff"):
        if l.startswith("##PAF"):
            c = l.rstrip("\n").split("\t")
            paf[c[1]].append((int(re.search(r"AS:i:(-?\d+)", l).group(1)), c[6], int(c[8]), int(c[9])))
    with open(fna, "rb") as fh:
        for g in GENES:
            p, cds = MAT[g][0][t], MAT[g][1][t].upper()
            sq = rec[(etq, g)]["secuencia"]
            mejor = None
            for AS, ctg, a, b in sorted(x for x in paf[g] if x[1] == sq):
                loc, a0, b0 = region(fh, fai, ctg, a + 1 - MARGEN, b + MARGEN)
                ex, dd, n_ex, cub = contraste_cds(cds, loc)
                res = (len(dd), -cub, f"{ctg}:{a0}-{b0}", ex, dd, n_ex, cub)
                if mejor is None or res[:2] < mejor[:2]:
                    mejor = res
            _, _, ctg, ex, dd, n_ex, cub = mejor
            ef = [efecto(cds, *x) for x in dd]
            for x, e in zip(dd, ef):
                difs.append([g, t, f"reconstruccion miniprot ({ens})", ctg, x[0], x[1] + 1, x[2], x[3], e])
            filas.append([g, t, "reconstruccion miniprot (ampliacion de bovidos)", ens.split("_")[0] + "_" +
                          ens.split("_")[1], "", ctg, len(p), n_ex, f"{cub / len(cds):.4f}", len(dd),
                          " | ".join(ef), "COINCIDE" if not dd else "DIFIERE"])

cab = ["gen", "taxon", "procedencia", "proteina", "gene_id", "secuencia_genomica", "aa", "exones_encadenado",
       "cds_encadenado", "diferencias_cds_locus", "efecto (proteina-codon-genoma) y RefSeq vigente", "estado"]
orden = OE1_TAX + list(BOV_TAX.values()) + list(BISON)
with open(L / "contraste_restantes.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n"); w.writerow(cab)
    w.writerows(sorted(filas, key=lambda x: (orden.index(x[1]), x[0])))
with open(L / "diferencias_restantes.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["gen", "taxon", "origen", "secuencia_genomica", "tipo", "nt_cds", "cds", "locus", "efecto"])
    w.writerows(difs)
rev = [x for x in filas if x[-1] != "COINCIDE"]
print("secuencias", len(filas), " coinciden", len(filas) - len(rev), " revisar", len(rev))
for x in rev:
    print("  ", x[0], x[1], x[3], x[5], "cub", x[8], "difs", x[9], x[10][:220])
for x in filas:
    if "RefSeq: igual" not in x[10] and x[-1] == "COINCIDE" and "RefSeq:" in x[10]:
        print("  RefSeq:", x[0], x[1], x[3], x[10])
