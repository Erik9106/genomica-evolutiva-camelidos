"""a05. Contraste de cada proteina elegida con el locus genomico de su gen (leccion de Bos taurus).

Locus: gene.fna de NCBI Datasets (FASTA_GENE), del ensamblaje verificado (en el perro, Release 106 anota
cinco ensamblajes: se usa UU_Cfam_GSD_1.0). miniprot alinea la proteina contra su propio locus; el CDS se
extrae del locus con las coordenadas de miniprot, se traduce y se compara residuo a residuo con la
proteina. Un XP_ es un modelo del propio genoma y deberia coincidir siempre; un NP_ puede venir de un cDNA
antiguo (el caso de Bos). Tambien se cuenta el numero de exones (una retrocopia procesada tiene uno) y se
anota el cromosoma.

Incluye Sus scrofa: las 20 secuencias del OE1 (rehacer/final; ACTL7A no tiene locus RefSeq) contra los loci
del ensamblaje nuevo GCF_054392235.1 (anotacion RS_2026_06), y si la accesion del OE1 sigue en la anotacion.

Uso:  python a05_locus.py preparar  -> locus/pares/<GEN>__<taxon>.{locus.fna,q.faa}
      (WSL) a05_miniprot_wsl.sh     -> locus/pares/<GEN>__<taxon>.gff
      python a05_locus.py leer      -> locus/contraste_locus.csv, locus/diferencias.csv
"""
import csv, json, re, sys
from encadenar import encadenar, CORTO
from comun import R, NUEVOS, SUS, GENES, OE1, OE1_FINAL, fasta, fasta_lista, gid, tr, rc

D = R / "datos_ncbi/ncbi_dataset/data"
PAR = R / "locus/pares"
ETQ = {sp: e for sp, (e, _) in NUEVOS.items()}; ETQ[SUS[0]] = SUS[1]
tabla = {(r["gene"], ETQ[r["especie"]]): r for r in csv.DictReader(open(R / "datos_ncbi/genes_nuevos.csv"))}
eleg = json.load(open(R / "seleccion/elegidas.json"))

def pares():
    """(gen, taxon, accesion, proteina, gene_id, secuencia genomica esperada)"""
    out = []
    for g in GENES:
        for et, c in eleg.get(g, {}).items():
            r = tabla[(g, et)]
            out.append((g, et, c["prot"], c["seq"], c["gene_id"], r["secuencia"], c["nt"]))
        if (g, "Sus_scrofa") in tabla:
            sus = fasta(OE1_FINAL / f"{g}.prot.fasta")["Sus_scrofa"]
            sus_nt = fasta(OE1_FINAL / f"{g}.cds.fasta")["Sus_scrofa"]
            acc = [x for x in csv.DictReader(open(OE1 / "rehacer/seleccion_final_isoformas.csv"))
                   if x["gene"] == g and x["especie"] == "Sus_scrofa"][0]["elegida"]
            r = tabla[(g, "Sus_scrofa")]
            out.append((g, "Sus_scrofa", acc, sus, r["gene_id"], r["secuencia"], sus_nt))
    return out

if sys.argv[1] == "preparar":
    PAR.mkdir(parents=True, exist_ok=True)
    loci = {}
    for h, s in fasta_lista(D / "gene.fna"):
        loci[(gid(h), h.split(":")[0])] = (h, s)
    n = 0
    for g, et, acc, p, gi, sec, nt in pares():
        h, s = loci[(gi, sec)]
        with open(PAR / f"{g}__{et}.locus.fna", "w", newline="\n") as f:
            f.write(f">{h.split()[0]}\n{s}\n")
        with open(PAR / f"{g}__{et}.q.faa", "w", newline="\n") as f:
            f.write(f">{acc}\n{p}\n")
        n += 1
    print("pares", n)
    sys.exit()

def leer_gff(p):
    alns, cur = [], None
    for l in open(p):
        if l.startswith("##PAF"):
            f = l.rstrip("\n").split("\t")
            cur = {"qlen": int(f[2]), "qs": int(f[3]), "qe": int(f[4]), "strand": f[5], "ctg": f[6],
                   "AS": int(re.search(r"AS:i:(-?\d+)", l).group(1)), "cds": []}
            alns.append(cur)
        elif not l.startswith("#") and "\tmRNA\t" in l:
            at = dict(kv.split("=", 1) for kv in l.rstrip("\n").split("\t")[8].split(";") if "=" in kv)
            cur.update(ident=float(at.get("Identity", 0)), fs=int(at.get("Frameshift", 0)), stop=int(at.get("StopCodon", 0)))
        elif not l.startswith("#") and "\tCDS\t" in l:
            f = l.split("\t"); cur["cds"].append((int(f[3]), int(f[4])))
    return alns

def nw(a, b, gap=-4):
    """Needleman-Wunsch simple (identidad +1 / -1) para los pocos casos de longitud distinta."""
    n, m = len(a), len(b)
    S = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(n + 1): S[i][0] = i * gap
    for j in range(m + 1): S[0][j] = j * gap
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            S[i][j] = max(S[i-1][j-1] + (1 if a[i-1] == b[j-1] else -1), S[i-1][j] + gap, S[i][j-1] + gap)
    i, j, A, B = n, m, [], []
    while i or j:
        if i and j and S[i][j] == S[i-1][j-1] + (1 if a[i-1] == b[j-1] else -1):
            A.append(a[i-1]); B.append(b[j-1]); i -= 1; j -= 1
        elif i and S[i][j] == S[i-1][j] + gap:
            A.append(a[i-1]); B.append("-"); i -= 1
        else:
            A.append("-"); B.append(b[j-1]); j -= 1
    return "".join(reversed(A)), "".join(reversed(B))

def efecto(cds, tipo, i, gc, gl, *_):
    """Traduce una diferencia del encadenado a su efecto en la proteina."""
    if tipo != "exon":
        return f"{tipo}@nt{i + 1}"
    if len(gc) == len(gl):
        out = []
        for k, (x, y) in enumerate(zip(gc, gl)):
            if x == y: continue
            q = i + k; c0 = q - q % 3
            cod_p = cds[c0:c0 + 3]; cod_g = cod_p[:q % 3] + y + cod_p[q % 3 + 1:]
            a, b = tr(cod_p), tr(cod_g)
            out.append(f"{a}{c0 // 3 + 1}{b}" if a != b else f"sinonima@codon{c0 // 3 + 1}")
        return ";".join(out)
    d = len(gc) - len(gl)
    return f"indel {'+' if d > 0 else ''}{d} nt en el CDS @codon{i // 3 + 1}" + (" (cambio de marco)" if d % 3 else "")

filas, difs = [], []
sus_ann = {h.split()[0]: s for h, s in fasta_lista(D / "protein.faa") if "Sus scrofa" in h}
for g, et, acc, p, gi, sec, cds in pares():
    L = fasta(PAR / f"{g}__{et}.locus.fna"); (ctg, loc), = L.items()
    alns = sorted(leer_gff(PAR / f"{g}__{et}.gff"), key=lambda a: -a["AS"])
    if not alns:
        filas.append([g, et, acc, len(p), sec, "SIN ALINEAMIENTO"] + [""] * 9); continue
    a = alns[0]
    segs = sorted(a["cds"])
    nt = "".join(loc[s - 1:e] for s, e in segs)
    if a["strand"] == "-": nt = rc(nt)
    t = tr(nt); t = t[:-1] if t.endswith("*") else t
    cov = (a["qe"] - a["qs"]) / a["qlen"]
    if len(t) == len(p):
        d = [(i + 1, x, y) for i, (x, y) in enumerate(zip(p, t)) if x != y]
        indel = 0
    else:
        A, B = nw(p, t)
        d, i = [], 0
        for x, y in zip(A, B):
            if x != "-": i += 1
            if x != y: d.append((i, x, y))
        indel = sum(1 for x, y in zip(A, B) if x == "-" or y == "-")
    sust = [x for x in d if x[1] != "-" and x[2] != "-"]
    en_anot = ""
    if et == "Sus_scrofa":
        en_anot = "misma accesion y secuencia" if sus_ann.get(acc) == p else (
            "accesion con otra secuencia" if acc in sus_ann else
            ("secuencia presente con otra accesion: " + ",".join(k for k, v in sus_ann.items() if v == p)
             if p in sus_ann.values() else "ausente de RS_2026_06"))
    ex, dd = encadenar(cds, loc)
    cub = lambda e: sum(b - a for a, b, _ in e)
    if cub(ex) < 0.5 * len(cds):                      # por si el locus estuviera en la otra hebra
        ex2, dd2 = encadenar(cds, rc(loc))
        if cub(ex2) > cub(ex): ex, dd = ex2, dd2
    efectos = [efecto(cds.upper(), *x) for x in dd]
    for x, e in zip(dd, efectos):
        difs.append([g, et, acc, x[0], x[1] + 1, x[2], x[3], e])
    n_ex = 1 + sum(1 for (a1, b1, p1), (a2, b2, p2) in zip(ex, ex[1:]) if p2 - (p1 + b1 - a1) > CORTO)
    estado = "COINCIDE" if not dd else "DIFIERE"
    filas.append([g, et, acc, len(p), sec, f"{a['ident']:.4f}", f"{cov:.4f}", a["fs"], len(segs), n_ex,
                  len(dd), " | ".join(efectos), en_anot, estado])

with open(R / "locus/contraste_locus.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["gen", "taxon", "proteina", "aa", "secuencia_genomica", "identidad_miniprot", "cobertura_miniprot",
                "cambios_marco_miniprot", "exones_miniprot", "exones_encadenado", "diferencias_cds_locus",
                "efecto (proteina-codon-genoma)", "Sus: en la anotacion RS_2026_06", "estado"])
    w.writerows(filas)
with open(R / "locus/diferencias.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gen", "taxon", "proteina", "tipo", "nt_cds", "cds", "locus", "efecto"]); w.writerows(difs)
rev = [r for r in filas if r[-1] != "COINCIDE"]
from encadenar import CORTO
print("pares", len(filas), " coinciden", len(filas) - len(rev), " revisar", len(rev))
for r in rev: print("  ", *r)
for r in filas:
    if r[1] == "Sus_scrofa" and r[12] != "misma accesion y secuencia": print("  Sus:", r[0], r[2], r[12])
