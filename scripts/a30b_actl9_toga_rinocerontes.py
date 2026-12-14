"""a30b. ACTL9 en las tablas de TOGA (Kirilenko et al. 2023, referencia hg38) de rinocerontes y tapires: todas las
proyecciones de ACTL9 humano, su clase, sus mutaciones (enmascaradas o no) y, sobre la secuencia de cada una, la
lesion compartida de a30 (nt alineados a los residuos 34-39 de B1 del caballo: 18 sin indels; la lesion da 22)
y si la copia tiene el marco completo (B1 entera, sin cambios de marco ni paradas).
TOGA solo exige intacto el 80 % central del CDS y enmascara los cambios de marco que se compensan: por eso se
mira la secuencia.
Uso:  python a30b_actl9_toga_rinocerontes.py tabla ; bash a30b_actl9_toga_rinocerontes_wsl.sh (WSL) ;
      python a30b_actl9_toga_rinocerontes.py resumen
Entrada: huecos/toga/<ensamblaje>/ (descarga de a27; aqui se completan geneAnnotation.bed y geneInactivatingMutations)
Salida: auditoria/actl9_perisodactilos/toga/ (proyecciones.csv, regiones.fna, b1.paf, b1_aln.txt, lesion.csv,
        tramo_res25_45.txt)
"""
import csv
import gzip
import re
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from a30_actl9_rinoceronte_negro import eventos  # noqa: E402

R = Path(__file__).resolve().parents[1]
T = R / "huecos/toga"
O = R / "auditoria/actl9_perisodactilos/toga"
TOGA = "https://genome.senckenberg.de/download/TOGA/human_hg38_reference/Perissodactyla"
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TX = "ENST00000324436.ACTL9"
# Ensamblajes de TOGA (rinocerontes y tapires) y su accesion en NCBI (None: DNA Zoo, sin secuencia en NCBI)
ENS = {"Ceratotherium_simum_cottoni__northern_white_rhinoceros__HLcerSimCot1": "GCA_004027795.1",
       "Ceratotherium_simum_cottoni__northern_white_rhinoceros__HLcerSimCot2": "GCA_021442165.1",
       "Ceratotherium_simum_simum__southern_white_rhinoceros__cerSim1": "GCF_000283155.1",
       "Diceros_bicornis__black_rhinoceros__HLdicBic1": "GCA_004027315.2",
       "Diceros_bicornis_minor__black_rhinoceros__HLdicBicMin2": "GCA_020826845.1",
       "Dicerorhinus_sumatrensis_sumatrensis__Sumatran_rhinoceros__HLdicSum1": "GCA_002844835.1",
       "Rhinoceros_unicornis__greater_Indian_rhinoceros__HLrhiUni1": None,
       "Tapirus_indicus__Asiatic_tapir__HLtapInd1": "GCA_004024905.1",
       "Tapirus_indicus__Asiatic_tapir__HLtapInd2": None,
       "Tapirus_terrestris__Brazilian_tapir__HLtapTer1": "GCA_004025025.1",
       "Tapirus_terrestris__Brazilian_tapir__HLtapTer2": None}
MARGEN = 300


def get(url, reintentos=3):
    for i in range(reintentos):
        try:
            time.sleep(0.4)
            return urllib.request.urlopen(url, timeout=120).read()
        except Exception:
            if i == reintentos - 1:
                raise
            time.sleep(3)


def corto(d):
    return d.split("__")[-1]


def tabla():
    O.mkdir(parents=True, exist_ok=True)
    filas, reg = [], []
    for d, acc in ENS.items():
        for f in ["geneAnnotation.bed.gz", "geneInactivatingMutations.tsv.gz"]:
            if not (T / d / f).exists():   # archivos crudos de TOGA: fuera de git
                (T / d / f).write_bytes(get(f"{TOGA}/{d}/{f}"))
        clase = {c[1]: c[2] for c in (l.rstrip("\n").split("\t") for l in gzip.open(T / d / "loss_summ_data.tsv.gz", "rt"))
                 if c[0] == "PROJECTION" and c[1].startswith(TX + ".")}
        orto = {c[3]: c[4] for c in (l.rstrip("\n").split("\t") for l in gzip.open(T / d / "orthologsClassification.tsv.gz", "rt"))
                if len(c) > 4 and c[1] == TX}
        mut = defaultdict(list)
        for l in gzip.open(T / d / "geneInactivatingMutations.tsv.gz", "rt"):
            c = l.rstrip("\n").split("\t")
            if len(c) == 8 and c[0] == "# " + TX and c[4] not in ("COMPENSATION",):
                mut[f"{TX}.{c[1]}"].append(f"{c[4]}{c[5]}@{c[3]}{'' if c[6] == 'unmasked' else '(m)'}")
        bed = {c[3]: (c[0], int(c[1]), int(c[2]), c[5]) for c in
               (l.split("\t") for l in gzip.open(T / d / "geneAnnotation.bed.gz", "rt")) if c[3].startswith(TX + ".")}
        for p, k in sorted(clase.items()):
            b = bed.get(p)
            filas.append({"ensamblaje": corto(d), "accesion": acc or "DNA Zoo", "proyeccion": p.split(".")[-1],
                          "clase_TOGA": k, "ortologia": orto.get(p, ""),
                          "locus": f"{b[0]}:{b[1] + 1}-{b[2]}({b[3]})" if b else "",
                          "mutaciones_TOGA": "; ".join(sorted(mut.get(p, []), key=lambda x: int(x.split("@")[1].split("(")[0])))})
            if b and acc:
                reg.append((f"{corto(d)}|{p.split('.')[-1]}|{k}", b[0], max(1, b[1] + 1 - MARGEN), b[2] + MARGEN))
    with open(O / "proyecciones.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0]))
        w.writeheader(); w.writerows(filas)
    with open(O / "regiones.fna", "w", newline="\n") as f:
        for n, sc, a, b in reg:
            t = get(f"{E}/efetch.fcgi?db=nuccore&id={sc}&rettype=fasta&seq_start={a}&seq_stop={b}&tool=curso_filogenia")
            f.write(f">{n} {sc}:{a}-{b}\n" + t.decode().split("\n", 1)[1])
    print(len(filas), "proyecciones;", len(reg), "regiones")


def tramo(b, desde=34, hasta=39):
    """Nucleotidos del genoma alineados a los residuos desde..hasta de B1 (una fila ##ATN y una ##AQA de miniprot)."""
    k, n = 0, 0
    for x, y in zip(b["ATN"], b["AQA"]):
        if y.isalpha():
            k += 1
        if desde <= k <= hasta and x.isalpha():
            n += 1
    return n


def resumen():
    prs = {(r["ensamblaje"], r["proyeccion"]): r for r in csv.DictReader(open(O / "proyecciones.csv", encoding="utf-8"))}
    ev = {}
    for l in open(O / "b1.paf", encoding="utf-8"):
        c = l.rstrip("\n").split("\t")
        cs = next(x for x in c if x.startswith("cs:Z:"))[5:]
        ev.setdefault(c[5], (f"{int(c[9]) / int(c[10]):.3f}", "; ".join(eventos(cs)) or "ninguno",
                             f"{int(c[2]) + 1}-{c[3]}", int(c[2]) == 0 and int(c[3]) == int(c[1])))
    blq, cur = {}, None
    for l in open(O / "b1_aln.txt", encoding="utf-8"):
        l = l.rstrip("\n")
        if not l.startswith("##"):
            n = l.split("\t")[5]; cur = None if n in blq else {}
            if cur is not None:
                blq[n] = cur
        elif cur is not None and l[:5] in ("##ATN", "##AQA"):
            cur[l[2:5]] = l[6:]
    filas = []
    for (ens, p), r in prs.items():
        n = f"{ens}|{p}|{r['clase_TOGA']}"
        idt, evs, cob, entera = ev.get(n, ("", "sin alineamiento", "", False))
        t = tramo(blq[n]) if n in blq else ""
        filas.append({**{k: r[k] for k in ("ensamblaje", "proyeccion", "clase_TOGA", "ortologia", "locus")},
                      "identidad_B1": idt, "cobertura_B1": cob, "nt_res34_39": t,
                      "marco_completo": "sí" if entera and evs == "ninguno" else ("no" if idt else ""),
                      "cambios_miniprot": evs, "mutaciones_TOGA": r["mutaciones_TOGA"]})
    with open(O / "lesion.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0]))
        w.writeheader(); w.writerows(filas)
    # Secuencia del genoma alineada a los residuos 25-45 de B1 (63 nt sin indels), con las copias de a30
    neg = {}
    cur = None
    for l in open(O.parent / "rinoceronte_negro/b1_aln.txt", encoding="utf-8"):
        l = l.rstrip("\n")
        if not l.startswith("##"):
            n = l.split("\t")[5]; cur = None if n in neg else {}
            if cur is not None:
                neg[n] = cur
        elif cur is not None and l[:5] in ("##ATN", "##AQA"):
            cur[l[2:5]] = l[6:]
    cob = {c[5]: (int(c[2]) + 1, int(c[3])) for pf in (O / "b1.paf", O.parent / "rinoceronte_negro/b1.paf")
           for c in (l.split("\t") for l in open(pf, encoding="utf-8")) if len(c) > 11}
    with open(O / "tramo_res25_45.txt", "w", newline="\n", encoding="utf-8") as f:
        f.write("# nt del genoma alineados a los residuos 25-45 de B1 del caballo (63 sin indels); cobertura de B1\n")
        for n, b in sorted({**blq, **neg}.items()):
            if "ATN" not in b:
                continue
            k, s = 0, ""
            for x, y in zip(b["ATN"], b["AQA"]):
                k += y.isalpha()
                if 25 <= k <= 45 and x.isalpha():
                    s += x
            q = cob.get(n, ("", ""))
            f.write(f"{len(s):3d} {len(s) - 63:+d} {n:32s} B1 {q[0]}-{q[1]}  {s}\n")
    cnt = defaultdict(lambda: defaultdict(int))
    for x in filas:
        cnt[x["ensamblaje"]]["marco_completo=" + (x["marco_completo"] or "sin_locus")] += 1
    for e, c in cnt.items():
        print(e, dict(c))
    print()
    for x in filas:
        if x["clase_TOGA"] in ("I", "PI") or x["ensamblaje"].startswith("HLtap"):
            print({k: x[k] for k in ("ensamblaje", "proyeccion", "clase_TOGA", "ortologia", "identidad_B1",
                                     "cobertura_B1", "marco_completo", "cambios_miniprot", "mutaciones_TOGA")})


if __name__ == "__main__":
    {"tabla": tabla, "resumen": resumen}[sys.argv[1]]()
