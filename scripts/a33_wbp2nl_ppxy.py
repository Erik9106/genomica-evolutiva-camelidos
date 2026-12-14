"""a33. Paso 8: motivo PPxY de WBP2NL en los 33 taxones y el extremo C del gato y del facoquero.

1. Recuento del patron PP.Y (criterio del OE1: scripts/fig_P1_tesis.py, solo lectura) sobre la proteina completa de
   cada taxon (final/WBP2NL.prot.fasta) y primera repeticion del extremo C (GPPPPGYT en Bos, con el PPGY en 183).
2. Gato y facoquero leen la repeticion C-terminal en otro marco (a10). Se comparan con sus parientes en RefSeq
   (Felidae, Suidae; y Pholidota, el pangolin, que no tiene PPxY en el marco normal) y se alinea con miniprot, sobre
   el locus de cada uno, una proteina en el marco normal del pariente mas cercano: si el genoma la codifica sin cambios
   de marco, la del modelo es una isoforma alternativa y no un error del ensamblaje.
Uso:  python a33_wbp2nl_ppxy.py descargar   -> auditoria/wbp2nl_ppxy/{parientes.faa, consultas.faa, loci.fna}
      (WSL) a33_wbp2nl_ppxy_wsl.sh         -> auditoria/wbp2nl_ppxy/miniprot_<locus>.gff
      python a33_wbp2nl_ppxy.py leer        -> auditoria/wbp2nl_ppxy/{ppxy_33.csv, parientes.csv, miniprot.csv,
                                                                      marco_normal_genoma.faa}
"""
import csv
import re
import sys
import time
import urllib.request
from comun import R, fasta, fasta_lista

O = R / "auditoria/wbp2nl_ppxy"
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
GRUPOS = ["Felidae", "Suidae", "Pholidota"]
# locus del gen en RefSeq (datos_ncbi), ampliado MARGEN nt a cada lado con efetch (el del gato acaba donde acaba su
# isoforma desplazada y no cubre el ultimo exon de la isoforma normal)
LOCI = {"Felis_catus": ("NC_058374.1", 135077752, 135096648, 1), "Phacochoerus_africanus": ("NC_062550.1", 6564361, 6592321, 2)}
MARGEN = 10000
# consultas en el marco normal: isoforma X1 del puma (311 aa) y del tigre (318 aa); Sus de la matriz
CONSULTAS = {"Puma_X1": "XP_086568267.1", "Panthera_tigris_X1": "XP_042849345.1"}
ppxy = lambda s: [m.start() + 1 for m in re.finditer(r"(?=PP.Y)", s)]


def get(url):
    for k in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as f:
                return f.read().decode()
        except Exception as e:
            print("  reintento", e); time.sleep(3)
    raise SystemExit("fallo " + url)


paso = sys.argv[1]
if paso == "descargar":
    O.mkdir(parents=True, exist_ok=True)
    out = []
    for g in GRUPOS:
        ids = re.findall(r"<Id>(\d+)</Id>", get(f"{EU}esearch.fcgi?db=protein&term=WBP2NL%5Bgene%5D+AND+{g}%5Borgn%5D"
                                                 f"+AND+refseq%5Bfilter%5D&retmax=200"))
        out.append(get(f"{EU}efetch.fcgi?db=protein&id={','.join(ids)}&rettype=fasta").strip())
        print(g, len(ids), "proteinas"); time.sleep(0.5)
    (O / "parientes.faa").write_text("\n".join(out) + "\n", newline="\n")
    par = {h.split()[0]: s for h, s in fasta_lista(O / "parientes.faa")}
    P = fasta(R / "final/WBP2NL.prot.fasta")
    q = {k: par[a] for k, a in CONSULTAS.items()}
    q.update({"Felis_catus_matriz": P["Felis_catus"], "Sus_scrofa_matriz": P["Sus_scrofa"],
              "Phacochoerus_africanus_matriz": P["Phacochoerus_africanus"]})
    (O / "consultas.faa").write_text("".join(f">{k}\n{v}\n" for k, v in q.items()), newline="\n")
    with open(O / "loci.fna", "w", newline="\n") as f:
        for t, (acc, a, b, hebra) in LOCI.items():
            sq = "".join(get(f"{EU}efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&seq_start={a - MARGEN}"
                             f"&seq_stop={b + MARGEN}&strand={hebra}").split("\n")[1:])
            assert len(sq) == b - a + 1 + 2 * MARGEN, (t, len(sq))
            f.write(f">{t} {acc}:{a - MARGEN}-{b + MARGEN} hebra {'+' if hebra == 1 else '-'}\n{sq}\n")
            time.sleep(0.4)
    print("consultas", list(q), "loci", list(LOCI))
    sys.exit()

if paso == "leer":
    # 1. los 33 taxones
    P = fasta(R / "final/WBP2NL.prot.fasta")
    # primera repeticion: tras el ancla [VI][VIAN][YHC] del final del dominio conservado (PPPGY en Bos, residuos 182-186)
    def primera(s):
        m = re.compile(r"[VI][VIAN][YHC]([GR].{7})").search(s, 165)
        return m.group(1) if m and m.start() < 200 else ""
    assert primera(P["Bos_taurus"]) == "GPPPPGYT", primera(P["Bos_taurus"])
    # traduccion del genoma con la consulta en el marco normal (miniprot, ##STA): gato con el tigre, facoquero con Sus
    gen = {}
    for t, q in (("Felis_catus", "Panthera_tigris_X1"), ("Phacochoerus_africanus", "Sus_scrofa_matriz")):
        for bloque in (O / f"miniprot_{t}.gff").read_text().split("##PAF")[1:]:
            c = bloque.split("\n")[0].split("\t")
            if c[1] == q:
                assert "fs:i:0" in c and "st:i:0" in c, (t, q)
                gen[t] = re.search(r"##STA\t(\S+)", bloque).group(1).rstrip("*")
    (O / "marco_normal_genoma.faa").write_text("".join(f">{t} traduccion del genoma guiada por {q}\n{gen[t]}\n"
        for t, q in (("Felis_catus", "Panthera_tigris_X1"), ("Phacochoerus_africanus", "Sus_scrofa_matriz"))), newline="\n")
    filas = []
    for t, s in P.items():
        pos = ppxy(s)
        g = gen.get(t, "")
        filas.append([t, len(s), len(pos), " ".join(map(str, pos)), primera(s),
                      "si" if re.search(r"PP.Y", primera(s)) else "no",
                      len(ppxy(g)) if g else "", " ".join(map(str, ppxy(g))) if g else "", primera(g) if g else "",
                      "modelo RefSeq con la repeticion C en otro marco; el genoma codifica el marco normal" if g else ""])
    with open(O / "ppxy_33.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["taxon", "aa", "copias_PPxY", "posiciones", "primera_repeticion", "PPxY_en_la_primera",
                    "copias_PPxY_marco_normal_genoma", "posiciones_marco_normal", "primera_repeticion_marco_normal", "nota"])
        w.writerows(filas)
    # 2. parientes en RefSeq
    pf = []
    for h, s in fasta_lista(O / "parientes.faa"):
        sp = h.split("[")[-1].rstrip("]")
        marco = ("desplazado (como el gato)" if "TPTG" in s or "PHLQD" in s else
                 ("normal" if s[150:].count("GY") >= 3 else "corta o sin repeticion"))
        pf.append([sp, h.split()[0], len(s), len(ppxy(s)), marco])
    with open(O / "parientes.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["especie", "proteina", "aa", "copias_PPxY", "marco_de_la_repeticion_C"]); w.writerows(pf)
    # 3. miniprot de las consultas sobre cada locus
    mp = []
    for t in LOCI:
        txt = (O / f"miniprot_{t}.gff").read_text()
        for bloque in txt.split("##PAF")[1:]:
            c = bloque.split("\n")[0].split("\t")
            sta = re.search(r"##STA\t(\S+)", bloque)          # con --trans
            tr_ = sta.group(1).rstrip("*") if sta else ""
            tag = {k: v for k, v in (x.split(":", 2)[0::2] for x in c[13:] if x.count(":") >= 2)}
            ql, qs, qe = int(c[2]), int(c[3]), int(c[4])
            mp.append([t, c[1], ql, f"{(qe - qs) / ql:.3f}", tag.get("fs", ""), tag.get("st", ""),
                       f"{int(c[10]) / int(c[11]):.3f}" if int(c[11]) else "", len(ppxy(tr_)), tr_[150:]])
    with open(O / "miniprot.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["locus", "consulta", "aa_consulta", "cobertura", "cambios_de_marco", "paradas",
                    "identidad_nt_alineada", "PPxY_en_la_traduccion", "traduccion_desde_151"]); w.writerows(mp)
    for x in mp: print(*x[:8], x[8][:90])
    from collections import Counter
    print(Counter((x[0].split()[0], x[4]) for x in pf))
