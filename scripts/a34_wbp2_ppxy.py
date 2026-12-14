"""a34. Motivo PPxY en WBP2, el paralogo de WBP2NL, en los 33 taxones.

En el raton, el knockout de Wbp2nl es fertil (Satouh et al. 2015) y WBP2, con PPxY, se localiza igual en el
espermatozoide y activa ovocitos (Hamilton et al. 2018). Pregunta: los camelidos, sin PPxY en WBP2NL (a33), lo
conservan en WBP2?
Mismo criterio que a33 (patron PP.Y sobre la proteina completa). Se cuentan todas las isoformas RefSeq de WBP2 de cada
taxon; se descartan las cabeceras de WBP2NL / postacrosomal.
V. vicugna, L. guanicoe y L. glama no tienen anotacion RefSeq: se busca WBP2 en sus ensamblajes (bases blast del OE1,
solo lectura) con blastn del locus de la alpaca y se traduce con miniprot de la isoforma X1 de la alpaca (261 aa).
Uso:  python a34_wbp2_ppxy.py descargar   -> auditoria/wbp2_ppxy/{wbp2_refseq.faa, busquedas.csv}
      python a34_wbp2_ppxy.py locus       -> auditoria/wbp2_ppxy/lamini/{alpaca_locus.fna, alpaca_X1.faa}
      (WSL) a34_wbp2_ppxy_wsl.sh blast     -> lamini/<ensamblaje>.blast.tsv
      python a34_wbp2_ppxy.py regiones    -> lamini/{regiones.tsv, <ensamblaje>.region.fna}
      (WSL) a34_wbp2_ppxy_wsl.sh miniprot  -> lamini/<ensamblaje>.gff
      python a34_wbp2_ppxy.py leer        -> auditoria/wbp2_ppxy/{wbp2_isoformas.csv, wbp2_33.csv, lamini.csv}
"""
import csv
import re
import sys
import time
import urllib.parse
import urllib.request
import gzip
from comun import R, OE1, fasta, fasta_lista, rc

O = R / "auditoria/wbp2_ppxy"
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TAXONES = list(fasta(R / "final/WBP2NL.prot.fasta"))
ppxy = lambda s: [m.start() + 1 for m in re.finditer(r"(?=PP.Y)", s)]
LAM = O / "lamini"
# locus de WBP2 de la alpaca (gen 102536138, hebra -; esummary da chrstart/chrstop en base 0) con 5 kb a cada lado
ALPACA = ("NC_133002.1", 58371039 + 1, 58378404 + 1, 2)
MARGEN = 5000
ALPACA_X1 = "XP_006220334.1"
# guanaco: 5 diferencias en 30 nt del exon del primer PPxY (rico en GC), donde llama y alpaca son identicas; con un
# indel de 1 nt que rompe el marco: patron de error del ensamblaje (lecturas cortas), no comprobado con lecturas
NOTA_GUANACO = ("; region del primer PPxY con 5 diferencias en 30 nt y un indel de 1 nt (llama y alpaca identicas): "
                "probable error del ensamblaje; los otros dos PPxY se conservan")
ENS = {"V.vicugna": "Vicugna_vicugna", "L.guanicoe": "Lama_guanicoe", "L.glama_Fan2020": "Lama_glama",
       "L.glama_chrom": "Lama_glama"}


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
    fas, filas = [], []
    for t in TAXONES:
        term = f'WBP2[gene] AND "{t.replace("_", " ")}"[orgn] AND refseq[filter]'
        ids = re.findall(r"<Id>(\d+)</Id>", get(f"{EU}esearch.fcgi?db=protein&retmax=100&term=" + urllib.parse.quote(term)))
        txt = get(f"{EU}efetch.fcgi?db=protein&id={','.join(ids)}&rettype=fasta").strip() if ids else ""
        # el taxon va en la cabecera para leerlo sin ambiguedad
        txt = re.sub(r"^>(\S+)", lambda m: f">{m.group(1)} taxon={t}", txt, flags=re.M)
        if txt:
            fas.append(txt)
        filas.append({"taxon": t, "busqueda": term, "proteinas": len(ids)})
        print(t, len(ids)); time.sleep(0.4)
    (O / "wbp2_refseq.faa").write_text("\n".join(fas) + "\n", newline="\n")
    with open(O / "busquedas.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(filas[0])); w.writeheader(); w.writerows(filas)
    sys.exit()

if paso == "locus":
    LAM.mkdir(parents=True, exist_ok=True)
    acc, a, b, hebra = ALPACA
    sq = "".join(get(f"{EU}efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&seq_start={a - MARGEN}&seq_stop={b + MARGEN}"
                     f"&strand={hebra}").split("\n")[1:])
    assert len(sq) == b - a + 1 + 2 * MARGEN, len(sq)
    (LAM / "alpaca_locus.fna").write_text(f">alpaca_WBP2 {acc}:{a - MARGEN}-{b + MARGEN} hebra -\n{sq}\n", newline="\n")
    q = {h.split()[0]: v for h, v in fasta_lista(O / "wbp2_refseq.faa")}[ALPACA_X1]
    (LAM / "alpaca_X1.faa").write_text(f">{ALPACA_X1}\n{q}\n", newline="\n")
    print("locus", len(sq), "consulta", len(q))
    sys.exit()

if paso == "regiones":
    # secuencia del bloque de mayor bitscore (la suma por secuencia la ganan repeticiones dispersas en el ensamblaje
    # cromosomico); region = extremos de los bloques de esa secuencia, en la misma hebra y a menos de 30 kb, +-10 kb
    out = []
    for e in ENS:
        filas = [l.split("\t") for l in (LAM / f"{e}.blast.tsv").read_text().splitlines() if l]
        mejor = max(filas, key=lambda f: float(f[7]))
        sid, c = mejor[0], (int(mejor[3]) + int(mejor[4])) // 2
        menos = lambda f: int(f[3]) > int(f[4])
        bl = [f for f in filas if f[0] == sid and menos(f) == menos(mejor) and abs((int(f[3]) + int(f[4])) // 2 - c) < 30000]
        pos = [int(x) for f in bl for x in (f[3], f[4])]
        hebra = "minus" if menos(mejor) else "plus"
        cubre = sum(int(f[2]) - int(f[1]) + 1 for f in bl)
        out.append([e, sid, max(1, min(pos) - 10000), max(pos) + 10000, hebra, len(bl), cubre,
                    round(sum(float(f[5]) * int(f[6]) for f in bl) / sum(int(f[6]) for f in bl), 2)])
        print(out[-1])
    (LAM / "regiones.tsv").write_text("".join("\t".join(map(str, r)) + "\n" for r in out), newline="\n")
    # las bases blast no tienen -parse_seqids: la region se extrae del .fna.gz del OE1 (como en a24)
    for e, sid, a, z, hebra, *_ in out:
        with gzip.open(OE1 / f"datos_genomicos/genomas_comprimidos/{e}.fna.gz", "rt") as f:
            nombre, trozos = None, []
            for l in f:
                if l.startswith(">"):
                    if nombre == sid:
                        break
                    nombre, trozos = l[1:].split()[0], []
                elif nombre == sid:
                    trozos.append(l.strip())
        sq = "".join(trozos)
        assert nombre == sid and len(sq) >= z, (e, nombre, len(sq))
        reg = sq[a - 1:z].upper()
        if hebra == "minus":
            reg = rc(reg)
        (LAM / f"{e}.region.fna").write_text(f">{e} {sid}:{a}-{z} {hebra}\n{reg}\n", newline="\n")
        print(e, "region", len(reg))
    sys.exit()

if paso == "leer":
    iso, por = [], {t: [] for t in TAXONES}
    for h, s in fasta_lista(O / "wbp2_refseq.faa"):
        t = re.search(r"taxon=(\S+)", h).group(1)
        desc = h.split(" taxon=")[1].split(" ", 1)[1] if " " in h.split(" taxon=")[1] else ""
        if re.search(r"N-terminal like|postacrosomal|WBP2NL", h, re.I):
            continue
        r = {"taxon": t, "proteina": h.split()[0], "aa": len(s), "ppxy": len(ppxy(s)),
             "posiciones": " ".join(map(str, ppxy(s))), "descripcion": desc}
        iso.append(r); por[t].append((r, s))
    with open(O / "wbp2_isoformas.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(iso[0])); w.writeheader(); w.writerows(iso)
    # Lamini sin anotacion: traduccion del genoma guiada por la X1 de la alpaca
    lam, gen = [], {}
    x1 = fasta(LAM / "alpaca_X1.faa")[ALPACA_X1]
    for e, t in ENS.items():
        bloque, = (LAM / f"{e}.gff").read_text().split("##PAF")[1:]
        c = bloque.split("\n")[0].split("\t")
        tag = {x.split(":")[0]: x.split(":")[-1] for x in c[13:]}
        g = re.search(r"##STA\t(\S+)", bloque).group(1).rstrip("*")
        dif = [f"{a}{i + 1}{b}" for i, (a, b) in enumerate(zip(x1, g)) if a != b] if len(g) == len(x1) else ["longitud"]
        lam.append({"ensamblaje": e, "taxon": t, "region": (LAM / f"{e}.region.fna").read_text().split("\n")[0][1:],
                    "cubierto": f"{c[3]}-{c[4]}/{c[2]}", "identidad_nt": round(int(c[10]) / int(c[11]), 4),
                    "cambios_marco": tag["fs"], "paradas": tag["st"], "aa": len(g), "ppxy": len(ppxy(g)),
                    "posiciones": " ".join(map(str, ppxy(g))), "difiere_de_alpaca_X1": " ".join(dif)})
        gen.setdefault(t, (e, g, tag["fs"], tag["st"]))
    with open(O / "lamini.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(lam[0])); w.writeheader(); w.writerows(lam)
    for r in lam:
        print(r)
    wbp2nl = {r["taxon"]: r for r in csv.DictReader(open(R / "auditoria/wbp2nl_ppxy/ppxy_33.csv", encoding="utf-8"))}
    filas = []
    for t in TAXONES:
        v = por[t]
        larga = max(v, key=lambda x: x[0]["aa"]) if v else None
        if not v and t in gen:
            e, g, fs, st = gen[t]
            filas.append({"taxon": t, "isoformas": 0, "ppxy_por_isoforma": "", "isoforma_larga": f"genoma ({e})",
                          "aa_larga": len(g), "ppxy_larga": len(ppxy(g)),
                          "motivos_larga": " ".join(g[q - 1:q + 3] for q in ppxy(g)), "ppxy_wbp2nl": wbp2nl[t]["copias_PPxY"],
                          "nota": f"sin anotacion RefSeq; miniprot de la X1 de alpaca: {fs} cambios de marco, {st} paradas"
                                  + (NOTA_GUANACO if t == "Lama_guanicoe" else "")})
            continue
        filas.append({"taxon": t, "isoformas": len(v),
                      "ppxy_por_isoforma": " ".join(sorted({str(x[0]["ppxy"]) for x in v})) if v else "",
                      "isoforma_larga": larga[0]["proteina"] if v else "", "aa_larga": larga[0]["aa"] if v else "",
                      "ppxy_larga": larga[0]["ppxy"] if v else "",
                      "motivos_larga": " ".join(larga[1][p - 1:p + 3] for p in ppxy(larga[1])) if v else "",
                      "ppxy_wbp2nl": wbp2nl[t]["copias_PPxY"] if t in wbp2nl else "",
                      "nota": "" if v else "sin anotacion RefSeq de WBP2; no se busco en el genoma"})
    with open(O / "wbp2_33.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(filas[0])); w.writeheader(); w.writerows(filas)
    for r in filas:
        print(f"{r['taxon']:28} iso={r['isoformas']:2} ppxy/iso={r['ppxy_por_isoforma']:8} larga={r['aa_larga']!s:4} "
              f"ppxy={r['ppxy_larga']!s:2} {r['motivos_larga']:20} wbp2nl={r['ppxy_wbp2nl']}")
