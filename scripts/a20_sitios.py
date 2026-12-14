"""a20. Sitios que sostienen las senales de STIM1 y WEE2 (modelo C de clados de codeml y RELAX de HyPhy).

Uso:  python a20_sitios.py                 STIM1 y WEE2 -> SITIOS.md
      python a20_sitios.py CDC20 ATP2A2    otros genes  -> SITIOS_CDC20_ATP2A2.md (anadido en la revision del paso 8)

Para cada gen:
  codeml   mejor replica de CmC y de M2a_rel (mayor lnL). lnf da la lnL de cada patron de columna; se asigna a cada
           codon por su patron (los codones de las 33 especies en el orden del alineamiento). La contribucion del
           sitio al LRT es 2 * (lnL_CmC - lnL_M2a_rel); la suma de todos los sitios es el LRT. rst de CmC da la
           probabilidad posterior (NEB) de la clase divergente (clase 2) en cada sitio.
  RELAX    "Evidence Ratios" del JSON: cociente de verosimilitud por sitio entre la alternativa y el modelo con K = 1
           y los demas parametros en sus valores de la alternativa. Se usa 2 * ln(ER), en la escala del LRT; su suma
           es mayor que el LRT porque el nulo no se reoptimiza (sirve para ordenar sitios, no para sumar).
Para los sitios que mas aportan: aminoacidos de Camelidae, Bovidae y el resto; huecos y codones ambiguos en la
columna y en las 5 columnas vecinas; si el sitio cae en un tramo marcado por el control de a10
(alineamientos/tramos_aberrantes.csv y tramos_marco.csv) o en una correccion desde el genoma.
Tambien: cuanto del LRT se concentra en los sitios principales y el recuento de cambios de aminoacido exclusivos de
cada grupo (todo el grupo con un residuo que no tiene ningun taxon de fuera del grupo) y de sitios variables dentro de
cada grupo. Controles de calidad y de linaje:
  - cambios exclusivos de una sola especie (aminoacido y sinonimos): un exceso en una especie es la huella de error de
    secuencia que se vio en los NP_ de Bos taurus y Sus scrofa;
  - diferencias por par dentro de cada grupo, de aminoacido y sinonimas;
  - en que linaje cae cada cambio de aminoacido dentro del grupo: el residuo derivado se decide con el grupo externo
    (para Camelidae, los demas Cetartiodactyla; para Bovidae, los demas rumiantes);
  - LRT aproximado de CmC sin los dos sitios que mas aportan (resta directa, sin reoptimizar).

Salidas en piloto_seleccion/resultados/sitios/: <GEN>_sitios.csv (todos los codones) y SITIOS.md.
"""
import csv, json, math, re, sys
from collections import Counter
from comun import R, fasta, tr
import itertools
from a12_clados import CAM, BOV, ART, RUM

P = R / "piloto_seleccion"
OUT = P / "resultados/sitios"
GENES = sys.argv[1:] or ["STIM1", "WEE2"]
TOP = 15


def lnl_salida(d):
    m = re.search(r"lnL\(ntime:\s*\d+\s+np:\s*\d+\):\s+(-?\d+\.\d+)", (d / "salida.txt").read_text(errors="replace"))
    return float(m.group(1)) if m else None


def mejor(g, an):
    ds = [d for d in (P / "codeml" / g).glob(f"{an}_r*") if (d / "salida.txt").exists()]
    ds = [(lnl_salida(d), d) for d in ds if lnl_salida(d) is not None]
    return max(ds, key=lambda x: x[0])


def lnf(d):
    """patron (tupla de codones en el orden del alineamiento) -> lnL del patron"""
    pat = {}
    for l in (d / "lnf").read_text().split("\n"):
        c = l.split()
        if len(c) > 5 and c[0].isdigit() and re.fullmatch(r"-?\d+\.\d+", c[2]):
            cod = tuple(re.findall(r"(\S{3}) \(", l))
            pat[cod] = float(c[2])
    return pat


def neb_clase2(d):
    t = (d / "rst").read_text(errors="replace")
    t = t[t.index("Naive Empirical Bayes"):]
    out = {}
    for l in t.split("\n"):
        m = re.match(r"\s*(\d+)\s+\S\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+\(", l)
        if m: out[int(m.group(1))] = float(m.group(4))
        elif out and not l.strip(): break
    return out


def aa(c):
    return "-" if c == "---" else ("X" if ("N" in c or "-" in c or "?" in c) else tr(c))


CORTO = {"Camelus_ferus": "Cfer", "Camelus_bactrianus": "Cbac", "Camelus_dromedarius": "Cdro", "Vicugna_pacos": "Vpac",
         "Vicugna_vicugna": "Vvic", "Lama_guanicoe": "Lgua", "Lama_glama": "Lgla",
         "Bos_taurus": "Btau", "Bos_indicus": "Bind", "Bos_grunniens": "Bgru", "Bison_bison": "Bbis", "Bison_bonasus": "Bbon",
         "Bubalus_bubalis": "Bbub", "Capra_hircus": "Chir", "Ovis_aries": "Oari"}


def valido(c):
    return "-" not in c and "N" not in c and "?" not in c


def unicos(seqs, orden, grupo):
    """por especie del grupo: residuos (aa) y codones sinonimos que no tiene ninguna otra de las 33"""
    L = len(seqs[orden[0]]) // 3
    aa_u, sin_u = Counter(), Counter()
    for i in range(L):
        c = {k: seqs[k][3 * i:3 * i + 3] for k in orden if valido(seqs[k][3 * i:3 * i + 3])}
        a = {k: tr(v) for k, v in c.items()}
        ca, cc = Counter(a.values()), Counter(c.values())
        for k in grupo:
            if k not in c: continue
            if ca[a[k]] == 1: aa_u[k] += 1
            elif cc[c[k]] == 1: sin_u[k] += 1
    return aa_u, sin_u


def por_pares(seqs, grupo):
    ks = [k for k in seqs if k in grupo]
    L = len(seqs[ks[0]]) // 3
    pa = ps = n = 0
    for x, y in itertools.combinations(ks, 2):
        n += 1
        for i in range(L):
            c1, c2 = seqs[x][3 * i:3 * i + 3], seqs[y][3 * i:3 * i + 3]
            if not (valido(c1) and valido(c2)) or c1 == c2: continue
            if tr(c1) != tr(c2): pa += 1
            else: ps += 1
    return pa / n, ps / n


def linajes(seqs, grupo, externo):
    """cambios de aminoacido dentro del grupo: conjunto de especies con el residuo derivado (decidido por el externo)"""
    ks = [k for k in seqs if k in grupo]
    L = len(seqs[ks[0]]) // 3
    out = Counter()
    for i in range(L):
        c = {k: seqs[k][3 * i:3 * i + 3] for k in seqs}
        if not all(valido(c[k]) for k in ks): continue
        a = {k: tr(c[k]) for k in ks}
        if len(set(a.values())) < 2: continue
        ext = Counter(tr(c[k]) for k in externo if k in c and valido(c[k]))
        anc = max(set(a.values()), key=lambda r: (ext.get(r, 0), list(a.values()).count(r)))
        if ext.get(anc, 0) == 0:
            out["(sin grupo externo que decida)"] += 1; continue
        der = tuple(sorted(k for k in ks if a[k] != anc))
        out[der] += 1
    return out


def leer_csv(p):
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader(f))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    aberr = leer_csv(R / "alineamientos/tramos_aberrantes.csv")
    marco = leer_csv(R / "alineamientos/tramos_marco.csv")
    corr = leer_csv(R / "seleccion/correcciones_genoma.csv")
    md = ["# Sitios que sostienen las señales de " + " y ".join(f"*{g}*" for g in GENES), "",
          "Generado por `scripts/a20_sitios.py`. Contribución por sitio al LRT del modelo C de clados (CmC frente a M2a_rel, "
          "mejor réplica de cada uno) y evidence ratio por sitio de RELAX (2 ln ER). Posición = codón del alineamiento filtrado "
          "(`piloto_seleccion/entradas/<GEN>.phy`), contado desde 1. Grupos: Cam = Camelidae (7), Bov = Bovidae (8), "
          "Resto = los demás taxones. En cada columna, residuo y número de taxones (N5S2: 5 con N y 2 con S).", "",
          "Abreviaturas: Cfer, Cbac y Cdro = *Camelus ferus*, *C. bactrianus* y *C. dromedarius*; Vpac y Vvic = *Vicugna pacos* "
          "y *V. vicugna*; Lgua y Lgla = *Lama guanicoe* y *L. glama*; Btau, Bind y Bgru = *Bos taurus*, *B. indicus* y "
          "*B. grunniens*; Bbis y Bbon = *Bison bison* y *B. bonasus*; Bbub = *Bubalus bubalis*; Chir = *Capra hircus*; "
          "Oari = *Ovis aries*.", ""]
    for g in GENES:
        # codones de la entrada de codeml (entradas/<GEN>.phy), la que vieron codeml y RELAX; se avisa si la matriz
        # cambio despues (ATP2A2: a24 enmascaro 6 codones de C. ferus despues de la corrida completa)
        filas_phy = [l.split() for l in (P / f"entradas/{g}.phy").read_text().split("\n")[1:] if l.strip()]
        orden = [x[0] for x in filas_phy]
        seqs = {x[0]: x[1] for x in filas_phy}
        aln = fasta(R / f"alineamientos/{g}.codon.filt.fasta")
        dif_matriz = {k: [i // 3 + 1 for i in range(0, len(seqs[k]), 3) if aln[k].upper()[i:i + 3] != seqs[k][i:i + 3]]
                      for k in orden if aln[k].upper() != seqs[k]}
        L = len(next(iter(seqs.values()))) // 3
        col = [{k: seqs[k][3 * i:3 * i + 3] for k in orden} for i in range(L)]
        (lc, dc), (lm, dm) = mejor(g, "CmC"), mejor(g, "M2a_rel")
        pc, pm = lnf(dc), lnf(dm)
        neb = neb_clase2(dc)
        rj = json.loads((P / f"relax/{g}.relax.json").read_text())
        er = rj["Site Log Likelihood"]["0"]["constrained"][0]
        assert len(er) == L, (g, len(er), L)
        filas = []
        for i, c in enumerate(col):
            clave = tuple(c[k] for k in orden)
            assert clave in pc and clave in pm, (g, i + 1)
            cam = Counter(aa(c[k]) for k in orden if k in CAM)
            bov = Counter(aa(c[k]) for k in orden if k in BOV)
            res = Counter(aa(c[k]) for k in orden if k not in CAM and k not in BOV)
            vec = [col[j] for j in range(max(0, i - 5), min(L, i + 6))]
            huecos_col = sum(1 for k in orden if aa(c[k]) in "-X")
            huecos_vec = sum(1 for v in vec for k in orden if aa(v[k]) in "-X")
            fuera = set(res) | set(bov)
            filas.append({
                "pos": i + 1, "delta_LRT_CmC": 2 * (pc[clave] - pm[clave]), "NEB_clase2": neb.get(i + 1),
                "relax_2lnER": 2 * math.log(er[i]),
                "Cam": "".join(f"{a}{n}" for a, n in cam.most_common()), "Bov": "".join(f"{a}{n}" for a, n in bov.most_common()),
                "Resto": "".join(f"{a}{n}" for a, n in res.most_common()),
                "Cam_codones": " ".join(c[k] for k in orden if k in CAM),
                "Cam_minoritarios": ",".join(CORTO[k] for k in orden if k in CAM and len(cam) > 1
                                             and aa(c[k]) != cam.most_common(1)[0][0]),
                "huecos_columna": huecos_col, "huecos_vecindad_11": huecos_vec,
                "cam_exclusivo": "".join(sorted(a for a in cam if a not in fuera and a not in "-X")),
                "cam_variable": len([a for a in cam if a not in "-X"]) > 1,
                "bov_exclusivo": "".join(sorted(a for a in bov if a not in (set(res) | set(cam)) and a not in "-X")),
                "bov_variable": len([a for a in bov if a not in "-X"]) > 1,
            })
        tot_c = sum(f["delta_LRT_CmC"] for f in filas)
        assert abs(tot_c - 2 * (lc - lm)) < 0.05, (g, tot_c, 2 * (lc - lm))
        with open(OUT / f"{g}_sitios.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(filas[0])); w.writeheader()
            for f in filas:
                w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in f.items()})

        def marcas(f):
            p = f["pos"]; m = []
            for a in aberr:
                if a["gen"] == g and int(a["ini"]) <= p <= int(a["fin"]): m.append(f"tramo aberrante {a['taxon']}")
            for a in marco:
                if a["gen"] == g and int(a["col_ini"]) <= p <= int(a["col_fin"]): m.append(f"tramo de marco {a['taxon']}")
            if f["huecos_columna"]: m.append(f"{f['huecos_columna']} huecos o ambiguos en la columna")
            elif f["huecos_vecindad_11"]: m.append(f"{f['huecos_vecindad_11']} huecos en ±5 codones")
            return "; ".join(dict.fromkeys(m))

        pos_c = sorted((f for f in filas if f["delta_LRT_CmC"] > 0), key=lambda f: -f["delta_LRT_CmC"])
        pos_r = sorted(filas, key=lambda f: -f["relax_2lnER"])
        acum = lambda lst, key, n: sum(f[key] for f in lst[:n])
        neg_c = sum(f["delta_LRT_CmC"] for f in filas if f["delta_LRT_CmC"] < 0)
        n_pos = sum(1 for f in filas if f["delta_LRT_CmC"] > 0.1)
        tot_r = sum(f["relax_2lnER"] for f in filas if f["relax_2lnER"] > 0)
        n_r = sum(1 for f in filas if f["relax_2lnER"] > 0.1)
        top_c = {f["pos"] for f in pos_c[:TOP]}; top_r = {f["pos"] for f in pos_r[:TOP]}
        cam_exc = sum(1 for f in filas if f["cam_exclusivo"]); bov_exc = sum(1 for f in filas if f["bov_exclusivo"])
        cam_var = sum(1 for f in filas if f["cam_variable"]); bov_var = sum(1 for f in filas if f["bov_variable"])
        corr_g = [c for c in corr if c["gen"] == g]
        md += [f"## *{g}* ({L} codones)", "",
               f"- **codeml.** LRT CmC frente a M2a_rel = {tot_c:.2f} (CmC: `{dc.name}`, lnL {lc:.3f}; M2a_rel: `{dm.name}`, "
               f"lnL {lm:.3f}). Sitios con aporte > 0.1: {n_pos}. Los {TOP} primeros suman {acum(pos_c, 'delta_LRT_CmC', TOP):.2f}; "
               f"el primero, {pos_c[0]['delta_LRT_CmC']:.2f}; los 5 primeros, {acum(pos_c, 'delta_LRT_CmC', 5):.2f}. "
               f"Los sitios con aporte negativo restan {-neg_c:.2f}.",
               f"- **RELAX.** k = {rj['test results']['relaxation or intensification parameter']:.3f}, LRT = {rj['test results']['LRT']:.2f}. "
               f"Sitios con 2 ln ER > 0.1: {n_r}; los {TOP} primeros suman {acum(pos_r, 'relax_2lnER', TOP):.2f} de {tot_r:.2f}.",
               f"- **Coinciden** {len(top_c & top_r)} de los {TOP} sitios principales de cada prueba.",
               f"- **Cambios de aminoácido exclusivos** (residuo que solo tiene el grupo): Camelidae {cam_exc} sitios, Bovidae {bov_exc}. "
               f"**Sitios variables dentro del grupo:** Camelidae {cam_var}, Bovidae {bov_var}.",
               "- **Entrada de codeml frente a la matriz actual:** " + ("; ".join(f"{k}, codones {' '.join(map(str, v))} distintos "
               "(corrección posterior a la corrida)" for k, v in dif_matriz.items()) or "idénticas") + ".",
               "- **Correcciones desde el genoma en este gen:** " + ("; ".join(f"{c['taxon']} ({c['cambios (aa-codon-aa; sinN = sinonimo)']})" for c in corr_g) or "ninguna") + ".",
               "", f"### Los {TOP} sitios que más aportan al LRT de CmC", "",
               "| Pos | Aporte | NEB clase 2 | RELAX 2 ln ER | Cam | Camélidos con el residuo minoritario | Bov | Resto | Marcas |", "|---|---|---|---|---|---|---|---|---|"]
        for f in pos_c[:TOP]:
            md.append(f"| {f['pos']} | {f['delta_LRT_CmC']:.2f} | {f['NEB_clase2']:.2f} | {f['relax_2lnER']:.2f} | {f['Cam']} | {f['Cam_minoritarios']} | {f['Bov']} | {f['Resto']} | {marcas(f)} |")
        md += ["", f"### Los {TOP} sitios con mayor evidence ratio de RELAX", "",
               "| Pos | RELAX 2 ln ER | Aporte CmC | Cam | Camélidos con el residuo minoritario | Bov | Resto | Marcas |", "|---|---|---|---|---|---|---|---|"]
        for f in pos_r[:TOP]:
            md.append(f"| {f['pos']} | {f['relax_2lnER']:.2f} | {f['delta_LRT_CmC']:.2f} | {f['Cam']} | {f['Cam_minoritarios']} | {f['Bov']} | {f['Resto']} | {marcas(f)} |")
        # ---- controles de calidad y de linaje
        aa_u, sin_u = unicos(seqs, orden, [k for k in orden if k in CAM | BOV])
        resto_u, _ = unicos(seqs, orden, [k for k in orden if k not in CAM | BOV])
        sin2 = tot_c - pos_c[0]["delta_LRT_CmC"] - pos_c[1]["delta_LRT_CmC"]
        md += ["", "### Controles", "",
               f"- **LRT de CmC sin los dos sitios que más aportan** ({pos_c[0]['pos']} y {pos_c[1]['pos']}; resta directa, sin "
               f"reoptimizar): {sin2:.2f}, p ≈ {math.exp(-max(sin2, 0) / 2):.3g} (2 g. l.).",
               "- **Cambios exclusivos de una sola especie** (aminoácido / sinónimos): "
               + ", ".join(f"{k} {aa_u[k]}/{sin_u[k]}" for k in orden if k in CAM | BOV)
               + f". Máximo fuera de los dos grupos: {max(resto_u.values())} ({max(resto_u, key=resto_u.get)}).",
               "- **Diferencias por par dentro del grupo** (aminoácido, sinónimas, cociente): "
               + "; ".join(f"{n} {a:.1f}, {s:.1f}, {a / s if s else float('nan'):.2f}"
                           for n, (a, s) in (("Camelidae", por_pares(seqs, CAM)), ("Bovidae", por_pares(seqs, BOV)))) + ".",
               "- **Linaje de los cambios de aminoácido dentro de cada grupo** (especies con el residuo derivado; número de sitios):"]
        for n, grp, ext in (("Camelidae", CAM, ART - CAM), ("Bovidae", BOV, RUM - BOV)):
            lin = linajes(seqs, grp, ext)
            md.append(f"  - {n}: " + "; ".join(f"{'+'.join(CORTO.get(x, x) for x in k) if isinstance(k, tuple) else k} {v}"
                                              for k, v in lin.most_common(8)) + ".")
        md.append("")
        print(g, f"LRT {tot_c:.2f}", f"top1 {pos_c[0]['delta_LRT_CmC']:.2f}", f"top5 {acum(pos_c, 'delta_LRT_CmC', 5):.2f}",
              f"n>0.1 {n_pos}", f"relax n>0.1 {n_r}", f"coinciden {len(top_c & top_r)}", f"cam_exc {cam_exc} bov_exc {bov_exc}")
    (OUT / ("SITIOS.md" if sys.argv[1:] in ([], ["STIM1", "WEE2"]) else f"SITIOS_{'_'.join(GENES)}.md")).write_text("\n".join(md), encoding="utf-8", newline="\n")
