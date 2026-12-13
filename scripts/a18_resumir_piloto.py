"""a18. Resume el piloto de seleccion (a17_piloto_wsl.sh). Lee piloto_seleccion/codeml/*/*/salida.txt,
piloto_seleccion/relax/*.relax.json y los registros de tiempo (registro/*.tsv). Escribe en piloto_seleccion/resultados/:

  codeml_replicas.csv   cada analisis y replica: estado, segundos, lnL, np y omegas
  codeml_pruebas.csv    por gen, con la mejor replica de cada modelo:
                          LRT ramas_T1 frente a M0 (2 g. l.): omegas de la troncal de Camelidae, de Bovidae y de fondo
                          LRT CmC frente a M2a_rel (2 g. l.): omega de la clase divergente en fondo, Camelidae y Bovidae
                          sensibilidad: omega de la troncal de Camelidae con T4 (Foley 2023)
                        q de Benjamini-Hochberg sobre los genes con la prueba completa
  relax.csv             k, LRT, p y q (BH), lnL, segundos
  tiempos.csv           segundos por analisis y factor frente al mismo analisis del OE1 con 14 taxones
                        (rehacer/paquete_codeml/<GEN>/<M0|dosratios|M2a>_r0/salida.txt, solo lectura)
  RESUMEN.md            tablas legibles, avance del piloto y extrapolacion a la corrida completa
Chi-cuadrado con 2 g. l.: p = exp(-LRT/2). Se usa solo la biblioteca estandar.
"""
import csv, json, math, re, statistics
from pathlib import Path
from comun import R, GENES

P = R / "piloto_seleccion"
OUT = P / "resultados"
OE1 = R.parents[1] / "rehacer" / "paquete_codeml"
ANALISIS = ["M0", "ramas_T1", "CmC", "M2a_rel", "ramas_T4"]
EQUIV_OE1 = {"M0": "M0", "ramas_T1": "dosratios", "M2a_rel": "M2a", "CmC": "M2a"}   # para el factor de tiempo


def segundos_time_used(txt):
    m = re.search(r"Time used:\s+([\d:]+)", txt)
    if not m: return None
    s = 0
    for x in m.group(1).split(":"): s = s * 60 + int(x)
    return s


def leer_codeml(f):
    t = f.read_text(errors="replace")
    if "Time used" not in t: return None
    d = {}
    m = re.search(r"lnL\(ntime:\s*\d+\s+np:\s*(\d+)\):\s+(-?\d+\.\d+)", t)
    d["np"], d["lnL"] = int(m.group(1)), float(m.group(2))
    m = re.search(r"omega \(dN/dS\) =\s+([\d.]+)", t)
    if m: d["w"] = [float(m.group(1))]
    m = re.search(r"w \(dN/dS\) for branches:\s+(.+)", t)
    if m: d["w"] = [float(x) for x in m.group(1).split()]
    bloque = t.split("MLEs of dN/dS (w) for site classes")[-1] if "MLEs of dN/dS (w) for site classes" in t else ""
    tipos = re.findall(r"branch type (\d):\s+([\d.\s]+)", bloque)
    if tipos:
        d["prop"] = [float(x) for x in re.search(r"proportion\s+([\d.\s]+)", bloque).group(1).split()]
        d["tipos"] = {int(k): [float(x) for x in v.split()] for k, v in tipos}
    else:
        mp, mw = re.search(r"\np:\s+([\d.\s]+)", bloque), re.search(r"\nw:\s+([\d.\s]+)", bloque)
        if mp and mw:
            d["prop"] = [float(x) for x in mp.group(1).split()]
            d["w"] = [float(x) for x in mw.group(1).split()]
    return d


def bh(ps):
    """q de Benjamini-Hochberg; ps: dict clave -> p"""
    orden = sorted(ps, key=ps.get)
    n, q, minimo = len(orden), {}, 1.0
    for i in range(n - 1, -1, -1):
        k = orden[i]
        minimo = min(minimo, ps[k] * n / (i + 1))
        q[k] = minimo
    return q


def tsv(f):
    return list(csv.DictReader(open(f), delimiter="\t")) if f.exists() else []


def fmt(x, n=4):
    return "" if x is None else (f"{x:.{n}g}" if isinstance(x, float) else str(x))


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    reg = {(r["gen"], r["analisis"], r["replica"]): r for r in tsv(P / "registro/codeml.tsv")}
    tareas = [l.split("\t") for l in (P / "tareas_codeml.txt").read_text().split("\n") if l]
    # ---- codeml: replicas
    res, filas = {}, []
    for g, a, k in tareas:
        d = leer_codeml(P / f"codeml/{g}/{a}_{k}/salida.txt") if (P / f"codeml/{g}/{a}_{k}/salida.txt").exists() else None
        r = reg.get((g, a, k), {})
        est = "ok" if d else (r.get("estado") or "pendiente")
        seg = int(r["segundos"]) if r.get("segundos", "-") not in ("-", "", None) else None
        filas.append([g, a, k, est, seg, fmt(d["lnL"], 10) if d else "", d["np"] if d else "",
                      " ".join(map(str, d.get("w", []))) if d else "",
                      " ".join(map(str, d.get("prop", []))) if d else "",
                      "; ".join(f"tipo{t}: {' '.join(map(str, v))}" for t, v in d.get("tipos", {}).items()) if d else ""])
        if d:
            d["seg"] = seg; d["rep"] = k
            res.setdefault((g, a), []).append(d)
    with open(OUT / "codeml_replicas.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gen", "analisis", "replica", "estado", "segundos", "lnL", "np", "omegas", "proporciones", "omegas_por_tipo_de_rama_CmC"])
        w.writerows(filas)
    mejor = {k: max(v, key=lambda d: d["lnL"]) for k, v in res.items()}
    difrep = {k: max(d["lnL"] for d in v) - min(d["lnL"] for d in v) for k, v in res.items() if len(v) > 1}
    # convergencia: cuantas replicas alcanzan la mejor lnL (a 0.01 o menos)
    en_opt = {k: sum(1 for d in v if mejor[k]["lnL"] - d["lnL"] <= 0.01) for k, v in res.items()}
    # ---- codeml: pruebas por gen
    pr, p_ramas, p_cmc = [], {}, {}
    for g in GENES:
        m0, ra, cm, m2, r4 = (mejor.get((g, a)) for a in ANALISIS)
        f = {"gen": g}
        if m0: f["w_M0"] = m0["w"][0]
        if ra:
            f["w_fondo"], f["w_troncal_Camelidae"], f["w_troncal_Bovidae"] = ra["w"][:3]
        if m0 and ra:
            lrt = max(0.0, 2 * (ra["lnL"] - m0["lnL"])); f["LRT_ramas"] = lrt; p_ramas[g] = f["p_ramas"] = math.exp(-lrt / 2)
        if cm:
            f["CmC_p_clase2"] = cm["prop"][2]
            f["CmC_w2_fondo"], f["CmC_w2_Camelidae"], f["CmC_w2_Bovidae"] = (cm["tipos"][t][2] for t in (0, 1, 2))
        if m2: f["M2a_rel_w2"] = m2["w"][2]
        if cm and m2:
            lrt = max(0.0, 2 * (cm["lnL"] - m2["lnL"])); f["LRT_CmC"] = lrt; p_cmc[g] = f["p_CmC"] = math.exp(-lrt / 2)
        if r4: f["T4_w_troncal_Camelidae"] = r4["w"][1]
        f["dif_lnL_replicas_max"] = max((difrep.get((g, a), 0) for a in ANALISIS), default=0)
        for a in ("CmC", "M2a_rel"):
            if (g, a) in res: f[f"replicas_en_optimo_{a}"] = f"{en_opt[(g, a)]}/{len(res[(g, a)])}"
        pr.append(f)
    qr, qc = bh(p_ramas), bh(p_cmc)
    for f in pr:
        if f["gen"] in qr: f["q_ramas"] = qr[f["gen"]]
        if f["gen"] in qc: f["q_CmC"] = qc[f["gen"]]
    cols = ["gen", "w_M0", "w_fondo", "w_troncal_Camelidae", "w_troncal_Bovidae", "LRT_ramas", "p_ramas", "q_ramas",
            "CmC_p_clase2", "CmC_w2_fondo", "CmC_w2_Camelidae", "CmC_w2_Bovidae", "M2a_rel_w2", "LRT_CmC", "p_CmC", "q_CmC",
            "T4_w_troncal_Camelidae", "dif_lnL_replicas_max", "replicas_en_optimo_CmC", "replicas_en_optimo_M2a_rel"]
    with open(OUT / "codeml_pruebas.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(cols); w.writerows([[fmt(f.get(c)) for c in cols] for f in pr])
    # ---- RELAX
    rreg = {r["gen"]: r for r in tsv(P / "registro/relax.tsv")}
    orden_relax = [l for l in (P / "tareas_relax.txt").read_text().split("\n") if l]
    rel, prel = [], {}
    for g in orden_relax:
        j = P / f"relax/{g}.relax.json"
        r = rreg.get(g, {})
        if j.exists():
            d = json.loads(j.read_text())
            tr = d["test results"]
            prel[g] = tr["p-value"]
            rel.append({"gen": g, "estado": "ok", "k": tr["relaxation or intensification parameter"], "LRT": tr["LRT"],
                        "p": tr["p-value"], "lnL_alternativo": d["fits"]["RELAX alternative"]["Log Likelihood"],
                        "segundos": int(r["segundos"]) if r.get("segundos", "-") not in ("-", "") else d["timers"]["Overall"]["timer"]})
        else:
            rel.append({"gen": g, "estado": r.get("estado", "pendiente"),
                        "segundos": int(r["segundos"]) if r.get("segundos", "-") not in ("-", "", None) else None})
    qrel = bh(prel)
    for f in rel:
        if f["gen"] in qrel: f["q"] = qrel[f["gen"]]
    colr = ["gen", "estado", "k", "LRT", "p", "q", "lnL_alternativo", "segundos"]
    with open(OUT / "relax.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(colr); w.writerows([[fmt(f.get(c)) for c in colr] for f in rel])
    # ---- tiempos y factor frente al OE1 (14 taxones)
    tiempos, factores = [], {}
    for (g, a), v in res.items():
        seg = max((d["seg"] or 0) for d in v)
        oe1 = None
        if a in EQUIV_OE1 and (OE1 / g / f"{EQUIV_OE1[a]}_r0" / "salida.txt").exists():
            oe1 = segundos_time_used((OE1 / g / f"{EQUIV_OE1[a]}_r0" / "salida.txt").read_text(errors="replace"))
        fac = seg / oe1 if oe1 and seg else None
        if fac: factores.setdefault(a, []).append(fac)
        tiempos.append([g, a, seg, oe1, fmt(fac, 3)])
    with open(OUT / "tiempos.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["gen", "analisis", "segundos_33_taxones_max_replicas", "segundos_OE1_14_taxones", "factor"])
        w.writerows(sorted(tiempos))
    # ---- extrapolacion: segundos por codon de cada analisis, aplicados a lo que falta
    cod = {g: int((P / f"entradas/{g}.phy").read_text().split("\n")[0].split()[1]) // 3 for g in GENES}
    spc = {a: statistics.median([d["seg"] / cod[g] for (g, aa), v in res.items() if aa == a for d in v if d["seg"]])
           for a in ANALISIS if any(aa == a for (_, aa) in res)}
    falta = [(g, a, k) for g, a, k in tareas if (g, a) not in res or k not in [d["rep"] for d in res[(g, a)]]]
    cpu_falta = sum(spc.get(a, max(spc.values()) if spc else 0) * cod[g] for g, a, _ in falta)
    hechos = sum(len(v) for v in res.values())
    # ---- RESUMEN.md
    ent = (P / "registro/entorno.txt").read_text().strip().split("\n")
    completo = hechos == len(tareas) and all(f["estado"] == "ok" for f in rel)
    L = ["# Selección: codeml y RELAX sobre la matriz de 33 taxones (piloto de 7 h y corrida completa)", "",
         "Generado por `scripts/a18_resumir_piloto.py` a partir de `piloto_seleccion/registro/` y de las salidas de codeml",
         "y HyPhy. Diseño, árboles y ajustes en `scripts/a17_preparar_seleccion.py`; ejecución en `scripts/a17_piloto_wsl.sh`.",
         "Réplicas nuevas y cola de la corrida completa en `scripts/a19_preparar_completo.py` y `scripts/a19_completo_wsl.sh`.", "",
         "## Ejecución", "", "```", *ent, "```", "",
         f"- codeml: **{hechos} de {len(tareas)}** análisis terminados (estados en `resultados/codeml_replicas.csv`).",
         f"- RELAX: **{sum(1 for f in rel if f['estado'] == 'ok')} de {len(rel)}** genes terminados.", ""]
    if factores:
        L += ["### Tiempo frente al OE1 (14 taxones, mismo análisis y gen)", "", "| Análisis | Genes | Factor mediano | Intervalo |", "|---|---|---|---|"]
        for a, v in factores.items():
            L.append(f"| {a} (OE1: {EQUIV_OE1[a]}) | {len(v)} | {statistics.median(v):.1f} | {min(v):.1f}-{max(v):.1f} |")
        L += ["", "CmC se compara con M2a del OE1 (no se corrió CmC con 14 taxones): es una referencia, no un factor exacto.", ""]
    if falta:
        L += [f"**Lo que falta de codeml** ({len(falta)} análisis) se estima en {cpu_falta / 3600:.1f} CPU-h "
              f"(mediana de segundos por codón de cada análisis), unas {cpu_falta / 3600 / 14:.1f} h de reloj con 14 procesos.", ""]
    L += ["## codeml", "", "Mejor réplica de cada modelo. LRT con 2 g. l.; q de Benjamini-Hochberg sobre los genes con la prueba completa.", "",
          "| Gen | ω M0 | ω fondo | ω troncal Camelidae | ω troncal Bovidae | p (q) ramas | ω2 CmC fondo / Camelidae / Bovidae | p (q) CmC | ω troncal Camelidae con T4 |",
          "|---|---|---|---|---|---|---|---|---|"]
    for f in pr:
        if len(f) <= 2: continue
        pq = lambda p, q: "" if p is None else f"{p:.3g} ({q:.3g})"
        cmc = "" if "CmC_w2_fondo" not in f else f"{f['CmC_w2_fondo']:.3g} / {f['CmC_w2_Camelidae']:.3g} / {f['CmC_w2_Bovidae']:.3g}"
        L.append(f"| {f['gen']} | {fmt(f.get('w_M0'), 3)} | {fmt(f.get('w_fondo'), 3)} | {fmt(f.get('w_troncal_Camelidae'), 3)} | "
                 f"{fmt(f.get('w_troncal_Bovidae'), 3)} | {pq(f.get('p_ramas'), f.get('q_ramas'))} | {cmc} | "
                 f"{pq(f.get('p_CmC'), f.get('q_CmC'))} | {fmt(f.get('T4_w_troncal_Camelidae'), 3)} |")
    multi = [k for k, v in res.items() if len(v) > 1]
    solas = sorted(k for k in multi if en_opt[k] < 2)
    L += ["", "**Convergencia.** Réplicas que alcanzan la mejor lnL de su modelo (a 0.01 o menos): "
          + "; ".join(f"{g} {a} {en_opt[(g, a)]}/{len(res[(g, a)])}" for g, a in sorted(multi)) + ".", "",
          f"Modelos cuyo mejor valor lo encontró una sola réplica: {len(solas)}"
          + (" (" + ", ".join(f"{g} {a}" for g, a in solas) + "). Si es CmC, su LRT frente a M2a_rel puede estar "
             "subestimado (la prueba es conservadora); si es M2a_rel, sobrestimado." if solas else "."), ""]
    L += ["## RELAX (prueba: Camelidae; referencia: Bovidae)", "", "k < 1: relajación en Camelidae respecto de Bovidae; k > 1: intensificación.", "",
          "| Gen | Estado | k | LRT | p | q (BH) | Segundos |", "|---|---|---|---|---|---|---|"]
    for f in rel:
        L.append(f"| {f['gen']} | {f['estado']} | {fmt(f.get('k'), 3)} | {fmt(f.get('LRT'), 3)} | {fmt(f.get('p'), 3)} | {fmt(f.get('q'), 3)} | {fmt(f.get('segundos'))} |")
    L += ["", "Corrida completa: los q de BH se calculan sobre los 21 genes." if completo else
          "Corrida incompleta: los q se calculan solo sobre los genes terminados y cambiarán al completarla.", ""]
    (OUT / "RESUMEN.md").write_text("\n".join(L), encoding="utf-8", newline="\n")
    print(f"codeml {hechos}/{len(tareas)}; RELAX {sum(1 for f in rel if f['estado'] == 'ok')}/{len(rel)}; escrito {OUT / 'RESUMEN.md'}")
