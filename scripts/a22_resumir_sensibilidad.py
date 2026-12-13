"""a22. Resume las pruebas de sensibilidad de a21 y las compara con la corrida principal (a18).

  STIM1 sin alpaca   CmC frente a M2a_rel (mejor de 5 replicas; LRT con 2 g. l.) y RELAX (Camelidae frente a Bovidae)
  WEE2               RELAX con Bovidae como prueba y los demas rumiantes como referencia; aBSREL en las 15 ramas de
                     Bovidae (p corregido por Holm-Bonferroni, el que da aBSREL); modelo A de rama-sitio de codeml en
                     la troncal de Bovidae (a23)
Lee piloto_seleccion/sensibilidad/ y, para comparar, piloto_seleccion/resultados/{codeml_pruebas,relax}.csv.
Escribe piloto_seleccion/resultados/sensibilidad/: codeml_replicas.csv, absrel_ramas.csv y SENSIBILIDAD.md.
"""
import csv, json, math, re
from collections import Counter
from comun import R, fasta, tr
from a12_clados import BOV, RUM
from a20_sitios import valido
from a18_resumir_piloto import leer_codeml, tsv

S = R / "piloto_seleccion/sensibilidad"
RES = R / "piloto_seleccion/resultados"
OUT = RES / "sensibilidad"


def fila(p, gen):
    with open(p, encoding="utf-8") as f:
        return next(r for r in csv.DictReader(f) if r["gen"] == gen)


def dist(rd):
    """distribucion de omega de un grupo en un ajuste de RELAX: 'w (proporcion)' por clase"""
    return ", ".join(f"{v['omega']:.3g} ({100 * v['proportion']:.1f} %)" for _, v in sorted(rd.items()))


def relax(j):
    d = json.loads(j.read_text())
    tr = d["test results"]
    rd = d["fits"]["RELAX alternative"]["Rate Distributions"]
    return {"k": tr["relaxation or intensification parameter"], "LRT": tr["LRT"], "p": tr["p-value"],
            "test": dist(rd["Test"]), "ref": dist(rd["Reference"])}


def arbol(t):
    """padre de cada nodo y hojas bajo cada nodo, desde el newick con nombres internos que guarda HyPhy"""
    par, hojas, pila = {}, {}, [[]]
    for x in re.findall(r"\(|\)[A-Za-z0-9_]*|,|[A-Za-z0-9_]+", t):
        if x == "(": pila.append([])
        elif x == ",": continue
        elif x.startswith(")"):
            hijos, n = pila.pop(), x[1:] or "root"
            hojas[n] = set()
            for h in hijos:
                par[h] = n; hojas[n] |= hojas.get(h, {h})
            pila[-1].append(n)
        else:
            pila[-1].append(x)
    for h in pila[0]: par[h] = "root"
    return par, hojas


def clado(b, hojas):
    if b not in hojas: return b.replace("_", " ")
    h = hojas[b]
    if h == BOV: return "troncal de Bovidae"
    gen = sorted({x.split("_")[0] for x in h})
    return "troncal de " + " + ".join(gen)


def subst(sub, par, b):
    """sustituciones en la rama b: codon del padre (el del ancestro mas cercano que aparezca) y codon de b"""
    out = []
    for s, v in sub.items():
        if b not in v: continue
        n = par[b]
        while n not in v: n = par[n]
        a, d = v[n], v[b]
        if a == d or not (valido(a) and valido(d)): continue
        out.append({"pos": int(s) + 1, "antes": a, "despues": d, "tipo": "sinónimo" if tr(a) == tr(d) else "no sinónimo"})
    return sorted(out, key=lambda c: c["pos"])


def modelo_a(f):
    """proporciones y omegas de las clases 0, 1, 2a y 2b del modelo A, y sitios BEB del primer plano"""
    t = f.read_text(errors="replace")
    b = t.split("MLEs of dN/dS (w) for site classes")[-1]
    num = lambda clave: [float(x) for x in re.search(clave + r"\s+([\d.\s]+)", b).group(1).split()[:4]]
    beb = []
    if "Bayes Empirical Bayes" in t:
        bloque = t.split("Bayes Empirical Bayes")[1].split("Prob(w>1):")[1]
        for l in bloque.split("\n")[1:]:
            m = re.match(r"\s+(\d+)\s+(\S)\s+([\d.]+\**)", l)
            if m: beb.append(m.groups())
            elif l.strip() and beb: break
            elif "The grid" in l or "Note:" in l: break
    return num("proportion"), num("background w"), num("foreground w"), beb


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    reg = {(r["caso"], r["analisis"], r.get("replica", "")): r for r in tsv(S / "registro/codeml.tsv")}
    regh = {(r["caso"], r["analisis"]): r for r in tsv(S / "registro/hyphy.tsv")}
    md = ["# Pruebas de sensibilidad de *STIM1* y *WEE2*", "",
          "Generado por `scripts/a22_resumir_sensibilidad.py`. Preparación en `scripts/a21_preparar_sensibilidad.py`; ejecución en "
          "`scripts/a21_sensibilidad_wsl.sh`; registro en `piloto_seleccion/sensibilidad/registro/`. Motivo: revisión de sitios "
          "(`resultados/sitios/SITIOS.md`; LEEME, sección 6c).", "",
          "```", (S / "registro/entorno.txt").read_text().strip(), "```", ""]

    # ---- STIM1 sin alpaca: codeml
    caso = "STIM1_sin_alpaca"
    res, filas = {}, []
    for an in ("CmC", "M2a_rel"):
        for k in range(5):
            d = leer_codeml(S / "codeml" / caso / f"{an}_r{k}" / "salida.txt")
            r = reg.get((caso, an, f"r{k}"), {})
            filas.append([caso, an, f"r{k}", r.get("estado", "pendiente"), r.get("segundos", ""), d["lnL"] if d else ""])
            if d: res.setdefault(an, []).append(d)
    ram = {}
    for an in ("A", "A_nula"):
        for k in range(3):
            f = S / "codeml/WEE2_ramasitio" / f"{an}_r{k}" / "salida.txt"
            d = leer_codeml(f) if f.exists() else None
            r = reg.get(("WEE2_ramasitio", an, f"r{k}"), {})
            if r or d:
                filas.append(["WEE2_ramasitio", an, f"r{k}", r.get("estado", "pendiente"), r.get("segundos", ""), d["lnL"] if d else ""])
            if d: ram.setdefault(an, []).append((d["lnL"], f))
    with open(OUT / "codeml_replicas.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["caso", "analisis", "replica", "estado", "segundos", "lnL"]); w.writerows(filas)
    orig = fila(RES / "codeml_pruebas.csv", "STIM1")
    md += ["## 1. *STIM1* sin *Vicugna pacos*", ""]
    if "CmC" in res and "M2a_rel" in res:
        cm, m2 = max(res["CmC"], key=lambda d: d["lnL"]), max(res["M2a_rel"], key=lambda d: d["lnL"])
        en = {an: sum(1 for d in res[an] if max(x["lnL"] for x in res[an]) - d["lnL"] <= 0.01) for an in res}
        lrt = max(0.0, 2 * (cm["lnL"] - m2["lnL"])); p = math.exp(-lrt / 2)
        w2 = [cm["tipos"][t][2] for t in (0, 1, 2)]
        md += ["**Modelo C de clados frente a M2a_rel** (mejor de 5 réplicas; 2 g. l.):", "",
               "| | Con alpaca (33 taxones) | Sin alpaca (32) |", "|---|---|---|",
               f"| LRT | {float(orig['LRT_CmC']):.2f} | {lrt:.2f} |",
               f"| p | {float(orig['p_CmC']):.3g} | {p:.3g} |",
               f"| ω2 fondo / Camelidae / Bovidae | {float(orig['CmC_w2_fondo']):.3g} / {float(orig['CmC_w2_Camelidae']):.3g} / "
               f"{float(orig['CmC_w2_Bovidae']):.3g} | {w2[0]:.3g} / {w2[1]:.3g} / {w2[2]:.3g} |",
               f"| Sitios en la clase divergente | {100 * float(orig['CmC_p_clase2']):.1f} % | {100 * cm['prop'][2]:.1f} % |",
               f"| Réplicas en el óptimo (CmC / M2a_rel) | {orig['replicas_en_optimo_CmC']} / {orig['replicas_en_optimo_M2a_rel']} | "
               f"{en['CmC']}/{len(res['CmC'])} / {en['M2a_rel']}/{len(res['M2a_rel'])} |", "",
               "El p con alpaca es el de la corrida principal sin corregir; allí el q de BH sobre 21 genes era 0.016.", ""]
    else:
        md += ["codeml sin terminar.", ""]
    j = S / f"hyphy/{caso}.relax.json"
    ro = fila(RES / "relax.csv", "STIM1")
    if j.exists():
        r = relax(j)
        md += ["**RELAX** (Camelidae frente a Bovidae):", "",
               "| | Con alpaca | Sin alpaca |", "|---|---|---|",
               f"| k | {float(ro['k']):.3f} | {r['k']:.3f} |", f"| LRT | {float(ro['LRT']):.2f} | {r['LRT']:.2f} |",
               f"| p | {float(ro['p']):.3g} | {r['p']:.3g} |", "",
               f"Distribución de ω sin alpaca. Camelidae: {r['test']}. Bovidae: {r['ref']}.", ""]
    else:
        md += [f"RELAX: {regh.get((caso, 'relax'), {}).get('estado', 'pendiente')}.", ""]

    # ---- WEE2: Bovidae como prueba
    md += ["## 2. *WEE2*: Bovidae como grupo de prueba", ""]
    j = S / "hyphy/WEE2_bovidae.relax.json"
    if j.exists():
        r = relax(j)
        md += ["**RELAX** (prueba: las 15 ramas de Bovidae; referencia: *Cervus*, *Odocoileus*, troncal de Cervidae, *Giraffa* "
               "y *Moschus*):", "",
               f"- k = {r['k']:.3f}, LRT = {r['LRT']:.2f}, p = {r['p']:.3g}. k < 1: relajación en Bovidae; k > 1: intensificación.",
               f"- Distribución de ω. Bovidae: {r['test']}. Demás rumiantes: {r['ref']}.", ""]
    else:
        md += [f"RELAX: {regh.get(('WEE2_bovidae', 'relax'), {}).get('estado', 'pendiente')}.", ""]
    j = S / "hyphy/WEE2_bovidae.absrel.json"
    if j.exists():
        d = json.loads(j.read_text())
        ba = d["branch attributes"]["0"]
        par, hojas = arbol(d["input"]["trees"]["0"])
        sub = d["substitutions"]["0"]
        cambios = {b: subst(sub, par, b) for b in ba}
        filas = []
        for b, v in ba.items():
            if v.get("Corrected P-value") is None: continue
            rdist = v.get("Rate Distributions", [])
            n_ns = sum(1 for c in cambios[b] if c["tipo"] == "no sinónimo")
            filas.append({"rama": b, "clado": clado(b, hojas), "p_corregido": v["Corrected P-value"],
                          "p": v.get("Uncorrected P-value"), "LRT": v.get("LRT"), "clases": v.get("Rate classes"),
                          "omega_base": v.get("Baseline MG94xREV omega ratio"),
                          "distribucion": "; ".join(f"{o:.3g} ({100 * q:.1f} %)" for o, q in rdist),
                          "cambios_no_sinonimos": n_ns, "cambios_sinonimos": len(cambios[b]) - n_ns})
        filas.sort(key=lambda f: (f["p_corregido"], f["p"]))
        with open(OUT / "absrel_ramas.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(filas[0])); w.writeheader(); w.writerows(filas)
        sig = [f for f in filas if f["p_corregido"] <= 0.05]
        md += [f"**aBSREL** en las ramas de Bovidae: {len(filas)} probadas (aBSREL borró por longitud cero 2 de las 15 marcadas, "
               f"internas de *Bos*); {len(sig)} con p corregido ≤ 0.05. Cambios N y S: sustituciones no sinónimas y sinónimas de "
               "la rama según la reconstrucción ancestral que da aBSREL.", "",
               "| Rama | Clado | p corregido | p sin corregir | LRT | ω (proporción) | Cambios N / S |", "|---|---|---|---|---|---|---|"]
        for f in filas:
            md.append(f"| {f['rama']} | {f['clado']} | {f['p_corregido']:.3g} | {f['p']:.3g} | {f['LRT']:.2f} | {f['distribucion']} "
                      f"| {f['cambios_no_sinonimos']} / {f['cambios_sinonimos']} |")
        md.append("")
        aberr = [a for a in csv.DictReader(open(R / "alineamientos/tramos_aberrantes.csv", encoding="utf-8")) if a["gen"] == "WEE2" and a["taxon"] in RUM]
        marco = [a for a in csv.DictReader(open(R / "alineamientos/tramos_marco.csv", encoding="utf-8")) if a["gen"] == "WEE2" and a["taxon"] in RUM]
        seqs = {k: v.upper() for k, v in fasta(S / "entradas/WEE2.fasta").items()}
        for f in sig:
            b = f["rama"]
            md += [f"Cambios en {b} ({f['clado']}), con el residuo actual de los bóvidos y de los demás rumiantes. "
                   "Marcas: tramos aberrantes o de marco de algún rumiante (`alineamientos/tramos_*.csv`).", "",
                   "| Codón | Antes → después | Bovidae hoy | Demás rumiantes | Marcas |", "|---|---|---|---|---|"]
            for c in cambios[b]:
                p = c["pos"]
                col = {k: seqs[k][3 * p - 3:3 * p] for k in seqs}
                bov = Counter(tr(col[k]) for k in BOV if valido(col[k]))
                rum = Counter(tr(col[k]) for k in RUM - BOV if valido(col[k]))
                m = [f"tramo aberrante {a['taxon']}" for a in aberr if int(a["ini"]) <= p <= int(a["fin"])]
                m += [f"tramo de marco {a['taxon']}" for a in marco if int(a["col_ini"]) <= p <= int(a["col_fin"])]
                md.append(f"| {p} | {c['antes']} ({tr(c['antes'])}) → {c['despues']} ({tr(c['despues'])}) | "
                          f"{''.join(f'{a}{n}' for a, n in bov.most_common())} | {''.join(f'{a}{n}' for a, n in rum.most_common())} "
                          f"| {'; '.join(dict.fromkeys(m))} |")
            md.append("")
    else:
        md += [f"aBSREL: {regh.get(('WEE2_bovidae', 'absrel'), {}).get('estado', 'pendiente')}.", ""]
    # ---- WEE2: modelo A de rama-sitio en la troncal de Bovidae (a23)
    if "A" in ram and "A_nula" in ram:
        (la, fa), (l0, _) = max(ram["A"]), max(ram["A_nula"])
        en = {an: sum(1 for l, _ in ram[an] if max(ram[an])[0] - l <= 0.01) for an in ram}
        lrt = max(0.0, 2 * (la - l0)); p1 = math.erfc(math.sqrt(lrt / 2))
        prop, fondo, frente, beb = modelo_a(fa)
        md += ["### Modelo A de rama-sitio de codeml (troncal de Bovidae como primer plano)", "",
               "Guiones `a23_preparar_ramasitio.py` y `a23_ramasitio_wsl.sh`. Modelo A (model = 2, NSsites = 2) con ω2 libre "
               "frente al mismo modelo con ω2 = 1 fijo; 3 réplicas de cada uno. Sin variación de la tasa sinónima entre sitios "
               "ni cambios múltiples, a diferencia de aBSREL.", "",
               f"- lnL: alternativa {la:.3f}, nula {l0:.3f}; réplicas en el óptimo {en['A']}/{len(ram['A'])} y "
               f"{en['A_nula']}/{len(ram['A_nula'])}.",
               f"- **LRT = {lrt:.2f}; p = {p1:.3g} con χ² de 1 g. l.** (con la mezcla 50:50 de 0 y χ²₁, p = {p1 / 2:.3g}).",
               "- Clases de sitios (0, 1, 2a, 2b): proporciones " + ", ".join(f"{x:.3f}" for x in prop) +
               "; ω de fondo " + ", ".join(f"{x:.3g}" for x in fondo) + "; ω de primer plano " + ", ".join(f"{x:.3g}" for x in frente) + "." + (" Con p0 = p1 = 0 todo el gen cae en las clases 2a y 2b: en el fondo equivalen a las 0 y 1, y en la "
               "troncal de Bovidae todos los sitios toman ω2." if prop[0] + prop[1] < 0.001 else ""),
               "- Sitios con probabilidad posterior BEB > 0.5 de ω > 1 en la troncal de Bovidae (codón; residuo de *Homo sapiens*, "
               "la primera secuencia; probabilidad): " +
               (", ".join(f"{a} {b} ({c})" for a, b, c in beb) if beb else "ninguno") + ".", ""]
    elif ram:
        md += ["### Modelo A de rama-sitio de codeml", "", "codeml sin terminar.", ""]
    (OUT / "SENSIBILIDAD.md").write_text("\n".join(md), encoding="utf-8", newline="\n")
    print("escrito", OUT / "SENSIBILIDAD.md")
