"""a32. Repeticion de arboles, seleccion y sustituciones de linaje tras las correcciones de a24, a25, a30c y a31.

Genes cuya matriz cambio despues de la corrida completa de seleccion (a19):
  ACTL9 (a30c: caballo B1 dentro, rinoceronte fuera), CCNB1, PLK1, PLCZ1 y WBP2NL (a24 y a25) y CDK1 (a31: 2 bases
  sinonimas de Ovis). FBXO43 (a31) no cambia en los filtrados y no se repite.
Pasos:
  python a32_repeticiones.py archivar   guarda lo anterior en */anterior_a32/ (arboles de gen de los 6 genes,
                                        concatenado y concordancia, entradas y salidas de codeml y RELAX de los 6,
                                        resumenes, reconstruccion ancestral y tablas de a26)
  (WSL) a11_arboles_wsl.sh              rehace los 6 arboles de gen (los demas se saltan), el concatenado y gCF/sCF
  python a12_clados.py; python a13_concordancia.py
  python a32_repeticiones.py comparar   ¿el concatenado nuevo tiene la topologia de T1? (si no, se para aqui)
  python a32_repeticiones.py preparar   entradas, codeml.ctl (14 replicas por gen: las de a17 y a19) y colas
  (WSL) a32_repeticiones_wsl.sh         codeml y RELAX de los 6 genes (a17_piloto_wsl.sh con FASE=a32)
  python a26_sustituciones_linaje.py preparar; (WSL) a26_asr_wsl.sh; python a26_sustituciones_linaje.py leer
  python a18_resumir_piloto.py          resumen de los 21 genes (los 15 no repetidos conservan sus salidas)
  python a32_repeticiones.py diferencias  antes y despues: codeml, RELAX, concordancia y sustituciones
Nota: las carpetas */anterior_a32/ se retiraron del repositorio despues de la comparacion; siguen en el commit
df754cb. archivar, comparar y diferencias ya no se pueden repetir sin recuperarlas (git checkout df754cb -- ...).
"""
import csv
import hashlib
import shutil
import sys
from comun import R, GENES, fasta

G6 = ["ACTL9", "CCNB1", "PLK1", "PLCZ1", "WBP2NL", "CDK1"]
A, P, S = R / "arboles", R / "piloto_seleccion", R / "sustituciones"
NUEVAS_A19 = {"CmC": [0.05, 0.8, 3.0], "M2a_rel": [0.05, 0.8, 3.0]}


def biparticiones(nwk, todos):
    """biparticiones no triviales de un arbol sin raiz (conjuntos canonicos: el lado sin Homo_sapiens)"""
    import re
    nwk = re.sub(r":[\d.eE+-]+", "", nwk.strip().rstrip(";"))
    nwk = re.sub(r"\)[^,();]+", ")", nwk)                       # soportes y etiquetas internas
    pila, out, nombre = [], set(), ""
    for c in nwk:
        if c == "(":
            pila.append(set())
        elif c in ",)":
            if nombre:
                pila[-1].add(nombre); nombre = ""
            if c == ")":
                h = pila.pop()
                if pila: pila[-1] |= h
                lado = frozenset(todos - h) if "Homo_sapiens" in h else frozenset(h)
                if 1 < len(lado) < len(todos) - 1: out.add(lado)
        else:
            nombre += c
    return out


paso = sys.argv[1]

if paso == "archivar":
    dest = {A: A / "anterior_a32", P: P / "anterior_a32", S: S / "anterior_a32"}
    for d in dest.values():
        assert not d.exists(), f"{d} ya existe: el archivo de a32 ya se hizo"
        d.mkdir()
    n = 0
    (dest[A] / "genes").mkdir()
    for g in G6:
        for f in sorted((A / "genes").glob(f"{g}.cds.*")):
            shutil.move(f, dest[A] / "genes" / f.name); n += 1
    shutil.move(A / "concat", dest[A] / "concat")
    for f in ("gene_trees.cds.nwk", "clados_por_gen.csv", "clados_resumen.csv", "concordancia_nodos.csv"):
        shutil.copy2(A / f, dest[A] / f); n += 1
    (dest[P] / "entradas").mkdir(); (dest[P] / "codeml").mkdir(); (dest[P] / "relax").mkdir()
    for g in G6:
        for f in sorted((P / "entradas").glob(f"{g}.*")):
            shutil.copy2(f, dest[P] / "entradas" / f.name); n += 1
        shutil.move(P / "codeml" / g, dest[P] / "codeml" / g); n += 1
        for f in sorted((P / "relax").glob(f"{g}.relax.*")):
            shutil.move(f, dest[P] / "relax" / f.name); n += 1
    shutil.copy2(P / "entradas/sha256.txt", dest[P] / "entradas/sha256.txt")
    shutil.copytree(P / "resultados", dest[P] / "resultados")
    for f in ("codeml.tsv", "relax.tsv", "entorno.txt"):
        shutil.copy2(P / "registro" / f, dest[P] / f)
    shutil.move(S / "asr", dest[S] / "asr")
    for f in sorted(S.glob("*.csv")):
        shutil.copy2(f, dest[S] / f.name); n += 1
    print(f"archivado en {', '.join(str(d.relative_to(R)) for d in dest.values())} ({n} entradas sueltas mas "
          f"concat/, asr/ y resultados/)")
    sys.exit()

if paso == "comparar":
    t1 = (A / "contrastes/topologias_candidatas.nwk").read_text().split("\n")[0]
    nuevo = (A / "concat/concat.treefile").read_text()
    viejo = (A / "anterior_a32/concat/concat.treefile").read_text()
    todos = set(fasta(R / "alineamientos/ACTL7A.codon.filt.fasta"))
    assert len(todos) == 33
    b1, bn, bv = (biparticiones(x, todos) for x in (t1, nuevo, viejo))
    print(f"biparticiones: T1 {len(b1)}, concatenado nuevo {len(bn)}, anterior {len(bv)}")
    print("RF(T1, nuevo) =", len(b1 ^ bn), "  RF(anterior, nuevo) =", len(bv ^ bn))
    for x in sorted(b1 - bn, key=len): print("  solo en T1:", sorted(x))
    for x in sorted(bn - b1, key=len): print("  solo en el nuevo:", sorted(x))
    sys.exit(0 if b1 == bn else 1)

if paso == "preparar":
    from a17_preparar_seleccion import ENT, CTL, ANALISIS, leer, arboles
    lineas = (A / "contrastes/topologias_candidatas.nwk").read_text().split("\n")
    T = {"T1": leer(lineas[0]), "T4": leer(lineas[3])}
    tam = {}
    for g in G6:
        aln = fasta(R / f"alineamientos/{g}.codon.filt.fasta")
        tax = set(aln)
        L = {len(s) for s in aln.values()}.pop(); tam[g] = L
        phy = [f"{len(aln)} {L}"] + [f"{k}  {v.upper()}" for k, v in aln.items()]
        (ENT / f"{g}.phy").write_text("\n".join(phy) + "\n", newline="\n")
        (ENT / f"{g}.fasta").write_text("".join(f">{k}\n{v.upper()}\n" for k, v in aln.items()), newline="\n")
        for nom, base in T.items():
            for tipo, nwk in arboles(base, tax).items():
                if nom == "T4" and tipo != "ramas": continue
                (ENT / f"{g}.{nom}{'.' + tipo if tipo else ''}.nwk").write_text(
                    f"{len(aln)} 1\n{nwk}\n" if tipo != "relax" else nwk + "\n", newline="\n")
        for an, (model, ns, arbol, omegas) in ANALISIS.items():
            for k, w in enumerate(omegas + NUEVAS_A19.get(an, [])):
                d = P / "codeml" / g / f"{an}_r{k}"
                d.mkdir(parents=True, exist_ok=True)
                (d / "codeml.ctl").write_text(CTL.format(seq=f"../../../entradas/{g}.phy",
                                                         tree=f"../../../entradas/{g}.{arbol}.nwk",
                                                         model=model, nssites=ns, omega=w), newline="\n")
    # sha256: se reescriben las lineas de los 6 genes; las de los otros 15 se comprueban
    sha = []
    for l in (ENT / "sha256.txt").read_text().split("\n"):
        if not l: continue
        h, f = l.split("  ")
        if f.split("/")[1].split(".")[0] in G6: continue
        assert hashlib.sha256((P / f).read_bytes()).hexdigest() == h, f"entrada cambiada: {f}"
        sha.append(l)
    for g in G6:
        for f in sorted(ENT.glob(f"{g}.*")):
            sha.append(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  entradas/{f.name}")
    sha.sort(key=lambda l: l.split("  ")[1])
    (ENT / "sha256.txt").write_text("\n".join(sha) + "\n", newline="\n")
    # colas: la de a18 (tareas_codeml.txt) ya tiene estas tareas; las de a32, del gen mas largo al mas corto
    previas = set(l for l in (P / "tareas_codeml.txt").read_text().split("\n") if l)
    orden = sorted(G6, key=lambda g: -tam[g])
    cola = []
    for bloque in (["M0", "ramas_T1"], ["CmC", "M2a_rel"], ["ramas_T4"]):
        for g in orden:
            for an in bloque:
                for k in range(len(ANALISIS[an][3]) + len(NUEVAS_A19.get(an, []))):
                    cola.append(f"{g}\t{an}\tr{k}")
    assert set(cola) <= previas, "tarea de a32 que a18 no resumiria"
    (P / "tareas_codeml_a32.txt").write_text("".join(t + "\n" for t in cola), newline="\n")
    (P / "tareas_relax_a32.txt").write_text("".join(g + "\n" for g in orden), newline="\n")
    for g in G6:
        r = (ENT / f"{g}.T1.ramas.nwk").read_text(); x = (ENT / f"{g}.T1.relax.nwk").read_text()
        assert r.count("#1") == r.count("#2") == 1 and "{Test}" in x and "{Reference}" in x, g
    print(f"codeml: {len(cola)} analisis; RELAX: {', '.join(orden)}; codones: "
          + ", ".join(f"{g} {tam[g] // 3}" for g in orden))
    sys.exit()

if paso == "diferencias":
    V, N = P / "anterior_a32/resultados", P / "resultados"
    out = R / "piloto_seleccion/resultados/a32_antes_despues.csv"
    filas = []
    for nombre, clave, cols in (("codeml_pruebas.csv", "gen", ["w_M0", "w_troncal_Camelidae", "w_troncal_Bovidae",
                                 "p_ramas", "q_ramas", "CmC_w2_fondo", "CmC_w2_Camelidae", "CmC_w2_Bovidae", "p_CmC",
                                 "q_CmC", "replicas_en_optimo_CmC", "replicas_en_optimo_M2a_rel"]),
                                ("relax.csv", "gen", ["k", "LRT", "p", "q"])):
        v = {r[clave]: r for r in csv.DictReader(open(V / nombre))}
        n = {r[clave]: r for r in csv.DictReader(open(N / nombre))}
        for g in GENES:
            for c in cols:
                if v[g].get(c) != n[g].get(c):
                    filas.append([nombre.split(".")[0], g, c, v[g].get(c), n[g].get(c), "repetido" if g in G6 else "q por BH"])
    v = {r["nodo"]: r for r in csv.DictReader(open(A / "anterior_a32/concordancia_nodos.csv"))}
    n = {r["nodo"]: r for r in csv.DictReader(open(A / "concordancia_nodos.csv"))}
    for k in sorted(set(v) | set(n)):
        for c in sorted(set(v.get(k, {})) | set(n.get(k, {}))):
            if c != "nodo" and v.get(k, {}).get(c) != n.get(k, {}).get(c):
                filas.append(["concordancia", k, c, v.get(k, {}).get(c), n.get(k, {}).get(c), ""])
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["tabla", "gen_o_nodo", "columna", "antes", "despues", "nota"]); w.writerows(filas)
    for x in filas: print(*x, sep=" | ")
    print(len(filas), "cambios ->", out.relative_to(R))
