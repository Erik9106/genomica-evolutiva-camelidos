"""a08. Matriz de 33 taxones: base de 19 + 14 taxones nuevos, con las correcciones frente al genoma.

Taxones nuevos: los 15 de a04 menos Orcinus orca (se queda Delphinapterus leucas: Monodontidae, distinto de la
familia de Tursiops, Delphinidae; ambos tienen los 21 genes y coinciden con su genoma).

Reglas (contraste de a05; leccion de Bos taurus):
  (a) XP_ que RefSeq modifico para compensar un indel del ensamblaje (cambio de marco frente al locus): se
      enmascara el codon del sitio y sus dos vecinos (NNN / X); no se inventan bases.
  (b) NP_ (y los Sus del OE1) con bases ausentes del genoma: se instalan las del genoma (Sus: GCF_054392235.1;
      perro: el ensamblaje de la Release 106 que menos difiere). El CDS corregido debe volver a encadenarse sobre el
      locus sin ninguna diferencia.
  (c) Perro: los modelos que coinciden exactamente con alguno de sus cinco ensamblajes se conservan (son
      haplotipos reales de perro; ver locus/perro_cinco_ensamblajes.csv).
  (d) Reconstrucciones desde el genoma (a07): FBXO43 de Equus, ACTL7A de Ceratotherium y ACTL7A de Sus
      (ensamblaje nuevo; misma proteina que KAO0126703.1 del OE1).
  (e) ACTL9 de Equus fuera (LOC100064595, paradas internas). ACTL7A de Delphinapterus desde el codon 3.
Salida: final/<GEN>.{prot,cds}.fasta y seleccion/procedencia_33.csv, seleccion/correcciones_genoma.csv
"""
import csv, json, collections
from comun import R, NUEVOS, GENES, fasta, fasta_lista, escribir, gid, tr, rc
from encadenar import encadenar

FUERA = {"Orcinus_orca"}
DON, ACC = ("GT", "GC", "AT"), ("AG", "AC")
eleg = json.load(open(R / "seleccion/elegidas.json"))
contraste = {(r["gen"], r["taxon"]): r for r in csv.DictReader(open(R / "locus/contraste_locus.csv"))}
difs = collections.defaultdict(list)
for r in csv.DictReader(open(R / "locus/diferencias.csv")):
    difs[(r["gen"], r["taxon"])].append(r)
perro = {r["gen"]: r for r in csv.DictReader(open(R / "locus/perro_cinco_ensamblajes.csv"))}

def locus(g, t):
    (_, l), = fasta(R / f"locus/pares/{g}__{t}.locus.fna").items()
    return l.upper()

def resolver(cds, i, n, loc, a, b, inicial):
    """Bases del genoma para un hueco no resuelto en un borde de exon (sustituciones, sin indels)."""
    mejor = None
    for u in range(4):                     # devolver nt del exon anterior
        for t in range(4):                 # tomar nt del exon siguiente
            ci, cf, A, B = i - u, i + n + t, a - u, b + t
            if ci < 0 or cf > len(cds) or A < 0: continue
            gc, L = cds[ci:cf], cf - ci
            cands = [loc[B - L:B]] if inicial else []
            for s in range(L + 1):
                intr = loc[A + s:B - (L - s)]
                if len(intr) >= 30 and intr[:2] in DON and intr[-2:] in ACC:
                    cands.append(loc[A:A + s] + loc[B - (L - s):B])
            for gs in cands:
                mm = sum(x != y for x, y in zip(gc, gs))
                if mejor is None or mm < mejor[0]:
                    mejor = (mm, ci, cf, gs)
    return mejor

def instalar(cds, loc):
    cds = cds.upper()
    nuevo = list(cds)
    indels = []
    for tipo, i, gc, gl, a, b in sorted(encadenar(cds, loc)[1], key=lambda x: -x[1]):   # de 3' a 5'
        n = len(gc)
        if tipo == "exon":
            if (len(gl) - n) % 3: raise ValueError(f"indel con cambio de marco en el exon @nt{i + 1}")
            if len(gl) != n: indels.append(f"indel en marco {len(gl) - n:+d} nt @codon{i // 3 + 1}")
            nuevo[i:i + n] = gl
        elif tipo == "cola":
            gs = loc[a:a + n]
            if sum(x != y for x, y in zip(gc, gs)) > max(1, n // 4): raise ValueError("cola")
            nuevo[i:i + n] = gs
        else:
            m = resolver(cds, i, n, loc, a, b, inicial=(a == 0))
            if m is None or m[0] > max(1, (m[2] - m[1]) // 4): raise ValueError(f"sin resolver @nt{i + 1}: {m}")
            nuevo[m[1]:m[2]] = m[3]
    nuevo = "".join(nuevo)
    resto = encadenar(nuevo, loc)[1]
    assert not resto, resto
    cambios = list(indels)
    for k in range(0, len(cds) if not indels else 0, 3):
        if cds[k:k + 3] != nuevo[k:k + 3]:
            x, y = tr(cds[k:k + 3]), tr(nuevo[k:k + 3])
            cambios.append(f"{x}{k // 3 + 1}{y}" if x != y else f"sin{k // 3 + 1}")
    return nuevo, cambios

def enmascarar(cds, codones):
    cds = list(cds.upper())
    for c in codones:
        cds[3 * (c - 1):3 * c] = "NNN"
    return "".join(cds)

def prot(nt):
    p = tr(nt); return p[:-1] if p.endswith("*") else p

proc, corr = [], []
(R / "final").mkdir(exist_ok=True)
for g in GENES:
    P, C = fasta(R / f"base/{g}.prot.fasta"), fasta(R / f"base/{g}.cds.fasta")
    origen = {k: "base (OE1 / ampliacion de bovidos)" for k in P}
    # --- Sus scrofa frente al ensamblaje nuevo -------------------------------------------------------
    if g == "ACTL7A":
        nt = fasta(R / "reconstruccion/ACTL7A__Sus_scrofa.cds.fasta")["Sus_scrofa"]
        assert prot(nt) == P["Sus_scrofa"]
        cam = [f"sin{k // 3 + 1}" for k in range(0, len(nt), 3) if nt[k:k + 3] != C["Sus_scrofa"].upper()[k:k + 3]]
        C["Sus_scrofa"] = nt; origen["Sus_scrofa"] = "OE1 (KAO0126703.1) con el CDS de GCF_054392235.1 (a07)"
        corr.append([g, "Sus_scrofa", "KAO0126703.1", "GCF_054392235.1", "genoma (reconstruccion)", " ".join(cam)])
    elif contraste[(g, "Sus_scrofa")]["estado"] == "DIFIERE":
        nt, cam = instalar(C["Sus_scrofa"], locus(g, "Sus_scrofa"))
        C["Sus_scrofa"], P["Sus_scrofa"] = nt, prot(nt)
        origen["Sus_scrofa"] = "OE1 con las bases de GCF_054392235.1"
        corr.append([g, "Sus_scrofa", contraste[(g, "Sus_scrofa")]["proteina"], "GCF_054392235.1", "instalar genoma", " ".join(cam)])
    # --- taxones nuevos --------------------------------------------------------------------------------
    for sp, (et, asm) in NUEVOS.items():
        if et in FUERA: continue
        rec = R / f"reconstruccion/{g}__{et}.cds.fasta"
        if rec.exists():
            nt = fasta(rec)[et]; P[et], C[et] = prot(nt), nt
            origen[et] = f"reconstruccion miniprot sobre {asm} (a07)"; continue
        c = eleg.get(g, {}).get(et)
        if c is None:
            origen[et] = "AUSENTE"; continue
        nt, acc = c["nt"].upper(), c["prot"]
        if len(nt) == 3 * len(c["seq"]) + 3: nt = nt[:-3]          # sin codon de parada
        r = contraste[(g, et)]
        nota = c.get("nota", "")
        if r["estado"] == "DIFIERE":
            d = difs[(g, et)]
            marco = [x for x in d if "cambio de marco" in x["efecto"]]
            if et == "Canis_lupus_familiaris" and int(perro[g]["minimo"]) == 0:
                nota = (nota + "; " if nota else "") + "coincide con " + perro[g]["ensamblajes_identicos"]
            elif marco and acc.startswith("XP_"):
                cods = sorted({int(x["efecto"].split("@codon")[1].split()[0]) + k for x in marco for k in (-1, 0, 1)})
                cods = [k for k in cods if 1 <= k <= len(nt) // 3]
                nt = enmascarar(nt, cods)
                nota = (nota + "; " if nota else "") + f"modelo modificado frente al genoma: codones {cods} enmascarados"
                corr.append([g, et, acc, asm, "enmascarar", " ".join(map(str, cods))])
            else:
                if et != "Canis_lupus_familiaris":
                    nt, cam = instalar(nt, locus(g, et))
                else:      # perro: el ensamblaje que menos difiere y donde la diferencia es instalable (sin indel)
                    PREF = {"UU_Cfam_GSD_1.0": (49220, 49260), "ROS_Cfam_1.0": (51800, 51900), "Dog10K_Boxer_Tasha": (6500, 6700),
                            "UMICH_Zoey_3.1": (49260, 49300), "UNSW_CanFamBas_1.0": (49740, 49780)}
                    for ens in sorted(PREF, key=lambda k: (int(perro[g][k]), k != "UU_Cfam_GSD_1.0")):
                        loc = [s.upper() for h, s in fasta_lista(R / "datos_ncbi/ncbi_dataset/data/gene.fna")
                               if gid(h) == c["gene_id"] and PREF[ens][0] <= int(h[3:9]) < PREF[ens][1]][0]
                        try:
                            nt2, cam = instalar(nt, loc); nt, asm = nt2, ens; break
                        except (ValueError, AssertionError) as e:
                            print("   perro", g, ens, "no instalable:", e)
                    else:
                        raise SystemExit(f"perro {g}: ningun ensamblaje instalable")
                nota = (nota + "; " if nota else "") + f"bases de {asm} instaladas: {' '.join(cam)}"
                corr.append([g, et, acc, asm, "instalar genoma", " ".join(cam)])
        p = prot(nt)
        assert "*" not in p, (g, et)
        P[et], C[et] = p, nt
        origen[et] = f"RefSeq {acc} ({asm})" + (f"; {nota}" if nota else "")
    for k in P:
        if tr(C[k][-3:]) == "*": C[k] = C[k][:-3]           # todos los CDS sin codon de parada
        t = prot(C[k]); assert t == P[k], (g, k)
        proc.append([g, k, len(P[k]), origen[k]])
    for k in [k for k, v in origen.items() if v == "AUSENTE"]:
        proc.append([g, k, 0, "AUSENTE"])
    escribir(R / f"final/{g}.prot.fasta", P)
    escribir(R / f"final/{g}.cds.fasta", C)
    print(g, len(P))

with open(R / "seleccion/procedencia_33.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gen", "taxon", "aa", "procedencia"]); w.writerows(proc)
with open(R / "seleccion/correcciones_genoma.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gen", "taxon", "proteina", "ensamblaje", "accion", "cambios (aa-codon-aa; sinN = sinonimo)"]); w.writerows(corr)
for r in corr: print(*r, sep=" | ")
