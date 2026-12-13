"""a04. Eleccion de isoforma de los 15 taxones nuevos (criterio del OE1, rehacer/LOG.md paso 1b; ../scripts/02).

Para cada gen se alinean (MAFFT --auto, WSL) las 19 secuencias de base/ con TODAS las isoformas pareadas
de los taxones nuevos. Coste de huecos de una candidata = media, sobre las 19 fijas, de la fraccion de
columnas en que una de las dos tiene residuo y la otra hueco. Gana la de menor coste; dentro de 1e-3
desempata la curacion (NP_ > XP_) y despues la menor diferencia de longitud con Bos taurus.
Leccion de Bos: todo NP_ elegido se contrasta despues con su locus (a05). Los NP_ que no coinciden con
su genoma se vetan (seleccion/vetados.txt) y se repite la eleccion.

Casos especiales (modelos RefSeq con codones de parada internos, traducidos como X por RefSeq):
  - ACTL7A de Orcinus orca y Delphinapterus leucas: TAG en el codon 2 en ambas especies, resto del ORF
    intacto; entra desde el codon 3 (el Tursiops del OE1 tampoco usa ese inicio).
  - ACTL9 de Equus caballus (LOC100064595): paradas en los codones 33 y 73 -> fuera de la matriz.

Uso:  python a04_elegir_isoforma.py preparar   -> seleccion/msa_in/<GEN>.faa
      (WSL) a04_mafft_wsl.sh                    -> seleccion/msa_out/<GEN>.aln
      python a04_elegir_isoforma.py elegir      -> seleccion/seleccion_isoformas.csv, seleccion/elegidas.json
"""
import json, csv, sys
from comun import R, NUEVOS, GENES, fasta, fasta_lista, gid, tr

TOL = 1e-3
ETQ = [e for e, _ in NUEVOS.values()]
iso = json.load(open(R / "seleccion/isoformas.json"))
vetados = set()
if (R / "seleccion/vetados.txt").exists():
    vetados = {l.split()[0] for l in open(R / "seleccion/vetados.txt") if l.strip() and not l.startswith("#")}

# casos especiales: proteina con X en la posicion de una parada -> entra recortada desde el codon 3
D = R / "datos_ncbi/ncbi_dataset/data"
P = {h.split()[0]: (h, s) for h, s in fasta_lista(D / "protein.faa")}
Cn = fasta_lista(D / "cds.fna")
for gen, et, acc in [("ACTL7A", "Orcinus_orca", "XP_012389112.2"), ("ACTL7A", "Delphinapterus_leucas", "XP_022433680.1")]:
    h, p = P[acc]
    nt = [c for hc, c in Cn if gid(hc) == gid(h)][0].upper()
    t = tr(nt).rstrip("*")
    assert t[1] == "*" and p[1] == "X" and t[2:] == p[2:] and "*" not in t[2:]
    iso[gen].setdefault(et, []).append({"prot": acc, "cds": "", "gene_id": gid(h), "aa": len(p) - 2,
                                        "seq": p[2:], "nt": nt[6:], "nota": "parada en el codon 2: entra desde el codon 3"})

if sys.argv[1] == "preparar":
    (R / "seleccion/msa_in").mkdir(exist_ok=True)
    for g in GENES:
        with open(R / f"seleccion/msa_in/{g}.faa", "w", newline="\n") as f:
            for k, s in fasta(R / f"base/{g}.prot.fasta").items():
                f.write(f">FIJO|{k}\n{s}\n")
            n = 0
            for et in ETQ:
                for c in iso.get(g, {}).get(et, []):
                    f.write(f">CAND|{et}|{c['prot']}\n{c['seq']}\n"); n += 1
        print(g, "candidatas", n)
    sys.exit()

filas, eleg = [], {}
for g in GENES:
    aln = fasta(R / f"seleccion/msa_out/{g}.aln")
    fijos = {k.split("|")[1]: v for k, v in aln.items() if k.startswith("FIJO")}
    lbt = len(fijos["Bos_taurus"].replace("-", ""))
    def coste(s):
        tot = 0.0
        for r in fijos.values():
            cols = [(a != "-", b != "-") for a, b in zip(s, r) if a != "-" or b != "-"]
            tot += sum(1 for a, b in cols if a != b) / len(cols)
        return tot / len(fijos)
    for et in ETQ:
        cands = [(coste(aln[f"CAND|{et}|{c['prot']}"]), c) for c in iso.get(g, {}).get(et, []) if c["prot"] not in vetados]
        if not cands:
            filas.append([g, et, "", "", "", "", 0, "", "SIN MODELO"]); continue
        mejor = min(x[0] for x in cands)
        emp = sorted([x for x in cands if x[0] - mejor <= TOL],
                     key=lambda x: (not x[1]["prot"].startswith("NP_"), abs(x[1]["aa"] - lbt), x[0]))
        cst, c = emp[0]
        eleg.setdefault(g, {})[et] = c
        nota = c.get("nota", "")
        if len(emp) > 1 and cst != mejor: nota = (nota + "; " if nota else "") + "desempate por curacion o longitud"
        filas.append([g, et, c["prot"], c["cds"], c["aa"], f"{cst:.5f}", len(cands), f"{mejor:.5f}", nota])

json.dump(eleg, open(R / "seleccion/elegidas.json", "w"))
with open(R / "seleccion/seleccion_isoformas.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["gen", "taxon", "proteina", "cds", "aa", "coste_huecos", "n_candidatas", "coste_minimo", "nota"])
    w.writerows(filas)
print("filas", len(filas), " NP_ elegidos:", sum(1 for r in filas if r[2].startswith("NP_")),
      " sin modelo:", [(r[0], r[1]) for r in filas if r[-1] == "SIN MODELO"])
