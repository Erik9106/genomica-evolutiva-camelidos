"""a08b. Residuos de los NP_ de Sus scrofa (OE1) que el ensamblaje nuevo no tiene: ¿los comparte otro taxon?

Para cada cambio de aminoacido instalado en Sus (seleccion/correcciones_genoma.csv) se lee la columna en el
alineamiento de eleccion de isoformas (seleccion/msa_out: las 19 fijas, con el Sus del OE1, y las candidatas
de los taxones nuevos; de estos se usa la isoforma elegida). Si el residuo del NP_ no aparece en ningun otro
taxon y el del genoma coincide con Phacochoerus o con la mayoria, lo mas probable es un error del cDNA
(como en Bos); si lo comparte Phacochoerus, un polimorfismo antiguo de Suidae.
Salida: seleccion/sus_residuos_np.csv
"""
import csv, json, re, collections
from comun import R, fasta

eleg = json.load(open(R / "seleccion/elegidas.json"))
filas = []
for r in csv.DictReader(open(R / "seleccion/correcciones_genoma.csv")):
    if r["taxon"] != "Sus_scrofa": continue
    for m in re.finditer(r"\b([A-Z])(\d+)([A-Z])\b", r["cambios (aa-codon-aa; sinN = sinonimo)"]):
        np_aa, pos, gen_aa = m.group(1), int(m.group(2)), m.group(3)
        aln = fasta(R / f"seleccion/msa_out/{r['gen']}.aln")
        sus = aln["FIJO|Sus_scrofa"]
        k, col = 0, None
        for j, a in enumerate(sus):
            if a != "-":
                k += 1
                if k == pos: col = j; break
        assert sus[col] == np_aa
        otros = {}
        for h, s in aln.items():
            t = h.split("|")[1]
            if t == "Sus_scrofa": continue
            if h.startswith("CAND") and eleg.get(r["gen"], {}).get(t, {}).get("prot") != h.split("|")[2]: continue
            if t == "Orcinus_orca": continue
            otros[t] = s[col].upper()
        cnt = collections.Counter(v for v in otros.values() if v != "-")
        filas.append([r["gen"], f"{np_aa}{pos}{gen_aa}", otros.get("Phacochoerus_africanus", "?"),
                      cnt.get(np_aa, 0), cnt.get(gen_aa, 0), sum(cnt.values()),
                      " ".join(f"{a}:{n}" for a, n in cnt.most_common())])
        print(*filas[-1], sep=" | ")
with open(R / "seleccion/sus_residuos_np.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["gen", "cambio (NP_-pos-genoma)", "Phacochoerus", "otros_con_residuo_NP", "otros_con_residuo_genoma",
                "otros_con_residuo", "recuento"])
    w.writerows(filas)
