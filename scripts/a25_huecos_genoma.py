"""a25. Los dos huecos de la matriz, buscados en el genoma: ACTL9 de Equus caballus y WBP2NL de Bos grunniens.

AVISO (a27): la conclusion «pseudogen en Equus» de este guion es falsa. miniprot se corrio con -N 1 y en ventanas
que no incluian las demas copias. LOC100064595 es solo la copia degradada; Equus tiene copias intactas de ACTL9
(LOC100064420 y LOC111774307 en el caballo). Ver a27_actl9_copias.py.

Modelos (NCBI Datasets, unico gen anotado por especie; huecos/ncbi/):
  - ACTL9 de caballo: LOC100064595, XP_005614791.2 (416 aa), gen sin intrones en NC_091690.1 (TB-T2T,
    GCF_041296265.1). Comprobaciones: encadenado del CDS de RefSeq sobre el locus, miniprot de ACTL9 de 5
    taxones contra el locus (cambios de marco, paradas, identidad) e identidad frente a pares funcionales de la
    matriz. BLAST remoto (megablast, refseq_genomes, Equidae) para ver si las lesiones estan en otros ensamblajes.
  - WBP2NL del yak: XP_086260487.1 (322 aa, X en 314) en NC_141169.1 (Bosgru_T2T1.0, GCF_055505025.1), y
    WBP2NL de B. mutus (XP_005907247.2, NWIPB_WYAK_1.1) como ensamblaje independiente.
  Otros equidos (el BLAST remoto contra refseq_genomes no salio de la cola de NCBI en 20 min): region sintenica
  junto a ADAMTS10 en E. przewalskii (NC_091836.1:52,850,000-53,010,000, GCF_037783145.1) y E. asinus
  (NC_091809.1:17,700,000-17,900,000, GCF_041296235.1), miniprot de las mismas consultas (huecos/miniprot/) y
  comprobacion de que el contexto de 13 nt de cada lesion del caballo (paradas y sitios de N) esta en ellas.
Uso:  python a25_huecos_genoma.py equidos   -> huecos/miniprot/ACTL9__<equido>.region.fna (despues, miniprot en WSL:
      miniprot -N 1 --gff --trans --outs=0.5 -P 0 <region> ACTL9__equidos.q.faa)
      python a25_huecos_genoma.py analizar  -> huecos/huecos.csv, huecos/actl9_lesiones_equidos.csv
      python a25_huecos_genoma.py instalar  -> anade WBP2NL del yak a final/ (codones 1-313, parada TAG propia)
      despues: a09 preparar, MAFFT de WBP2NL (a09_mafft_wsl.sh), a09 hilar y a10, como en el flujo original.
      python a25_huecos_genoma.py marco_gato -> WBP2NL del gato: enmascara de nuevo las columnas 170-235
  Con el yak, MAFFT recoloca al gato y al facoquero dentro de la repeticion C-terminal y el barrido de a09 deja de
  marcar las ventanas 170-191 del gato (quedan justo por debajo del umbral de 0.80 de los demas). a10 enmascara
  entonces 202-236 y no 170-236 como antes. La prueba de marco de a10 sobre 170-202 da otro marco (marco leido 0.25,
  marco +1 0.47 frente a Homo): se restituye el tramo anterior. Hay que repetir este paso si se vuelve a correr a10.
"""
import csv, re, sys
from comun import R, fasta, fasta_lista, escribir, tr, rc
from encadenar import encadenar

H = R / "huecos"
D = H / "ncbi/ncbi_dataset/data"
P, C = fasta(D / "protein.faa"), fasta(D / "cds.fna")
G = {h.split()[0].split(":")[0]: s.upper() for h, s in fasta_lista(D / "gene.fna")}
cds = lambda acc: next(v for k, v in C.items() if k.startswith(acc)).upper()

def ident_aln(al, a, b):
    c = [(x, y) for x, y in zip(al[a], al[b]) if x != "-" and y != "-"]
    return sum(x == y for x, y in c) / len(c)

def ench(c, loc):
    ex, dd = encadenar(c, loc)
    if sum(b - a for a, b, _ in ex) < len(c) / 2: ex, dd = encadenar(c, rc(loc))
    return dd

EQ = {"Equus_przewalskii": ("NC_091836.1", 52_850_000, 53_010_000), "Equus_asinus": ("NC_091809.1", 17_700_000, 17_900_000)}
if sys.argv[1] == "equidos":
    import urllib.request
    E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text"
    for nom, (acc, a, b) in EQ.items():
        t = urllib.request.urlopen(f"{E}&id={acc}&seq_start={a}&seq_stop={b}", timeout=300).read().decode()
        open(H / f"miniprot/ACTL9__{nom}.region.fna", "w", newline="\n").write(t)
    sys.exit()

if sys.argv[1] == "analizar":
    filas = []
    # lesiones del caballo T2T y su contexto en los otros equidos
    loc = G["NC_091690.1"]; c = cds("XM_005614734.3")
    k, mapa, les = loc.find(c[:60]), {}, []
    for q, ch in enumerate(c):
        if ch == "N": les.append((f"N insertada (nt {q + 1} del CDS)", k)); continue
        mapa[q] = k; k += 1
    les += [(f"parada (codon {x})", mapa[3 * (x - 1)]) for x in (33, 73)]
    regs = {}
    for nom in EQ:
        (_, r), = fasta(H / f"miniprot/ACTL9__{nom}.region.fna").items(); r = r.upper(); regs[nom] = r + "|" + rc(r)
    with open(H / "actl9_lesiones_equidos.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["lesion", "nt_locus_caballo", "contexto_13nt"] + [f"en {n}" for n in EQ])
        for t, k in les:
            ctx = loc[k - 6:k + 7]; w.writerow([t, k + 1, ctx] + [ctx in regs[n] for n in EQ])
    eq = []
    for nom in EQ:
        for l in open(H / f"miniprot/ACTL9__{nom}.gff"):
            if "\tmRNA\t" in l and "Ceratotherium" not in l:
                at = dict(kv.split("=", 1) for kv in l.rstrip("\n").split("\t")[8].split(";") if "=" in kv)
                eq.append(f"{nom} con {at['Target'].split()[0].split('|')[1]}: {float(at['Identity']):.2f}, "
                          f"{at.get('Frameshift', 0)} marcos, {at.get('StopCodon', 0)} paradas")
    # --- ACTL9 de caballo
    c = cds("XM_005614734.3"); t = tr(c)
    dd = ench(c, G["NC_091690.1"])
    ns = [i + 1 for i, x in enumerate(c) if x not in "ACGT"]
    mp = []
    for l in open(H / "miniprot/ACTL9__Equus_caballus.gff"):
        if "\tmRNA\t" in l:
            at = dict(kv.split("=", 1) for kv in l.rstrip("\n").split("\t")[8].split(";") if "=" in kv)
            mp.append(f"{at['Target'].split()[0].split('|')[1]}: identidad {float(at['Identity']):.3f}, "
                      f"{at.get('Frameshift', 0)} cambios de marco, {at.get('StopCodon', 0)} paradas")
    al = fasta(R / "alineamientos/ACTL9.prot.aln.fasta")
    pares = [("Ceratotherium_simum", "Canis_lupus_familiaris"), ("Ceratotherium_simum", "Bos_taurus"),
             ("Canis_lupus_familiaris", "Felis_catus"), ("Bos_taurus", "Sus_scrofa")]
    filas.append(["ACTL9", "Equus_caballus", "XP_005614791.2", "GCF_041296265.1 (TB-T2T)", len(P["XP_005614791.2"]),
                  f"paradas en los codones {[i + 1 for i, a in enumerate(t[:-1]) if a == '*']}; "
                  f"{len(ns)} N insertadas por RefSeq en {len(dd)} sitios del CDS (nt {ns}) para compensar cambios de marco",
                  " | ".join(mp),
                  "; ".join(f"{a}-{b} {ident_aln(al, a, b):.2f}" for a, b in pares),
                  "COPIA DEGRADADA (lesiones compartidas con E. przewalskii y E. asinus: ver actl9_lesiones_equidos.csv; "
                  + " | ".join(eq) + "): no se incorpora. CORREGIDO EN a27: no es el unico ACTL9 de Equus; hay copias "
                  "intactas (huecos/copias/copias_actl9.csv)"])
    # --- WBP2NL del yak y de B. mutus
    for acc, xm, sec, ens in [("XP_086260487.1", "XM_086404361.1", "NC_141169.1", "GCF_055505025.1 (Bosgru_T2T1.0)"),
                              ("XP_005907247.2", "XM_005907185.2", "NC_091621.1", "GCF_027580195.1 (NWIPB_WYAK_1.1)")]:
        c = cds(xm); t = tr(c); dd = ench(c, G[sec])
        par = [i + 1 for i, a in enumerate(t[:-1]) if a == "*"]
        filas.append(["WBP2NL", "Bos_grunniens" if acc.startswith("XP_086") else "Bos_mutus", acc, ens, len(P[acc]),
                      f"CDS encadenado sobre el locus con {len(dd)} diferencias; paradas internas en los codones {par}"
                      + (f" ({c[3 * (par[0] - 1):3 * par[0]]})" if par else ""),
                      "", f"extremo C: ...{t[:par[0] - 1][-12:] if par else t.rstrip('*')[-12:]}",
                      "se incorporan los codones 1-313 (la parada TAG 314 es la del genoma)" if par else "control"])
    with open(H / "huecos.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gen", "taxon", "modelo", "ensamblaje", "aa_modelo", "contraste con el locus", "miniprot",
                    "identidad / extremo", "decision"])
        w.writerows(filas)
    for x in filas: print(*x, sep=" | ")
    sys.exit()

if sys.argv[1] == "marco_gato":
    import collections
    A = R / "alineamientos"
    ns = {}; exec(open(R / "scripts/a10_marcos.py", encoding="utf-8").read().split("ven = collections")[0], ns)
    pf, cf = fasta(A / "WBP2NL.prot.filt.sin_enmascarar.fasta"), fasta(A / "WBP2NL.codon.filt.sin_enmascarar.fasta")
    a, b = 170, 236
    nt = cf["Felis_catus"][3 * a:3 * 202].replace("-", "")
    ids = [ns["ident"](tr(nt[k:]), pf["Homo_sapiens"][a:202].replace("-", "")) for k in range(3)]
    assert max(ids[1:]) >= ids[0] + 0.15, ids
    P, Cn = fasta(A / "WBP2NL.prot.filt.fasta"), fasta(A / "WBP2NL.codon.filt.fasta")
    p, c = list(P["Felis_catus"]), list(Cn["Felis_catus"])
    n = 0
    for j in range(a, b):
        if p[j] not in "-X": p[j] = "X"; c[3 * j:3 * j + 3] = "NNN"; n += 1
    P["Felis_catus"], Cn["Felis_catus"] = "".join(p), "".join(c)
    escribir(A / "WBP2NL.prot.filt.fasta", P); escribir(A / "WBP2NL.codon.filt.fasta", Cn)
    filas = list(csv.reader(open(A / "tramos_marco.csv")))
    filas = [x for x in filas if not x[-1].startswith("a25")]
    filas.append(["WBP2NL", "Felis_catus", str(a), "202", "Homo_sapiens"] + [f"{x:.2f}" for x in ids] +
                 ["a25: otro marco, enmascarar (tramo que el barrido dejo de marcar al anadir el yak)"])
    with open(A / "tramos_marco.csv", "w", newline="") as f:
        csv.writer(f).writerows(filas)
    print("gato: identidad por marco en 170-202", [round(x, 2) for x in ids], "; enmascarados", n, "residuos mas")
    sys.exit()

if sys.argv[1] == "instalar":
    Pf, Cf = fasta(R / "final/WBP2NL.prot.fasta"), fasta(R / "final/WBP2NL.cds.fasta")
    assert "Bos_grunniens" not in Pf
    c = cds("XM_086404361.1")
    assert not ench(c, G["NC_141169.1"]) and c[939:942] == "TAG"
    nt = c[:939]; p = tr(nt)
    assert "*" not in p and p == P["XP_086260487.1"][:313] and p.endswith("TTSSS")
    orden = list(Pf)
    i = orden.index("Bos_indicus") + 1                              # mismo orden que en los otros genes
    orden.insert(i, "Bos_grunniens")
    Pf["Bos_grunniens"], Cf["Bos_grunniens"] = p, nt
    escribir(R / "final/WBP2NL.prot.fasta", {k: Pf[k] for k in orden})
    escribir(R / "final/WBP2NL.cds.fasta", {k: Cf[k] for k in orden})
    filas = list(csv.reader(open(R / "seleccion/procedencia_33.csv")))
    if not any(x[:2] == ["WBP2NL", "Bos_grunniens"] for x in filas):
        j = next(k for k, x in enumerate(filas) if x[:2] == ["WBP2NL", "Bos_indicus"]) + 1
        filas.insert(j, ["WBP2NL", "Bos_grunniens", "313",
                         "XP_086260487.1 hasta su parada propia (TAG, codon 314; RefSeq lee a traves de ella); "
                         "CDS encadenado sin diferencias sobre GCF_055505025.1 (a25)"])
        with open(R / "seleccion/procedencia_33.csv", "w", newline="") as f:
            csv.writer(f).writerows(filas)
    print("WBP2NL de Bos_grunniens instalado:", len(p), "aa")
