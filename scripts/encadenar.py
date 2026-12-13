"""Encadenado exacto de un CDS sobre su locus genomico (contraste nucleotido a nucleotido).

El CDS se recorre de 5' a 3': cada tramo se ancla con un k-mero exacto aguas abajo del exon anterior y se
extiende mientras coincida. Lo que queda entre dos tramos se resuelve asi:
  - nada en el CDS                           -> intron si el salto del locus es > 30 nt; si no, delecion;
  - hueco del locus corto (<= 30 nt)         -> diferencia dentro de un exon (sustitucion o indel);
  - hueco largo y el tramo del CDS se coloca como microexon (>= 3 nt, flanqueado por AG...GT/GC, o por
    AC...AT de los intrones U12, como el primer intron de PLCZ1) mas,
    opcionalmente, el comienzo del exon siguiente -> sin diferencia;
  - si no                                    -> diferencia sin resolver (revision manual).
Devuelve exones (cds_ini, cds_fin, locus_ini) en base 0 y la lista de diferencias
(tipo, nt del CDS, tramo del CDS, tramo del locus, locus_ini, locus_fin del hueco).
"""
K = 12
CORTO = 30

def _indice(loc, k=K):
    idx = {}
    for p in range(len(loc) - k + 1):
        idx.setdefault(loc[p:p + k], []).append(p)
    return idx

def _extender(cds, i, loc, p):
    n = 0
    while i + n < len(cds) and p + n < len(loc) and cds[i + n] == loc[p + n]:
        n += 1
    return n

def _microexon(m, loc, a, b, inicial=False, final=False):
    """m colocado como exon entero dentro de loc[a:b], lejos de los bordes y con senales de empalme."""
    n = len(m)
    if n < 3:
        return False
    o = loc.find(m, a)
    while o != -1 and o + n <= b:
        acc = inicial or (o - a >= 20 and loc[o - 2:o] in ("AG", "AC"))       # AC: intrones U12 AT-AC
        don = final or (b - (o + n) >= 20 and loc[o + n:o + n + 2] in ("GT", "GC", "AT"))
        if acc and don:
            return True
        o = loc.find(m, o + 1)
    return False

def encadenar(cds, loc):
    cds, loc = cds.upper(), loc.upper()
    idx = _indice(loc)
    exones, difs = [], []
    i, last = 0, 0
    while i < len(cds):
        anc = None
        for j in range(i, len(cds) - K + 1):
            hits = [p for p in idx.get(cds[j:j + K], []) if p >= last][:300]
            if hits:
                # el acierto mas cercano que se extienda >= 20 nt (o hasta el final del CDS); si no, el mas largo
                ext = sorted((p, _extender(cds, j, loc, p)) for p in hits)
                buenos = [(p, n) for p, n in ext if n >= 20 or j + n == len(cds)]
                p, n = buenos[0] if buenos else max(ext, key=lambda x: (x[1], -x[0]))
                anc = (j, p, n)
                break
        if anc is None:                                   # cola sin ancla (< K nt o distinta)
            gap_c, a, b = cds[i:], last, len(loc)
            if not (_microexon(gap_c, loc, a, b, inicial=not exones, final=True) or loc[a:a + len(gap_c)] == gap_c):
                difs.append(("cola", i, gap_c, loc[a:a + len(gap_c) + 10], a, len(loc)))
            else:
                exones.append((i, len(cds), loc.find(gap_c, a)))
            break
        j, p, n = anc
        if j == i and exones and 0 < p - last <= CORTO:   # el locus tiene bases que el CDS no: delecion
            difs.append(("exon", i, "", loc[last:p], last, p))
        if j > i:
            gap_c, gl = cds[i:j], loc[last:p]
            if exones and len(gl) <= CORTO:
                difs.append(("exon", i, gap_c, gl, last, p))
            else:
                ok = False
                # el ancla puede haber tomado 1-3 nt del final del intron (p. ej. ...AG|G): se prueba a devolverlos
                for t in range(0, min(4, n)):
                    gc, pp = cds[i:j + t], p + t
                    for s in range(len(gc) + 1):              # microexon + comienzo del exon siguiente
                        m, bb = gc[:s], gc[s:]
                        if bb and loc[pp - len(bb):pp] != bb:
                            continue
                        if m == "" or _microexon(m, loc, last, pp - len(bb), inicial=not exones):
                            ok = True; break
                    if ok: break
                if not ok:
                    difs.append(("sin_resolver", i, gap_c, gl[:40] + ("..." if len(gl) > 80 else "") + gl[-40:], last, p))
        exones.append((j, j + n, p))
        i, last = j + n, p + n
    return exones, difs

if __name__ == "__main__":
    import random
    random.seed(1)
    r = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    e1, e2, e3, e4 = "ATG" + r(60), r(5), r(90), r(40) + "TAA"
    intr = lambda: "GT" + r(300) + "AG"
    loc = r(50) + e1 + intr() + e2 + intr() + e3 + intr() + e4 + r(50)
    cds = e1 + e2 + e3 + e4
    print("exacto:", encadenar(cds, loc)[1])
    mut = cds[:100] + ("A" if cds[100] != "A" else "C") + cds[101:]
    print("sustitucion en 100:", encadenar(mut, loc)[1])
    print("insercion en 120:", encadenar(cds[:120] + "G" + cds[120:], loc)[1])
    print("delecion en 150:", encadenar(cds[:150] + cds[151:], loc)[1])
    print("delecion en 100:", encadenar(cds[:100] + cds[101:], loc)[1])
    print("parada al final, sin parada:", encadenar(cds[:-3], loc)[1])
    loc2 = r(50) + "ATG" + intr()[:-2] + "TTTCTAG" + "GCTGATCAG" + r(80) + r(30)
    print("primer exon ATG y exon 2 con G inicial:", encadenar("ATG" + "GCTGATCAG" + loc2[-110:-30], loc2)[1])
