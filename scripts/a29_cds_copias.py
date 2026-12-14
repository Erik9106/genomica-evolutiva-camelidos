"""a29 (2). Contraste a nivel de CDS de los casos con varias copias (auditoria/auditoria_copias.csv): numero de
exones y CDS de cada copia frente al CDS de la matriz (identico, o identidad NW sobre columnas alineadas), y
CALM1 de cada taxon frente a CALM1, CALM2 y CALM3 de su especie (misma proteina, distinto gen).
Uso: python a29_cds_copias.py > auditoria/cds_copias.txt
"""
import csv,json,urllib.request,time,re
from collections import defaultdict
import urllib.parse
rows=list(csv.DictReader(open("auditoria/auditoria_copias.csv",encoding="utf-8")))
G=json.load(open("auditoria/genes.json",encoding="utf-8"))
def fa(p):
    d={};k=None
    for l in open(p,encoding="utf-8"):
        l=l.strip()
        if l.startswith(">"): k=l[1:].split()[0]; d[k]=""
        elif k: d[k]+=l.upper()
    return d
casos=defaultdict(list)
for r in rows:
    if int(r["n_copias"])>=2 and r["taxon"]!="Ceratotherium_simum": casos[(r["gen"],r["taxon"])].append(r)
gids=sorted({r["gene_id"] for v in casos.values() for r in v})
info={}
for i in range(0,len(gids),100):
    x=json.loads(urllib.request.urlopen(f"https://api.ncbi.nlm.nih.gov/datasets/v2/gene/id/{','.join(gids[i:i+100])}/product_report?page_size=1000").read())
    for rep in x.get("reports",[]):
        if "product" not in rep: continue
        p=rep["product"]
        for t in p.get("transcripts",[]):
            if not t.get("protein"): continue
            ex=max((len(gl.get("exons",[])) for gl in t.get("genomic_locations",[])),default=0)
            chrom=",".join(gl["genomic_accession_version"] for gl in t.get("genomic_locations",[]))
            info[t["protein"]["accession_version"]]=(t["accession_version"],t["cds"]["range"][0]["begin"],t["cds"]["range"][0]["end"],ex,chrom)
accs=sorted({info[r["proteina"]][0] for v in casos.values() for r in v if r["proteina"] in info})
seqs={}
for i in range(0,len(accs),100):
    t=urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&tool=curso_filogenia&id="+",".join(accs[i:i+100])).read().decode()
    for b in t.split(">")[1:]:
        h,*s=b.split("\n"); seqs[h.split()[0]]="".join(s).upper()
    time.sleep(0.4)
for (g,t),v in casos.items():
    m=fa(f"final/{g}.cds.fasta").get(t,"").replace("-","")
    print(f"== {g} {t}  (CDS de la matriz {len(m)} nt)")
    for r in v:
        if r["proteina"] not in info: print("   ",r["proteina"],"sin datos"); continue
        xm,a,b,ex,chrom=info[r["proteina"]]
        cds=seqs.get(xm,"")[int(a)-1:int(b)]
        # identidad sin alinear: comparar como subcadena o posicion a posicion si misma longitud
        if m and cds:
            core=m.replace("N","")
            if m in cds or cds.startswith(m[:-3]) : idn="identico"
            elif len(cds)==len(m): idn="%.4f"%(sum(x==y for x,y in zip(cds,m) if y!="N")/len(m))
            else: idn=f"long {len(cds)} vs {len(m)}"
        else: idn="?"
        print(f"   {r['simbolo']:<14} {r['proteina']:<16} exones={ex:<3} {chrom:<16} CDS_vs_matriz={idn}")

def nw(a,b,ma=1,mi=-1,g=-2):
    n,m=len(a),len(b); prev=[j*g for j in range(m+1)]; tb=[]
    # identidad global aproximada con banda completa (secuencias < 2000 nt)
    import array
    P=[array.array('i',[0])*(m+1) for _ in range(n+1)]
    for j in range(m+1): P[0][j]=j*g
    for i in range(1,n+1):
        P[i][0]=i*g; ai=a[i-1]; Pi=P[i]; Pp=P[i-1]
        for j in range(1,m+1):
            s=Pp[j-1]+(ma if ai==b[j-1] else mi)
            u=Pp[j]+g; l=Pi[j-1]+g
            Pi[j]=s if s>=u and s>=l else (u if u>=l else l)
    i,j=n,m; same=0; cols=0; gaps=0
    while i>0 and j>0:
        s=P[i-1][j-1]+(ma if a[i-1]==b[j-1] else mi)
        if P[i][j]==s: same+=a[i-1]==b[j-1]; cols+=1; i-=1; j-=1
        elif P[i][j]==P[i-1][j]+g: i-=1; gaps+=1
        else: j-=1; gaps+=1
    gaps+=i+j
    return f"{same/cols:.4f} sobre {cols} nt alineados, {cols-same} diferencias, {gaps} nt en huecos"
print("\n#### identidad de nucleotidos (NW) en los casos no identicos")
for (g,t),v in casos.items():
    if (g,t) not in [("CALM1","Ovis_aries"),("CALM1","Bos_indicus"),("CALM1","Bubalus_bubalis"),("CALM1","Cervus_elaphus"),("CALM1","Odocoileus_virginianus"),("CCNB1","Ovis_aries"),("CCNB1","Felis_catus"),("MARCKS","Canis_lupus_familiaris")]: continue
    m=fa(f"final/{g}.cds.fasta").get(t,"").replace("-","")
    print("==",g,t)
    for r in v:
        xm,a,b,ex,chrom=info[r["proteina"]]
        cds=seqs.get(xm,"")[int(a)-1:int(b)-3]
        print(f"   {r['simbolo']:<14} exones={ex:<3} {len(cds)} nt  identidad_nt={nw(m,cds)}")

print("\n#### CALM1 de la matriz frente a CALM1/2/3 de la especie (identidad nt)")
mat=fa("final/CALM1.cds.fasta")
T={"Bos_taurus":9913,"Bos_indicus":9915,"Bos_grunniens":30521,"Bubalus_bubalis":89462,"Bison_bison":9901,"Capra_hircus":9925,"Ovis_aries":9940,"Homo_sapiens":9606,"Sus_scrofa":9823,"Cervus_elaphus":9860}
def nwid(a,b):
    import array
    n,m=len(a),len(b); P=[array.array('i',[0])*(m+1) for _ in range(n+1)]
    for j in range(m+1): P[0][j]=-2*j
    for i in range(1,n+1):
        P[i][0]=-2*i
        for j in range(1,m+1):
            P[i][j]=max(P[i-1][j-1]+(1 if a[i-1]==b[j-1] else -1),P[i-1][j]-2,P[i][j-1]-2)
    i,j=n,m;s=c=0
    while i>0 and j>0:
        if P[i][j]==P[i-1][j-1]+(1 if a[i-1]==b[j-1] else -1): s+=a[i-1]==b[j-1];c+=1;i-=1;j-=1
        elif P[i][j]==P[i-1][j]-2: i-=1
        else: j-=1
    return s/c
for t,tx in T.items():
    out=[]
    for sym in ["CALM1","CALM2","CALM3"]:
        try:
            r=json.loads(urllib.request.urlopen(f"https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/{sym}/taxon/{tx}/product_report").read())
        except Exception as e:
            out.append(f"{sym}: -"); continue
        best=None
        for rep in r.get("reports",[]):
            p=rep.get("product",{})
            for tr in p.get("transcripts",[]):
                if not tr.get("protein") or tr["protein"].get("length")!=149: continue
                xm=tr["accession_version"]; a,b=int(tr["cds"]["range"][0]["begin"]),int(tr["cds"]["range"][0]["end"])
                s="".join(urllib.request.urlopen(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={xm}&rettype=fasta&tool=curso_filogenia").read().decode().split("\n")[1:]).upper()[a-1:b-3]
                best=(nwid(mat[t].replace("-",""),s),xm); break
            if best: break
        out.append(f"{sym}: {best[0]:.3f}" if best else f"{sym}: sin 149 aa")
        time.sleep(0.35)
    print(f"{t:<16}", "  ".join(out))

# taxones sin anotacion RefSeq (reconstrucciones): identidad nt de cada CDS con su pariente mas cercano de la matriz
print("\n#### taxones sin anotacion frente a su pariente (identidad nt, alineamiento de codones filtrado)")
from pathlib import Path as _P
_pares = {"Vicugna_vicugna": "Vicugna_pacos", "Lama_guanicoe": "Vicugna_pacos", "Lama_glama": "Vicugna_pacos",
          "Bison_bonasus": "Bison_bison"}
for _p in sorted(_P("alineamientos").glob("*.codon.filt.fasta")):
    if "sin_enmascarar" in _p.name:
        continue
    _a = fa(str(_p))
    def _id(x, y):
        c = [(u, v) for u, v in zip(_a[x], _a[y]) if u in "ACGT" and v in "ACGT"]
        return sum(u == v for u, v in c) / len(c)
    print(f"{_p.name.split('.')[0]:<9}", "  ".join(f"{t}={_id(t, s):.4f}" for t, s in _pares.items()))
