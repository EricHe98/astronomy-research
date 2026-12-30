from obtain import *
def initial_conditions():
    from pypdf import PdfReader
    pdf=PdfReader(get("https://arxiv.org/pdf/2604.09268v2","jin.pdf","pdf"))
    q="\n".join(p.extract_text() for p in pdf.pages[-3:])
    rows=[]
    for m in re.finditer(r'(?m)^(\d+) ((?:[+\-]?\d\.\d+e[+\-]\d+\s+){13})(\d+\.\d+)',q):
        assert int(m[1])==len(rows)+1
        rows.append([int(m[1]),*map(float,m[2].split()),float(m[3])])
    assert len(rows)==40,len(rows)
    np.savetxt("modes.csv",rows,header="mode,mb,pb,eb,ib,wb,Mb,mc,pc,ec,ic,node_diff,wc,Mc,chi_red",comments="",delimiter=",",fmt="%.13g")

def ground():
    url="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    p=CACHE/"koinet.tsv"
    if not p.exists():
        r=requests.get(url,params={"-source":"J/A+A/618/A41","-out.max":"unlimited"},timeout=120)
        r.raise_for_status()
        assert r.text.count("#Table")==14
        p.write_bytes(r.content)
    data={}
    for chunk in p.read_text(encoding="utf8").split("#Table")[2:]:
        name=chunk.split(":")[0].strip().split("_A41_")[1]
        data[name]=np.array([[float(u) if u.strip() else np.nan for u in l.split("\t")] for l in chunk.splitlines() if l.startswith("245")])
        a=data[name];print(name,a.shape, a[0,0]-2450000,round(np.ptp(a[:,0])*24,1),np.nanmedian(a[:,1:3],axis=0))
    assert len(data)==13
    np.savez_compressed(CACHE/"ground.npz",**data)
