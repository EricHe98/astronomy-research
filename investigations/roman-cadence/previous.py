"""Check previous unreviewed Roman flags by name and coordinates, independently of the search filter."""
from windows import *

SHA="3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c"
ROOTURL=f"https://raw.githubusercontent.com/macrogrants/skydex/{SHA}/findings/code/roman-lmc-short-period-variable-candidates/"
PARTS=["dsct_dateA_confirmed","dsct_dateA_not_confirmed","dsct_dateA_not_measurable",
       "ew","ea","rot_ell","rrl","uncl"]


def source(name):
    p=C/("cao-"+name)
    if not p.exists():
        r=requests.get(ROOTURL+name,timeout=100)
        r.raise_for_status()
        p.write_bytes(r.content)
    return p


def run():
    tables=[]
    labels={}
    for k in PARTS:
        p=source(f"periodic_{k}.csv")
        d=pd.read_csv(p)
        d["file"]=k
        d["line"]=np.arange(len(d))+2
        tables.append(d)
        labels[k]=dict(n=len(d),sha256=sha256(p.read_bytes()).hexdigest())
    c=pd.concat(tables,ignore_index=True)
    assert len(c)==c.id.nunique()==17468
    t=read("targets")
    tree=cKDTree(unit(c.ra,c.dec))
    entries=[]
    for a in t.itertuples():
        q=unit(a.ra,a.dec)
        byname=np.flatnonzero(c.known.fillna("").str.contains(a.id,regex=False))
        ids=sorted(set(tree.query_ball_point(q,2/206265.))|set(byname))
        for i in ids:
            u=c.iloc[i]
            d=np.linalg.norm(q-unit(u.ra,u.dec))*206264.806
            yes=i in byname
            entries.append(dict(id=a.id,source=u.id,file=u.file,line=u.line,sep=d,by_name=yes,
                 within_half=d<=.5,flags=u.fl,previous_second="m" in str(u.fl),period_h=u.P_h,
                 uncertainty_h=u.eP_h,F146=u.f146,classification=u.cls,earlier=u.dA,pixels=u.pix))
    p=pd.DataFrame(entries)
    save(p,"previous_roman")
    (HERE/"previous_files.json").write_text(json.dumps(dict(commit=SHA,files=labels),indent=2)+"\n")
    m=p[p.by_name|p.within_half].merge(read("optical")[["id","kind","passes","late","prior_multiple"]],on="id")
    print("matches",len(p),len(m),m.id.nunique(),"names",m.by_name.sum())
    print(pd.crosstab(m.kind,m.previous_second))
    print(m[m.previous_second|m.id.str.endswith(("08375","08620"))][
        ["id","source","flags","kind","period_h","sep","passes","prior_multiple"]].round(4).to_string(index=False))


if __name__=="__main__":
    run()
