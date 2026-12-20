"""How often would the same star lists associate after an artificial sky displacement?"""
from census import HERE,ogle,historical,near,unit,ARC,np,pd,save,cKDTree


def full():
    x=pd.read_csv(HERE/"positions.csv",dtype={"source_id":str})
    # Include distant sources as competitors in mutual-nearest tests.
    from census import gaia,BOXES
    v=pd.concat([gaia(a) for a in BOXES],ignore_index=True)
    v=v.merge(x[["source_id","pmra","pmdec","legacy","eclipse","pulsator","ogle","old_name"]],
              on="source_id",how="left",validate="one_to_one")
    v["seen"]=v.ra.between(79.30,81.26)&v.dec.between(-70.05,-69.06)
    return v


def relocate(v,current,old,east,north,dt=0):
    x=v[["source_id","area","ra","dec","seen"]].copy()
    x.ra+=(east+dt*v.pmra.fillna(0)/1000)/3600/np.cos(np.deg2rad(v.dec))
    x.dec+=(north+dt*v.pmdec.fillna(0)/1000)/3600
    z=near(x,current,"")
    h=near(x,old,"old_")
    same=z.ogle.str.replace("-0+","-",regex=True)==h.old_name.str.replace("-0+","-",regex=True)
    clean=x.sep.le(.4)&x.next.gt(2)&x.mutual&~x.seen
    x["eclipse"]=clean&z.family.eq("ecl")&z.kind.isin(["C","NC"])
    x["pulsator"]=clean&z.family.isin(["rrlyr","dsct"])
    x["legacy"]=x.eclipse&x.old_sep.le(.5)&x.old_next.gt(2)&x.old_mutual&same&h.old_kind.isin(["C","NC"])
    x["match"]=z.ogle
    x["old_match"]=h.old_name
    return x


def main():
    v=full()
    current=ogle()
    old=historical()
    base=relocate(v,current,old,0,0)
    for k in ["eclipse","pulsator","legacy"]:
        assert base[k].eq(v[k].eq(True)).all()
    a=v[v.eclipse.eq(True)|v.pulsator.eq(True)][["source_id","area","ogle","old_name","legacy","eclipse","pulsator","pmra","pmdec"]].copy()
    for dt in [0,-5,-16,5]:
        b=relocate(v,current,old,0,0,dt).loc[a.index]
        tag="t"+str(dt)
        a[tag+"_sep"]=b.sep
        a[tag+"_same"]=b.match.eq(a.ogle)
        a[tag+"_clean"]=(b.eclipse|b.pulsator)&b.match.eq(a.ogle)
        a[tag+"_legacy"]=b.legacy&b.match.eq(a.ogle)&b.old_match.eq(a.old_name)
    save(a,"motion")
    print(a[a.legacy].groupby("area")[[k for k in a if k.endswith("_legacy")]].sum())
    checks=[]
    for radius in [10.,30.,60.]:
        for angle in np.arange(0,360,45):
            t=np.deg2rad(angle)
            b=relocate(v,current,old,radius*np.sin(t),radius*np.cos(t))
            for region,q in b.groupby("area"):
                checks.append(dict(area=region,radius=radius,angle=angle,legacy=q.legacy.sum(),
                                   eclipse=q.eclipse.sum(),pulsator=q.pulsator.sum(),total=(~q.seen).sum()))
    r=pd.DataFrame(checks)
    save(r,"shifted")
    print(r.groupby("area")[["legacy","eclipse","pulsator"]].agg(["mean","max"]).round(3))


if __name__=="__main__":
    main()
