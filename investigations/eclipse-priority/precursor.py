"""Trace the OGLE-IV database keys to pre-Gaia observations. Positions only."""
from epochs import read
from census import OCVS,get,save,BOXES,np,pd,cKDTree,unit,ang,ARC,SOURCES

PRE="https://ogle.astrouw.edu.pl/ogle/ogle3/OIII-CVS/"


def main():
    x=read("positions")
    x=x[x.eclipse].sort_values("source_id").reset_index(drop=True)
    current={}
    earlier=[]
    for area in BOXES:
        records=get(area+"_ecl.dat",OCVS+area+"/ecl/ident.dat").decode("latin1").splitlines()
        current.update({l[:18].strip():l[66:81].strip() for l in records})
        lines=get(area+"_iii_ident.dat",PRE+area+"/ecl/ident.dat").decode("latin1").splitlines()
        for l in lines:
            star,field,index,kind,ra,dec=l.split()[:6]
            earlier.append(dict(iii=star,db=field+"."+index,iii_type=kind,iii_ra=ang(ra,True),iii_dec=ang(dec,False)))
    p=pd.DataFrame(earlier)
    assert len(p)==32259 and p.iii.is_unique and p.db.is_unique
    xyz=unit(x.ra,x.dec)
    uvw=unit(p.iii_ra,p.iii_dec)
    dist,ix=cKDTree(uvw).query(xyz,k=2)
    x["db"]=x.ogle.map(current)
    assert x.db.notna().all()
    x["near_iii"]=p.iii.to_numpy()[ix[:,0]]
    x["sep_iii"]=2*ARC*np.arcsin(dist[:,0]/2)
    x["next_iii"]=2*ARC*np.arcsin(dist[:,1]/2)
    w=x[["source_id","area","ogle","legacy","db","near_iii","sep_iii","next_iii"]].merge(
        p,on="db",how="left",validate="many_to_one")
    w["shared_id"]=w.iii.notna()
    w["unique"]=w.shared_id&~w.db.duplicated(keep=False)
    w["matched"]=w.unique&w.iii.eq(w.near_iii)&w.sep_iii.le(.6)&w.next_iii.gt(2.)
    w["reason"]=np.select([w.db.eq(""),~w.shared_id,~w.unique,w.iii.ne(w.near_iii),
                           w.sep_iii.gt(.6),w.next_iii.le(2.)],
                          ["no key","absent from III ECL","duplicate key","different nearest",
                           "position","neighbour"],"match")
    assert w.matched.eq(w.reason.eq("match")).all()
    assert w.loc[w.matched,"iii"].is_unique and len(w)==5421
    save(w,"precursor")
    save(pd.DataFrame(SOURCES),"precursor_sources")
    print(w.groupby(["area","legacy","reason"]).size().to_string())


if __name__=="__main__":
    main()
