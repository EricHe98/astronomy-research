"""Test association against shifted skies, real neighbours with swapped periods and all OGLE-IV DSCT positions."""
from scipy.spatial import cKDTree
from previous import source,PARTS
from windows import read,save,pd,np,unit,ogle
from counterpart_images import FOUR
from align import ARC


def catalogue():
    entries=[]
    for f in PARTS:
        data=pd.read_csv(source(f"periodic_{f}.csv"),keep_default_na=False)
        data["file"]=f
        data["line"]=np.arange(len(data))+2
        entries.append(data)
    t=pd.concat(entries,ignore_index=True)
    assert len(t)==t.id.nunique()==17468 and t.known.eq("").sum()==16978
    return t


def displace(q,r,pa):
    ra=np.deg2rad(q.ra.values)
    dec=np.deg2rad(q.dec.values)
    u=unit(q.ra.values,q.dec.values)
    east=np.column_stack([-np.sin(ra),np.cos(ra),np.zeros(len(q))])
    north=np.cross(u,east)
    angle=np.deg2rad(pa)
    return u*np.cos(r/ARC)+(np.sin(angle)*east+np.cos(angle)*north)*np.sin(r/ARC)


def pairs(t,tree,c,r=0.,pa=0.):
    xyz=displace(t,r,pa)
    near=tree.query_ball_point(xyz,2/ARC)
    records=[]
    for i,ii in enumerate(near):
        for j in sorted(ii):
            a=c.iloc[j]
            b=t.iloc[i]
            delta=ARC*np.linalg.norm(tree.data[j]-xyz[i])
            records.append(dict(id=b.id,source=a.id,sep=delta,blank=a.known=="",known=a.known,
                                named=b.id in a.known,flags=a.fl,roman_h=a.P_h,roman_err_h=a.eP_h,
                                ogle_h=24*b.p,ogle_err_h=24*b.e,file=a.file,line=a.line))
    cols="id source sep blank known named flags roman_h roman_err_h ogle_h ogle_err_h file line".split()
    return pd.DataFrame(records,columns=cols)


def enumerate_trials():
    c=catalogue()
    t=read("targets").query("early+late>0").sort_values("id").reset_index(drop=True)
    assert len(t)==276
    tree=cKDTree(unit(c.ra.values,c.dec.values))
    actual=pairs(t,tree,c)
    assert set(actual.source)==set(read("position_prior").query("release=='Cao' and optical<=2").source)
    checks=[]
    displaced=[]
    matched=[]
    def count(d,period,tag,shift=0,r=0.,pa=0.):
        frac=abs(d.roman_h.values/period-1)
        row=dict(trial=tag,shift=shift,offset=r,bearing=pa)
        for name,limit in [("half",.5),("one",1.),("two",2.)]:
            for k,idx in [("all",d.sep.values<=limit),("blank",(d.sep.values<=limit)&d.blank.values.astype(bool))]:
                key=k+"_"+name
                row[key]=idx.sum()
                row[key+"_1pct"]=(idx&(frac<=.01)).sum()
                row[key+"_tight"]=(idx&(frac<=.001)).sum()
        checks.append(row)
        return frac
    actual["frac"]=count(actual,actual.ogle_h.values,"original")
    save(actual,"counterpart_pairs")
    for r in (10,20,40,80):
        for pa in np.arange(64)*360/64:
            d=pairs(t,tree,c,r,pa)
            d["frac"]=count(d,d.ogle_h.values,"displaced",r=r,pa=pa)
            if len(d):
                displaced.append(d.assign(offset=r,bearing=pa))
    save(pd.concat(displaced,ignore_index=True),"counterpart_displaced")
    ij=t.id.to_list()
    j=np.arange(len(t))
    order=pd.Index(ij).get_indexer(actual.id)
    assert (order>=0).all()
    for shift in range(1,len(t)):
        ix=np.roll(j,-shift)[order]
        h=t.p.values[ix]*24
        frac=count(actual,h,"rotated",shift)
        selected=frac<=.01
        matched.append(actual.loc[selected,["id","source","sep","blank"]].assign(
            shift=shift,donor=t.id.values[ix][selected],donor_h=h[selected],frac=frac[selected]))
    save(pd.concat(matched,ignore_index=True),"counterpart_rotations")
    z=pd.DataFrame(checks)
    save(z,"counterpart_trials")
    print(z.groupby("trial")[["all_two","all_two_1pct","blank_two","blank_two_1pct","blank_two_tight"]]
          .agg(["mean","max","sum"]).round(3).to_string())
    print(actual[actual.blank&(actual.frac<=.01)].to_string(index=False))
    b=read("position_prior")
    a=b[b.release.eq("Cao")&b.consistent&~b.named]
    assert set(a.id)==set(FOUR) and a.source.is_unique
    stars=ogle()
    rad=cKDTree(unit(stars.ra.values,stars.dec.values))
    full=[]
    for name in FOUR:
        link=a[a.id==name].iloc[0]
        xyz=unit(link.ra,link.dec)
        for k in sorted(rad.query_ball_point(xyz,2/ARC)):
            item=stars.iloc[k]
            full.append(dict(source=link.source,id=item.id,oglera=item.ra,ogledec=item.dec,
                             measured_id=name,sep=ARC*np.linalg.norm(xyz-rad.data[k]),p=item.p,
                             frac=abs(link.hours/(24*item.p)-1)))
    save(pd.DataFrame(full),"counterpart_neighbours")
    print("full sky checks",len(full))


if __name__=="__main__":
    enumerate_trials()
