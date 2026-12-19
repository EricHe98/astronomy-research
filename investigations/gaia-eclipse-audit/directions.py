"""Freeze an external direction from three Roman frames. No Gaia light curves."""
import acquire
from axis_frames import AXIS,STEPS,roster,frames
from catalogues import pd,np,save
from footprints import ARC,unit
from register import Field


def axis(w,i,j):
    # Initial bearing east of north. The predicted sign is axial (period 180 deg).
    ra1,dec1,ra2,dec2=np.deg2rad([w.ra[i],w.dec[i],w.ra[j],w.dec[j]])
    e=np.sin(ra2-ra1)*np.cos(dec2)
    n=np.cos(dec1)*np.sin(dec2)-np.sin(dec1)*np.cos(dec2)*np.cos(ra2-ra1)
    return np.rad2deg(np.arctan2(e,n))%180


def change(theta,phi):
    return abs((theta-phi+90)%180-90)


def close(w,position,radius):
    d=np.linalg.norm(w.sky-position,axis=1)*ARC
    candidates=np.flatnonzero((d<=radius)&(w.code==0))
    if not len(candidates):
        return -1,np.nan
    i=candidates[np.argmin(d[candidates])]
    return int(i),d[i]


def repeat(r,w,i,j):
    a,da=close(w,r.sky[i],.08)
    b,db=close(w,r.sky[j],.08)
    good=a>=0 and b>=0 and a!=b
    angle=axis(w,a,b) if good else np.nan
    shift=change(axis(r,i,j),angle)
    return dict(target_offset=da,other_offset=db,angle=angle,shift=shift,confirmed=shift<=10)


def identify(a,fields):
    r=fields[324]
    u=unit(a.ra_now,a.dec_now)
    i,d=close(r,u,.15)
    info=dict(source_id=a.source_id,located=i>=0,sep=d,count=0,confirmed=False)
    if i<0:
        return info,[]
    info.update(row=r.row[i],ra=r.ra[i],dec=r.dec[i],flux=r.flux[i])
    dist=np.linalg.norm(r.sky-r.sky[i],axis=1)*ARC
    possible=np.flatnonzero((dist<=.8)&(dist>0))
    qualifying=possible[(r.code[possible]==0)&(dist[possible]>=.20)&(r.flux[possible]>=.10*r.flux[i])]
    info["count"]=len(qualifying)
    best=qualifying[np.argmax(r.flux[qualifying])] if len(qualifying) else -1
    options=[]
    for j in possible:
        pair=dict(companion=r.row[j],other_ra=r.ra[j],other_dec=r.dec[j],
                  ratio=r.flux[j]/r.flux[i],rho=dist[j],theta=axis(r,i,j))
        rec=dict(source_id=a.source_id,code=r.code[j],candidate=j in qualifying,
                 selected=j==best,**pair)
        if j in qualifying:
            for k in (108,540):
                rec.update({f"{name}_{k}":v for name,v in repeat(r,fields[k],i,j).items()})
        if j==best:
            info.update(pair)
            info.update(confirmed=rec["confirmed_108"] or rec["confirmed_540"],
                        repeat108=rec["angle_108"],repeat540=rec["angle_540"],
                        both=rec["confirmed_108"] and rec["confirmed_540"])
        options.append(rec)
    return info,options


def main():
    acquire.ROOT=AXIS
    sources=roster()
    m=frames()
    rows=[]
    options=[]
    for det,group in sources.groupby("late_det"):
        fields={a.step:Field(a.key) for a in m[m.det==det].itertuples()}
        assert set(fields)==set(STEPS)
        for a in group.itertuples():
            info,choices=identify(a,fields)
            rows.append(info)
            options.extend(choices)
    x=pd.DataFrame(rows).sort_values("source_id")
    assert len(x)==294 and x.source_id.is_unique
    save(x,"sky_axes")
    save(pd.DataFrame(options).sort_values(["source_id","rho"]),"axis_choices")
    g=sources.merge(x,on="source_id",validate="one_to_one",suffixes=("_gaia",""))
    for v in [g[g.unmatched & ~g.primary],g[g.primary],g[g.known],g[g.test_box & ~g.unmatched]]:
        k=v[v.confirmed]
        print(len(v),"located",v.located.sum(),"companions",v["count"].gt(0).sum(),
              "repeated",len(k),"single",k["count"].eq(1).sum(),"detectors",k.late_det.nunique())


if __name__=="__main__":
    main()
