"""Match transit geometry, without importing Gaia's fitted variability diagnostics."""
from catalogues import CACHE,pd,np,read,save
from gaia_download import one


def angles(value):
    r=np.array([float(k) for k in str(value).strip("()").split(",")])
    assert len(r)==10
    af=r[1:][np.isfinite(r[1:])]
    if not len(af):
        return np.nan
    assert np.all(abs(af)<=360)
    z=np.mean(np.exp(2j*np.deg2rad(af)))
    assert abs(z)>.99
    return np.rad2deg(np.angle(z))/2%180


def data():
    root=CACHE/"astrometry"
    root.mkdir(parents=True,exist_ok=True)
    roster=read("gaia_files").sort_values("dr4")
    index=[]
    blocks=[]
    for name,part in roster.groupby("batch",sort=False):
        d,key,digest=one(part,root,"EPOCH_ASTROMETRY")
        assert key==name
        for a in part.itertuples():
            index.append(dict(source_id=a.source_id,dr4=a.dr4,batch=name,sha256=digest,
                              n=sum(d.source_id==a.dr4)))
        y=d[["source_id","transit_id"]].copy()
        y["psi"]=d.scan_pos_angle.map(angles)
        blocks.append(y)
        if len(blocks)%10==1:
            print(len(index),"of",len(roster),flush=True)
    files=pd.DataFrame(index)
    save(files,"astrometry_files")
    out=pd.concat(blocks,ignore_index=True).rename(columns={"source_id":"dr4"})
    assert not out.duplicated(["dr4","transit_id"]).any()
    return out


if __name__=="__main__":
    d=data()
    print(d.dr4.nunique(),"sources",len(d),"transits",d.psi.isna().sum(),"missing angles")
