"""Bound a single unknown catalogue correction using all published, explicitly named pairs."""
from counterpart_trials import catalogue
from windows import read,save,pd,np,ogle
from counterpart_images import FOUR
from align import ARC

COS=np.cos(np.deg2rad(-69.5))
RADIUS=.5


def measure(x,y,a):
    # Subtract the catalogue-minus-Roman shift just as in 09_xmatch.py, then take the spherical angle.
    dra=((a.ra-a.roman_ra)*3600-x/COS)/ARC
    ddec=((a.dec-a.roman_dec)*3600-y)/ARC
    u=np.sin(ddec/2)**2+np.cos(np.deg2rad(a.roman_dec))*np.cos(np.deg2rad(a.dec)-y/ARC)*np.sin(dra/2)**2
    return 2*ARC*np.arcsin(np.sqrt(u))


def load():
    c=catalogue()
    c["id_ogle"]=c.known.str.extract(r"(OGLE-LMC-DSCT-\d{5})",expand=False)
    named=c[c.id_ogle.notna()][["id_ogle","id"]].rename(columns={"id":"source","id_ogle":"id"})
    assert len(named)==named.id.nunique()==188
    trials=read("counterpart_pairs").query("blank and frac<=.01")[["id","source"]]
    assert set(trials.id)==set(FOUR)
    pairs=pd.concat([named.assign(anchor=True),trials.assign(anchor=False)])
    data=pairs.merge(ogle()[["id","ra","dec"]],on="id",validate="one_to_one").merge(
        c[["id","ra","dec"]].rename(columns={"id":"source","ra":"roman_ra","dec":"roman_dec"}),
        on="source",validate="one_to_one")
    assert len(data)==192 and data.dec.between(-70.1,-69.0).all() and data.roman_dec.between(-70.1,-69.0).all()
    data["det"]=data.source.str.split().str[-1].str[:2].astype(int)
    data["dra"]=(data.ra-data.roman_ra)*COS*3600
    data["ddec"]=(data.dec-data.roman_dec)*3600
    data["raw"]=[measure(0,0,a) for a in data.itertuples()]
    return data


def enclose(ref,targets,omitted,step):
    # Half a publication unit in each coordinate is <= .0018 arcsec, or < .002 on this sky.
    # Rounding the unknown translation to a node adds <= step/2 per axis in the code's frame.
    # The on-sky east scale differs from COS by <4%. Even adding both axis errors linearly,
    # .0021 + 1.04*step bounds rounding, gridding and machine precision.
    pad=.0021+1.04*step
    # Feasible translations differ by < .55 arcsec per axis from each catalogue pair.
    # The original code also bounds the translation via a 1.5 arcsec nearest match.
    def nodes(d):
        return np.arange(np.floor((max(d)-.55)/step),np.ceil((min(d)+.55)/step)+1)*step
    x,y=map(np.ravel,np.meshgrid(nodes(ref.dra),nodes(ref.ddec)))
    order=np.hypot(ref.dra-ref.dra.median(),ref.ddec-ref.ddec.median()).sort_values(ascending=False)
    for a in ref.loc[order.index].itertuples():
        mask=measure(x,y,a)<=RADIUS+pad
        x,y=x[mask],y[mask]
        if len(x)==0:
            raise ValueError(f"Inconsistent named-pair constraints, omitted detector {omitted}")
    # Keep one feasible example at rounded positions as a separate check for nonempty intersection.
    i=np.argmin((x-x.mean())**2+(y-y.mean())**2)
    worst=max(measure(x[i],y[i],a) for a in ref.itertuples())
    for a in targets.itertuples():
        sep=measure(x,y,a)
        low=max(0.,sep.min()-pad)
        high=sep.max()+pad
        yield dict(id=a.id,source=a.source,omitted=omitted,anchors=len(ref),step=step,pad=pad,nodes=len(x),
                   dra_min=x.min()-step/2,dra_max=x.max()+step/2,ddec_min=y.min()-step/2,ddec_max=y.max()+step/2,
                   example_x=x[i],example_y=y[i],worst=worst,raw=a.raw,lower=low,upper=high,outside=low>RADIUS)


def run():
    p=load()
    named=p[p.anchor]
    save(p,"radius_inputs")
    records=[]
    for chip in [0]+sorted(named.det.unique()):
        for step in ([.002,.0005] if not chip else [.002]):
            records.extend(enclose(named[named.det!=chip],p[~p.anchor],chip,step))
    r=pd.DataFrame(records)
    save(r,"radius_bounds")
    print(r[r.omitted.eq(0)].round(5).to_string(index=False))
    print(r.groupby("id").agg({"lower":"min","upper":"max","worst":"max","outside":"all"}))


if __name__=="__main__":
    run()
