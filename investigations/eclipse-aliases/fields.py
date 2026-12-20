"""Inspect the whole TESS field and place the extraction on each plausible rival."""
from astropy.io import fits
from astropy.wcs import WCS
from census import save,pd,np
from cutouts import read,location
from tess_fit import X,Y
from hardware import geometry
from pilot import neighbourhood


def stars(a):
    p=neighbourhood(a)
    p["east"]=(p.ra-a.ra)*3600*np.cos(np.radians(a.dec))
    p["north"]=(p.dec-a.dec)*3600
    p["ogle"]=a.ogle
    p["target"]=p.source_id.eq(a.source_id)
    # Colour check, not a PRF or an absolute calibration. Keep missing colours.
    p["rp_rate"]=a.rate*10**(-.4*(p.phot_rp_mean_mag-p.phot_rp_mean_mag.iloc[0]))
    p["g_rate"]=a.rate*10**(-.4*(p.phot_g_mean_mag-p.phot_g_mean_mag.iloc[0]))
    return p


def maps(z,a,p):
    header=fits.getheader(location(a),2)
    w=WCS(header,naxis=2)
    x,y=w.all_world2pix(p.ra.to_numpy(),p.dec.to_numpy(),0)
    closest=np.rint(np.stack([x,y],axis=-1)).astype(int)
    u=z.sort_values(["y","x"])
    assert len(u)==121
    co=u.cosine.to_numpy().reshape(11,11)
    si=u.sine.to_numpy().reshape(11,11)
    m=u.projection.to_numpy().reshape(11,11)
    amp=np.hypot(co,si)
    c=getattr(a,z.trial.iloc[0]+"_cosine")
    s=getattr(a,z.trial.iloc[0]+"_sine")
    signal=np.hypot(c,s)
    norm=signal or 1.
    q=(si*c-co*s)/norm
    assert np.allclose(m,(co*c+si*s)/norm,atol=1.e-9,equal_nan=True)
    py,px=np.unravel_index(np.nanargmax(m),m.shape)
    ay,ax=np.unravel_index(np.nanargmax(amp),m.shape)
    key=dict(ogle=a.ogle,sector=a.sector,trial=z.trial.iloc[0],detector=a.detector,year=a.year,
             full_on=a.full_on,amplitude=signal,xc=a.xc,yc=a.yc)
    rows=[]
    for i,b in enumerate(p.itertuples()):
        cx,cy=closest[i]
        inside=(0<=cx<=10 and 0<=cy<=10)
        use=np.maximum(abs(X-cx),abs(Y-cy))<=1
        valid=use.sum()==9 and np.isfinite(m[use]).all()
        row=dict(key,source_id=b.source_id,target=b.target,offset=b.offset,x=x[i],y=y[i],cx=cx,cy=cy,
                 peak_x=px,peak_y=py,amp_x=ax,amp_y=ay,peak_distance=np.hypot(x[i]-px,y[i]-py),
                 inphase_peak=m[py,px],amp_peak=amp[ay,ax],amp_distance=np.hypot(x[i]-ax,y[i]-ay),
                 same_pixel=cx==a.xc and cy==a.yc,
                 peak_at_star=cx==px and cy==py,amp_peak_at_star=cx==ax and cy==ay,
                 single=m[cy,cx] if inside else np.nan,quadrature=q[cy,cx] if inside else np.nan,
                 inphase=m[use].sum() if valid else np.nan,perp=q[use].sum() if valid else np.nan,
                 absolute=np.hypot(co[use].sum(),si[use].sum()) if valid else np.nan)
        if b.target:
            assert row["same_pixel"] and np.isclose(row["inphase"],signal,atol=1.e-8)
        rows.append(row)
    return rows


def main():
    d=geometry(read("sectors_pilot"))
    p=read("pilot").merge(read("pilot_forecast")[["ogle","rate"]],on="ogle",validate="one_to_one")
    candidates={a.ogle:stars(a) for a in p.itertuples() if a.ogle in set(d.ogle)}
    sky=pd.concat(candidates.values(),ignore_index=True)
    save(sky,"fields")
    z=read("maps_pilot").groupby(["ogle","sector","trial"])
    allrows=[]
    for a in d[d.usable].itertuples():
        for trial in ["A","B"]:
            allrows.extend(maps(z.get_group((a.ogle,a.sector,trial)),a,candidates[a.ogle]))
    h=pd.DataFrame(allrows)
    save(h,"field_sectors")
    h=h[h.full_on].copy()
    h["fraction"]=h.inphase/h.amplitude
    h["pixel_contrast"]=h.single/h.amplitude
    v=h.groupby(["ogle","source_id","trial"],as_index=False).agg(
        sectors=("sector","size"),usable=("inphase","count"),same_pixel=("same_pixel","sum"),
        strongest=("peak_at_star","sum"),strongest_amp=("amp_peak_at_star","sum"),
        nearest_peak=("peak_distance","median"),nearest_abs=("amp_distance","median"),
        median_amp=("absolute","median"),aligned=("inphase","median"),quadrature=("perp","median"),
        one_pixel=("single","median"),relative=("fraction","median"),one_relative=("pixel_contrast","median"))
    t=v.merge(sky[["ogle","source_id","target","offset","east","north","phot_variable_flag",
                   "g_rate","rp_rate"]],validate="many_to_one").sort_values(["ogle","trial","offset"])
    save(t,"field_results")
    q=t[t.trial.eq("A")&(t.target|t.offset.lt(6)|t.phot_variable_flag.eq("VARIABLE")|
                         (t.offset.lt(55)&t.g_rate.gt(40)))]
    print(q.drop(columns=["source_id","phot_variable_flag","ogle"]).round(3).to_string(index=False))


if __name__=="__main__":
    main()
