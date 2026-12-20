"""A feasibility calculation, not measured TESS precision or completeness."""
from census import HERE,save,np,pd
from pilot import pilot,neighbourhood


def predict(tmag,depth,r42,r63,r108):
    # Equal weight to neighbours inside two pixels, then a pessimistic wing term.
    scene=1+r42+.10*(r63-r42)+.01*(r108-r63)
    amp=.25*(1-10**(-.4*depth))
    flux=15000*10**(-.4*(tmag-10))
    noise=.01*max(1,10**(.4*(tmag-16)))*np.sqrt(2/360)
    coherent=.001*scene
    return dict(tmag=tmag,rate=flux,amplitude=amp,scene=scene,noise=noise,
                systematic=coherent,margin=amp/np.hypot(noise,coherent),
                double_margin=amp/np.hypot(noise,2*coherent))


def plan(a,tmag,depth):
    t=neighbourhood(a)
    z=t.iloc[1:]
    flux=10**(-.4*(z.phot_g_mean_mag-t.phot_g_mean_mag.iloc[0]))
    ratios=[flux[z.offset.le(h)].sum() for h in [6,21,42,63,108]]
    b=predict(tmag,depth,*ratios[2:])
    b.update({f"ratio{h}":v for h,v in zip([6,21,42,63,108],ratios)})
    b.update(none_g=int(z.phot_g_mean_mag.isna().sum()),nearest=z.offset.min())
    b["useful"]=b["margin"]>=4 and b["double_margin"]>=2 and b["ratio6"]<b["amplitude"]
    return b


def main():
    d=pd.read_csv(HERE/"pilot_catalogues.csv",dtype=str)
    m=d[d.source_id.eq(d.GAIA)].set_index("ogle")
    assert len(m)==10 and m.index.is_unique
    proposals=[]
    for a in pilot().itertuples():
        b=plan(a,float(m.loc[a.ogle,"Tmag"]),a.depth_i)
        proposals.append(dict(ogle=a.ogle,source_id=a.source_id,
            dr4_dips=2/a.period4,ground_dips=2/a.current,
            delta_sidereal=abs(2/a.period4-2/a.current)-1.00273790935,**b))
    z=pd.DataFrame(proposals)
    save(z,"pilot_forecast")
    print(z[["ogle","amplitude","noise","systematic","margin","double_margin","useful"]].round(5).to_string(index=False))


if __name__=="__main__":
    main()
