"""Published DR3 models and planning information only. No new G transits."""
from census import HERE,np,pd,save,SOURCES
from links import tap


# Periodic model evaluated as in the earlier Roman-field audit.
def curve(a,phase):
    # In magnitudes. Periodically repeated Gaussians plus a half-period cosine.
    result = np.full_like(phase,a.geom_model_reference_level,dtype=float)
    for j in (1,2):
        key = f"geom_model_gaussian{j}_"
        centre,sigma,d = [getattr(a,key+item) for item in ("phase","sigma","depth")]
        if np.isfinite(centre):
            assert sigma>0 and d>=0
            for k in (-2,-1,0,1,2):
                result += d*np.exp(-.5*((phase-centre-k)/sigma)**2)
    amp = a.geom_model_cosine_half_period_amplitude
    if np.isfinite(amp):
        result += amp*np.cos(4*np.pi*(phase-a.geom_model_cosine_half_period_phase))
    return result


def main():
    s=pd.read_csv(HERE/"positions.csv",dtype={"source_id":str})
    s=s[s.eclipse|s.pulsator]
    ids=sorted(s.source_id)
    result=[]
    for j in range(0,len(ids),100):
        sel=ids[j:j+100]
        sql="SELECT e.* FROM gaiadr3.vari_eclipsing_binary AS e WHERE e.source_id IN ("+",".join(sel)+")"
        data=tap("models.csv",sql)
        assert set(sel)==set(data.source_id) and data.source_id.is_unique
        result.append(data)
        if j%500==0:
            print("Published models",j,len(data),flush=True)
    q=pd.concat(result).sort_values("source_id").reset_index(drop=True)
    np.testing.assert_allclose(q.frequency,s.set_index("source_id").loc[ids,"frequency"],rtol=1.e-9)
    p=np.arange(4096)/4096
    measures=[]
    for a in q.itertuples():
        y=curve(a,p)
        assert np.isfinite(y).all()
        lo,hi=np.quantile(y,[.1,.9])
        delta=np.ptp(y)-a.derived_primary_ecl_depth
        check=np.isfinite(delta) and abs(delta)>.001
        fine=np.ptp(curve(a,np.arange(65536)/65536)) if check else np.nan
        measures.append(dict(source_id=a.source_id,uniform_rms=np.std(y),width=hi-lo,
                             span=np.ptp(y),depth_difference=delta,refined_span=fine,
                             refined_difference=fine-a.derived_primary_ecl_depth))
    save(q,"models")
    v=pd.DataFrame(measures)
    save(v,"sizes")
    save(pd.DataFrame(SOURCES),"model_sources")
    x=s.merge(v,on="source_id",validate="one_to_one")
    print(x[x.legacy].groupby("area")[["width","uniform_rms","span"]].median().round(4))
    print(x.depth_difference.abs().describe().round(6))


if __name__=="__main__":
    main()
