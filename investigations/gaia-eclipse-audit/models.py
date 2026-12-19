"""Stated amplitudes and widths of the public DR3 geometric light curves."""
from catalogues import pd, np, FILES, tap, read, save, BOX

MODEL = ("SELECT e.* FROM gaiadr3.vari_eclipsing_binary AS e "
         "JOIN gaiadr3.gaia_source AS s ON e.source_id=s.source_id WHERE "+BOX)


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
    q = read("field")
    box = tap("gaia_dr3_models.csv",MODEL).sort_values("source_id")
    m = q[q.in_period].merge(box,on="source_id",suffixes=("_prior",""),validate="one_to_one")
    assert len(m)==604 and np.allclose(m.frequency,m.frequency_prior)
    save(box[box.source_id.isin(m.source_id)],"dr3_models")
    rows = []
    for a in m.itertuples():
        p = np.arange(4096)/4096
        y = curve(a,p)
        height = y.max()-y.min()
        lo,hi = np.quantile(y,[.1,.9])
        rows.append(dict(source_id=a.source_id,model_width=hi-lo,span=height,
                      phase_max=p[np.argmax(y)],derived=a.derived_primary_ecl_depth,
                      difference=height-a.derived_primary_ecl_depth,short=a.early_inside,
                      inside=a.late_inside,unmatched=a.variable_sep>2))
    out = pd.DataFrame(rows)
    save(out,"nominal")
    save(pd.DataFrame(FILES.values()),"model_inputs")
    z = out[out.inside & out.unmatched]
    print(z[["model_width","span","derived","difference"]].describe().round(5))
    print("Width >=0.10",(z.model_width>=.1).sum(),"width >=.08",(z.model_width>=.08).sum())
    print("Largest absolute differences",z.difference.abs().nlargest().round(4).to_dict())


if __name__=="__main__":
    main()
