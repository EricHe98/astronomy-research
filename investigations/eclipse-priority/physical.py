"""Translate a period choice into a scale at fixed total mass. No distance inference."""
import numpy as np
from astropy.constants import GM_sun,R_sun
from census import save,pd,SOURCES
from epochs import read
from links import tap
from clock_audit import cells

STARS=["OGLE-LMC-ECL-12109","OGLE-LMC-ECL-04155","OGLE-SMC-ECL-01594",
       "OGLE-SMC-ECL-03299","OGLE-LMC-ECL-09282","OGLE-SMC-ECL-03953",
       "OGLE-LMC-ECL-02140","OGLE-LMC-ECL-20180","OGLE-LMC-ECL-03784"]


def orbit(days):
    return np.cbrt(GM_sun.value*(86400*days/(2*np.pi))**2)/R_sun.value


def limits(a,col,k,seed):
    """Weighted medians equal a literal expansion of the sampled fields."""
    s=a.dropna(subset=[col]).sort_values(col)
    y=s[col].to_numpy()
    beta=cells(s,k)
    m=beta.max()+1
    rng=np.random.default_rng(seed)
    draws=[]
    for i in range(50):
        W=rng.multinomial(m,np.full(m,1/m),size=100)
        u=W[:,beta].cumsum(axis=1)
        n=u[:,-1]
        a1=(u<=((n-1)//2)[:,None]).sum(axis=1)
        a2=(u<=(n//2)[:,None]).sum(axis=1)
        draws.extend((y[a1]+y[a2])/2)
    return np.quantile(draws,[.025,.975])


def main():
    e=read("verdicts").copy()
    atlas=e[e.ogle.isin(STARS)].copy()
    assert len(atlas)==len(STARS)
    sql=("SELECT source_id,parallax,parallax_error,pmra_error,pmdec_error,astrometric_excess_noise,"
         "phot_g_mean_flux_over_error FROM gaiadr3.gaia_source WHERE source_id IN ("+
         ",".join(sorted(atlas.source_id))+")")
    astrometry=tap("examples.csv",sql)
    atlas=atlas.merge(astrometry,on="source_id",validate="one_to_one")
    assert len(atlas)==len(STARS)
    atlas["formal_seconds"]=atlas.p3_err*86400
    atlas["old_scale"]=orbit(atlas.p3)
    atlas["ref_scale"]=orbit(atlas.current)
    atlas["scale_ratio"]=atlas.ref_scale/atlas.old_scale
    atlas["flux_lost"]=1-10.**(-.4*atlas.depth_i)
    cols=["ogle","iii","source_id","dr4","ra","dec","kind","phot_g_mean_mag","max_i","max_v","pmra",
          "pmdec","pmra_error","pmdec_error","parallax","parallax_error","ruwe","ipd_frac_multi_peak",
          "p3","formal_seconds","period4","period2016","current","period_iii","old_scale","ref_scale",
          "scale_ratio","depth_i","depth2_i","flux_lost","ratio","later","drift","later_used","pairs",
          "eligible","factor_current","tier","new_vs_current"]
    save(atlas.set_index("ogle").loc[STARS].reset_index()[cols],"examples")
    save(pd.DataFrame(SOURCES),"example_sources")
    z=e[e.eclipse&e.tier.eq(0)].copy()
    z["ground_hours"]=24*z.current
    z["new_hours"]=24*z.period4
    z["period_ratio"]=z.current/z.p3
    z["old_scale"]=orbit(z.p3)
    z["ground_scale"]=orbit(z.current)
    z["scale_ratio"]=z.ground_scale/z.old_scale
    z["formal_seconds"]=z.p3_err*86400
    z["flux_lost"]=1-10.**(-.4*z.depth_i)
    # Half of the reference period, if two nearly identical dips were confused.
    z["half_scale_ratio"]=z.scale_ratio*(.5**(2/3))
    z["old_scale_ratio"]=(z.period2016/z.p3)**(2/3)
    z["third_scale_ratio"]=(z.period_iii/z.p3)**(2/3)
    rows=[]
    for tag,b in [("stable",z[z.stable_ref]),("all",z),("external",z[~z.in_literature]),
                  ("pre_gaia",z[z.legacy&z.period_iii.notna()])]:
        for col in ["hours","ground_hours","new_hours","period_ratio","old_scale","ground_scale","scale_ratio",
                    "half_scale_ratio","formal_seconds","flux_lost","old_scale_ratio","third_scale_ratio"]:
            if not b[col].notna().any():
                continue
            lo,med,hi=b[col].quantile([.25,.5,.75])
            v=np.array([limits(b,col,k,62000+k) for k in (2,4)])
            rows.append(dict(sample=tag,quantity=col,n=b[col].count(),q25=lo,median=med,q75=hi,
                             low=v[:,0].min(),high=v[:,1].max()))
    save(pd.DataFrame(rows),"orbit_scale")
    print(pd.DataFrame(rows).query("sample=='stable'").round(4).to_string(index=False))


if __name__=="__main__":
    main()
