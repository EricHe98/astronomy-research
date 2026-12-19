"""An untouched Gaia sample outside both Roman visits, plus the boundary ledger."""
from catalogues import CACHE,np,pd,read,save
from models import curve
from links import match


def select():
    f=read("field")
    mask=(~f.late_inside)&f.reserved_sep.gt(2)
    test=f.in_period & f.variable_sep.gt(2)
    ctrl=f.compatible & f.binary_sep.le(.5)
    x=f[mask & (test|ctrl)].copy()
    left=np.minimum(x.ra-79.30,81.26-x.ra)*np.cos(np.deg2rad(x.dec))
    bottom=np.minimum(x.dec+70.05,-69.06-x.dec)
    x["guard"]=np.minimum(left,bottom)*3600
    x["independent"]=x.late_visible.eq(0)&x.early_visible.eq(0)&x.guard.gt(2)
    x["known"]=ctrl.loc[x.index]
    x["test_box"]=x.in_period
    x["unmatched"]=test.loc[x.index]
    x["tile"]=1+np.floor(6*(x.ra-79.30)/1.96).astype(int)+6*np.floor(3*(x.dec+70.05)/.99).astype(int)
    assert x.tile.between(1,18).all()
    assert len(x)==440 and not x.source_id.isin(read("targets").source_id).any()
    assert ((x.known & x.independent).sum(),(x.unmatched & x.independent).sum())==(83,241)
    assert (x.known ^ x.unmatched).all()
    m=pd.read_csv(CACHE/"gaia_dr3_models.csv",dtype={"source_id":str})
    z=x.merge(m,on="source_id",suffixes=("_earlier",""),validate="one_to_one")
    assert len(z)==len(x) and np.allclose(z.period*z.frequency,1)
    z["width"]=[np.ptp(np.quantile(curve(a,np.arange(4096)/4096),[.1,.9])) for a in z.itertuples()]
    high=z.width.ge(.15)&z.phot_g_mean_mag.le(19.5)&z.model_type.ne("ELLIPSOIDAL")
    z["primary"]=high&z.unmatched
    z["positive"]=high&z.known
    cols=("source_id ra dec period model_type phot_g_mean_mag global_ranking width early_visible "
          "late_visible late_det variable_name variable_sep binary_name binary_sep previous_sep "
          "guard tile test_box unmatched known primary positive independent")
    save(z[cols.split()],"outer")
    print(z.groupby(["independent","unmatched"])[["known","unmatched","primary","positive"]].sum())
    return z


if __name__=="__main__":
    select()
    match("outer","outer_")
