"""Freeze target, neighbouring-variable, and positive-control lists before fluxes."""
from catalogues import CACHE,pd,np,save,read
from models import curve


def main():
    x = read("field")
    m = pd.read_csv(CACHE/"gaia_dr3_models.csv",dtype={"source_id":str})
    test = x.in_period & x.late_inside
    control = (x.late_inside & x.compatible & x.binary_sep.le(.5)&x.reserved_sep.gt(2))
    z = x[test|control].copy()
    z["test_box"] = test[z.index]
    z["known"] = control[z.index]
    z["unmatched"] = z.test_box & z.variable_sep.gt(2)
    z = z.merge(m,on="source_id",suffixes=("_earlier",""),validate="one_to_one")
    assert len(z)==int((test|control).sum())
    z["width"] = [np.ptp(np.quantile(curve(a,np.arange(4096)/4096),[.1,.9])) for a in z.itertuples()]
    z["strong"] = (z.width.ge(.15)&z.phot_g_mean_mag.le(19.5)&z.model_type.ne("ELLIPSOIDAL"))
    z["primary"] = z.strong & z.unmatched
    z["positive"] = z.strong & z.known
    assert not (z.primary & z.positive).any() and z.reserved_sep.gt(2).all()
    assert (z.test_box.sum(),z.unmatched.sum(),z.primary.sum())==(225,191,51)
    assert (z.known.sum(),z.positive.sum())==(72,53)
    assert z.loc[z.primary,"previous_sep"].gt(2).all()
    keep = "source_id ra dec period model_type phot_g_mean_mag global_ranking width early_det early_inside late_det variable_name variable_sep binary_name binary_sep compatible previous_sep test_box unmatched known strong primary positive"
    save(z[keep.split()],"targets")
    save(m[m.source_id.isin(z.source_id)].sort_values("source_id"),"target_models")
    f = pd.read_csv(CACHE/"forecasts.csv")
    q = f[(f.visit=="late")&(f.file=="ecl")&(f.P<17/24)&(f.core>=.95*648)]
    q = q[["ogle","ra","dec","I","P","depth1","reserved","det","core"]].copy()
    q["positive"] = (~q.reserved)&q.I.le(19.8)&q.depth1.ge(.15)
    assert (len(q),q.reserved.sum(),q.positive.sum())==(69,5,34)
    save(q,"roman_controls")
    print("Gaia sources",len(z),"primary",z.primary.sum(),"optical controls",z.positive.sum(),
          "Roman controls",q.positive.sum())


if __name__=="__main__":
    main()
