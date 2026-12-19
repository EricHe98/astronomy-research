"""Test the legacy timetable at the same sky positions as the primary result."""
from inputs import np,pd,OGLE,FILES,get,save,read,ogle
from forecast import deg,unit,ARC
from timing import events,link

URL = OGLE.replace("ogle4/OCVS","ogle3/OIII-CVS")+"ecl/"


def legacy():
    get("III_README",URL+"README")
    data = {}
    for l in get("III_ecl.dat",URL+"ecl.dat").read_text().splitlines():
        key = l[:18]
        data[key] = [float(l[a-1:b]) for a,b in [(35,45),(48,56),(59,63)]]
    rows = []
    for l in get("III_ident.dat",URL+"ident.dat").read_text(errors="replace").splitlines():
        k = l[:18]
        field = l[20:28].strip()+"."+str(int(l[29:35]))
        ra,dec = deg(l[44:55],True),deg(l[56:67])
        rows.append([k,field,ra,dec,*data[k]])
    q = pd.DataFrame(rows,columns="legacy field old_ra old_dec old_P old_T0 old_depth".split())
    q.old_T0 += 2450000
    q["matches"] = q.groupby("field").field.transform("size")
    assert len(q)==q.legacy.nunique()==26121
    return q


def crosswalk(x):
    lines = ogle("ecl","ident.dat").read_text(errors="replace").splitlines()
    m = pd.DataFrame([[l[:18],l[49:65].strip(),l[66:81].strip()] for l in lines],
                     columns=["ogle","survey_IV","field"])
    m["modern_count"] = m.groupby("field").field.transform("size")
    v = x.merge(m,on="ogle",validate="one_to_one")
    old = legacy()
    z = v.merge(old.drop_duplicates("field"),on="field",how="left",validate="many_to_one")
    z["shift_arcsec"] = np.linalg.norm(unit(z.ra,z.dec)-unit(z.old_ra,z.old_dec),axis=1)*ARC
    z["link_status"] = np.select([z.field.eq(""),z.legacy.isna(),z.matches.gt(1)|z.modern_count.gt(1)],
                                  ["no III field","no III row","ambiguous"],"linked")
    z["same_id"] = z.legacy.eq(z.ogle)
    return z


def predictions(a):
    q = a.copy()
    centre = (q.start+q.end)/2
    for kind in ["old","new"]:
        p,epoch = (q.P,q.T0) if kind=="new" else (q.old_P,q.old_T0)
        pred = epoch+p*np.rint((centre-epoch)/p)
        scheduled = pred.between(q.start+2/24,q.end-2/24)
        q[kind+"_centre"] = pred
        q[kind+"_watch"] = scheduled
        u = (q.hjd-epoch)/p
        q[kind+"_hours"] = (u-np.rint(u))*24*p
        q[kind+"_either_h"] = (2*u-np.rint(2*u))*12*p
        q[kind+"_hit"] = scheduled & ((q.hjd-pred).abs()<=2/24)
    assert q.new_watch.eq(q.primary).all()
    q["shift_h"] = (q.new_centre-q.old_centre)*24
    q["delta_period_s"] = (q.P-q.old_P)*86400
    return q


def stats(q,width):
    def counts(x):
        row = [len(x)]
        for k in ["old","new"]:
            w = x[k+"_watch"]
            good = w & ((x.hjd-x[k+"_centre"]).abs()*24<=width)
            row += [int(w.sum()),int(good.sum())]
        return row
    d = np.array([counts(q[q.det==i]) for i in range(1,19)])
    r = np.random.default_rng(1018)
    n,a,b,c,e = d[r.integers(0,len(d),(10000,len(d)))].sum(axis=1).T
    delta = (e-b)/n
    gain = e/c-b/a
    assert np.isfinite(gain).all()
    t,old,found,recent,new = d.sum(axis=0)
    return dict(width_h=width,systems=t,old_watches=old,old_hits=found,new_watches=recent,new_hits=new,
                delta_per_system=(new-found)/t,system_low=np.quantile(delta,.025),system_high=np.quantile(delta,.975),
                gain_per_watch=new/recent-found/old,watch_low=np.quantile(gain,.025),watch_high=np.quantile(gain,.975))


def main():
    x = read("forecasts")
    z = crosswalk(x[x.visit.eq("late")])
    z["reason"] = np.select([z.status.ne("eligible"),z.link_status.ne("linked"),~z.old_P.ge(2)],
                            ["modern exclusion","no unique old clock","old period below 2 d"],"use")
    save(z[["ogle","field","survey_IV","legacy","link_status","same_id","old_ra","old_dec","shift_arcsec",
            "old_P","old_T0","old_depth","P","T0","depth1","matches","modern_count","status","reason"]],"clock_links")
    save(pd.DataFrame(FILES.values()),"legacy_sources")
    print(z[z.status.eq("eligible")].link_status.value_counts().to_dict())
    print(z.reason.value_counts().to_dict())
    q = predictions(link(z[z.reason.eq("use")],events(),read("event_neighbours")))
    q = q[["ogle","legacy","id","P","T0","old_P","old_T0","delta_period_s","shift_arcsec","shift_h",
           "det","start","end","old_centre","new_centre","hjd","old_hours","new_hours","old_either_h",
           "new_either_h","old_watch","new_watch","old_hit","new_hit"]]
    save(q,"clock_pairs")
    counts = pd.DataFrame([stats(q,width) for width in [2,1,.5]])
    save(counts,"clock_comparison")
    print(counts.round(4).to_string(index=False))
    print(pd.crosstab(q.old_hit,q.new_hit))
    print("matched systems",q.id.notna().sum(),"within 2h either phase",
          q[["old_either_h","new_either_h"]].abs().le(2).sum().to_dict())


if __name__=="__main__":
    main()
