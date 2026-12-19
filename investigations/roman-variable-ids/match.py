"""Associate sky positions before testing Roman dip times. Preserve the full neighbourhood."""
from inputs import BANDS, CAO, PER, FILES, OLD, get, read, save, pd, np
from forecast import optical, deg, unit, ARC, cKDTree

EVENT = "eclipse_events.csv"


def xyz(q):
    return unit(q.ra,q.dec)


def blocked(q, binaries):
    old = pd.read_csv(get("excluded.csv", OLD))
    raw = unit(old.ra_hms.map(lambda x:deg(x, True)), old.dec_dms.map(deg))
    pos = np.vstack([raw,xyz(binaries[binaries.reserved])])
    return cKDTree(pos).query(xyz(q))[0]*ARC <= 2


def load_roman(binaries):
    # Deliberately omit t_mid_mjd, depths, repeat flags and test statistics.
    e = pd.read_csv(get(EVENT,CAO+EVENT), usecols=["id","ra","dec","known"],keep_default_na=False)
    rows = []
    for suffix in PER:
        fn = "periodic_"+suffix+".csv"
        rows.append(pd.read_csv(get(fn,CAO+fn), keep_default_na=False,
                                usecols=["id","ra","dec","P_h","cls","known"]))
    p = pd.concat(rows, ignore_index=True)
    assert len(p)==p.id.nunique()==17468 and len(e)==e.id.nunique()==2074
    for x in (e,p):
        x["masked"] = blocked(x,binaries)
        x["unnamed"] = x.known.eq("")
    assert p.unnamed.sum()==16978 and e.unnamed.sum()==1842
    return e,p


def displace(q, arcsec, angle):
    a,d = np.deg2rad(q.ra.to_numpy()),np.deg2rad(q.dec.to_numpy())
    east = np.stack([-np.sin(a),np.cos(a),a*0],axis=1)
    north = np.stack([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)],axis=1)
    return (np.cos(arcsec/ARC)*xyz(q)
            + np.sin(arcsec/ARC)*(np.cos(angle)*east+np.sin(angle)*north))


def neighbours(left, locations, right, tree):
    edges = cKDTree(locations).sparse_distance_matrix(tree,2/ARC,output_type="ndarray")
    i,j = edges["i"], edges["j"]
    z = pd.DataFrame(dict(ogle=left.ogle.to_numpy()[i], id=right.id.to_numpy()[j],
                          sep=edges["v"]*ARC))
    z = z.sort_values(["sep","ogle","id"]).reset_index(drop=True)
    z["mutual"] = ~z.ogle.duplicated() & ~z.id.duplicated()
    z["competition"] = z.ogle.duplicated(False) | z.id.duplicated(False)
    return z


def qualify(z, x, p):
    q = z.merge(x[["ogle","family","P"]], on="ogle",validate="many_to_one")
    q = q.merge(p[["id","cls","known","P_h","unnamed"]],on="id",validate="many_to_one")
    q["ratio"] = q.P_h/(24*q.P)
    mult = np.array([.5,1.,2.])
    q["harmonic"] = mult[np.argmin(abs(q.ratio.to_numpy()[:,None]/mult-1),axis=1)]
    q["rel_error"] = abs(q.ratio/q.harmonic-1)
    q["new_class"] = q.family.ne("dsct") & ~q.cls.str.upper().str.startswith("DSCT")
    q["lead"] = q.new_class & q.unnamed & q.rel_error.le(.01)
    return q


def main():
    x = read("forecasts")
    x = x[x.visit.eq("late")].copy()
    e,p = load_roman(x)
    print("masked",e.masked.sum(),p.masked.sum(),"classes",p.cls.value_counts().to_dict())
    other = [optical(c) for c in BANDS if c!="ecl"]
    b = x[~x.reserved & x.file.eq("ecl")].copy()
    y = pd.concat([x[~x.reserved],*other], ignore_index=True)
    assert y.ogle.is_unique and b.ogle.is_unique
    er,pr = e[~e.masked],p[~p.masked]
    et,pt = cKDTree(xyz(er)), cKDTree(xyz(pr))
    es = neighbours(b,xyz(b),er,et)
    ps = qualify(neighbours(y,xyz(y),pr,pt),y,pr)
    es["accepted"] = es.mutual & es.sep.le(.5)
    es = es.merge(er[["id","known","unnamed"]],on="id",validate="many_to_one")
    for name,raw,z in [("event",e,es),("periodic",p,ps)]:
        raw["near"] = raw.id.isin(z.id)
        raw["pair"] = raw.id.isin(z.loc[z.mutual & z.sep.le(.5),"id"])
        save(raw,name+"_inventory")
        save(z,name+"_neighbours")
    save(y[["ogle","family","ra","dec","file","P"]],"external")
    print("event pairs, paired unnamed",len(es),es.accepted.sum(),(es.accepted & es.unnamed).sum())
    print("periodic leads",ps[ps.lead][["ogle","id","sep","rel_error"]].to_string(index=False))
    tests, shifted = [],[]
    for distance in [10,20,40,80]:
        for j in range(64):
            theta = 2*np.pi*j/64
            ev = neighbours(b,displace(b,distance,theta),er,et)
            pe = qualify(neighbours(y,displace(y,distance,theta),pr,pt),y,pr)
            ev = ev[ev.mutual & ev.sep.le(1)].copy()
            ev["distance"],ev["bearing"] = distance,j
            shifted.append(ev)
            tests.append(dict(distance=distance,bearing=j,event_03=ev.sep.le(.3).sum(),
                              event_05=ev.sep.le(.5).sum(),event_10=len(ev),
                              periodic_leads=pe.lead.sum(),periodic_close=(pe.lead & pe.sep.le(.5)).sum()))
    save(pd.concat(shifted,ignore_index=True),"shifted_events")
    test = pd.DataFrame(tests)
    save(test,"shifted_positions")
    print(test.iloc[:,2:].mean().to_dict())
    save(pd.DataFrame(FILES.values()),"identity_sources")


if __name__ == "__main__":
    main()
