"""Link stars using astrometric and mean-light metadata only.

Neighbour criteria adapted from the public eclipse audit, commit 44b420d.
Never request newer fitted periods, variability decisions or epoch data here.
"""
import io
from census import HERE,get,save,pd,np,SOURCES,TAP,sha256


def tap(tag,sql):
    params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",MAXREC=20000,QUERY=sql)
    name=tag[:-4]+"_"+sha256(sql.encode()).hexdigest()[:15]+".csv"
    raw=get(name,TAP,params)
    t=pd.read_csv(io.BytesIO(raw),dtype={"source_id":str,"dr3_source_id":str})
    assert len(t)<20000
    return t


def match():
    prefix=""
    q=pd.read_csv(HERE/"positions.csv",dtype={"source_id":str})
    q=q[q.eclipse|q.pulsator].copy()
    assert len(q)==5547 and not q.seen.any()
    ids = sorted(q.source_id)
    matches = []
    for j in range(0,len(ids),100):
        batch = ",".join(ids[j:j+100])
        sql = ("SELECT d.dr3_source_id,d.source_id,d.angular_distance,d.magnitude_difference,"
               "d.proper_motion_propagation,d.probable_match,f.has_epoch_photometry,"
               "s.ra,s.dec,s.phot_g_mean_mag,s.unreliable_g_photometry "
               "FROM gaiadr4.dr3_neighbourhood AS d "
               "LEFT OUTER JOIN gaiadr4.all_source_flags AS f ON f.source_id=d.source_id "
               "LEFT OUTER JOIN gaiadr4.gaia_source AS s ON s.source_id=d.source_id "
               "WHERE d.dr3_source_id IN ("+batch+")")
        x = tap(prefix+f"neighbours{j}.csv",sql).rename(columns={"source_id":"dr4","dr3_source_id":"source_id"})
        matches.append(x)
        print(j,len(x),flush=True)
    t = pd.concat(matches,ignore_index=True).sort_values(["source_id","angular_distance","dr4"])
    for k in ["probable_match","has_epoch_photometry","unreliable_g_photometry"]:
        t[k] = t[k].astype(str).str.lower().isin(["true","t","1"])
    assert t.source_id.isin(ids).all() and not t.duplicated(["source_id","dr4"]).any()
    p = t[t.probable_match].copy()
    t["n_probable"] = t.source_id.map(p.groupby("source_id").size()).fillna(0).astype(int)
    # Include DR3 neighbours outside the survey box and selection.
    keys = sorted(p.dr4.unique())
    reverse = []
    for j in range(0,len(keys),100):
        sql = ("SELECT dr3_source_id,source_id,probable_match FROM gaiadr4.dr3_neighbourhood "
               "WHERE source_id IN ("+",".join(keys[j:j+100])+")")
        r = tap(prefix+f"reverse{j}.csv",sql).rename(columns={"source_id":"dr4","dr3_source_id":"source_id"})
        r["probable_match"] = r.probable_match.astype(str).str.lower().isin(["true","t","1"])
        reverse.append(r[r.probable_match])
    claims = pd.concat(reverse).sort_values(["dr4","source_id"])
    assert not claims.duplicated(["dr4","source_id"]).any()
    assert set(zip(p.dr4,p.source_id)) <= set(zip(claims.dr4,claims.source_id))
    save(claims,prefix+"reverse_claims")
    t["n_claims"] = t.dr4.map(claims.groupby("dr4").size()).fillna(0).astype(int)
    t["accepted"] = (t.probable_match & t.n_probable.eq(1) & t.n_claims.eq(1) &
                     t.angular_distance.le(500) & t.magnitude_difference.abs().le(.75))
    save(t,prefix+"dr4_neighbours")
    census = q[["source_id","area","ogle","eclipse","legacy","pulsator","ready"]].copy()
    census["matches"] = census.source_id.map(t.groupby("source_id").size()).fillna(0).astype(int)
    census["probable"] = census.source_id.map(p.groupby("source_id").size()).fillna(0).astype(int)
    chosen = t[t.accepted]
    assert chosen.dr4.is_unique
    c = census.merge(chosen.drop(columns=["n_probable","n_claims"]),on="source_id",how="left",validate="one_to_one")
    c["status"] = np.select([c.matches.eq(0),c.probable.ne(1),c.dr4.isna(),
                             ~c.has_epoch_photometry.eq(True)],
                            ["no neighbours","ambiguous or absent","identity cut","no epochs"],"retrieve")
    save(c,prefix+"links")
    save(pd.DataFrame(SOURCES),prefix+"link_sources")
    print(c.groupby(["area","status"])[["eclipse","legacy","pulsator","ready"]].sum().to_string())


if __name__=="__main__":
    match()
