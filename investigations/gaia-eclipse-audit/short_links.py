"""Link the intact OGLE Roman controls to Gaia DR4, independent of variability labels."""
from scipy.spatial import cKDTree
from catalogues import tap,FILES,pd,np,read,save,CACHE
from footprints import unit,ARC


def get(q):
    tables=[]
    for j in range(0,len(q),8):
        circles=["1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',"+
                 f"{a.ra:.10f},{a.dec:.10f},0.00056))" for a in q.iloc[j:j+8].itertuples()]
        sql=("SELECT source_id,ra,dec,phot_g_mean_mag,unreliable_g_photometry "
             "FROM gaiadr4.gaia_source WHERE "+" OR ".join(circles))
        t=tap(f"cones{j}.csv",sql)
        print(j,len(t),flush=True)
        tables.append(t)
    return pd.concat(tables,ignore_index=True).drop_duplicates("source_id").rename(columns={"source_id":"dr4"})


def main():
    q=read("ogle_widths").sort_values("ogle")
    t=get(q)
    sky=unit(t.ra,t.dec)
    tree=cKDTree(sky)
    rows=[]
    for a in q.itertuples():
        v=unit(a.ra,a.dec)
        i=np.asarray(tree.query_ball_point(v,2/ARC),int)
        k=t.iloc[i].copy()
        k["sep"]=2*ARC*np.arcsin(np.linalg.norm(sky[i]-v,axis=1)/2)
        k["ogle"]=a.ogle
        rows.append(k)
    cand=pd.concat(rows,ignore_index=True).sort_values(["ogle","sep"])
    close=cand[cand.sep.le(.5)]
    cand["n_close"]=cand.ogle.map(close.groupby("ogle").size()).fillna(0).astype(int)
    cand["selected"]=cand.sep.le(.5) & cand.n_close.eq(1) & ~cand.dr4.isin(close.loc[close.dr4.duplicated(False),"dr4"])
    save(cand,"short_neighbours")
    w=cand[cand.selected].copy()
    ids=",".join(sorted(w.dr4))
    flags=tap("short_flags.csv","SELECT source_id,has_epoch_photometry FROM gaiadr4.all_source_flags "
              "WHERE source_id IN ("+ids+")").rename(columns={"source_id":"dr4"})
    w=w.merge(flags,on="dr4",how="left",validate="one_to_one")
    x=q.merge(w.drop(columns=["ra","dec","n_close","selected"]),on="ogle",how="left",validate="one_to_one")
    x["n_close"]=x.ogle.map(close.groupby("ogle").size()).fillna(0).astype(int)
    x["has_series"]=x.has_epoch_photometry.astype(str).str.lower().isin(["true","t","1"])
    x["in_original"]=x.dr4.isin(read("links").dr4.dropna())
    save(x,"short_links")
    save(pd.DataFrame(FILES.values()),"short_astrometry")
    print(x.groupby("positive")[["has_series","in_original"]].sum())
    print(x.groupby("positive").phot_g_mean_mag.describe().round(3))


if __name__=="__main__":
    main()
