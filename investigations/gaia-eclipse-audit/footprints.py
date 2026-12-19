"""Census from DR3 and OGLE identifiers and WFI footprints alone."""
import json
from scipy.spatial import cKDTree
from catalogues import CACHE, pd, np, sha256, read, save

ARC = 180*3600/np.pi
VISITS = {"early":("r0101801003",216), "late":("r0101802001",648)}
HASH = "c1edd57cab8231dea2b1c9be384e38a7256f531617a9bfb267c606232811f609"


def unit(ra,dec):
    r,d = np.deg2rad(ra),np.deg2rad(dec)
    return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],axis=-1)


def archive():
    f = CACHE/"geometry.json"
    if not f.exists():
        from astroquery.mast import MastMissions
        q = MastMissions(mission="roman_wfi").query_criteria(program="1018",exposure_type="WFI_IMAGE",
            limit=99000,select_cols=["program","detector","optical_element","productLevel","exposure_start_time"])
        assert 0<len(q)<99000
        f.write_text(json.dumps([{k:str(r[k]) for k in q.colnames} for r in q]))
    t = pd.DataFrame(json.loads(f.read_text()))
    t = t[t.exposure_start_time<="2026-12-18T17:36:15.2370000"].sort_values("fileSetName")
    out = t[["fileSetName","s_region","productLevel","exposure_start_time"]]
    assert sha256(out.to_csv(index=False,lineterminator="\n").encode()).hexdigest()==HASH
    return t


def sky_at(q,year):
    dt = year-2016.
    return unit(q.ra+dt*q.pmra.fillna(0)/(3.6e6*np.cos(np.deg2rad(q.dec))),
                q.dec+dt*q.pmdec.fillna(0)/3.6e6)


def count(q,meta,visit):
    key,n = VISITS[visit]
    frames = meta[meta.fileSetName.str.startswith(key)]
    assert len(frames)==18*n
    xyz = sky_at(q,2026.91)
    tree = cKDTree(xyz)
    core = np.zeros((len(q),18),int)
    visible = np.zeros(len(q),int)
    for r in frames.itertuples():
        points = np.fromstring(r.s_region.removeprefix("POLYGON ICRS "),sep=" ").reshape(4,2)
        corners = unit(*points.T)
        mid = corners.mean(0)
        ix = np.array(tree.query_ball_point(mid,np.linalg.norm(corners-mid,axis=1).max()+1e-5),int)
        normals = np.cross(corners,np.roll(corners,1,axis=0))
        normals *= np.sign(normals@mid)[:,None]/np.linalg.norm(normals,axis=1)[:,None]
        distance = ARC*np.arcsin((xyz[ix]@normals.T).min(1))
        visible[ix[distance>0]] += 1
        core[ix[distance>5],int(r.detector[-2:])-1] += 1
    q[visit+"_visible"] = visible
    q[visit+"_core"] = core.max(1)
    q[visit+"_det"] = np.where(core.max(1)>0,core.argmax(1)+1,0)
    q[visit+"_inside"] = core.max(1)>=.95*n


def match(q):
    prior = pd.read_csv(CACHE/"forecasts.csv")
    ext = pd.read_csv(CACHE/"external.csv")
    e = prior[prior.visit=="late"]
    t = pd.concat([ext[ext.family!="ecl"],e[ext.columns]],ignore_index=True)
    assert t.ogle.is_unique and len(e)==3005
    xyz = unit(q.ra,q.dec)
    for prefix,b in [("variable",t),("binary",t[t.file=="ecl"]),("reserved",e[e.reserved])]:
        d,j = cKDTree(unit(b.ra,b.dec)).query(xyz,k=2)
        q[prefix+"_sep"] = 2*ARC*np.arcsin(d[:,0]/2)
        q[prefix+"_next"] = 2*ARC*np.arcsin(d[:,1]/2)
        q[prefix+"_name"] = b.ogle.to_numpy()[j[:,0]]
        q[prefix+"_period"] = b.P.to_numpy()[j[:,0]]
    p = pd.read_csv(CACHE/"paired_watches.csv",usecols=["ogle","old_phase"])
    earlier = set(p.loc[p.old_phase.notna(),"ogle"])|set(prior.loc[
            prior[["primary","minus","plus","half"]].any(axis=1),"ogle"])
    earlier |= {"OGLE-LMC-ECL-"+i for i in ["13341","48436","13655","31931","48481","13272","13314","12946"]}
    b = e[e.ogle.isin(earlier)]
    q["previous_sep"] = ARC*cKDTree(unit(b.ra,b.dec)).query(xyz)[0]
    q["period_ratio"] = q.period/q.binary_period
    q["compatible"] = np.min(np.abs(q.period_ratio.to_numpy()[:,None]/np.array([.5,1,2])-1),axis=1)<=.01


def main():
    q = read("gaia_box")
    meta = archive()
    for v in VISITS:
        count(q,meta,v)
    match(q)
    assert q.loc[q.in_period,"frequency"].notna().all()
    assert np.allclose(q.loc[q.in_period,"period"]*q.loc[q.in_period,"frequency"],1)
    save(q,"field")
    print("DR3 ECL",len(q),"in period",q.in_period.sum(),"ever covered",q.late_visible.gt(0).sum())
    z = q[q.in_period & q.late_inside]
    print("Inside",len(z),"reserved",z.reserved_sep.le(2).sum(),"repeat",z.previous_sep.le(2).sum())
    print("Near OGLE",[(r,int((z.variable_sep<=r).sum()),int(((z.binary_sep<=r)&z.compatible).sum()))
                       for r in (.3,.5,1,2)])
    print(pd.crosstab(z.binary_sep.le(.5)&z.compatible,z.early_inside))
    print(z.groupby(z.variable_sep.gt(2))[["phot_g_mean_mag","global_ranking","derived_primary_ecl_depth",
        "derived_primary_ecl_duration","period","frequency_error"]].median().to_string())


if __name__=="__main__":
    main()
