"""Match-radius tests, intentional sky displacements, and conditional orbital sizes."""
from astropy.constants import GM_sun,R_sun
from census import ogle,np,pd,save,SOURCES,CACHE
from cutouts import read
from release4 import table
from periods import factor,select,ground,solutions
from scipy.spatial import cKDTree
from census import unit,ARC


def dr4():
    records=read("dr4_sources")
    names=records.loc[records.file.str.startswith(("fields4_","extra4_")),"file"]
    frames=[pd.read_csv(CACHE/f,dtype={"source_id":str}) for f in names]
    out=pd.concat([d[["source_id","ra","dec"]] for d in frames if len(d)],ignore_index=True)
    assert len(out)==49770 and out.source_id.is_unique
    return out.sort_values("source_id").reset_index(drop=True)


def displaced():
    sky=ogle()
    xyz=unit(sky.ra,sky.dec)
    tree=cKDTree(xyz)
    og=ground().set_index("ogle")
    space=dr4().merge(solutions()[["source_id","frequency","period4"]],validate="one_to_one")
    prior=set(pd.read_csv(CACHE/"previous.csv").ogle)
    original=read("clocks")
    target=set(original.loc[original.flag,"source_id"])
    reserved=set(original.loc[original.flag&original.group.eq("new"),"source_id"])
    counts=[]
    for distance in [0,5,10,20]:
        for angle in (range(0,360,45) if distance else [0]):
            rad=np.deg2rad(angle)
            de=distance*np.sin(rad)
            dn=distance*np.cos(rad)
            xyz4=unit(space.ra+de/3600/np.cos(np.radians(space.dec)),space.dec+dn/3600)
            d,j=tree.query(xyz4,k=2)
            _,back=cKDTree(xyz4).query(xyz)
            sep,other=2*ARC*np.arcsin(d.T/2)
            ids=j[:,0]
            nearest=sky.iloc[ids].reset_index(drop=True)
            possible=((other>2)&(back[ids]==np.arange(len(space)))&(sep<=1)&
                      nearest.ogle.str.contains("-ECL-")&nearest.kind.isin(["C","NC"]))
            z=space.loc[possible].copy()
            z["sep"]=sep[possible]
            z["ogle"]=nearest.loc[possible,"ogle"]
            z["current"]=z.ogle.map(og.current)
            z["factor"]=factor(z.period4,z.current)
            z["flag"]=select(z)
            z["reserved"]=~(z.ogle.isin(prior)|(z.ra.between(79.30,81.26)&z.dec.between(-70.05,-69.06)))
            for radius in [.2,.3,.4,.5,1.]:
                t=z[z.sep.le(radius)]
                v=t[t.reserved]
                caught=set(t.loc[t.flag,"source_id"])
                if distance==0 and radius==.4:
                    assert len(t)==26837 and caught==target and len(v)==22232
                counts.append(dict(distance=distance,pa=angle,radius=radius,links=len(t),flags=t.flag.sum(),
                                   reserved=len(v),reserved_flags=v.flag.sum(),retained=len(target&caught),
                                   retained_reserved=len(reserved&caught),coincidences=" ".join(t.loc[t.flag,"ogle"])))
    return pd.DataFrame(counts)


def size(period,total):
    return (GM_sun.value*total*(period*86400/(2*np.pi))**2)**(1/3)/R_sun.value


def main():
    c=read("candidates").query("flag").copy()
    sql=("SELECT source_id,parallax,parallax_error,pmra_error,pmdec_error,ra_error,dec_error,duplicated_source "
         "FROM gaiadr4.all_source_astrometry WHERE source_id IN ("+",".join(c.source_id)+")")
    p=table(sql,"physical4")
    assert len(p)==len(c)
    save(pd.DataFrame(SOURCES),"scale_sources")
    s=ogle().set_index("ogle")
    v=c.merge(p,validate="one_to_one")
    v["east"]=(v.ra-v.ogle.map(s.ra))*np.cos(np.radians(v.dec))*3600
    v["north"]=(v.dec-v.ogle.map(s.dec))*3600
    assert np.allclose(v.sep,np.hypot(v.east,v.north),atol=1.e-5)
    # OGLE tabulates J2000 coordinates. Its effective observation epoch need not be 2000.
    for epoch in (2000,2010,2015):
        v[f"sep_{epoch}"]=np.hypot(v.east-(2017.5-epoch)*v.pmra/1000,
                                    v.north-(2017.5-epoch)*v.pmdec/1000)
    v["a_A"]=size(v.period4,2.)
    v["a_B"]=size(v.current,2.)
    v["scale_B_over_A"]=v.a_B/v.a_A
    v["dP_A_s"]=v.frequency_error*v.period4**2*86400
    v["depth_pct"]=100*(1-10**(-.4*v.depth_i))
    v["VI"]=v.max_v-v.max_i
    cols=["ogle","source_id","group","ra","dec","east","north","sep","sep_2000","sep_2010","sep_2015","next",
          "ruwe","duplicated_source","ipd_frac_multi_peak","parallax","parallax_error","pmra","pmra_error",
          "pmdec","pmdec_error","ra_error","dec_error","phot_g_mean_mag","bp_rp","max_i","max_v","VI",
          "depth_i","depth2_i","depth_pct","period4","dP_A_s","current","a_A","a_B","scale_B_over_A"]
    save(v[cols],"physical")
    tests=displaced()
    save(tests,"sky_offsets")
    print(tests[tests.distance.eq(0)].iloc[:,:9].to_string(index=False))
    print(tests[tests.distance.gt(0)].groupby("radius")[["links","flags","retained"]].max())
    print(v[["ogle","sep","sep_2000","sep_2015","a_A","a_B"]].round(4).to_string(index=False))


if __name__=="__main__":
    main()
