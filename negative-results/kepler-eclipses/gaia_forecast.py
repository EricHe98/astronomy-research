"""Pre-test DR4 availability, counterpart audit and independent passband predictions. No epoch data."""
from hashlib import sha256
import numpy as np
import pandas as pd
from astropy.io.votable import parse_single_table
from atmospheres import model,SVO,fetch,TEMPS
from basics import read,C,save
import requests

GURL="https://gea.esac.esa.int/tap-server/tap/sync"


def tap(sql,name):
    path=C/("gt-"+name+".csv")
    if not path.exists():
        r=requests.get(GURL,params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=sql),timeout=180)
        r.raise_for_status()
        if b"QUERY_STATUS" in r.content[:450]:
            raise ValueError("TAP failure")
        path.write_bytes(r.content)
    t=pd.read_csv(path,dtype={"source_id":str,"dr3_source_id":str})
    t["digest_"+name.split("-")[0]]=sha256("\n".join(sorted(path.read_text().splitlines())).encode()).hexdigest()
    return t


def matches():
    p=read("physical").sort_values("KIC")
    v=p[p.group!='field']
    ids=",".join(v.Source)
    sql=f"""SELECT d.dr3_source_id,d.source_id,d.angular_distance,d.probable_match,f.has_epoch_xp,f.has_epoch_rv,f.has_epoch_rvs,f.has_epoch_photometry,f.non_single_star,s.phot_bp_n_obs,s.phot_rp_n_obs,s.phot_g_n_obs,s.phot_g_mean_mag,s.grvs_mag,s.unreliable_g_photometry,s.phot_variable_best_class
FROM gaiadr4.dr3_neighbourhood AS d
JOIN gaiadr4.all_source_flags AS f ON f.source_id=d.source_id
LEFT OUTER JOIN gaiadr4.gaia_source AS s ON s.source_id=d.source_id
WHERE d.dr3_source_id IN ({ids})"""
    z=tap(sql,"all91-ids")
    u=v[["KIC","Source","group"]].merge(z,left_on="Source",right_on="dr3_source_id",how="left")
    u=u.sort_values(["KIC","source_id"])
    save(u,"gaia_matches")
    x=u[u.probable_match].copy()
    assert len(x)==x.KIC.nunique()==x.source_id.nunique()==91
    ids=",".join(x.source_id)
    sql=f"SELECT source_id,rv_assumed_sb2,rv_nb_transits,nb_transits_total,rv_nb_deblended_transits,fraction_double_lined,rvs_spec_sig_to_noise,rv_visibility_periods_used,rv_expected_sig_to_noise FROM gaiadr4.all_source_rvs WHERE source_id IN ({ids})"
    a=x.merge(tap(sql,"all91rv"),on="source_id",how="left")
    q=f"SELECT source_id,frequency,frequency_error,g_num_obs,bp_usable,rp_usable,reference_time,derived_primary_ecl_phase,derived_secondary_ecl_phase FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({ids})"
    a=a.merge(tap(q,"all91clock"),on="source_id",how="left")
    save(a,"gaia_inventory")
    return a


def intensities():
    bands=["Gbp","G","Grp"]
    obs=[]
    for b in bands:
        f=fetch(SVO+"GAIA/GAIA4."+b,C/("DR4_"+b+".xml"))
        tab=parse_single_table(f)
        vals={p.name:p.value for p in tab.params}
        assert vals["filterID"]=="GAIA/GAIA4."+b and int(vals["DetectorType"])==1
        q=tab.to_table()
        lam=np.array(q["Wavelength"],float)
        wt=np.array(q["Transmission"],float)*lam
        obs.append((b,lam,wt,sha256(np.stack([lam,wt]).astype("<f8").tobytes()).hexdigest()))
    table=[]
    for t in TEMPS:
        (wave,lo,hi),_=model(t)
        for label,flux in [("CK40",lo),("CK45",hi),("Planck",None)]:
            row=dict(model=label,T=t)
            for b,lam,wt,h in obs:
                j=np.interp(lam,wave,flux) if flux is not None else 1/lam**5/np.expm1(1.438777e8/(lam*t))
                row[b]=np.log(np.trapezoid(wt*j,lam)/np.trapezoid(wt,lam))
                row[b+"_sha"]=h
            table.append(row)
    d=pd.DataFrame(table)
    save(d,"gaia_grid")
    return d


def main():
    a=matches()
    d=intensities()
    z=read("atmospheres")
    p=read("physical").set_index("KIC")
    rows=[]
    for name,g in d.groupby("model"):
        for star in z[z.model==name].itertuples():
            def intensity(temp):
                return np.array([np.interp(temp,g["T"],g[b]) for b in ("Gbp","G","Grp")])
            blue,middle,red=np.tanh((intensity(star.T1)-intensity(star.T2)+np.log(star.grey))/2)
            rows.append(dict(KIC=star.KIC,group=star.group,model=name,shift=star.shift,BP=blue,G=middle,
                RP=red,contrast=blue-red,g_gap=p.at[star.KIC,"g_A"]-star.g))
    t=pd.DataFrame(rows)
    save(t,"gaia_predictions")
    sel=t[(t["shift"]==0)&(t.model=="CK40")]
    print(sel.groupby("group")[["BP","G","RP","contrast","g_gap"]].median().round(5))
    print(a.groupby("group")[["phot_bp_n_obs","phot_rp_n_obs","rv_nb_transits"]].agg(["min","median","max"]).to_string())
    print(t[t.group=="unequal"].groupby(["model","shift"]).contrast.median().round(5))


if __name__=="__main__":
    main()
