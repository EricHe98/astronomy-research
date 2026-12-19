from windows import *
from astropy.coordinates import SkyCoord
import astropy.units as u
import io

TAP="https://gea.esac.esa.int/tap-server/tap/sync"


def table(name,sql,url=TAP):
    path=C/(name+".csv")
    if not path.exists():
        r=requests.post(url,data=dict(LANG="ADQL",REQUEST="doQuery",FORMAT="csv",QUERY=sql),timeout=180)
        r.raise_for_status()
        assert not r.content.startswith(b"<")
        path.write_bytes(r.content)
    return pd.read_csv(path,dtype={"source_id":str})


def near(k,pre,r):
    return " OR ".join("1=CONTAINS(POINT('ICRS',"+pre+"ra,"+pre+"dec),CIRCLE('ICRS',"+str(x.ra)+","+str(x.dec)+","+str(r/3600)+"))" for x in k.itertuples())


def positions():
    t=read("targets").set_index("id")
    q=read("optical").query("kind=='singlemode' and passes").sort_values("score",ascending=False)
    k=t.loc[q.id]
    z=[]
    for rel,cols in [("dr4","phot_variable_best_class"),("dr3","phot_variable_flag,ruwe,duplicated_source")]:
        x=table(rel+"-screen","SELECT source_id,ra,dec,phot_g_mean_mag,"+cols+" FROM gaia"+rel+".gaia_source WHERE "+near(k,"",2))
        i,d,_=SkyCoord(x.ra,x.dec,unit="deg").match_to_catalog_sky(SkyCoord(k.ra,k.dec,unit="deg"))
        x["id"]=k.index[i]
        x["dist"]=d.arcsec
        x["release"]=rel
        z.append(x)
    ids=",".join(z[0].source_id)
    y=table("dr4-flags-all","SELECT s.source_id,s.phot_g_n_obs,s.phot_bp_n_obs,s.phot_rp_n_obs,s.parallax,s.parallax_error,f.has_epoch_photometry FROM gaiadr4.gaia_source AS s LEFT OUTER JOIN gaiadr4.all_source_flags AS f ON s.source_id=f.source_id WHERE s.source_id IN ("+ids+")")
    z[0]=z[0].merge(y,on="source_id",how="left")
    d=pd.concat(z,ignore_index=True).sort_values(["id","release","dist"])
    save(d,"gaia_near")
    print(d[d.id.str.endswith(("08375","08620"))][["id","release","source_id","dist","phot_g_mean_mag","phot_g_n_obs","duplicated_source","ruwe","has_epoch_photometry"]].to_string(index=False))
    print(d.groupby("release").size())


if __name__=="__main__":
    positions()
