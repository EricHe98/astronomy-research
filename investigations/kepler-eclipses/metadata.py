"""Archive and colour metadata for the five deep short-period systems. No epoch fluxes."""
import io
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
import time
import requests
import numpy as np
import pandas as pd
from astropy.table import Table
from villanova import HERE,C

VIZ="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
GATOR="https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
FIELDS={"gaia":("I/355/gaiadr3","_r,Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag,BP-RP,Plx,e_Plx,RUWE,VarFlag"),
        "2mass":("II/246/out","_r,2MASS,RAJ2000,DEJ2000,Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg,prox"),
        "wise":("II/328/allwise","_r,AllWISE,RAJ2000,DEJ2000,W1mag,e_W1mag,W2mag,e_W2mag,ccf,var"),
        "eclipse":("I/358/veb","_r,Source,Freq,e_Freq,TimeRef,DepthGauss1,DepthGauss2,Rank")}


def save(t,key):
    t.to_csv(HERE/(key+".csv"),index=False,float_format="%.12g",lineterminator="\n")


def get(url,params,f,marker):
    for attempt in range(3):
        try:
            if not f.exists():
                r=requests.get(url,params=params,timeout=(12,150))
                r.raise_for_status()
                if marker not in r.text or "#ERROR" in r.text:
                    raise ValueError(r.text[-110:])
                f.write_bytes(r.content)
            return f.read_text(encoding="utf8")
        except (requests.RequestException,ValueError):
            if attempt==2:
                raise
            time.sleep(3**attempt)


def check(row):
    k=row.KIC
    result=dict(KIC=k)
    for name,(source,fields) in FIELDS.items():
        radius=150 if name in ("gaia","2mass") else 20
        f=C/f"{k}-{name}.tsv"
        params={"-source":source,"-c":f"{row.ra} {row.dec:+.7f}","-c.rs":str(radius),"-out.max":15000,
                "-out":fields,"-sort":"_r"}
        text=get(VIZ,params,f,"#Table")
        lines=[l for l in text.splitlines() if l.strip() and not l.startswith("#")]
        result[name+"_sha"]=sha256("\n".join(lines).encode()).hexdigest()
        if len(lines)<4:
            continue
        d=pd.read_csv(io.StringIO("\n".join(lines[:1]+lines[3:])),sep="\t",skipinitialspace=True,dtype={"Source":str})
        assert len(d)<15000
        star=d.iloc[0]
        result[name+"_r"]=star["_r"]
        result[name+"_n"]=len(d)
        if name=="gaia":
            result["next_gaia"]=d.iloc[1]["_r"]
            result["next_g"]=d.iloc[1].Gmag
        if star["_r"]<=2:
            for field in fields.split(",")[1:]:
                if field in star.index:
                    result[name+"_"+field]=star[field]
    fields="ra,dec,mjd,scan_id,frame_num,qi_fact,qual_frame"
    path=C/f"{k}-times.tbl"
    get(GATOR,dict(catalog="neowiser_p1bs_psd",spatial="Cone",objstr=f"{row.ra:.7f} {row.dec:+.7f}",
          radius="6",radunits="arcsec",outfmt="1",selcols=fields),path,"scan_id")
    t=Table.read(path,format="ascii.ipac").to_pandas()
    body=b"\n".join(sorted(l.strip() for l in path.read_bytes().splitlines() if l.strip() and not l.startswith(b"\\")))
    result["times_sha"]=sha256(body).hexdigest()
    z=t[t.dist<1.5].sort_values("dist").drop_duplicates(["scan_id","frame_num"]).sort_values("mjd")
    result["all_neo"]=len(t)
    result["near_neo"]=len(z)
    result["best_neo"]=int((z.qi_fact==1).sum())
    result["seasons"]=int((z.mjd.diff()>30).sum())+int(len(z)>0)
    return result


def main():
    d=pd.read_csv(HERE/"coverage.csv")
    z=d[(d.period<.65)&(d.primary_depth>.15)&(d.blocks>=8)&(d.KIC!=9472174)]
    assert len(z)==5
    with ThreadPoolExecutor(3) as pool:
        a=pd.DataFrame(pool.map(check,z.itertuples()))
    save(a,"metadata")
    print(a.filter(regex="KIC|gaia_Source|gaia_Gmag|gaia_Plx|2mass_.*mag$|wise_W1|eclipse_Freq|next_gaia|best_neo|near_neo|seasons").round(4).to_string(index=False))


if __name__=="__main__":
    main()
