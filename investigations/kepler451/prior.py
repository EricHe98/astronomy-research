"""Small coordinate-based prior-work cross-check. Table rows stay in the archive cache."""
from hashlib import sha256
import io
import json
import pandas as pd
import requests
from preflight import CACHE,HERE,VIZ,STAR
from infrared_times import TAP


def lookup(label,url,params):
    path=CACHE/("prior-"+label+".txt")
    if not path.exists():
        r=requests.get(url,params=params,timeout=180)
        r.raise_for_status()
        path.write_bytes(r.content)
    return path.read_text(encoding="utf8")


def main():
    CACHE.mkdir(parents=True,exist_ok=True)
    checks={}
    for cat in ["varwisepure","varwiseext","allwise_p3as_psd"]:
        query=(f"select top 5 * from {cat} where 1=contains(point('ICRS',ra,dec),"
               "circle('ICRS',294.635918,46.066407,0.0033333333))")
        raw=lookup(cat,TAP,dict(REQUEST="doQuery",LANG="ADQL",QUERY=query,FORMAT="csv"))
        df=pd.read_csv(io.StringIO(raw),dtype=str)
        assert "ra" in df and len(df)<5
        checks[cat]=dict(radius_arcsec=12,rows=len(df),sha256=sha256(raw.encode()).hexdigest())
        if cat=="allwise_p3as_psd":
            keys="designation ra dec w1mpro w1sigmpro w2mpro w2sigmpro w1sigp1 w2sigp1 var_flg nb w1rchi2 w2rchi2".split()
            checks[cat]["sources"]=df[keys].to_dict("records")
    for label,cat in [("gvar","I/358/veb"),("chen","J/ApJS/237/28")]:
        data=lookup(label,VIZ,{"-source":cat,"-c":"294.635918 46.066407","-c.rs":"10","-out.all":"1"})
        assert "#Table" in data and "#ERROR" not in data
        clean=[l for l in data.splitlines() if l.strip() and not l.startswith("#")]
        rows=[l.split("\t") for l in clean if l.strip()[0].isdigit()]
        checks[cat]=dict(radius_arcsec=10,rows=len(rows),
                         sha256=sha256("\n".join(clean).encode()).hexdigest())
        if label=="gvar":
            keys=clean[0].split("\t")
            assert len(rows)==1 and STAR in rows[0]
            checks[cat]["freq_per_day"]=float(rows[0][keys.index("Freq")])
    (HERE/"prior.json").write_text(json.dumps(checks,indent=2)+"\n")
    print(checks)


if __name__=="__main__":
    main()
