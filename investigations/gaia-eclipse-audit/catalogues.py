"""Pre-selection metadata only. No epoch photometry or Roman outcomes."""
from pathlib import Path
from hashlib import sha256
import io
import time
import requests
import pandas as pd
import numpy as np

HERE = Path(__file__).resolve().parent
CACHE = HERE.parents[1]/"data/cache/gaia-eclipse-audit"
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
RAW = "https://raw.githubusercontent.com/"
CLOCKS = RAW+"EricHe98/roman-m13g/a1f78190e6963b3effae3997360d98ceee5b5a1d/investigations/roman-variable-ids/"
CAO = RAW+"macrogrants/skydex/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/findings/code/roman-lmc-short-period-variable-candidates/"
BOX = "s.ra BETWEEN 79.30 AND 81.26 AND s.dec BETWEEN -70.05 AND -69.06"
SOURCE = ("s.source_id,s.ra,s.dec,s.phot_g_mean_mag,s.bp_rp,s.pmra,s.pmdec,"
          "s.parallax,s.parallax_error,s.ipd_frac_multi_peak,s.ruwe")
EB = ("e.frequency,e.frequency_error,e.global_ranking,e.model_type,e.reference_time,"
      "e.derived_primary_ecl_phase,e.derived_primary_ecl_depth,e.derived_primary_ecl_duration,"
      "e.derived_secondary_ecl_phase,e.derived_secondary_ecl_depth,e.derived_secondary_ecl_duration,"
      "e.geom_model_cosine_half_period_amplitude,e.reduced_chi2")
QUERY = (
    f"SELECT {SOURCE},c.best_class_name,c.best_class_score,rr.pf,rr.p1_o,{EB},"
    "st.frequency AS short_freq,ms.frequency1 AS ms_freq "
    "FROM gaiadr3.gaia_source AS s "
    "JOIN gaiadr3.vari_classifier_result AS c ON s.source_id=c.source_id "
    "LEFT JOIN gaiadr3.vari_eclipsing_binary AS e ON s.source_id=e.source_id "
    "LEFT JOIN gaiadr3.vari_rrlyrae AS rr ON s.source_id=rr.source_id "
    "LEFT JOIN gaiadr3.vari_short_timescale AS st ON s.source_id=st.source_id "
    "LEFT JOIN gaiadr3.vari_ms_oscillator AS ms ON s.source_id=ms.source_id "
    f"WHERE {BOX} AND c.best_class_name='ECL'")
FILES = {}


def save(x,name):
    x.to_csv(HERE/(name+".csv"),index=False,float_format="%.15g",lineterminator="\n")


def read(name):
    return pd.read_csv(HERE/(name+".csv"),dtype={"source_id":str,"dr4":str,"dr3_source_id":str})


def download(name,url,params=None):
    CACHE.mkdir(parents=True,exist_ok=True)
    f = CACHE/name
    if not f.exists():
        for i in range(4):
            try:
                r = requests.get(url,params=params,timeout=(15,150))
                r.raise_for_status()
                if r.content.lstrip().startswith(b"<") or not r.content.strip():
                    raise ValueError(r.text[:240])
                tmp = f.with_suffix(".part")
                tmp.write_bytes(r.content)
                tmp.replace(f)
                break
            except (requests.RequestException,ValueError) as exc:
                print(i,name,str(exc)[:150],flush=True)
                if i==3:
                    raise
                time.sleep(3*(i+1))
    raw = f.read_bytes()
    fingerprint = b"\n".join(sorted(raw.splitlines())) if params else raw
    FILES[name] = dict(file=name,source=url,query=params["QUERY"] if params else "",
                      rows=len(raw.splitlines())-1,sha256=sha256(fingerprint).hexdigest())
    return raw


def tap(name,query):
    params = dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",MAXREC=100000,QUERY=query)
    raw = download(name,TAP,params)
    x = pd.read_csv(io.BytesIO(raw),dtype={"source_id":str,"dr3_source_id":str,"dr4":str})
    assert len(x)<100000
    return x


def main():
    x = tap("class_ECL.csv",QUERY).sort_values("source_id")
    assert len(x)==2029 and x.source_id.is_unique and x.source_id.str.fullmatch("[0-9]{18,19}").all()
    x["period"] = x.pf.fillna(x.p1_o).fillna(1/x.frequency).fillna(1/x.short_freq).fillna(1/x.ms_freq)
    x["in_period"] = x.period.gt(4/1440)&x.period.lt(17/24)
    print(len(x),"ECL",x.in_period.sum(),"period range",flush=True)
    print(x[x.in_period].groupby("model_type",dropna=False).size(),flush=True)
    save(x,"gaia_box")
    for file in ["external","forecasts","paired_watches"]:
        download(file+".csv",CLOCKS+file+".csv")
    download("summary_xmatch_catalogs.csv",CAO+"summary_xmatch_catalogs.csv")
    save(pd.DataFrame(FILES.values()),"catalogue_inputs")


if __name__=="__main__":
    main()
