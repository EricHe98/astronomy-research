"""Re-query reordered, shorter MAST position lists at twice the search radius."""
import json
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy import units as u
from astroquery.mast import MastMissions
from preflight import HERE,C,save


def main():
    x=pd.concat([pd.read_csv(HERE/(name+".csv"))[["key","ra","dec"]] for name in ["source_rows","recent"]])
    # Keep every published position, including alternate coordinates.
    x=x.sample(frac=1,random_state=408).reset_index(drop=True)
    obs=[]
    for start in range(0,len(x),8):
        t=x.iloc[start:start+8]
        path=C/("wide-%03d.json"%start)
        if not path.exists():
            q=MastMissions(mission="roman_wfi").query_region(
              coordinates=list(SkyCoord(t.ra,t.dec,unit="deg")),radius=20*u.arcsec,
              exposure_type="WFI_IMAGE",select_cols=["program","detector","optical_element","exposure_start_time"],limit=45000)
            assert len(q)<45000
            path.write_text(json.dumps([{k:str(r[k]) for k in q.colnames} for r in q]))
        obs.extend(json.loads(path.read_text()))
    a=pd.DataFrame(obs).drop_duplicates("fileSetName").sort_values("fileSetName")
    orig=pd.read_csv(HERE/"roman.csv")
    missing=set(orig.fileSetName)-set(a.fileSetName)
    extra=a[~a.fileSetName.isin(orig.fileSetName)]
    print(len(a),"unique products",len(missing),"missing",len(extra),"additional")
    assert not missing
    save(extra,"wide_extra")
    result=dict(positions=len(x),products=len(a),missing=len(missing),extra=len(extra))
    (HERE/"wide.json").write_text(json.dumps(result,indent=2)+"\n")
    if len(extra):
        print(extra[["fileSetName","exposure_start_time"]].head(10).to_string(index=False))


if __name__=="__main__":
    main()
