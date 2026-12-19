"""Additional Roman exposures outside 1018. Metadata only, at the frozen long positions."""
from astropy.coordinates import SkyCoord
import astropy.units as u
from counterpart_images import FOUR
from windows import read,save,np,pd,unit,MastMissions,C,CUT,json,sha256
from align import ARC


def query(a):
    name=C/("other-windows-"+a.id[-5:]+".json")
    if not name.exists():
        q=MastMissions(mission="roman_wfi").query_criteria(
            coordinates=SkyCoord(a.late_ra,a.late_dec,unit="deg"),radius=.5*u.arcsec,
            exposure_type="WFI_IMAGE",limit=99000,
            select_cols=["program","detector","optical_element","productLevel","exposure_start_time"])
        assert 864<=len(q)<99000
        name.write_text(json.dumps([{k:str(r[k]) for k in q.colnames} for r in q]))
    x=pd.DataFrame(json.loads(name.read_text()))
    x=x[x.exposure_start_time<=CUT].sort_values("fileSetName").reset_index(drop=True)
    assert x.fileSetName.is_unique and x.program.eq("1018").sum()==864
    x["id"]=a.id
    x["sca"]=x.detector.str[-2:].astype(int)
    x["l4"]=x.productLevel.str.split(", ").apply(lambda parts:"4" in parts)
    sky=unit(a.late_ra,a.late_dec)
    edges=[]
    for polygon in x.s_region:
        coords=np.fromstring(polygon.removeprefix("POLYGON ICRS "),sep=" ").reshape(4,2)
        p=unit(*coords.T)
        norm=np.cross(p,np.roll(p,-1,axis=0))
        norm/=np.linalg.norm(norm,axis=1)[:,None]
        norm*=np.sign(norm@p.mean(axis=0))[:,None]
        edges.append(ARC*np.arcsin((norm@sky).min()))
    x["edge"]=edges
    x["eligible"]=x.l4&x.edge.gt(5)
    return x


def inventory():
    g=read("guide").set_index("id").loc[FOUR].reset_index()
    return pd.concat([query(a) for a in g.itertuples()],ignore_index=True)


def run():
    x=inventory()
    entries=[]
    for (key,p,band),q in x.groupby(["id","program","optical_element"]):
        records=q[["fileSetName","s_region","productLevel","exposure_start_time"]].to_csv(
                index=False,lineterminator="\n").encode()
        good=q[q.eligible]
        entries.append(dict(id=key,program=p,band=band,n=len(q),l4=q.l4.sum(),usable=len(good),
             scas=good.sca.nunique(),start=good.exposure_start_time.min(),end=good.exposure_start_time.max(),
             sha256=sha256(records).hexdigest()))
    save(pd.DataFrame(entries),"additional_windows")
    z=x[x.program.ne("1018")&x.optical_element.eq("F146")].copy()
    start=pd.to_datetime(z.exposure_start_time,format="ISO8601")
    z["date"]=start.dt.date
    z["hjd_proxy"]=start.astype("datetime64[ns]").astype("int64")/8.64e13+2440587.5
    save(z[["id","program","sca","date","fileSetName","exposure_start_time","productLevel","edge","eligible"]],"additional_frames")
    print(z.groupby(["id","program"]).eligible.agg(["size","sum"]).to_string())
    print(z[z.eligible].groupby(["id","date","sca"]).hjd_proxy.agg(["size",lambda q:round(np.ptp(q)*24,2)]).to_string()[:2300])


if __name__=="__main__":
    run()
