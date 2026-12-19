"""Independent OGLE I-band variability of the complete unreserved Roman control set."""
from concurrent.futures import ThreadPoolExecutor
import io
from catalogues import CACHE,CLOCKS,FILES,pd,np,read,save,download

IV = "https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/phot/I/"
III = "https://ogle.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/ecl/phot/I/"


def measure(info):
    name,legacy=info
    url=(III if legacy else IV)+name+".dat"
    key=("III_" if legacy else "I-")+name+".dat"
    b=download(key,url)
    y=np.loadtxt(io.BytesIO(b),ndmin=2)
    use=np.isfinite(y[:,:3]).all(axis=1)&(y[:,2]>0)
    t,m,e=y[use,:3].T
    FILES[key]["rows"]=len(y)
    assert len(m)>=2
    w=np.ptp(np.quantile(m,[.1,.9]))
    return dict(ogle=name,survey="III" if legacy else "IV",raw=len(y),valid=len(m),
                start=t.min(),end=t.max(),I_med=np.median(m),I_error=np.median(e),I_width=w)


def main():
    q=read("roman_controls").query("not reserved")
    links=pd.read_csv(io.BytesIO(download("clock_links.csv",CLOCKS+"clock_links.csv")))
    meta=q.merge(links[["ogle","survey_IV","link_status","same_id"]],on="ogle",how="left",validate="one_to_one")
    old=meta.survey_IV.isna()
    assert meta.loc[old,"link_status"].eq("linked").all() and meta.loc[old,"same_id"].eq(True).all()
    assert len(meta)==64
    with ThreadPoolExecutor(2) as pool:
        x=pd.DataFrame(pool.map(measure,zip(meta.ogle,old)))
    out=q.merge(x,on="ogle",validate="one_to_one")
    save(out,"ogle_widths")
    save(pd.DataFrame(FILES.values()).sort_values("file"),"ogle_files")
    print(out.groupby(["positive","survey"]).I_width.describe().round(3))


if __name__=="__main__":
    main()
