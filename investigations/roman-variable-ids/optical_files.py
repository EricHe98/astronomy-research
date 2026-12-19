"""Retrieve only individual public I-band files for the frozen optical comparison."""
from concurrent.futures import ThreadPoolExecutor
from acquire import targets
from inputs import pd, FILES, OGLE, CACHE, get, read, save
from legacy import URL


def fetch(name):
    try:
        return get("I-"+name+".dat",OGLE+"ecl/phot/I/"+name+".dat")
    except Exception as exc:
        print(name, str(exc)[:150], flush=True)
        return None


def run():
    names = sorted(set(targets("early").ogle)|set(targets("late").ogle))
    assert len(names)==419
    x = read("clock_links")
    absent = x[x.ogle.isin(names) & x.survey_IV.eq("")]
    assert len(absent)==13 and absent.same_id.all() and absent.link_status.eq("linked").all()
    for k in absent.ogle:
        get("III_"+k+".dat", URL+"phot/I/"+k+".dat")
    save(absent[["ogle","field","legacy","shift_arcsec"]],"old_photometry")
    names = [k for k in names if k not in set(absent.ogle)]
    missing = []
    with ThreadPoolExecutor(2) as pool:
        for i,(name,path) in enumerate(zip(names,pool.map(fetch,names)),1):
            if path is None:
                missing.append(name)
            if i%50==0:
                print(i, "of", len(names), flush=True)
    get("ecl_remarks.txt", OGLE+"ecl/remarks.txt")
    files = pd.DataFrame(FILES.values()).sort_values("file")
    save(files[files.file.ne("excluded.csv")],"photometry_sources")
    print("Missing individual files",missing)
    if missing:
        raise RuntimeError("resolve missing photometry before analysis")


if __name__ == "__main__":
    run()
