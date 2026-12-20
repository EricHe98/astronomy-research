"""Reconcile bulk retrieval against DataLink, then produce the local transit caches.

No ground periods or DR4 model fits are read here. The comparison is a format
check on the same photons, never another observation.
"""
import argparse
from hashlib import sha256
import io
import requests
import bulk3
import bulk4
from epochs import plan,load,DTYPES,FIELDS,correction
from census import HERE,CACHE,pd,np,save,SOURCES


def audit_ids(r):
    first,second=list(plan(r))[:2]
    return [first,second[:4]]


def pieces4(keys=None):
    parts=[]
    if keys is None:
        records=pd.read_csv(HERE/"bulk4_files.csv",dtype={"sources":str}).set_index(["file","group"])
    for rec in bulk4.entries():
        if keys is not None and not keys.intersection(rec.sources.split()):
            continue
        f=bulk4.locate(rec)
        raw=f.read_bytes()
        q=pd.read_csv(io.BytesIO(raw),dtype=DTYPES)
        assert set(q.source_id)==set(rec.sources.split())
        if keys is None:
            row=records.loc[(rec.file,rec.group)]
            assert row.sha256==sha256(raw).hexdigest() and row.rows==len(q)
            assert rec.footer_sha256==row.footer_sha256
        parts.append(q)
    d=pd.concat(parts,ignore_index=True)
    return d if keys is None else d[d.source_id.isin(keys)]


def verify(r,d,session):
    rows=[]
    for batch in audit_ids(r):
        ref,h=load(r,batch,session)
        sub=d[d.source_id.isin(batch)]
        p=sub.merge(ref,on=["source_id","transit_id"],how="outer",validate="one_to_one",indicator=True)
        assert len(p)==len(ref) and p._merge.eq("both").all()
        for k in FIELDS[r][2:]:
            row=dict(release=r,ids=" ".join(batch),transits=len(p),column=k,datalink_sha256=h)
            if k=="rejected_by_photometry":
                # This DataLink summary flag is absent from the raw DR3 bulk catalogue.
                row.update(test="DataLink counts only",true_count=int(p[k].sum()),
                           true_with_valid_G=int((p[k]&p.g_transit_mag_x.notna()).sum()))
            else:
                x,y=p[k+"_x"],p[k+"_y"]
                assert x.isna().equals(y.isna())
                if r==4 and k in ("g_flux","g_flux_error","g_mag"):
                    x1,y1=x.astype("float32"),y.astype("float32")
                    row.update(test="archive float32",max_delta=abs(x-y).max())
                elif k in ("g_transit_time","g_transit_flux","g_transit_flux_error","g_transit_mag","g_obs_time"):
                    # Source strings in DataLink and bulk can round the last bit differently.
                    scale=np.spacing(np.maximum(1.,np.maximum(abs(x.fillna(0)),abs(y.fillna(0)))))
                    assert (abs(x-y).le(4*scale)|x.isna()).all()
                    row.update(test="at most 4 ulps",max_delta=abs(x-y).max(),mismatches=0)
                    rows.append(row)
                    continue
                else:
                    x1,y1=x,y
                    row.update(test="exact")
                fail=(~(x1.eq(y1)|x1.isna())).sum()
                assert not fail,(k,fail)
                row.update(mismatches=fail)
            rows.append(row)
    return rows


def all_data(r):
    d=pd.read_parquet(CACHE/f"dr{r}.parquet")
    assert set(d.source_id)==set(sum(list(plan(r)),[]))
    assert d.transit_id.str.fullmatch("[0-9]+").all()
    assert not d.duplicated(["source_id","transit_id"]).any()
    return d.sort_values(["source_id","transit_id"]).reset_index(drop=True)


def assemble(test):
    records=[]
    counts=[]
    with requests.Session() as session:
        for r in [3,4]:
            if test:
                ids=set(sum(audit_ids(r),[]))
                if r==3:
                    parts=[bulk3.acquire(job)[0] for job in bulk3.entries() if ids.intersection(job[2])]
                    d=pd.concat(parts,ignore_index=True)
                    d=d[d.source_id.isin(ids)]
                else:
                    d=pieces4(ids)
            else:
                if r==4:
                    pieces4().to_parquet(CACHE/"dr4.parquet",index=False)
                d=all_data(r)
                expected=pd.read_csv(HERE/f"bulk{r}_files.csv").rows.sum()
                assert len(d)==expected
                for k,v in d.groupby("source_id",sort=True):
                    raw=v.to_csv(index=False,lineterminator="\n",float_format="%.17g").encode()
                    counts.append(dict(release=r,id=k,n=len(v),sha256=sha256(raw).hexdigest()))
            records.extend(verify(r,d,session))
            print(r,d.source_id.nunique(),len(d),flush=True)
    correction()
    save(pd.DataFrame([r for r in SOURCES if r["file"]=="renorm.zip"]),"correction_source")
    save(pd.DataFrame(records),"delivery_check")
    if not test:
        save(pd.DataFrame(counts),"transit_counts")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--test",action="store_true",help="Only the initial 20 stars per release")
    assemble(p.parse_args().test)
