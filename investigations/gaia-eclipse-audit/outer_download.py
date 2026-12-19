"""Disjoint source acquisition for the prespecified processing replication."""
import argparse
from catalogues import read,save,np,pd,CACHE
from dr3_download import batch
from gaia_download import one


def get(release):
    old=release=="dr3"
    q=read("outer_links")
    assert len(q)==440
    assert not q.source_id.isin(read("targets").source_id).any()
    assert not q.dr4.dropna().isin(read("links").dr4.dropna()).any()
    if old:
        key="source_id"
        size=6
    else:
        q=q[q.status=="retrieve"]
        key="dr4"
        size=4
    q=q.sort_values(key)
    files=[]
    frames=[]
    for seq,indices in enumerate(np.array_split(np.arange(len(q)),int(np.ceil(len(q)/size)))):
        g=q.iloc[indices]
        if old:
            d,name,digest=batch(g.source_id.tolist())
        else:
            d,name,digest=one(g)
        for a in g.itertuples():
            files.append(dict(source_id=a.source_id,dr4=a.dr4,batch=name,sha256=digest,
                              n=int((d.source_id==getattr(a,key)).sum())))
        frames.append(d)
        if seq%15==0:
            print(release,len(files),"of",len(q),flush=True)
    save(pd.DataFrame(files),"outer_files_"+release)
    t=pd.concat(frames,ignore_index=True).rename(columns={"source_id":key})
    assert not t.duplicated([key,"transit_id"]).any()
    print(release,len(t),"transits",flush=True)
    return t


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("release",choices=["dr3","dr4","both"])
    a=p.parse_args()
    for name in ["dr3","dr4"] if a.release=="both" else [a.release]:
        get(name)
