"""Extract both complete Roman date sequences, centred on the selected long position."""
import argparse
import time
from concurrent.futures import ThreadPoolExecutor,as_completed
from images import patch,visits,cutout_dir,label_for
from windows import read,save,np,pd,json

FOUR=["OGLE-LMC-DSCT-"+k for k in ("08525","08589","08670","08888")]


def fetch(job):
    for attempt in range(3):
        try:
            patch(job)
            return
        except Exception:
            if attempt==2:
                raise
            time.sleep(5*(attempt+1))


def extract(visit,workers,targets):
    g=read("guide").set_index("id")
    v=visits()
    frames={}
    jobs=[]
    for key in targets:
        a=g.loc[key]
        folder=cutout_dir(key)
        folder.mkdir(parents=True,exist_ok=True)
        f=v[(v.date==visit)&(v.sca==a[visit+"_det"])].sort_values("step")
        assert len(f)==(648 if visit=="late" else 216)
        frames[key]=f
        jobs.extend((t,a.late_ra,a.late_dec,folder) for t in f.itertuples()
                    if not (folder/(t.fileSetName+".npz")).exists())
    jobs.sort(key=lambda j:j[0].step)
    failed=[]
    print(visit,"remaining",len(jobs),flush=True)
    with ThreadPoolExecutor(workers) as pool:
        futures={pool.submit(fetch,j):j[0].fileSetName for j in jobs}
        for i,task in enumerate(as_completed(futures),1):
            if task.exception() is not None:
                failed.append(futures[task])
                print("incomplete",failed[-1],type(task.exception()).__name__,flush=True)
            if i%100==0:
                print(visit,i,flush=True)
    if failed:
        raise RuntimeError(f"{len(failed)} incomplete cutouts. Rerun to resume.")
    for key,f in frames.items():
        data=[]
        for name in f.fileSetName:
            with np.load(cutout_dir(key)/(name+".npz")) as z:
                a=json.loads(str(z["meta"]))
                assert name==a["name"]
                data.append(a)
        save(pd.DataFrame(data).drop(columns="transferred"),"images_"+label_for(visit,key))
        print(key,visit,len(data),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("visit",choices=["late","early"])
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--targets",nargs="+",choices=FOUR,default=FOUR)
    args=parser.parse_args()
    extract(args.visit,args.workers,args.targets)
