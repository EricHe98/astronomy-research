"""Why can a displaced control be invisible? Audit native pixels and the resampled area separately."""
from windows import read,save,C,json,pd,np
from sky import E,N
from counterpart_images import FOUR


def run():
    out=[]
    for visit in ("late","early"):
        x=read("counterpart_maps_"+visit)
        q=read("counterpart_displaced_"+visit)
        for key in FOUR:
            short=key[-5:]
            frames=read("images_"+short+"_"+visit)
            target=x[x.id==key].iloc[0]
            rival=q[q.id==key].iloc[0]
            coords=np.array([[target.anchor_e,target.anchor_n],[rival.east,rival.north]])
            flags=[]
            for a in frames.itertuples():
                with np.load(C/("images-"+short)/(a.name+".npz")) as z:
                    native=coords@np.linalg.inv(json.loads(a.jac)).T+[a.x,a.y]
                    ij=np.rint(native).astype(int)
                    assert (ij>=0).all() and (ij<49).all()
                    flags.append(z["dq"][ij[:,1],ij[:,0]])
            for jump in (False,True):
                with np.load(C/f"link-{short}-{visit}-{int(jump)}.npz") as z:
                    used=z["field_used"]
                    np.testing.assert_array_equal(used,z["pointing_used"])
                    for j,role in enumerate(("pulse","alternative")):
                        raw=np.array(flags)[:,j]
                        u,v=coords[j]
                        distance=np.hypot(E-u,N-v)
                        region=distance<.1
                        out.append(dict(id=key,visit=visit,jump=jump,role=role,east=u,north=v,
                            n=len(raw),zero=np.sum(raw==0),jump_only=np.sum(raw==4),
                            other=np.sum((raw!=0)&(raw!=4)),central=used.flat[distance.argmin()],
                            maximum=used[region].max(),cells=region.sum(),
                            sufficient=np.sum(used[region]>=.6*len(raw)),
                            finite_map=np.isfinite(z["field"][region]).sum()))
    data=pd.DataFrame(out)
    save(data,"counterpart_coverage")
    print(data[data.role=="alternative"][["id","visit","jump","n","zero","jump_only","other",
          "central","maximum","sufficient","finite_map"]].to_string(index=False))


if __name__=="__main__":
    run()
