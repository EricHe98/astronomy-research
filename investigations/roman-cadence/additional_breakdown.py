"""Explain the failed extra-epoch forecasts with all programmes retained. No revised selection."""
import io
import asdf
from additional_forecast import measure
from counterpart_images import FOUR
from align import Field,visits
from windows import C,read,save,np,pd


def programme(key):
    raw=(C/"additional_headers"/(key+".yaml")).read_bytes()
    with asdf.open(io.BytesIO(raw),lazy_load=True,memmap=False,lazy_tree=True) as data:
        return str(data["roman"]["meta"]["program"]["title"])


def run():
    frames=read("additional_times")
    descriptions={k:programme(d.name.iloc[0]) for k,d in frames.groupby("program")}
    series=read("additional_series").query("role=='pulse'")
    v=visits().query("date=='late' and step==0").set_index("sca")
    g=read("guide").set_index("id").loc[FOUR].reset_index()
    rows=[]
    field=[]
    for a in g.itertuples():
        t=frames[frames.id==a.id].sort_values("hjd").reset_index(drop=True)
        t["fileSetName"]=t.name
        z,meta=measure(a.id,t,Field(v.loc[a.late_det]),a)
        c=z["role"]=="control"
        y=pd.DataFrame(z["mag"][:,c],columns=z["row"][c])
        diff=y-y.groupby([t.program,t.sca]).transform("mean")
        for k,label in descriptions.items():
            u=t.program==k
            q=series[(series.id==a.id)&(series.program==k)]
            m=meta[u]
            # Like the forecast, remove one mean per programme and detector. One
            # usable point on a detector supplies no residual degrees of freedom.
            valid=diff[u].notna().sum()
            if u.any():
                groups=y[u].notna().groupby(t.sca[u]).any().sum()
            else:
                groups=valid*0
            df=valid-groups
            scatter=np.sqrt((diff[u]**2).sum()/df.where(df>0))
            for key in valid.index:
                field.append(dict(id=a.id,program=k,row=key,n=valid[key],dof=df[key],rms=scatter[key]))
            rows.append(dict(id=a.id,program=k,title=label,available=u.sum(),used=len(q),
                     dates=q.date.nunique(),detectors=q.sca.nunique(),matched=m.ncal.median(),
                     zp=m.zp.median(),null=np.sum(q.measured**2),prediction=np.sum((q.measured-q.centred)**2),
                     leverage=np.sum(q.centred**2),dot=np.sum(q.centred*q.measured),
                     rms=np.sqrt(np.mean((q.measured-q.centred)**2)),controls=scatter.notna().sum(),
                     control_median=scatter.median(),control_p90=scatter.quantile(.9)))
    out=pd.DataFrame(rows)
    save(out,"additional_programmes")
    save(pd.DataFrame(field),"additional_field_scatter")
    print(out[out.available>0][["id","program","available","used","zp","leverage","rms","controls",
                                "control_median","control_p90"]].round(4).to_string(index=False))


if __name__=="__main__":
    run()
