"""Audit the limiting test exposure and the competing centroid, retaining every forecast point."""
from transfer import population,one,curve,forecast,frequencies
from images import PATCH,LEAD
from evidence import plt,INK,MUTED,BLUE,OCHRE
from windows import *
import matplotlib


def flags(b):
    a=read("locations_"+b).iloc[0]
    native=[]
    for r in read("images_"+b).itertuples():
        u,v=np.linalg.inv(json.loads(r.jac))@np.array([a.anchor_e,a.anchor_n])
        j,i=round(u+r.x),round(v+r.y)
        with np.load(PATCH/(r.name+".npz")) as z:
            dq=int(z["dq"][i,j])
        native.append(dict(visit=b,step=r.step,col=r.x0+j,row=r.y0+i,dq=dq,low_qe=bool(dq&8192)))
    return pd.DataFrame(native)


def limits(d,star):
    # Variation of the trained waveform plus uncertainty of the short-visit baseline.
    train,test=curve(LEAD,"late"),curve(LEAD,"early")
    f,g=frequencies(star)
    samples=[forecast(train,test,f,g,skip=k) for k in np.unique(train[-1]//108)]
    hrs=d.t_h.to_numpy()
    basis=np.column_stack([np.ones(len(d)),hrs-hrs.mean()])
    for key in ("primary","screen","coupled"):
        trained=np.std([s[key][1] for s in samples],axis=0)*np.sqrt(len(samples)-1)
        residual=(d.relative-d[key]).to_numpy()
        offsets=[]
        for h in [.5,2.]:
            block=np.floor(hrs/h)
            shift=[]
            for k in np.unique(block):
                keep=block!=k
                delta=np.linalg.lstsq(basis[keep],residual[keep],rcond=1.e-9)[0]
                shift.append(basis@delta)
            offsets.append(np.std(shift,axis=0)*np.sqrt(len(shift)-1))
        d[key+"_error"]=np.hypot(np.maximum(trained,.004*.4*np.log(10)),np.maximum(*offsets))
    save(d[["step","t_h","primary_error","screen_error","coupled_error"]],"forecast_uncertainty")


def show(d):
    fig=plt.figure(figsize=(12,9),dpi=155)
    fig.subplots_adjust(left=.08,right=.95,top=.78,bottom=.113)
    gs=fig.add_gridspec(2,3,height_ratios=[1,1.12],hspace=.62,wspace=.24)
    fig.text(.076,.948,"The shorter visit cannot settle the source",weight="bold",fontsize=22)
    fig.text(.077,.907,"November 17   ·   All 216 measurements   ·   Only the baseline and trend were refitted for the forecasts.",size=11)
    ax=fig.add_subplot(gs[0,:])
    for k,c,ls,title in [("primary",OCHRE,"--","Main pulse alone"),("screen",BLUE,"-","Both rhythms"),("coupled","#773773",":","Both with harmonics and combinations")]:
        ax.fill_between(d.t_h,(d[k]-d[k+"_error"])*100,(d[k]+d[k+"_error"])*100,color=c,alpha=.11,lw=0)
        ax.plot(d.t_h,d[k]*100,c=c,lw=1.85,ls=ls,label=title)
    ax.scatter(d.t_h,d.relative*100,s=8,c=INK,alpha=.8,zorder=4,label="Measured flux")
    ax.set(xlabel="Hours after the start of the visit",ylabel="Relative flux change (%)",xlim=(-.09,7),ylim=(-49,19))
    ax.legend(ncol=4,loc="lower left",bbox_to_anchor=(-.01,1.05),frameon=False,fontsize=9.5)
    r=d.loc[d.relative.idxmin()]
    ax.annotate("A low-efficiency detector pixel coincides with the largest drop",
                (r.t_h,r.relative*100),(.93,-38),arrowprops={"arrowstyle":"->","color":MUTED},color=INK)
    early=np.load(C/"maps-early_jump.npz")
    late=np.load(C/"maps-late_jump.npz")
    title=["Nov 17 • 2.73 hours","Nov 17 • 2.11 hours","Nov 29–30 • 2.11 hours"]
    data=[early["field"][0],early["field"][2],late["field"][2]]
    peak=max(np.nanmax(x[np.hypot(early["E"],early["N"])<1.6]) for x in data)
    for j,im in enumerate(data):
        ax=fig.add_subplot(gs[1,j])
        block="early" if j<2 else "late"
        a=read("locations_"+block+"_jump")
        pos=a[(a.model=="field")&(a.clock==("primary" if j==0 else "second"))].iloc[0]
        bright=read("challenge_"+block).iloc[0]
        radius=early["N"].max()+.105/2
        pic=ax.imshow(im,interpolation="nearest",origin="lower",cmap="inferno",vmin=0,vmax=peak,
                      extent=(radius,-radius,-radius,radius))
        ax.add_patch(plt.Circle((pos.anchor_e,pos.anchor_n),.19,edgecolor="#5cebdc",facecolor="none",lw=1.6))
        ax.add_patch(plt.Circle((bright.rival_east,bright.rival_north),.19,edgecolor="white",facecolor="none",lw=1.2,ls="--"))
        ax.plot(pos.east,pos.north,"+",ms=11,c="black",mew=3)
        ax.plot(pos.east,pos.north,"+",ms=10,c="white",mew=1.7)
        ax.set(xlim=(1.05,-1.05),ylim=(-1.4,.7),xlabel="East offset (arcsec)",xticks=[.75,0,-.75])
        ax.set_title(title[j],loc="center",pad=6,fontsize=11)
        if j==0:
            ax.set_ylabel("North offset (arcsec)")
        else:
            ax.tick_params(labelleft=False)
    cb=fig.add_axes([.934,.117,.012,.251])
    fig.colorbar(pic,cax=cb,label="Amplitude (DN/s)")
    fig.text(.08,.426,"Shading shows time-block uncertainty in the forecast and fitted baseline. The images below admit pixels flagged only for a jump.",size=9.5)
    fig.text(.078,.032,"The cross marks peak variability. At 2.11 hours it switches from the bright neighbour (dashed) to the target (turquoise) between dates.",fontsize=9.5)
    fig.savefig(HERE/"short-visit.png")
    plt.close(fig)


def main():
    star=next(population().query("id==@LEAD").itertuples())
    info,detail=one(star)
    native=pd.concat([flags("early"),flags("late")],ignore_index=True)
    save(native,"target_core")
    q=native.query("visit=='early'").merge(detail,on="step",validate="one_to_one")
    f,g=frequencies(star)
    data=[]
    for label,drop in [("all",np.zeros(len(q),bool)),("omit_low_qe",q.low_qe.to_numpy()),
                       ("strict_core",q.dq.to_numpy()!=0)]:
        z=forecast(curve(LEAD,"late"),curve(LEAD,"early"),f,g,omit=drop)
        for key,(mse,pred) in z.items():
            v=q.relative.to_numpy()[~drop]
            data.append(dict(rule=label,n=len(v),model=key,rms=np.sqrt(mse),
                             median_absolute=np.median(abs(v-pred))))
    a=pd.DataFrame(data)
    save(a,"prediction_sensitivity")
    save(pd.DataFrame([info]),"prediction_summary")
    print(q.loc[q.relative.idxmin()].to_string())
    print(a[a.model.isin(["primary","screen","coupled"])].round(5).to_string(index=False))
    limits(q,star)
    show(q)


if __name__=="__main__":
    main()
