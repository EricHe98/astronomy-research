"""One different-detector forecast and both sets of full-resolution image tests."""
from images import SECOND,cutout_dir
from align import path,ARC
from sky import E,N,PIX,FIELD
from evidence import plt,INK,MUTED,BLUE,OCHRE,AsinhNorm
import matplotlib
from windows import *


def masks():
    rows=[]
    for block in ("early","late"):
        tags="08358_"+block
        im=read("images_"+tags)
        target=read("locations_"+tags).iloc[0]
        with np.load(path(SECOND,block)) as z:
            i=np.flatnonzero(z["role"]=="target").item()
            for a in im.itertuples():
                u,v=np.linalg.inv(json.loads(a.jac))@np.array([target.anchor_e,target.anchor_n])
                col,row=round(a.x+u),round(a.y+v)
                with np.load(cutout_dir(SECOND)/(a.name+".npz")) as patch:
                    dq=int(patch["dq"][row,col])
                j=int(a.step)
                code=z["code"][j,i]
                flag=warn=0
                if code==4:
                    with np.load(C/"patches"/(a.name+".npz")) as p:
                        point=z["sky"][i]+z["shift"][j]
                        d=np.linalg.norm(unit(p["ra_psf"],p["dec_psf"])-point,axis=1)*ARC
                        k=np.argmin(d)
                        assert d[k]<.08
                        flag,warn=p["psf_flags"][k],p["warning_flags"][k]
                        assert flag or warn
                rows.append(dict(visit=block,step=j,col=a.x0+col,row=a.y0+row,dq=dq,code=code,
                                 psf_flags=flag,warning_flags=warn))
    t=pd.DataFrame(rows)
    save(t,"other_flags")
    print(t.groupby(["visit","code","psf_flags","warning_flags"]).size())


def show():
    d=read("other_predictions")
    im=read("images_08358_early")
    im["hours"]=(im.hjd-im.hjd.iloc[0])*24
    allpoints=im[["hours","step"]].merge(d.drop(columns="hours"),how="left",on="step",validate="one_to_one")
    missing=allpoints.observed.isna()
    scores=read("other_performance")
    alias=scores[scores.model.str.startswith("screen")&scores.model.ne("screen")].sort_values("rms").iloc[0]
    fig=plt.figure(figsize=(11.6,11.8),dpi=155)
    fig.text(.075,.957,"Does the second rhythm travel to another detector?",weight="bold",size=20)
    fig.text(.076,.923,"OGLE-LMC-DSCT-08358    ·    Predict 17 November on WFI15 from 29–30 November on WFI14",size=11)
    ax=fig.add_axes([.084,.683,.866,.175])
    for k,color,style,title in [("primary",MUTED,"--","Main pulse alone"),
            (alias.model,OCHRE,":","Best daily rival"),("screen",BLUE,"-","Both pulses")]:
        y=100*allpoints[k]
        se=100*allpoints[k+"_err"]
        ax.fill_between(allpoints.hours,y-se,y+se,color=color,alpha=.14,lw=0)
        ax.plot(allpoints.hours,y,ls=style,lw=1.9,color=color,label=title)
    ax.scatter(allpoints.hours,100*allpoints.observed,s=9,c=INK,alpha=.83,zorder=4,label="Measured light")
    ax.plot(allpoints.loc[missing,"hours"],np.zeros(missing.sum())+.01,"|",color="#a96a9a",
            transform=ax.get_xaxis_transform(),markersize=7,label="Flagged scan")
    ax.set_xlim(-.05,7.)
    ax.set_ylabel("Relative flux change (%)")
    ax.set_xlabel("Hours from the start of the shorter visit")
    ax.legend(loc="lower left",bbox_to_anchor=(-.012,1.02),ncol=5,frameon=False,fontsize=9.3)
    fig.text(.08,.613,"Each line uses the longer visit’s waveform. Only the baseline and slope change. Shaded bands show time-block uncertainty.",size=9.2)
    fig.text(.08,.589,"The 49 flagged measurements leave gaps in the catalogue curve. The images below use all 216 and 648 exposures.",size=9.2)
    data={}
    for row,date in enumerate(["early","late"]):
        key="08358_"+date
        with np.load(C/("maps-"+key+".npz")) as f:
            data[date]=[f["field_image"],f["field"][0],f["field"][2]]
    maxmap=max(np.nanmax(data[k][i][FIELD]) for k in data for i in (1,2))
    maxfield=max(np.nanmax(data[k][0]) for k in data)
    grid=fig.add_gridspec(2,3,left=.084,right=.92,bottom=.107,top=.535,wspace=.10,hspace=.21)
    extent=float(N.max()+PIX/2)
    for j,date in enumerate(data):
        where=read("locations_08358_"+date).query("model=='field'").reset_index(drop=True)
        for i,plane in enumerate(data[date]):
            ax=fig.add_subplot(grid[j,i])
            if i:
                options=dict(cmap=matplotlib.colormaps["inferno"].with_extremes(bad="#87949b"),vmin=0,vmax=maxmap)
            else:
                options=dict(cmap=matplotlib.colormaps["magma"].with_extremes(bad="#87949b"),
                             norm=AsinhNorm(linear_width=.6,vmin=0,vmax=maxfield))
            pic=ax.imshow(plane,origin="lower",interpolation="nearest",
                          extent=(extent,-extent,-extent,extent),**options)
            ax.add_patch(plt.Circle((where.anchor_e[0],where.anchor_n[0]),.17,
                         edgecolor="#40ebd9",facecolor="none",lw=1.6))
            if i:
                w=where.iloc[i-1]
                ax.plot(w.east,w.north,"+",mew=3,c="black",ms=10)
                ax.plot(w.east,w.north,"+",mew=1.4,c="white",ms=10)
            if j==0:
                ax.set_title(["Roman field","1.61-hour changes","1.26-hour changes"][i],size=11,pad=9)
            if i==0:
                ax.set_ylabel(("17 Nov  ·  WFI15" if j==0 else "29–30 Nov  ·  WFI14")+"\nNorth (arcsec)")
            else:
                ax.tick_params(labelleft=False)
            ax.set(xlim=(1.64,-1.64),ylim=(-1.64,1.64),xticks=[1,0,-1],yticks=[-1,0,1])
            if j:
                ax.set_xlabel("East (arcsec)")
            else:
                ax.tick_params(labelbottom=False)
    fig.colorbar(pic,cax=fig.add_axes([.927,.135,.013,.376]),label="Variable amplitude (DN/s)")
    fig.text(.08,.041,"Ring = catalogue source. Cross = peak variation. Grey = masked. The four amplitude panels share a linear scale.",size=9.3)
    fig.text(.08,.021,"Both field images use the same stretch. All panels use the original flags and the fit including field variations.",size=9.3)
    fig.savefig(HERE/"other-detector.png")
    plt.close(fig)


if __name__=="__main__":
    masks()
    show()
