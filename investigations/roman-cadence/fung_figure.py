"""Show which proposed periods the full time series and the spatial test distinguish."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import AsinhNorm
from sky import N,PIX,FIELD
from windows import np,read,C,HERE
from fung import A,B,CAND

DARK="#172e44"
COLORS=["#006e74","#ae471e"]


def points(ax):
    fixed=read("fung_fixed")
    hist=read("fung_comparisons")
    rows=[(A,"08808  ·  second"),(B,"08872  ·  second"),
          (CAND,"08847  ·  closest clean"),(CAND,"08847  ·  Cao position")]
    ax.set_axisbelow(True)
    ax.grid(axis="x",color="#d9e4e9",lw=.7)
    ax.axvline(0,color="#526779",lw=.9)
    labels=[]
    for i,(star,title) in enumerate(rows):
        if i%2==0:
            ax.axhspan(2*i-.5,2*i+1.5,color="#f2f6f8",zorder=-2)
        for k,visit in enumerate(["late","early"]):
            n=2*i+k
            labels.append(title+"    "+("21 h" if not k else "7 h"))
            for j in range(2):
                if star==CAND:
                    h=hist[hist.id.eq(star)&hist.visit.eq(visit)&hist.alias.eq(0)&
                           hist["style"].eq("ordinary")&hist.model.eq(["catalogue","reported"][j])]
                    s=h[h.cao.eq(True) if i==3 else h.nominal.eq(True)].iloc[0]
                    value,err=s.amplitude,s.amp_scale
                else:
                    alt="ratio" if star==A else "reported"
                    s=fixed[fixed.id.eq(star)&fixed.visit.eq(visit)&fixed.role.eq("target")&
                            fixed.proposal.eq(["ground",alt][j])].iloc[0]
                    value,err=s.second,s.second_err
                ax.errorbar(value*1000,n-.14+j*.28,xerr=err*1000,color=COLORS[j],
                    markersize=6,capsize=2.8,lw=1.3,marker="o" if not j else "s",
                    markerfacecolor="white" if j else COLORS[j],mew=1.5,
                    label=(["Optical trial","Fung interpretation"][j] if n==0 else None))
    ax.set(yticks=np.arange(8),yticklabels=labels,ylim=(7.5,-.5),xlim=(-13,54),
           xlabel="Fitted semiamplitude (millimagnitudes)")
    ax.spines[:].set_visible(False)
    ax.tick_params(axis="y",length=0,pad=14)
    ax.legend(loc="lower left",bbox_to_anchor=(-.02,.99),frameon=False,ncol=2)


def maps(fig):
    fields={}
    changes={}
    where={}
    for date in ("late","early"):
        for tag in ("","ratio_"):
            key=tag+"08808_"+date
            with np.load(C/("maps-"+key+".npz")) as f:
                fields[date]=f["field_image"]
                changes[date,tag]=f["field"][2]
            where[date,tag]=read("locations_"+key).query("model=='field' and clock=='second'").iloc[0]
    maxmap=max(np.nanmax(v[FIELD]) for v in changes.values())
    maxfield=max(np.nanmax(v) for v in fields.values())
    grid=fig.add_gridspec(2,3,left=.105,right=.904,bottom=.088,top=.472,wspace=.11,hspace=.15)
    lim=float(N.max()+PIX/2)
    for j,date in enumerate(["late","early"]):
        for i,plane in enumerate([fields[date],changes[date,""],changes[date,"ratio_"]]):
            ax=fig.add_subplot(grid[j,i])
            if i:
                options=dict(cmap=matplotlib.colormaps["inferno"].with_extremes(bad="#85929a"),vmin=0,vmax=maxmap)
            else:
                options=dict(cmap=matplotlib.colormaps["magma"].with_extremes(bad="#85929a"),
                             norm=AsinhNorm(linear_width=.6,vmin=0,vmax=maxfield))
            im=ax.imshow(plane,origin="lower",interpolation="nearest",extent=(lim,-lim,-lim,lim),**options)
            pos=where[date,"" if i<2 else "ratio_"]
            ax.add_patch(plt.Circle((pos.anchor_e,pos.anchor_n),.17,edgecolor="#38ebdd",facecolor="none",lw=1.35))
            if i:
                for color,width in (("black",3),("white",1.1)):
                    ax.plot(pos.east,pos.north,"+",mew=width,c=color,ms=10)
            if j==0:
                ax.set_title(["08808  ·  Roman field","17.059 cycles/day","16.818 cycles/day"][i],size=11,pad=10)
            ax.set(xlim=(1.64,-1.64),ylim=(-1.64,1.64),xticks=[1,0,-1],yticks=[-1,0,1])
            if i:
                ax.tick_params(labelleft=False)
            else:
                ax.set_ylabel(("21 h  ·  648 scans" if not j else "7 h  ·  216 scans")+"\nNorth (arcsec)")
            if j:
                ax.set_xlabel("East (arcsec)")
            else:
                ax.tick_params(labelbottom=False)
    fig.colorbar(im,cax=fig.add_axes([.917,.116,.013,.322]),label="Variable amplitude (DN/s)")


def draw():
    plt.rcParams.update({"font.size":10,"axes.labelcolor":DARK,"text.color":DARK,
                         "xtick.color":DARK,"ytick.color":DARK,"axes.titlecolor":DARK})
    fig=plt.figure(figsize=(10.7,12.6),facecolor="white")
    fig.text(.045,.956,"Can Roman tell the proposed periods apart?",fontsize=18,weight="bold")
    fig.text(.045,.929,"The top two tests concern a second rhythm. For 08847 the question is which star carries the main pulse.",size=10.4)
    points(fig.add_axes([.316,.649,.642,.233]))
    fig.text(.045,.587,"For 08808 the two proposed pulses differ by almost three cycles between visits.",size=13,weight="bold")
    fig.text(.045,.560,"The bars show time-block error scales with a 4 mmag floor. Compare the two fits within each visit. They use the same data.",size=9.6)
    fig.text(.045,.539,"The ratio 0.7801 implies 16.818 cycles per day if the published optical primary is the longer period.",size=9.6)
    maps(fig)
    fig.text(.045,.034,"Ring = reference star. Cross = peak of changing light. Grey = masked. The two field images share a stretch.",size=9.4)
    fig.text(.045,.016,"The original pixel flags apply. The four maps use the model including field variations and one linear colour scale.",size=9.4)
    fig.savefig(HERE/"period-alternatives.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    draw()
