"""Compare the original and repeat assignments, including both model-sensitive cases."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from windows import HERE,read,np

INK="#17334a"
GOOD="#007770"
EARLY="#315b99"
OLD="#a44522"
MUTED="#54667b"


def figure():
    q=read("guide").query("lost_repeat").sort_values(["both","id"],ascending=[False,True])
    prev=read("primary_checks").query("role=='initial'").set_index("id")
    assert len(q)==len(prev)==23
    plt.rcParams.update({"text.color":INK,"axes.labelcolor":INK,"xtick.color":MUTED,"font.size":10})
    fig=plt.figure(figsize=(11.6,10.9),facecolor="white")
    fig.text(.042,.953,"Which star is pulsing?  ·  23 first matches worth checking",weight="bold",size=18)
    fig.text(.042,.915,"Of 157 known variables observed twice, 117 gave a clear position both times. These are the 23 our first long-visit match missed.",size=10)
    ax=fig.add_axes([.042,.135,.918,.705])
    ax.set(xlim=(-78,137),ylim=(len(q)-.45,-.55),yticks=[],xticks=np.arange(0,121,20))
    ax.spines[:].set_visible(False)
    for x in np.arange(0,121,20):
        ax.axvline(x,color="#aec0c8" if x==0 else "#dce5ea",lw=.85)
    for x,h in [(-77,"OGLE ID"),(-59,"Detector¹"),(-36,"First choice"),(0,"Main pulse  ·  semiamplitude in millimagnitudes")]:
        ax.text(x,1.014,h,transform=ax.get_xaxis_transform(),weight="bold",size=10.4)
    for j,v in enumerate(q.itertuples()):
        if not v.both or j%2==0:
            ax.axhspan(j-.5,j+.5,color="#fdefdf" if not v.both else "#f1f6f7",zorder=-5,lw=0)
        old=prev.loc[v.id]
        ax.text(-77,j,v.id[-5:],va="center",family="monospace",size=10.3)
        ax.text(-59,j,f"{int(v.late_det):02d} / {int(v.early_det):02d}",va="center",family="monospace",
                weight="bold" if v.changed_detector else "normal",color=INK if v.changed_detector else MUTED)
        exists=old.status=="fit"
        ax.text(-36,j,"Other" if exists else "None",va="center",size=9.6,color=OLD if exists else MUTED)
        for y,a,e,c,marker in [(j-.17,v.late_primary,v.error,GOOD,"o"),
                                (j+.17,v.early_primary,v.early_primary_err,EARLY,"D"),
                                (j,old.all_primary,old.error,OLD,"s")]:
            if np.isfinite(a):
                assert -23.9<(a-e)*1000 and (a+e)*1000<137
                ax.errorbar(a*1000,y,xerr=e*1000,fmt=marker,color=c,lw=1.25,capsize=2.5,
                    ms=4.8,mew=1.1,mfc="white" if c==EARLY else c)
    handles=[Line2D([],[],color=c,marker=s,ms=6,mfc="white" if c==EARLY else c,lw=1.3)
             for c,s in [(OLD,"s"),(GOOD,"o"),(EARLY,"D")]]
    fig.legend(handles,["First choice, long visit","Pulse position, long visit","Pulse position, short visit"],
               ncol=3,loc="upper left",bbox_to_anchor=(.032,.903),frameon=False,columnspacing=3.1)
    fig.text(.042,.081,"The two shaded rows at the bottom are inconclusive. Their periods nearly repeat with Roman’s pointing pattern.",size=10.3,weight="bold")
    fig.text(.042,.053,"Bars include time-block and comparison scatter. Long-visit bars also allow 108 pointing offsets and the change in the fitted pulse.",size=9.5,color=MUTED)
    fig.text(.042,.029,"¹ Long / short detector. Bold means a change. None means no clean entry within 0.35″ on the first long image. Each row is one star.",size=9.5,color=MUTED)
    fig.savefig(HERE/"primary-positions.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    figure()
