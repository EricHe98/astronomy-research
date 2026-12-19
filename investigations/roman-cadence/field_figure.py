"""One row per forwarded object, full positive or additional infrared pass."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from windows import HERE,read,np

INK="#172e44"
GREY="#566678"
LIGHT="#dbe5ec"
GOLD="#a23f1b"
TEAL="#006e74"


def display():
    q=read("ledger")
    r=read("repeat_errors")[["id","all_second","cycle_second","conservative","survives"]]
    q=q.merge(r,how="left",on="id",validate="one_to_one")
    order=[("Known doubles · full long visit",q.positive),
           ("Sent forward by the optical test",q.family_member),
           ("Additional infrared passes",q.long_single&~q.family_member&q.late_screen.eq(True)),
           ("Known double · partial margin",q.type.eq("multimode")&q.late.between(1,647))]
    rows=[]
    for label,mask in order:
        z=q[mask].sort_values("id")
        if len(z):
            rows.append(label)
            rows.extend(z.itertuples())
    return rows


def figure():
    rows=display()
    fits=[a for a in rows if not isinstance(a,str) and np.isfinite(a.late_second_err)]
    lim=1000*max(a.late_second+max(a.late_second_err,a.conservative) for a in fits)
    lim=max(55,5*np.ceil(lim/5)+2)
    total=len(rows)
    fig=plt.figure(figsize=(11,2.55+.306*total),facecolor="white")
    axes=[fig.add_axes([l,.141,w,.739]) for l,w in [(0.035,.308),(.361,.345),(.748,.215)]]
    lab,mag,alias=axes
    for ax in axes:
        ax.set_ylim(total-.45,-.7)
        ax.spines[:].set_visible(False)
        ax.set_yticks([])
        ax.tick_params(axis="x",colors=GREY,length=0,pad=6,labelsize=9)
    lab.set_xlim(0,1)
    lab.set_xticks([])
    mag.set_xlim(-10,lim)
    mag.axvline(0,color=GREY,linewidth=.85)
    mag.set_xticks(np.arange(0,lim,10))
    alias.set_xlim(-3.05,3.05)
    alias.axvline(0,color=GREY,linewidth=1)
    alias.set_xticks([-3,-2,-1,0,1,2,3],["1/1000","1/100","1/10","1","10","100","1000"])
    for ax in (mag,alias):
        ax.set_axisbelow(True)
        ax.grid(axis="x",color=LIGHT,linewidth=.65)
    for ax,label in zip(axes,["OGLE ID      Used      Original test","Second pulse  ·  millimagnitudes","Gain ÷ best daily rival"]):
        ax.set_title(label,color=INK,weight="bold",size=11,loc="left",pad=10)
    for j,a in enumerate(rows):
        if isinstance(a,str):
            for ax in axes:
                ax.axhspan(j-.44,j+.44,color="#e8f1f5",zorder=1)
            lab.text(.015,j,a,color=INK,weight="bold",va="center",fontsize=10)
            continue
        if j%2:
            for ax in axes:
                ax.axhspan(j-.45,j+.45,color="#f6f9fa",zorder=-2)
        n=int(a.late_n)
        passed=a.late_screen==True
        color=TEAL if passed else GREY
        reason=("pass" if passed else "no match" if a.late_status=="no_clean_match" else
                "no frequency" if a.late_status=="no_frequency" else
                "coverage" if n<400 or a.late_hours<16 else "no score" if not np.isfinite(a.late_second_score)
                else "amplitude" if a.late_second_score<4 else "daily rival")
        lab.text(.015,j,a.id[-5:],va="center",color=INK,fontsize=10,fontfamily="monospace")
        lab.text(.40,j,str(n),va="center",ha="right",color=INK,fontsize=10,fontfamily="monospace")
        lab.text(.53,j,reason,va="center",color=color,fontsize=10,weight="bold" if passed else "normal")
        if not np.isfinite(a.late_second_err):
            mag.text(2,j,"No usable estimate",color=GREY,va="center",fontsize=9,style="italic")
            continue
        err=max(a.late_second_err,a.conservative)
        mag.errorbar(1e3*a.late_second,j,xerr=1e3*err,fmt="o",color=color,lw=1.25,
                     capsize=2.8,markersize=5,zorder=3)
        if np.isfinite(a.cycle_second):
            mag.plot(1e3*a.cycle_second,j+.17,"D",mfc="white",mec=GOLD,mew=1.3,ms=4.6,zorder=4)
        if np.isfinite(a.late_max_daily) and a.late_max_daily>0:
            x=-np.log10(a.late_max_daily)
            alias.plot(np.clip(x,-3,3),j,">" if x>3 else "<" if x< -3 else "o",ms=5,color=color)
    fig.text(.035,.966,"Which second rhythms survived the long Roman visit?",color=INK,
             fontsize=18,weight="bold",va="top")
    fig.text(.035,.925,"A pass needs 400 measurements across 16 hours, four error scales and a better fit than all four daily rivals.",
             fontsize=10.2,color=GREY)
    fig.legend(handles=[Line2D([],[],color=TEAL,marker="o",lw=0,label="Original pass"),
        Line2D([],[],color=GREY,marker="o",lw=0,label="Original failure"),
        Line2D([],[],color=GOLD,mfc="white",marker="D",lw=0,label="Fit with 108 pointing offsets")],
        loc="lower left",bbox_to_anchor=(.024,.060),ncol=3,frameon=False,fontsize=10,labelcolor=INK)
    fig.text(.035,.041,"Bars show the larger error scale, including the pointing check where measurable. Each dot is a fit to one star.",
             color=GREY,fontsize=9.5)
    fig.text(.035,.021,"On the right, a ratio above one favours the tested period. This measures relative fit improvement, not significance.",
             color=GREY,fontsize=9.5)
    fig.savefig(HERE/"field-screen.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    figure()
