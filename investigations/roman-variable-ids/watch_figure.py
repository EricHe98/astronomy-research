"""Worked example and two-date benchmark for a four-hour observer."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Circle
from matplotlib.ticker import PercentFormatter
from inputs import np, pd, HERE, save
from score import load_series
from lightcurves import calibrated

INK, OLD, NEW, GREY = "#152d45", "#ad4b20", "#006e72", "#485e72"


def example():
    q = pd.read_csv(HERE/"paired_watches.csv")
    a = q[(q.visit=="late") & (q.ogle=="OGLE-LMC-ECL-12356")].iloc[0]
    assert a.old_status=="below cut" and a.new_status=="pass"
    z = load_series("late",a.ogle)
    target, = np.flatnonzero(z["role"]=="target")
    t = z["hjd"]
    # The full-visit normalization is only for plotting a continuous curve.
    # The scored contrasts come from each four-hour watch independently.
    flux, _, _ = calibrated(z, np.ones(len(t),bool))
    f = flux[:,target]
    data = pd.DataFrame(dict(ogle=a.ogle, step=np.arange(len(t)), hjd=t,
                             old_hour=24*(t-a.old_centre), new_hour=24*(t-a.new_centre),
                             relative=f/np.nanmedian(f),
                             formal_sigma=z["err"][:,target]/z["flux"][:,target]*f/np.nanmedian(f)))
    save(data,"example_12356")
    return data, 24*(a.old_centre-a.new_centre)


def plot():
    p,d = example()
    plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":GREY,"ytick.color":GREY,"font.family":"DejaVu Sans"})
    fig = plt.figure(figsize=(12,8.35),facecolor="white")
    fig.text(.058,.937,"What can a four-hour watch catch?",size=23,weight="bold")
    fig.text(.059,.898,"Probable advantage for the updated timetable   /   Roman WFI • Large Magellanic Cloud • November 2026",
             size=12,color=GREY)
    ax = fig.add_axes([.106,.558,.578,.26])
    ax.errorbar(p.new_hour,p.relative,yerr=p.formal_sigma,fmt=".",color=INK,
                ecolor="#94a7b7",elinewidth=.7,ms=3.5,ls="none",zorder=3)
    for c,y,col,label in [(0,1.355,NEW,"Updated watch"),(d,1.165,OLD,"Older watch")]:
        ax.plot([c-2,c+2],[y,y],lw=3,color=col,solid_capstyle="butt")
        ax.vlines([c-2,c+2],y-.033,y+.033,color=col,lw=1.6)
        ax.vlines(c,.265,y,color=col,linestyle="--",lw=1.25)
        ax.text(c,y+.035,label,ha="center",color=col,size=10.5,weight="bold")
    ax.set(xlim=(-5.25,6.16),ylim=(.25,1.52),xticks=np.arange(-5,7),
           yticks=[.4,.6,.8,1.0],ylabel="Relative infrared light",
           xlabel="Hours from the updated prediction")
    ax.grid(axis="y",color="#e6ebef")
    diagram = fig.add_axes([.736,.711,.22,.119],xlim=(0,6),ylim=(0,2.6),aspect="equal")
    diagram.axis("off")
    for i,offset in enumerate([.93,.16,-.93]):
        x = 1+2*i
        diagram.add_patch(Circle((x-offset/2,1.35),.55,color="#f6bc4d",ec="#ac6916"))
        diagram.add_patch(Circle((x+offset/2,1.35),.46,color="#35618a",ec=INK))
        diagram.text(x,.23,["Before","Eclipse","After"][i],ha="center",size=9)
    fig.text(.743,.684,"OGLE-LMC-ECL-12356",size=11,weight="bold")
    fig.text(.743,.652,"The old prediction came\n3 h 21 min later. By then\nthe pair was brightening.\nThis unusually deep dip\nillustrates the test.",
             size=10.6,va="top",linespacing=1.27)
    fig.text(.059,.435,"How often did the middle look fainter than both ends?",size=15,weight="bold")
    ax2 = fig.add_axes([.258,.156,.468,.231], xlim=(-.015,.85),ylim=(-.46,3.55))
    ax2.grid(axis="x",color="#e0e7eb")
    ax2.set_xticks(np.arange(0,.81,.2))
    ax2.xaxis.set_major_formatter(PercentFormatter(1))
    ax2.set_yticks([3,2,1,0],["29–30 Nov    Primary","Either eclipse","17 Nov    Primary","Either eclipse"])
    ax2.tick_params(axis="y",length=0,pad=13)
    ax2.axhline(1.5,color="#d9e3e8",lw=1)
    data = pd.read_csv(HERE/"replay.csv").query("cohort=='all' and method=='hit'")
    for i,(date,kind) in enumerate([("late","primary"),("late","either"),("early","primary"),("early","either")]):
        row = data[(data.visit==date)&(data["mode"]==kind)].iloc[0]
        alt = pd.read_csv(HERE/f"swap_tests_{date}.csv")
        second = alt[(alt.rule=="hit")&(alt.test=="historical_"+kind)].iloc[0]
        for k,c,dy,xx in [("old",OLD,.157,.772),("new",NEW,-.157,.89)]:
            rate = row[k+"_rate"]
            low, high = row[k+"_low"], row[k+"_high"]
            y = 3-i+dy
            ax2.errorbar(rate,y,xerr=[[rate-low],[high-rate]],color=c,fmt="o",ms=7,capsize=3,lw=1.55)
            other = second["other" if k=="old" else "rate"]
            ax2.plot(other,y,"D",ms=5.6,mec=c,mfc="white",mew=1.35)
            fig.text(xx,.156+.231*(3-i+.46)/4.01,f"{row[k+'_hits']} / {row[k+'_n']}",ha="center",
                     color=c,va="center",size=11.5,weight="bold")
    for xx,label,c in [(.772,"Older",OLD),(.89,"Updated",NEW)]:
        fig.text(xx,.394,label,color=c,ha="center",size=11,weight="bold")
    for a in [ax,ax2]:
        for side in ["top","right","left"]:
            a.spines[side].set_visible(False)
        a.spines["bottom"].set_color("#99aabb")
    fig.text(.058,.075,"Dots and counts use the original calibration. Open diamonds allocate comparison stars first. Each watch covers one star.",
             size=10.25,color=GREY)
    fig.text(.058,.047,"Bars give 95% detector resampling ranges within a visit. Two visits to one field cannot measure variation across fields.",
             size=10.25,color=GREY)
    fig.savefig(HERE/"four_hours.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    plot()
