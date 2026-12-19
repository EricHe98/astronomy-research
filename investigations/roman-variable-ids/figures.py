"""Figures made solely from the frozen watch and clock ledgers."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from inputs import HERE, np,pd,read,save

NAVY = "#142C42"
SUB = "#516879"
OLD = "#B75125"
NEW = "#00796E"
LINE = "#D6E0E3"
SKY = "#E6F4F0"
GOLD = "#E0A33F"
PAPER = "#FFFFFF"


def style():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"text.color":NAVY,
        "axes.labelcolor":SUB,"xtick.color":SUB,"ytick.color":SUB,"axes.edgecolor":LINE,
        "axes.spines.top":False,"axes.spines.right":False,"xtick.major.size":0,"ytick.major.size":0,
        "axes.titleweight":"bold","axes.titlelocation":"left","figure.facecolor":PAPER,
        "axes.facecolor":PAPER,"savefig.facecolor":PAPER,"axes.unicode_minus":True})


def finish(fig,name):
    fig.savefig(HERE/(name+".png"),dpi=155,metadata={"Software":"Matplotlib"})
    plt.close(fig)


def header(fig,tag,label,sub):
    fig.text(.059,.952,tag.upper(),color=NEW,size=10,weight="bold")
    fig.text(.058,.893,label,size=21,weight="bold")
    fig.text(.060,.852,sub,color=SUB,size=11.4)


def intervals():
    x = read("clock_pairs")
    y = read("alternating_watches")
    rng = np.random.default_rng(1018)
    ix = rng.integers(0,18,(10000,18))
    rows = []
    for name,q in [("primary",x),("either",y)]:
        for k in ["old","new"]:
            h = q.groupby("det")[[k+"_watch",k+"_hit"]].sum().reindex(range(1,19),fill_value=0).to_numpy()
            n,m = h.sum(axis=0)
            a,b = h[ix].sum(axis=1).T
            lo,hi = np.quantile(b/a,[.025,.975])
            rows.append(dict(schedule=name,table=k,scheduled=n,hits=m,rate=m/n,low=lo,high=hi))
    frame = pd.DataFrame(rows)
    save(frame,"watch_rates")
    return frame


def overview():
    style()
    fig = plt.figure(figsize=(12.6,9))
    header(fig,"Roman    /    Large Magellanic Cloud    •    29–30 November 2026",
           "Which timetable caught more eclipses?",
           "Two editions of the same survey tell us when to look. We checked for a reported dip within two hours of each prediction.")
    fig.text(.06,.783,"A    How often a four-hour watch caught a dip",size=13,weight="bold")
    ax = fig.add_axes([.217,.542,.398,.197])
    ax.set_xlim(0,76)
    ax.set_ylim(-.55,3.6)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xticks([0,20,40,60],["0%","20%","40%","60%"])
    ax.grid(axis="x",c=LINE,lw=.7)
    ax.set_axisbelow(True)
    for a,y in zip(intervals().itertuples(),[3,2.2,.75,-.05]):
        c = OLD if a.table=="old" else NEW
        ax.barh(y,100*a.rate,color=c,height=.47)
        ax.plot([100*a.low,100*a.high],[y,y],lw=1.4,color=NAVY,marker="|",ms=8)
        ax.text(100*a.high+1.6,y,f"{a.hits}/{a.scheduled}",va="center",fontsize=10,weight="bold")
    for y,label in [(2.6,"Primary only"),(.35,"Either half-cycle")]:
        ax.text(-2.6,y,label,ha="right",va="center",size=10.6,weight="bold")
    fig.text(.653,.727,"●  OGLE-III  ·  2011",weight="bold",color=OLD,size=11.5)
    fig.text(.653,.687,"●  Updated OGLE  ·  2025 release",weight="bold",color=NEW,size=11.5)
    fig.text(.653,.641,"Same 478 systems. Each timetable picks\nits own watches inside the Roman visit.",size=10.3,linespacing=1.48,va="top")
    fig.text(.653,.565,"Lines show 95% detector resampling ranges.\nBoth tests use the same night.",size=9.5,color=SUB,linespacing=1.45,va="top")
    fig.text(.06,.439,"B    How close was the nearest predicted half-cycle?",size=13,weight="bold")
    fig.text(.060,.402,"Only the 60 systems with a reported dip are shown here. Each column connects the two predictions for one star.",color=SUB,size=10.5)
    ax = fig.add_axes([.143,.126,.792,.235])
    u = read("clock_pairs")
    q = u[u.id.ne("")].copy()
    for k in ["old","new"]:
        q[k] = q[k+"_either_h"].astype(float).abs()*60
    q = q.sort_values("old").reset_index(drop=True)
    i = np.arange(len(q))
    ax.set_xlim(-1,60)
    ax.set_yscale("symlog",linthresh=12,base=10)
    ax.set_ylim(0,2300)
    ax.axhspan(0,120,color=SKY,zorder=-2)
    ax.set_yticks([0,15,60,120,360,1440],["0","15 min","1 h","2 h","6 h","24 h"])
    ax.set_xticks([])
    ax.grid(axis="y",lw=.75,color=LINE,zorder=-1)
    ax.axhline(120,color=NEW,linewidth=.9,ls="--")
    ax.vlines(i,q.old,q.new,color="#8599A2",lw=.85)
    ax.scatter(i,q.old,s=28,facecolors=PAPER,edgecolors=OLD,linewidths=1.45,zorder=3)
    ax.scatter(i,q.new,s=22,color=NEW,zorder=4)
    for k,offset in [("13272",(-64,-8)),("13314",(-60,4))]:
        j = int(q.index[q.ogle.str.endswith(k)][0])
        ax.annotate(k,(j,q.new.iloc[j]),xytext=offset,textcoords="offset points",
                    arrowprops=dict(color=NEW,arrowstyle="-"),color=NEW,size=9,weight="bold")
    ax.text(.013,.91,"Median miss    81 min  →  15 min",transform=ax.transAxes,weight="bold",va="top",size=11)
    fig.text(.143,.083,"Ordered by the older timetable’s error. The shaded band is within two hours. Spacing on the vertical scale changes above 12 min.",size=9.2,color=SUB)
    fig.text(.06,.031,"Optical data   Graczyk et al. and Głowacki et al.   •   Roman events   Cao and collaborators, SkyDex   •   Each test uses the strongest listed dip.",size=9.1,color=SUB)
    finish(fig,"timetables")


def watches():
    style()
    q = pd.read_csv(HERE/"watches.csv")
    fig = plt.figure(figsize=(13.6,8.6))
    header(fig,"Full schedule    /    410 watches on 384 systems",
           "A dip at the predicted time, or somewhere else?",
           "Each row is one scheduled watch. A missing dot means the event catalogue has no positional match for that system.")
    for j,(k,title) in enumerate([("primary","Primary"),("minus","Quarter orbit before"),
                                 ("plus","Quarter orbit after"),("half","Half an orbit later")]):
        a = q[q.phase.eq(k)].sort_values("predicted")
        x0 = .069+j*.238
        ax = fig.add_axes([x0,.201,.203,.521])
        ax.set_xlim(-17,17)
        ax.set_ylim(110,-1)
        ax.axvspan(-2,2,facecolor=SKY,zorder=0)
        ax.axvline(0,color=NEW,lw=.7,zorder=1)
        ax.hlines(np.arange(len(a)),-2,2,lw=1.2,color="#9BBFB3")
        for g,c in [(a.hit,NEW),(~a.hit,OLD)]:
            ax.scatter(a.loc[g,"delta_h"],np.flatnonzero(g),s=15,c=c,edgecolors="white",lw=.25,zorder=4)
        ax.set_xticks([-12,-6,0,6,12],["−12","−6","0","+6","+12"])
        ax.set_yticks([0,24,49,74,99],["1","25","50","75","100"] if not j else [""]*5)
        ax.grid(axis="y",color=LINE,lw=.65)
        if j==0:
            ax.set_ylabel("Watches in time order",labelpad=9)
        fig.text(x0,.781,title,size=11.4,weight="bold")
        fig.text(x0,.746,f"{a.hit.sum()} inside  ·  {a.id.isna().sum()} absent  ·  {len(a)} total",size=9.1,color=SUB)
    fig.text(.50,.132,"Hours between the predicted centre and the reported dip   ·   later is positive",size=11,ha="center")
    fig.text(.071,.072,"●  Inside the watch",color=NEW,weight="bold")
    fig.text(.254,.072,"●  Elsewhere that night",color=OLD,weight="bold")
    fig.text(.476,.072,"Green lines mark the four-hour watches. The last panel is a separate diagnostic.",size=9.5,color=SUB)
    fig.text(.071,.026,"OGLE-IV collection and Roman program 1018. Event centres from Cao and collaborators. A star with a blank row could still have dimmed.",size=9,color=SUB)
    finish(fig,"watches")


if __name__=="__main__":
    overview()
    watches()
