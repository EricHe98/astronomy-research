"""Physical explanation and comparison of a fixed half-period with measured eclipse locations."""
from figures import *
from secondary import LIMITS
from ground import load,group_median
from inputs import CACHE


def bins():
    q = read("secondary_test")
    s = read("all_pairs")
    rows = []
    for name in LIMITS:
        m = q[q.ogle.eq(name)].iloc[0]
        level = s[s.ogle.eq(name)].I.iloc[0]
        _,obs = load(name)
        jd,mag,_ = obs.T
        phase = ((jd-float(m.epoch))/float(m.period))%1
        flux = 10**(-.4*(mag-level))
        years,ix = np.unique(np.floor((jd-2455378.5)/365.25),return_inverse=True)
        rng = np.random.default_rng(int(name[-5:]))
        weights = rng.multinomial(len(years),np.ones(len(years))/len(years),size=2000)
        for n in range(200):
            use = np.floor(phase*200)==n
            if use.sum()<5 or len(np.unique(ix[use]))<3:
                continue
            medians = group_median(flux[use],ix[use],weights)
            if np.isfinite(medians).sum()<1900:
                continue
            value = np.median(flux[use])
            low,high = np.nanquantile(medians,[.025,.975])
            rows.append(dict(ogle=name,n=use.sum(),phase=(n+.5)/200,relative=value,
                             lower=min(value,low),upper=max(value,high)))
    y = pd.DataFrame(rows)
    save(y,"optical_bins")
    return y


def geometry(ax):
    ax.set_xlim(0,10)
    ax.set_ylim(0,2)
    ax.set_aspect("equal")
    ax.axis("off")
    for x,sign,txt in [(1,1,"First eclipse"),(5,0,"Both visible"),(9,-1,"Second eclipse")]:
        d = 1.03 if not sign else .21
        parts = [(x-d/2,.425,GOLD),(x+d/2,.315,"#3F779A")]
        for a,r,c in (parts if sign>=0 else parts[::-1]):
            ax.add_patch(Circle((a,1.2),r,color=c,ec=PAPER,lw=1.3))
        ax.text(x,.29,txt,ha="center",va="center",size=9,weight="bold")
    for a,b in [(1.74,4.0),(6,8.26)]:
        ax.annotate("",(b,1.2),(a,1.2),arrowprops={"arrowstyle":"->","color":SUB,"lw":1.2})


def make():
    style()
    q = pd.read_csv(HERE/"secondary_test.csv")
    s = pd.read_csv(HERE/"all_pairs.csv")
    fig = plt.figure(figsize=(12.6,9.1))
    header(fig,"The two largest timing misses    /    orbital geometry",
           "The second eclipse can come early or late",
           "In a stretched orbit, the stars change speed. The two eclipses need not be half an orbit apart.")
    ax = fig.add_axes([.064,.66,.50,.17])
    geometry(ax)
    fig.text(.602,.780,"The view from Earth",weight="bold",size=11)
    fig.text(.602,.747,"The stars cross twice. The sketches show\nwhich star is in front. Their relative sizes\nand colours are illustrative.",va="top",color=SUB,linespacing=1.38)
    r = bins()
    for j,name in enumerate(LIMITS):
        m = q[q.ogle.eq(name)].iloc[0]
        event = s[s.ogle.eq(name)].iloc[0]
        t = r[(r.ogle==name)&r.phase.between(.32,.73)]
        pos = [.095,.407-j*.249,.575,.169]
        ax = fig.add_axes(pos)
        ax.axvspan(.5-2/24/m.period,.5+2/24/m.period,color="#F9E9DD")
        ax.axvline(.5,color=OLD,lw=1.4,ls="--")
        ax.axvspan(m.sec_low,m.sec_high,color="#BFDAD5")
        ax.axvline(m.sec_phase,color=NEW,lw=1.45)
        ax.errorbar(t.phase,t.relative,yerr=[t.relative-t.lower,t.upper-t.relative],ms=3.6,
                    color=NAVY,ecolor="#617889",elinewidth=1,fmt="o",capsize=1.8,lw=0)
        span = event.dur_h/48/m.period
        ax.plot([m.roman_phase-span,m.roman_phase+span],[.573,.573],color=NEW,lw=3.5,solid_capstyle="round")
        ax.scatter([m.roman_phase],[.573],marker="D",s=46,facecolor=NEW,edgecolor="white",zorder=5)
        ax.set_xlim(.32,.73)
        ax.set_ylim(.53,1.095)
        ax.set_yticks([.6,.8,1],["60%","80%","100%"])
        ax.set_xticks([.35,.40,.45,.5,.55,.60,.65,.70])
        ax.set_xticklabels([f"{v:.2f}" for v in ax.get_xticks()] if j else [])
        ax.grid(axis="y",lw=.6,color=LINE)
        ax.set_ylabel("Optical light")
        ax.set_title(f"{name}    /    {m.period:.2f} days per orbit",size=11.3,pad=9)
        fig.text(.708,pos[1]+.128,f"{abs(m.new_either_h):.1f} hours "+("late" if m.new_either_h>0 else "early"),
                 size=14.3,weight="bold",color=OLD)
        fig.text(.708,pos[1]+.095,"relative to half an orbit",color=SUB,size=10)
        fig.text(.708,pos[1]+.048,f"{abs(m.sec_hours)*60:.0f} minutes "+("late" if m.sec_hours>0 else "early"),
                 size=13,weight="bold",color=NEW)
        fig.text(.708,pos[1]+.016,"relative to the optical dip",color=SUB,size=10)
    fig.text(.383,.093,"Fraction of an orbit since the predicted first eclipse",ha="center",color=SUB,size=10.3)
    fig.text(.06,.052,"Dots show OGLE I-band medians and 95% season ranges. Orange marks the four-hour watch. Green marks the optical fit and its model range.",size=9,color=SUB)
    fig.text(.06,.022,"Green diamonds below the curves mark the Roman times. Horizontal bars give search widths. Timing errors are unknown. Sources   OGLE and Cao et al.",size=9,color=SUB)
    finish(fig,"secondaries")


if __name__=="__main__":
    make()
