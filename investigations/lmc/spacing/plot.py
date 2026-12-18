"""Draw the measured spacing, model sensitivity and both independently fitted eclipse shapes."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from astropy.time import Time
from profiles import HERE,P,wrap,curve,optical,CUTS

INK = "#172E43"
TEAL = "#00796E"
RUST = "#B14523"
PURPLE = "#6E479F"
GRAY = "#506776"
MINUTES = P*1440


def read(name):
    return json.loads((HERE/(name+".json")).read_text())


def decorate(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y",color="#DCE5E9",lw=.8)
    ax.spines[["right","top"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#B4C4CC")
    ax.tick_params(colors=INK,labelsize=9,length=3)


def model(jd,result,key):
    z = result[key][0]
    angle = 2*np.pi*(jd-2458000)/(365.25*z["years"])
    a,b = z["coef"][-2:]
    return MINUTES*(a*np.cos(angle)+b*np.sin(angle)+(z["coef"][-3] if key=="free_offset" else 0.))


def main():
    fits = read("profiles")["I"]
    photo = read("photometry")
    roman = read("roman")["1.5"]
    clock = read("clock")
    optical_data = optical("I")
    t = optical_data[:,0]
    def year(jd):
        return 2000.+(jd-2451545.)/365.25
    plt.rcParams.update({"font.family":"DejaVu Sans","text.color":INK,"axes.labelcolor":INK})
    fig = plt.figure(figsize=(10.6,8.05))
    fig.text(.092,.946,"The interval between eclipses changes",size=20,weight="bold")
    fig.text(.093,.907,"OGLE-LMC-ECL-31706     /     0.9717279-day orbit     /     Positive values mean the secondary is late.",size=10.5,color=GRAY)
    ax = fig.add_axes([.10,.569,.852,.275])
    decorate(ax)
    jd = np.linspace(2455200,2462520,500)
    for key,col,ls in [("nominal",TEAL,"-"),("free_offset",GRAY,"--")]:
        ax.plot(year(jd),model(jd,clock,key),color=col,ls=ls,lw=1.65)
    ax.axhline(0,color="#7D8F98",lw=.85)
    for i,r in enumerate(fits):
        y = r["main"]["D"]*MINUTES
        x = year(r["mid"])
        dates = year(t[np.searchsorted(CUTS,t)==i])
        q = np.array(r["bootstrap"]["quantiles"])[:,2]*MINUTES
        ax.hlines(y,dates.min(),dates.max(),color=INK,lw=2.0)
        ax.errorbar(x,y,yerr=np.array([[y-q[0]],[q[-1]-y]]),color=INK,capsize=4,lw=1.7,
                    marker="o",markersize=6,mec="white")
    point = roman["main"]["D"]*MINUTES
    low,_,high = np.asarray(roman["resampling"]["percentiles"])*MINUTES
    ax.errorbar(year(np.mean(photo["time"])),point,yerr=[[point-low],[high-point]],capsize=4,
                color=RUST,lw=1.6,marker="D",markersize=7,mec="white",zorder=5)
    ax.set(xlim=(2009.5,2030.4),ylim=(-47,48),xticks=np.arange(2010,2031,2),
           yticks=np.arange(-40,41,20),ylabel="Offset from half an orbit (min)")
    ax.legend(handles=[Line2D([],[],ls="none",marker=m,color=c,label=l) for m,c,l in
              [("o",INK,"OGLE I"),("D",RUST,"Roman F146")]]+
              [Line2D([],[],ls=ls,color=c,label=lab) for ls,c,lab in
              [("-",TEAL,"Optical sinusoid"),("--",GRAY,"With free mean")]],
              ncol=4,loc="lower center",bbox_to_anchor=(.5,.99),fontsize=9,frameon=False)
    fig.text(.10,.498,"Horizontal spans cover OGLE observations. Vertical bars show central 95% resampling ranges.",size=9.4,color=GRAY)
    fig.text(.10,.469,"The curves use optical measurements alone. Their divergence illustrates why a precession period is uncertain.",size=9.4,color=GRAY)
    phase = np.asarray(photo["phase"])
    flux = np.asarray(photo["apertures"]["1.5"]["flux"],float)[:,0]
    for j in (0,1):
        ax = fig.add_axes([.10+j*.452,.122,.401,.245])
        decorate(ax)
        x = wrap(phase-.5*j)
        ok = abs(x)<.13
        p = roman["main"]["fits"][j]["params"]
        xx = np.linspace(-.13,.13,400)
        col = TEAL if not j else PURPLE
        ax.axvline(0,color="#8194A0",ls=":",lw=1.4)
        ax.axvline(p[0]*MINUTES,color=col,ls="--",lw=1.)
        ax.scatter(x[ok]*MINUTES,flux[ok],color=col,s=18,alpha=.77,ec="white",lw=.45,zorder=3)
        ax.plot(xx*MINUTES,curve(xx,p),lw=1.8,color=col)
        ax.set(xlim=(-181,181),ylim=(.58,1.07),xticks=[-150,-75,0,75,150],xlabel="Minutes from nominal center")
        if not j:
            ax.set_ylabel("Relative F146 flux")
        ax.set_title(("Primary" if not j else "Secondary")+f"    {p[0]*MINUTES:+.1f} min",color=col,
                     size=12,weight="bold",loc="left",pad=8)
    fig.text(.10,.03,"Separate Roman pointings, 29–30 November 2026. Dotted lines mark catalog phases 0 and 0.5. Dashed lines mark fits.",size=9,color=GRAY)
    fig.savefig(HERE/"spacing.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
