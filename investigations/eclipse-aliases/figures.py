"""Render scientific figures entirely from the released measurements."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from hardware import geometry
from census import HERE,np,pd
from cutouts import read
from duration import STAR

INK="#142d40"
FADE="#465f70"
BLUE="#006da5"
ORANGE="#b15117"
TEAL="#007565"
LINE="#d9e2e8"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.titlesize":12,
                     "axes.labelcolor":INK,"axes.edgecolor":LINE,"text.color":INK,
                     "xtick.color":FADE,"ytick.color":FADE,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.titleweight":"bold","axes.titlepad":11,
                     "axes.axisbelow":True,"savefig.facecolor":"white"})


def header(fig,title,subtitle,left=.085):
    fig.text(left,.953,title,fontsize=18,weight="bold",va="top")
    fig.text(left,.883,subtitle,color=FADE,fontsize=10.5,va="top")


def finish(fig,name,caption,left=.085):
    fig.text(left,.035,caption,size=9,color=FADE,va="bottom",linespacing=1.5)
    fig.savefig(HERE/(name+".png"),dpi=155)
    plt.close(fig)


def bars(ax,x,y,lo,hi,color,fmt="o",**kw):
    err=np.maximum(0,np.vstack([y-lo,hi-y]))
    return ax.errorbar(x,y,err,fmt=fmt,ms=4.4,color=color,capsize=2,lw=1.,**kw)


def smc():
    fig,axes=plt.subplots(1,2,figsize=(12,6.5),sharex=True,sharey=True)
    fig.subplots_adjust(left=.085,right=.971,bottom=.235,top=.705,wspace=.08)
    header(fig,"A dip every day, or every eight months?",
           "OGLE-SMC-ECL-07689    /    At the right period, the two telescopes should see dips at the same phase.")
    g=read("smc_transits")
    assert len(g)==88 and g.clean.sum()==62
    v=read("fold")
    a=read("physical").query("ogle==@STAR").iloc[0]
    for ax,tag,p,title in zip(axes,"AB",[a.period4,a.current],
                              ["Gaia clock   ·   23 h 50 min between dips","OGLE clock   ·   252 days between dips"]):
        ax.set_title(title,loc="left")
        ax.set(xlim=(-.016,1.016),ylim=(.43,-.19),xlabel="Fraction of the interval between dips")
        ax.grid(axis="y",color=LINE,lw=.75)
        z=v[(v.trial==tag)&(v.band=="I")]
        assert z.lo.notna().all()
        zero=z["median"].median()
        for good in [False,True]:
            q=g[g.clean.eq(good)]
            phase=((q.t-2457000)*2/p)%1
            base=q.g_mag-g.g_mag.median()
            ax.errorbar(phase,base,yerr=q.e,fmt="o",color=ORANGE if good else "#929ca4",
                        mfc=ORANGE if good else "white",capsize=0,ms=4,alpha=.80,lw=.75)
        bars(ax,z.phase,z["median"]-zero,z.lo-zero,z.hi-zero,BLUE,"s")
    axes[0].set_ylabel("Dimming relative to median (mag)")
    fig.legend(handles=[
        Line2D([],[],ls="",marker="s",color=BLUE,label="OGLE I   ·   2,256 measurements"),
        Line2D([],[],ls="",marker="o",color=ORANGE,label="Gaia G   ·   62 strict-quality visits"),
        Line2D([],[],ls="",marker="o",color="#929ca4",mfc="white",label="26 other Gaia visits")],
        loc="center",bbox_to_anchor=(.50,.812),frameon=False,ncols=3,fontsize=10)
    finish(fig,"two-clocks","The catalogues give 1.987 and 504.617 days for a proposed orbit with two dips. Each panel repeats the same data at half that period.\nSquares show seasonal medians with 95% whole-season ranges. Circles show single visits with quoted errors. Phase zero is JD 2457000.")


def field(ax,star,x,r):
    p=x[x.ogle.eq(star)]
    size=12*np.clip(10**(-.22*(p.phot_g_mean_mag.fillna(21)-19)),.25,12)
    ax.scatter(p.east,p.north,s=size,c=FADE,edgecolors="none",alpha=.75)
    ax.scatter([0],[0],marker="o",s=94,facecolor="none",edgecolor=ORANGE,lw=1.7)
    ax.scatter([0],[0],marker="+",s=35,c=ORANGE,lw=1.1)
    ax.set_aspect(1.)
    ax.set(xlim=(r,-r),ylim=(-r,r),xlabel="East offset (arcsec)")
    ax.grid(color=LINE,lw=.45)
    ax.tick_params(labelsize=9)


def crowding():
    fig,axes=plt.subplots(1,3,figsize=(12,5.1))
    fig.subplots_adjust(left=.068,right=.977,bottom=.243,top=.722,wspace=.27)
    header(fig,"What fits inside a space-camera pixel?",
           "Gaia star positions around three targets. Each dashed box is the angular size of one TESS pixel.",.068)
    v=read("new_neighbours")
    p=read("physical").set_index("ogle")
    v["east"]=(v.ra-v.ogle.map(p.ra))*3600*np.cos(np.radians(v.dec))
    v["north"]=(v.dec-v.ogle.map(p.dec))*3600
    x=pd.concat([v,read("fields")],ignore_index=True)
    for ax,star,title in zip(axes,["OGLE-LMC-ECL-40989",STAR,"OGLE-SMC-ECL-01451"],
                             ["LMC 40989   ·   eligible","SMC 07689   ·   rejected","SMC 01451   ·   rejected"]):
        field(ax,star,x,30)
        ax.add_patch(plt.Rectangle((-10.5,-10.5),21,21,fill=False,ls="--",lw=1.3,color=TEAL))
        ax.set_title(title,fontsize=11)
        ax.set_xticks([20,0,-20])
    axes[0].set_ylabel("North offset (arcsec)")
    finish(fig,"fields","Larger dots indicate brighter Gaia DR3 sources. Orange circles mark the targets. The dots show catalogue positions.\nThe 21″ squares are centred for scale. The actual pixel grid changes with camera orientation. All three maps have the same scale.",.068)

def population():
    w=read("windows")
    q=w[w.group.eq("new")&w.area.eq("both")].sort_values("offset")
    fig,ax=plt.subplots(figsize=(11.5,5.65))
    fig.subplots_adjust(left=.083,right=.965,bottom=.25,top=.75)
    header(fig,"Six period conflicts line up with Earth’s rotation",
           "22,232 reserved pairs   /   Each mark counts conflicts in a window 0.0004 cycles per day wide.")
    comp=q[q.offset.ne(0)]
    ax.vlines(comp.freq,0,comp.hits,color="#7a97a7",lw=1.5)
    ax.scatter(comp.freq,comp.hits,color="#5b798c",s=13)
    f=q.loc[q.offset.eq(0),"freq"].iat[0]
    ax.vlines(f,0,6,color=ORANGE,lw=3.5)
    ax.scatter([f],[6],color=ORANGE,s=54,zorder=5)
    ax.axhline(comp.hits.mean(),color=TEAL,ls="--",lw=1.3)
    ax.text(f+.0016,5.93,"6   ·   one cycle per sidereal day",color=ORANGE,va="center",weight="bold")
    ax.scatter([1],[0],s=60,facecolor="white",edgecolor=BLUE,linewidth=1.8,zorder=4)
    ax.annotate("Solar day   ·   0",(1,0),(.983,4.35),ha="center",color=BLUE,
                arrowprops=dict(arrowstyle="->",color=BLUE,shrinkB=6))
    ax.set(xlim=(f-.0515,f+.0515),ylim=(-.23,6.55),ylabel="Number of pairs",
           xlabel="Difference or reflected sum of the two dip frequencies (cycles per day)")
    ax.set_yticks(range(7))
    ax.grid(axis="y",color=LINE,lw=.6)
    finish(fig,"frequency","The 200 neighbouring windows average 0.50 matches (dashed line) and peak at 3. Counts are exact for the selected catalogues.\nThe excess of 5.5 has a 0.59–11.48 range across resampled sky regions. Rank measures how unusual the count is locally.")


def tess():
    w=read("wave")
    w=w[w.extraction.eq("value")]
    stars=read("fields")
    sectors=geometry(read("sectors_pilot"))
    rates=read("pilot_forecast").set_index("ogle").rate
    fig,axes=plt.subplots(2,2,figsize=(12,8),gridspec_kw={"width_ratios":[1.95,1]})
    fig.subplots_adjust(left=.086,right=.98,top=.766,bottom=.165,hspace=.49,wspace=.2)
    header(fig,"Which cycle appears in the space-camera images?",
           "Both stars have a strong brightness cycle. The original test of the pair is inconclusive because a control set failed.")
    for (ax,sky),name in zip(axes,["OGLE-LMC-ECL-40904","OGLE-LMC-ECL-40989"]):
        d=w[w.ogle.eq(name)]
        rate=rates[name]
        for trial,c,offset,label in [("A",BLUE,-.003,"Gaia period"),("B",ORANGE,.003,"OGLE period")]:
            z=d[d.trial.eq(trial)]
            bars(ax,z.phase+offset,100*z.value/rate,100*z.lo/rate,100*z.hi/rate,c,"o" if trial=="A" else "s",label=label)
        ax.set(xlim=(-.01,1.01),ylim=(-19,16),xlabel="Fraction of each proposed orbit",ylabel="Change in flux (%)")
        ax.grid(axis="y",color=LINE,lw=.7)
        ax.set_title(f"{name}   ·   {int(z.sectors.iloc[0])} illuminated sectors",loc="left",fontsize=11)
        field(sky,name,stars,70)
        s=sectors[sectors.ogle.eq(name)&sectors.full_on]
        sky.scatter(s.A_east,s.A_north,marker="x",s=25,c=BLUE,linewidth=1.2)
        sky.set(ylabel="North (arcsec)")
        sky.set_xticks([50,0,-50])
        sky.set_title("Centres of varying light",fontsize=10.5)
        if name.endswith("40989"):
            sky.annotate("Brighter star",(10.89,24.67),(52,48),size=8.5,ha="left",
                         arrowprops=dict(arrowstyle="->",color=FADE,shrinkB=5))
            sky.annotate("Variable",(-57.57,-4.9),(21,-47),size=8.5,
                         arrowprops=dict(arrowstyle="->",color=FADE,shrinkB=6))
    items,labels=axes[0,0].get_legend_handles_labels()
    items+=[Line2D([],[],ls="",marker="x",color=BLUE),Line2D([],[],ls="",marker="o",color=ORANGE,mfc="white")]
    fig.legend(items,labels+["Sector centroid","Catalogue target"],ncols=4,loc="center",frameon=False,
               bbox_to_anchor=(.49,.837))
    finish(fig,"space-camera","Both folds use the same photons. Units are fractions of each star’s estimated TESS rate. Bars span 95% ranges by sector, detector and year.\nMaps show Gaia DR3 sources and the measured positions at the Gaia frequency. Centroid calibration is several arcseconds, larger than the crosses.")


if __name__=="__main__":
    smc()
    population()
    crowding()
    tess()
