"""Use one scale for all residual panels, including the off-centre controls."""
from figures import *
from inputs import CACHE
from spatial import R,PITCH,INNER
from secondary import LIMITS
from matplotlib.colors import AsinhNorm, Normalize


def locations():
    style()
    tab = read("locations")
    cases = tab[~tab.jumps & tab.sigma.eq(.10)].sort_values(["ogle","visit"])
    assert len(cases)==5
    arr = []
    for a in cases.itertuples():
        with np.load(CACHE/(a.ogle+"-"+a.visit+"-maps.npz")) as data:
            arr.append([data[k] for k in ["field_0_10","dip_0_10","null_0_10"]])
    cube = np.array(arr)
    top = np.nanpercentile(cube[:,0][:,INNER],99.85)
    vmax = np.nanmax(abs(cube[:,1:][:,:,INNER]))
    norms = [AsinhNorm(linear_width=top*.04,vmin=0,vmax=top),
             AsinhNorm(linear_width=vmax*.07,vmin=-vmax,vmax=vmax)]
    fig = plt.figure(figsize=(12.5,13.5))
    fig.text(.051,.964,"ROMAN    /    FOUR UNNAMED ECLIPSE POSITIONS",size=10,color=NEW,weight="bold")
    fig.text(.05,.922,"Where did the light disappear?",size=22,weight="bold")
    fig.text(.052,.894,"The cross marks the reported position. In the two right-hand maps, red means more light and blue means less.",color=SUB,size=10.7)
    titles = ["Surrounding stars","Outside minus centre","Before minus after, halved"]
    for j,k in enumerate(titles):
        fig.text(.356+.219*j,.847,k,weight="bold",size=10.5,ha="center")
    extent = (R+.5)*PITCH
    for i,a in enumerate(cases.itertuples()):
        base = .689-i*.149
        y = base+.101
        fig.text(.053,y,a.ogle[-5:]+"   /   "+("17 Nov" if a.visit=="early" else "29–30 Nov"),
                 weight="bold",size=11)
        fig.text(.053,y-.024,a.id,size=9.9,color=SUB)
        fig.text(.053,y-.05,f"{a.frames} exposures",size=9.8)
        fig.text(.053,y-.073,f"Peak offset  {a.radius:.2f}″",size=9.8)
        n = tab[tab.visit.eq(a.visit)&tab.ogle.eq(a.ogle)].passed.sum()
        fig.text(.053,y-.098,f"{n}/4 image checks pass",weight="bold",color=NEW if n==4 else OLD,size=9.4)
        for j in range(3):
            ax = fig.add_axes([.277+.219*j,base,.158,.143])
            im = ax.imshow(cube[i,j],origin="lower",extent=(-extent,extent,-extent,extent),
                      norm=norms[int(j>0)],cmap="magma" if j==0 else "RdBu_r",interpolation="nearest")
            ax.set_xlim(-1.35,1.35)
            ax.set_ylim(-1.35,1.35)
            ax.set_axis_off()
            ink = "white" if j==0 else NAVY
            for sign in [-1,1]:
                ax.plot([.14*sign,.28*sign],[0,0],color=ink,lw=.9)
                ax.plot([0,0],[.14*sign,.28*sign],color=ink,lw=.9)
            if j==0:
                ax.plot([-.99,-.49],[-1.10,-1.10],c=NAVY,lw=5)
                ax.plot([-.99,-.49],[-1.10,-1.10],c="white",lw=2)
                ax.text(-.95,-.99,"0.5″",color="white",size=8)
            if i==0 and j<2:
                cax = fig.add_axes([.924,.61-j*.295,.012,.195])
                c = fig.colorbar(im,cax=cax)
                c.set_ticks([0,2,10,round(top)] if j==0 else [-8,-3,-1,0,1,3,8])
                c.ax.set_yticklabels([str(i) for i in ([0,2,10,round(top)] if j==0 else [-8,-3,-1,0,1,3,8])])
                c.ax.minorticks_off()
                c.ax.tick_params(labelsize=8)
                cax.set_title("Field" if j==0 else "Residual",size=8.2,loc="center",pad=8)
    fig.text(.052,.064,"North is up, east is left. Each field spans 2.7″. All residuals use one colour scale. White space at a detector edge means missing sky.",color=SUB,size=9.4)
    fig.text(.052,.04,"F146 count rate in DN/s after local background removal. Strict pixel mask and 0.10″ smoothing shown. The right column tests changes between shoulders.",color=SUB,size=9.1)
    finish(fig,"where")


def problem():
    style()
    v = read("locations")
    v = v[(v.visit=="early")&v.ogle.str.endswith("31931")]
    z = np.load(CACHE/"OGLE-LMC-ECL-31931-early-maps.npz")
    maximum = np.nanmax([np.nanmax(abs(z[f"dip_{j}_{s}"][INNER])) for j in [0,1] for s in [10,15]])
    norm = AsinhNorm(linear_width=maximum*.07,vmin=-maximum,vmax=maximum)
    fig = plt.figure(figsize=(11.6,6.5))
    header(fig,"Limiting case    /    31931    •    17 November","A second patch changes the answer",
           "The central red spot persists. A stronger blue spot appears off centre when we admit pixels flagged for a jump.")
    extent = (R+.5)*PITCH
    for j in [0,1]:
        t = v[(v.jumps==bool(j))&v.sigma.eq(.10)].iloc[0]
        a = fig.add_axes([.09+.414*j,.217,.32,.50])
        a.set_title(["Strict mask","Jump-only flags also allowed"][j],size=11.2)
        im = a.imshow(z[f"dip_{j}_10"],cmap="RdBu_r",norm=norm,interpolation="nearest",
                      origin="lower",extent=(-extent,extent,-extent,extent))
        a.set_xlim(-1.30,1.30)
        a.set_ylim(-1.30,1.30)
        a.set_xticks([-1,0,1],["1″ E","0","1″ W"])
        a.set_yticks([-1,0,1],["1″ S","0","1″ N"])
        a.add_patch(Circle((0,0),.22,ec=NAVY,fill=False,lw=1.5))
        a.add_patch(Circle((-t.peak_e,t.peak_n),.10,ec=GOLD,fill=False,lw=1.8))
        a.text(.5,-.175,f"Strongest change   {t.peak:+.2f} DN/s   ·   {t.radius:.2f}″ from centre",
               ha="center",transform=a.transAxes,weight="bold",size=10)
    cax = fig.add_axes([.877,.23,.016,.47])
    sc = fig.colorbar(im,cax=cax,ticks=[-6,-2,0,2,6],format="%g")
    cax.set_title("DN/s",size=9)
    fig.text(.064,.057,"Black circle marks the catalogue position. Gold marks the strongest change of either sign. White gaps are masked.",size=9.6,color=SUB)
    fig.text(.064,.024,"Both panels use the same 71 images, 0.10″ smoothing and colour scale. Red means fading at the predicted time. Blue means brightening.",size=9,color=SUB)
    finish(fig,"limiting")
    z.close()


def context():
    style()
    images = []
    for k in LIMITS:
        with np.load(CACHE/(k+"-late-maps.npz")) as d:
            images.append(d["context_0"])
    top = np.nanpercentile(np.stack(images),99.8)
    fig = plt.figure(figsize=(10,5.7))
    fig.text(.06,.905,"The two fields behind the timing misses",size=18,weight="bold")
    fig.text(.06,.843,"Roman F146   •   Same exposure time and intensity scale   •   North up, east left",size=10.6,color=SUB)
    width = (R+.5)*PITCH
    for i,k in enumerate(LIMITS):
        a = fig.add_axes([.075+.44*i,.185,.387,.564])
        a.set_axis_off()
        a.set_title(k,size=10.8)
        im = a.imshow(images[i],extent=(-width,width,-width,width),origin="lower",interpolation="nearest",
                      cmap="magma",norm=AsinhNorm(linear_width=.04*top,vmin=0,vmax=top))
        a.add_patch(Circle((0,0),.48,fill=False,edgecolor="white",lw=1))
        a.plot([-1.75,-.75],[-1.75,-1.75],lw=5,c=NAVY)
        a.plot([-1.75,-.75],[-1.75,-1.75],lw=2,c="white")
        a.text(-1.75,-1.57,"1″",color="white",size=9)
    fig.text(.06,.095,"Circles mark the optical positions. Each image shows one frame near the middle of the long visit.",size=10,color=SUB)
    fig.text(.06,.05,"Bright pixels saturate the display at the same level in both panels. White gaps are masked. These images show the crowding.",size=9.3,color=SUB)
    finish(fig,"fields")


if __name__=="__main__":
    locations()
    context()
    problem()
