"""Show the unsuccessful primary comparison, including an unreliable series and a false alarm."""
from illustrations import plt, np, read, field, finish, header, GREY, NAVY, AMBER, GREEN, BLUE, GRID
from register import path
from roman import choices, light


def compare(ax,q,optical,title):
    col="expected" if optical else "scale"
    good=q.measurable
    x=q[col]
    y=q.upper
    ok=np.isfinite(x+y)
    assert ok[good].all() and x[ok].between(.002,1).all() and y[ok].between(.015,5).all()
    frac=.75 if optical else .5
    assert np.allclose(q.threshold[ok],frac*x[ok])
    below=good&(y<q.threshold)
    grey=ok&~good
    for mask,marker,colr in [(grey,"x","#98A6B0"),(good&~below,"o",BLUE),(below,"D",AMBER)]:
        ax.scatter(x[mask],y[mask],s=23 if marker!="x" else 17,marker=marker,c=colr,
                   linewidths=.9 if marker=="x" else .4,edgecolors=None if marker=="x" else "white",
                   zorder=3,alpha=.9)
    xx=np.geomspace(.002,1,100)
    ax.plot(xx,xx,c=GREY,lw=1.15)
    ax.plot(xx,frac*xx,c=AMBER,lw=1.3,ls="--")
    ax.set(xscale="log",yscale="log",xlim=(.002,1),ylim=(.015,5))
    ax.set_xticks([.003,.01,.03,.1,.3,1],[".003",".01",".03",".1",".3","1"])
    ax.set_yticks([.02,.05,.1,.2,.5,1,2,4],[".02",".05",".1",".2",".5","1","2","4"])
    ax.grid(color=GRID,linewidth=.5)
    ax.minorticks_off()
    ax.set_title(title,pad=9)
    ax.set_xlabel(f"{below.sum()} below cut   ·   {good.sum()}/{len(q)} testable   ·   {(~ok).sum()} missing",fontsize=9)


def plot():
    x=read("joint").query("primary")
    g=read("gaia").query("positive")
    o=read("positive_roman").query("positive")
    r=read("roman").query("visit=='late' and rule=='nearest'")
    rc=r[r.name.isin(x.name)]
    ro=r[r.name.isin(o.name)]
    assert (len(x),len(g),len(rc),len(ro))==(51,53,51,34)
    f=plt.figure(figsize=(13.4,11.1))
    header(f,"Inconclusive   /   Can two telescopes rule out the old prediction?",
           "Most stars lack a usable test in both bands. Even known binaries can show little variation during the long infrared visit.")
    grid=f.add_gridspec(1,4,left=.065,right=.965,bottom=.615,top=.815,wspace=.22)
    for j,(q,title) in enumerate(zip([x,g,rc,ro],["Gaia   ·   candidates","Gaia   ·   known binaries",
                                               "Roman   ·   candidates","Roman   ·   known binaries"])):
        a=f.add_subplot(grid[0,j])
        compare(a,q,j<2,title)
        if j==0:
            a.set_ylabel("Upper width estimate (mag)")
        else:
            a.tick_params(labelleft=False)
    f.text(.065,.86,"Across   Predicted G width at the new times for Gaia. Full G width or catalogue I depth for Roman. Both axes use log scales in magnitudes.",fontsize=9.7)
    f.text(.065,.549,"Solid   Equal width          Dashed   Screening cut (75% in G, 50% in F146)          Orange   Below cut          Blue   Above cut          ×   Unusable estimate",fontsize=9.4,fontweight="bold")
    f.text(.065,.506,"Three tests in the Roman field",fontsize=14,fontweight="bold")
    f.text(.065,.48,"Each point is one infrared exposure relative to that visit’s median. Higher is brighter. Bars show the catalogue flux error only.",fontsize=10,color=GREY)
    cases=[("4657953055443733760","Only joint flag"),("4658171823884493184","Unreliable Gaia G"),
           ("OGLE-LMC-ECL-47782","Known binary")]
    grid=f.add_gridspec(3,3,left=.055,right=.965,top=.424,bottom=.103,
                       width_ratios=[1.25,1.75,4.4],wspace=.17,hspace=.36)
    for i,(k,label) in enumerate(cases):
        p=f.add_subplot(grid[i,0])
        field(p,k)
        p.set_xlabel(k,fontsize=8,labelpad=3)
        p.set_title(label,fontsize=9.7,pad=4)
        for j,v in enumerate(["early","late"]):
            name=k if k.startswith("OGLE") else "DR3_"+k
            with np.load(path(v,name)) as h:
                u=choices(h)["nearest"]
                assert u>=0
                y=light(h)[0][:,u]
                y=y-np.nanmedian(y)
                m=np.isfinite(y)
                t=(h["bjd"]-h["bjd"][0])*24
                err=(2.5/np.log(10))*h["err"][m,u]/h["flux"][m,u]
            assert (y[m]+err).max()<.24 and (y[m]-err).min()>-.14
            a=f.add_subplot(grid[i,j+1])
            a.axhline(0,color=GREY,lw=.9,ls="--")
            a.errorbar(t[m],y[m],yerr=err,fmt=".",ms=3.1,alpha=.78,elinewidth=.6,c=GREEN)
            a.set(xlim=(-.14,7.12 if j==0 else 21.45),ylim=(.24,-.14),yticks=[-.1,0,.1,.2])
            a.grid(axis="y",color=GRID,lw=.55)
            if not i:
                a.set_title(["17 November   ·   6.9 hours","29–30 November   ·   21.2 hours"][j],pad=6)
            if not j:
                a.set_ylabel("Δ mag",fontsize=9)
            if i==2:
                a.set_xlabel("Hours since first exposure",fontsize=9)
    f.text(.065,.032,"Roman F146, 2026   ·   North up, east left. The bottom binary falls below the long-visit cut but varies strongly in the earlier visit. The visits are scaled separately.",color=GREY,fontsize=9.5)
    finish(f,"widths")


if __name__=="__main__":
    plot()
