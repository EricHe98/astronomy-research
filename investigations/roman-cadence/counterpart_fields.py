"""Common intensity scales, competing locations and the identification that limits each test."""
from matplotlib.colors import AsinhNorm
from primary_figure import plt,INK,GOOD,OLD,MUTED
from counterpart_maps import coords
from sky import E,N,PIX
from windows import C,HERE,np,read
from counterpart_images import FOUR


def cube(a,v,jump):
    with np.load(C/f"link-{a.id[-5:]}-{v}-{int(jump)}.npz") as z:
        return z["field_image"],z["pointing"],z["field"]


def draw(jump=False):
    cat=read("cross_identifications").set_index("id").loc[FOUR].reset_index()
    figures={(r.id,v):cube(r,v,jump) for r in cat.itertuples() for v in ["late","early"]}
    both=list(figures.values())+[cube(r,v,not jump) for r in cat.itertuples() for v in ["late","early"]]
    flux=np.stack([q[0] for q in both])
    pulse=np.stack([m for q in both for m in q[1:]])
    level=np.nanpercentile(flux,99.9)
    top=np.nanmax(pulse)
    norms=[AsinhNorm(linear_width=level*.02,vmin=0,vmax=level),
           AsinhNorm(linear_width=top*.08,vmin=0,vmax=top)]
    cmaps=[plt.get_cmap(k).copy() for k in ["gray","inferno"]]
    for cm in cmaps:
        cm.set_bad("#8799a6")
    ext=[E.max()+PIX/2,E.min()-PIX/2,N.min()-PIX/2,N.max()+PIX/2]
    records={v:read("counterpart_maps_"+v) for v in ("late","early")}
    tests={v:read("counterpart_displaced_"+v) for v in ("late","early")}
    plt.rcParams.update({"text.color":INK,"font.size":10,"xtick.color":MUTED,"ytick.color":MUTED,"axes.labelcolor":INK})
    fig=plt.figure(figsize=(12.4,11.8),facecolor="white")
    fig.text(.034,.96,"Which point of light carries the older rhythm?",size=18,weight="bold")
    note="Only the jump flag is allowed" if jump else "All flagged pixels excluded"
    fig.text(.034,.929,f"{note}. Bright colours show stronger changes at the OGLE period. Blue-grey marks missing information.",size=10.4)
    width=.158
    step=.171
    left=.146
    for j,label in enumerate(["Field · long","Long · pointing","Long · field","Short · pointing","Short · field"]):
        fig.text(left+step*j+width/2,.889,label,ha="center",size=10.6,weight="bold")
    handles={}
    for i,r in enumerate(cat.itertuples()):
        y=.708-.184*i
        fig.text(.026,y+.124,r.id[-5:],weight="bold",size=13.5)
        fig.text(.026,y+.098,r.source.replace("RLMCV ",""),size=10.4)
        fig.text(.026,y+.069,f"{r.period_h*60:.1f} min",size=10)
        passed=getattr(r,"late_"+("jump" if jump else "strict")+"_passed") and getattr(r,"early_"+("jump" if jump else "strict")+"_passed")
        fig.text(.026,y+.039,"Pass" if passed else "Incomplete",color=GOOD if passed else OLD,size=9.7,weight="bold")
        origin=coords(r,r.ra,r.dec)
        for col,(visit,k) in enumerate([("late",0),("late",1),("late",2),("early",1),("early",2)]):
            ax=fig.add_axes([left+step*col,y,width,width*12.4/11.8])
            norm=int(k>0)
            image=figures[r.id,visit][k]
            handles[norm]=ax.imshow(image,origin="lower",extent=ext,norm=norms[norm],cmap=cmaps[norm],interpolation="nearest")
            obs=records[visit]
            q=obs[(obs.id==r.id)&(obs.jump==jump)]
            u=tests[visit]
            test=u[(u.id==r.id)&(u.jump==jump)].iloc[0]
            if test.available:
                ax.plot(test.east,test.north,marker="s",ms=7,mec="#f3df55",mfc="none",mew=1.3)
            ax.plot(*origin,marker="+",ms=10,color="#51fff4",mew=1.5)
            ax.plot(0,0,marker="o",ms=11,mec="white",mfc="none",mew=1.1)
            if k:
                m=q[q.model==("pointing" if k==1 else "field")].iloc[0]
                ax.plot(m.east,m.north,marker="x",mew=1.45,color="#259dff",ms=6)
                if m.rival_ratio>=.75:
                    ax.plot(m.rival_east,m.rival_north,marker="^",ms=8,mec="white",mfc="none",mew=1.3)
                if not m.passed:
                    ax.text(.05,.055,"Failed",color="white",size=8.2,transform=ax.transAxes,
                            bbox=dict(facecolor="#852f20",edgecolor="none",pad=2.3))
            ax.set(xlim=(1.64,-1.64),ylim=(-1.64,1.64),xticks=[],yticks=[])
            ax.spines[:].set_visible(False)
            if not col:
                ax.plot([1.44,.44],[-1.36,-1.36],color="white",lw=1.8)
                ax.text(.94,-1.22,"1″",ha="center",va="bottom",color="white",size=8.8)
    for key,x,title in [(0,.148,"Median field brightness"),(1,.58,"Fitted pulse semiamplitude")]:
        cax=fig.add_axes([x,.121,.328,.011])
        bar=fig.colorbar(handles[key],cax=cax,orientation="horizontal",extend="max" if not key else "neither")
        end=level if not key else top
        ticks=end*np.array([0,.03,.14,.42,1])
        bar.set_ticks(ticks,labels=[f"{v:.2g}" for v in ticks])
        bar.outline.set_visible(False)
        bar.ax.tick_params(labelsize=8,length=2)
        cax.set_title(title+"  ·  DN/s",fontsize=9.3,loc="left",pad=4)
    fig.text(.033,.064,"North up, east left. The plus marks OGLE, the white ring the long-visit position, the square the displaced test and the blue cross the fitted peak.",size=9.2)
    fig.text(.033,.042,"Triangles mark strong competitors. A failure can also come from unstable positions or a missed displaced signal. All pulse panels share one scale.",size=9.2)
    fig.text(.033,.020,"Pointing fits detector motion. Field also fits shared background changes. These images reuse the catalogue exposures.",size=9.1,color=MUTED)
    fig.savefig(HERE/("counterpart-jump.png" if jump else "counterpart-maps.png"),dpi=165)
    plt.close(fig)


if __name__=="__main__":
    draw()
    draw(True)
