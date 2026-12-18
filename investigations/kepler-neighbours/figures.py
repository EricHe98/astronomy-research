"""Shared sky scales, full sample, both host predictions, including failed tests."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
import numpy as np
from scipy.ndimage import map_coordinates

from census import HERE,WREN
from detect import read
from images import path_for
from jband import cutout,subtract

INK="#162e41"
TEAL="#00746c"
RED="#ae452b"
LIGHT="#e0e7ec"
NAMES={7211141:"827",3756264:"1906",11125613:"1254",12406749:"1752",12459913:"620",6962109:"1134"}
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.edgecolor":LIGHT,
        "axes.labelcolor":INK,"text.color":INK,"xtick.color":INK,"ytick.color":INK,"savefig.facecolor":"white"})


def project(d,x,y,j,side=3.4,order=1):
    a=np.linspace(-side,side,201)
    north,west=np.meshgrid(a,a,indexing="ij")
    dx,dy=np.einsum("ij,jab->iab",np.linalg.inv(j),np.array([-west,north]))
    return map_coordinates(d.astype(float),[y+dy,x+dx],order=order,mode="constant",cval=np.nan)


def roman(k,f):
    with np.load(path_for(dict(kepid=k,file=f))) as z:
        a,dq=z["data"].astype(float),z["dq"]
        e=json.loads(str(z["entry"]))
    j=np.array([[e["xx"],e["xy"]],[e["yx"],e["yy"]]])
    a-=np.nanmedian(a)
    a[(dq&1)!=0]=np.nan
    a[(dq&2)!=0]=np.nan
    v=project(np.arcsinh(a/2),e["x"],e["y"],j,order=0)
    return v,e["utc"][:10]


def field():
    six=read("six").query("rule=='main' and match==True").set_index("kepid")
    f=read("j_fields").set_index("kepid")
    pri=read("positions").query("primary").set_index("kepid")
    jt=read("j_tests").query("source=='Fung' and angle==0 and method=='moffat'").set_index("kepid")
    rm=read("sources").query("rule=='main' and n>=2")
    q=read("quality").set_index(["kepid","file"])
    fig,axes=plt.subplots(6,4,figsize=(10.4,14))
    fig.subplots_adjust(left=.202,right=.988,bottom=.070,top=.901,wspace=.035,hspace=.06)
    fig.text(.022,.966,"Which neighbours also appear in the older sky?",fontsize=19,weight="bold")
    fig.text(.022,.941,"Every panel spans 6.8 arcseconds. North is up and east is left. Rings mark the Roman position.",fontsize=11)
    for i,name in enumerate(["Roman  •  2026","Roman  •  repeat","UKIRT  •  2009","UKIRT  •  star removed"]):
        axes[0,i].set_title(name,fontsize=10.5,pad=9,weight="bold")
    cmap=plt.colormaps["magma"].copy()
    cmap.set_bad("#626e78")
    for i,(k,name) in enumerate(NAMES.items()):
        u=six.loc[k]
        files=rm[(rm.kepid==k)&(abs(rm.sep-u.reported)<=.18)].iloc[0].files.split("+")
        available=[b for b in files if q.loc[(k,b),"edge_pix"]>0]
        im1,date=roman(k,available[0])
        im2,date=roman(k,available[-1])
        a,x,y,j,date,yr,seeing=cutout(f.loc[k],pri.loc[k])
        meta,res,_=subtract(a,x,y,j,seeing)
        raw=project((a-meta["sky"])/meta["std"],meta["x"],meta["y"],j)
        sub=project(res/meta["std"],meta["x"],meta["y"],j)
        z=jt.loc[k]
        for l,(ax,d) in enumerate(zip(axes[i],[im1,im2,np.arcsinh(raw),sub])):
            kw=dict(cmap=cmap,vmin=-.22,vmax=5.6) if l<2 else (
                dict(cmap=cmap,vmin=-1.5,vmax=6.1) if l==2 else dict(cmap="RdBu_r",vmin=-7,vmax=7))
            ax.imshow(d,origin="lower",extent=[3.4,-3.4,-3.4,3.4],interpolation="nearest",**kw)
            ax.set(xticks=[],yticks=[])
            for sp in ax.spines.values():
                sp.set_visible(False)
            ax.add_patch(Circle((u.east,u.north),.48,fill=False,ec="#6cfbea" if l<3 else "#152e41",lw=1.25))
            if k==6962109 and l>=2:
                ax.add_patch(Circle((u.fixed_e,u.fixed_n),.34,fill=False,ls="--",ec="#f8b84d" if l<3 else INK,lw=1.1))
            if l==0:
                ax.plot([2.98,1.98],[-2.96,-2.96],c="white",lw=2)
                ax.text(2.5,-2.69,"1″",color="white",ha="center",fontsize=8)
            if l<2:
                ax.text(.04,.95,available[0 if l==0 else -1].split("_")[2].upper(),color="white",
                        va="top",transform=ax.transAxes,fontsize=8)
        y0=axes[i,0].get_position().y0+axes[i,0].get_position().height*.5
        fig.text(.025,y0+.020,"Kepler-"+name,weight="bold",fontsize=13)
        fig.text(.025,y0-.001,f"{u.sep:.2f}″  •  {int(u.n)} frames",fontsize=10)
        fig.text(.025,y0-.023,"J peak matched" if z.hit else "No J match",color=TEAL if z.hit else RED,weight="bold")
    fig.text(.024,.043,"Grey marks masked Roman pixels. The dashed circle at Kepler-1134 shows the stationary-background prediction.",fontsize=9)
    fig.text(.024,.025,"Common stretch within columns. Red means extra light after subtraction, blue means a deficit. A match cannot identify the transit host.",fontsize=9)
    fig.savefig(HERE/"fields.png",dpi=158)
    plt.close(fig)


def offsets():
    t=read("geometry").query("source=='Fung' and basis=='roman' and model=='comoving'")
    v=read("geometry").query("source=='Fung' and basis=='roman' and model=='fixed'").set_index("kepoi_name")
    fig,axes=plt.subplots(2,5,figsize=(13,6.6))
    fig.subplots_adjust(left=.075,right=.99,bottom=.18,top=.80,wspace=.055,hspace=.10)
    fig.text(.025,.93,"Where could the missing light come from?",fontsize=19,weight="bold")
    fig.text(.025,.88,"Five signals have two-epoch neighbour evidence. The two rows reuse the same Kepler transits.",fontsize=11)
    order=["Kepler-827 b","Kepler-1906 b","Kepler-1254 b","Kepler-1254 c","Kepler-1254 d"]
    for col,r in enumerate(t.set_index("kepler_name").loc[order].itertuples()):
        axes[0,col].set_title(r.Index,fontsize=11,weight="bold",pad=9)
        for row,f in enumerate(["oot","kic"]):
            ax=axes[row,col]
            center=np.array([getattr(r,f+"_e"),getattr(r,f+"_n")])
            lim=getattr(r,f+"_limit")
            ax.add_patch(Circle(center,lim,ec="#617a8d",fc="#e6edf2",lw=1.25))
            for l in [r,v.loc[r.kepoi_name]]:
                vec=np.array([l.secondary_e,l.secondary_n])
                base=np.zeros(2) if row==0 else np.array([r.primary_kic_e,r.primary_kic_n])
                for tag,color in [(0,TEAL),(1,RED)]:
                    a=base+tag*vec
                    b=a-(.5 if row==0 else 0)*vec
                    ax.plot(*np.array([a,b]).T,lw=3,c=color,solid_capstyle="round",alpha=.9)
                    ax.plot(*a,"o",color=color,ms=6,mec="white",mew=.7)
            ax.plot(*center,marker="+",markersize=13,mew=2,color=INK)
            ax.set_aspect("equal")
            ax.set(xlim=(5,-5),ylim=(-5,5),xticks=[4,2,0,-2,-4],yticks=[-4,-2,0,2,4])
            ax.tick_params(labelsize=8,length=2,labelleft=col==0,labelbottom=row==1)
            ax.set_axisbelow(True)
            ax.grid(color=LIGHT,lw=.6)
            if col==0:
                ax.set_ylabel(("From blended light" if row==0 else "From catalogue")+"\nNorth (″)",fontsize=10)
    handles=[Line2D([],[],marker="+",ms=11,mew=2,ls="",c=INK,label="Missing light"),
        Line2D([],[],lw=6,color="#abbdc9",label="Screening allowance"),
        Line2D([],[],lw=3,marker="o",color=TEAL,label="Brighter star"),
        Line2D([],[],lw=3,marker="o",color=RED,label="Neighbour")]
    fig.legend(handles=handles,loc="lower center",ncol=4,bbox_to_anchor=(.5,.045),frameon=False)
    fig.text(.53,.117,"← East (arcsec)",ha="center",fontsize=10)
    fig.text(.5,.018,"Segments allow shifts in the blended centre. The grey circles include the failed Roman calibration floor and are not probability contours.",ha="center",fontsize=9)
    fig.savefig(HERE/"offsets.png",dpi=160)
    plt.close(fig)


if __name__=="__main__":
    field()
    offsets()
