"""Show Roman and ACS pixels on the same tangent plane. Resampling is for display only."""
import json

import astropy.units as u
from astropy.coordinates import SkyCoord
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import map_coordinates

from acs_photometry import LEDGER, OUT, POS, load
from guided_test import GUIDED
from registration import image, invert

axis = np.linspace(-1.57,1.57,239)
east,north = np.meshgrid(axis[::-1],axis)
sky = np.column_stack([east.ravel(),north.ravel()])


def sample(img,xy):
    use = np.isfinite(img)
    weight = map_coordinates(use.astype(float),xy.T[::-1],order=1)
    z = map_coordinates(np.where(use,img,0),xy.T[::-1],order=1)
    return np.divide(z,weight,out=np.full_like(z,np.nan),where=weight>.6).reshape(east.shape)


def hst(row,shift):
    d,_,wcs,start,_ = load(row)
    coord = SkyCoord(*POS,unit="deg").spherical_offsets_by((sky[:,0]+shift[0])*u.arcsec,
                                                         (sky[:,1]+shift[1])*u.arcsec)
    xy = np.column_stack(wcs.world_to_pixel_values(coord.ra.deg,coord.dec.deg))-start
    return sample(d,xy)


def roman():
    frames = json.loads((OUT/"guided_frames.json").read_text())["frames"]
    rows = json.loads((OUT/"mask_registration.json").read_text())["guided"]
    cube = []
    for f,r in zip(frames,rows,strict=True):
        if f["dataset"]!=r["dataset"]:
            raise ValueError("Wrong pointing")
        if not r["exclusions"]:
            xy = invert(f,sky+r["offset"])
            cube.append(sample(image(f,GUIDED),xy))
    return np.nanmedian(cube,axis=0)


def main():
    ap = json.loads((OUT/"acs_measurements.json").read_text())
    test = json.loads((OUT/"optical_checks.json").read_text())
    acs = json.loads(LEDGER.read_text())
    may = json.loads((OUT/"acs_may.json").read_text())[0]
    frames = [roman(),hst(acs[0],ap["i"]["astrometry"]["offset_arcsec"]),
              hst(acs[1],ap["v"]["astrometry"]["offset_arcsec"]),
              hst(may,test["may"]["summary"]["astrometry"]["offset_arcsec"])]
    names = ["Roman  ·  F146","Hubble  ·  F814W","Hubble  ·  F606W","Hubble  ·  F606W"]
    dates = ["29–30 Sep 2026","2 Apr 2025","2 Apr 2025","8 May 2025"]
    fig,axes = plt.subplots(1,4,figsize=(14,5.25))
    fig.subplots_adjust(left=.045,right=.99,top=.708,bottom=.17,wspace=.07)
    fig.text(.042,.925,"Which star brightened in 2011?",fontsize=19,weight="bold",color="#182e44")
    fig.text(.042,.854,"Three peaks recur across telescopes. One bright feature appears only in the April F606W image.",
             fontsize=12,color="#36536b")
    cmap = plt.get_cmap("magma").copy()
    cmap.set_bad("#686f76")
    for i,(ax,d,title,date) in enumerate(zip(axes,frames,names,dates)):
        norm = np.arcsinh((d-.95)/.45) if i==0 else np.arcsinh(d/.17)
        ax.imshow(norm,cmap=cmap,origin="lower",extent=(1.575,-1.575,-1.575,1.575),
                  vmin=-.28,vmax=4.3 if i==0 else 5.5)
        ax.set_xticks([1,0,-1])
        ax.set_yticks([-1,0,1])
        if i!=0:
            ax.set_yticklabels([])
        ax.tick_params(labelsize=9,length=2,color="#516075")
        ax.set_title(title+"\n"+date,fontsize=11,pad=8,color="#182e44")
        ax.plot(0,0,marker="+",color="white",ms=10,mew=1)
        for key in ("A","B","C"):
            x,y = test["matches"][key]["roman_median"]
            ax.add_patch(plt.Circle((x,y),.14,color="#70eff2",fill=False,lw=1))
            ax.text(x+.21,y+.06,key,ha="center",va="center",color="#83faff",weight="bold",fontsize=10)
        if i>=2:
            x,y = test["may"]["tests"]["extra"]["april_position"]
            ax.annotate("",(x,y-.10),(x-.14,y-.53),arrowprops=dict(arrowstyle="->",lw=1.4,color="white"))
    axes[0].set_ylabel("North offset (arcsec)",fontsize=10)
    fig.text(.51,.091,"East offset (arcsec)",fontsize=10,ha="center")
    fig.text(.042,.035,"The cross marks the reported event position. Gray pixels are masked. The two F606W panels use the same brightness scale.",
             fontsize=10,color="#36536b")
    fig.savefig(OUT/"moa274_field.png",dpi=160)


if __name__=="__main__":
    main()
