"""Independent J-band search with two treatments of the primary's wings."""
import re
import warnings
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS,FITSFixedWarning
from scipy.ndimage import maximum_filter,map_coordinates
from scipy.optimize import least_squares

from census import HERE,write
from exofop import JDIR
from detect import read,FWHM


def mad(x):
    return 1.4826*np.nanmedian(abs(x-np.nanmedian(x)))


def cutout(row,star):
    d,h=fits.getdata(JDIR/f"{int(row.fid)}.fits",header=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",FITSFixedWarning)
        w=WCS(h)
    day=re.search(r"w(\d{4})(\d\d)(\d\d)",h["PROV0001"]).groups()
    date="-".join(day)
    yr=Time(date).jyear
    c=np.cos(np.deg2rad(star.dec))
    ra=star.RA_ICRS+(yr-2016)*star.pmRA_adopted/3.6e6/c
    dec=star.DE_ICRS+(yr-2016)*star.pmDE_adopted/3.6e6
    x,y=w.world_to_pixel_values(ra,dec)
    x,y=float(x),float(y)
    r,b=w.pixel_to_world_values([x,x+1,x],[y,y,y+1])
    j=3600*np.array([(r[1:]-r[0])*c,b[1:]-b[0]])
    x0,y0=round(x)-36,round(y)-36
    a=d[y0:y0+73,x0:x0+73].astype(float)
    if a.shape!=(73,73):
        raise ValueError("Missing central field")
    return a,x-x0,y-y0,j,date,yr,h["SEEING"]


def subtract(a,x,y,j,seeing):
    Y,X=np.indices(a.shape)
    r=np.hypot(X-x,Y-y)
    m=np.isfinite(a)&(r<13)
    sky=np.nanmedian(a[r>22])
    std=mad(a[r>22])
    high=np.nanmax(a[r<3])-sky
    if not (std>0 and high>0):
        raise ValueError("Cannot locate primary")
    z=(a[m]-sky)/high
    u,v=X[m]-x,Y[m]-y

    def model(p,xp,yp):
        dx,dy,s,t,c,b,h,f=p
        l,r=(xp-dx)/s,(yp-dy)/t
        return h*(1+(l*l+r*r+2*c*l*r)*(2**(1/b)-1))**(-b)+f

    start=[0,0,np.clip(seeing/2,1,4),np.clip(seeing/2,1,4),0,3,1,0]
    fit=least_squares(lambda p:model(p,u,v)-z,start,loss="soft_l1",f_scale=max(std/high,.01),
        bounds=([-3,-3,.65,.65,-.65,1.1,.1,-.1],[3,3,6,6,.65,10,3,.1]),max_nfev=160)
    fx,fy=x+fit.x[0],y+fit.x[1]
    residual=a-sky-high*model(fit.x,X-x,Y-y)
    flip=a-map_coordinates(a,[2*fy-Y,2*fx-X],order=1,mode="constant",cval=np.nan)
    return dict(x=fx,y=fy,shift=np.hypot(*(j@fit.x[:2])),sky=sky,std=std,
                fit_ok=fit.success,wx=fit.x[2]*2,wy=fit.x[3]*2,beta=fit.x[5]),residual,flip


def search(a,x,y,j,noise,method):
    Y,X=np.indices(a.shape)
    scale=np.sqrt(abs(np.linalg.det(j)))
    r=np.hypot(X-x,Y-y)
    good=np.isfinite(a)
    candidates=(r*scale>=.70)&(r*scale<=3.4)&good&(a==maximum_filter(np.where(good,a,-np.inf),3))
    for iy,ix in zip(*np.where(candidates)):
        R=np.hypot(X-ix,Y-iy)
        ann=(abs(r-r[iy,ix])<1.6)&good&(R>4)
        if ann.sum()<25:
            continue
        med=np.median(a[ann])
        sig=max(mad(a[ann]),noise)
        amp=a[iy,ix]-med
        if amp<3*sig:
            continue
        m=(R<=5)&good
        u,v,z=X[m]-ix,Y[m]-iy,(a[m]-med)/amp

        def fun(p):
            i,l,w,h,c,s,t=p
            return h*np.exp(-.5*((u-i)**2+(v-l)**2)/w**2)+c+s*u+t*v-z

        f=least_squares(fun,[0,0,1.7,1,0,0,0],bounds=([-2,-2,.4,0,-2,-1,-1],[2,2,5,4,2,1,1]),
                        loss="soft_l1",f_scale=max(.08,sig/amp),max_nfev=100)
        east,north=j@np.array([ix+f.x[0]-x,iy+f.x[1]-y])
        width=f.x[2]*FWHM*scale
        yield dict(method=method,east=east,north=north,sep=np.hypot(east,north),px=ix,py=iy,
                   width=width,contrast=amp/sig,peak=amp,scatter=sig,
                   accepted=(amp>=5*sig and .5<=width<=1.5 and f.success))


def main():
    files=read("ukirt_files")
    pri=read("positions").query("primary").set_index("kepid")
    peaks,fields,cat=[],[],[]
    for row in files.itertuples():
        key=dict(kepid=row.kepid,fid=row.fid)
        star=pri.loc[row.kepid]
        if pd.isna(row.sha256):
            fields.append(dict(**key,error="no download"))
            continue
        if row.ext=="src":
            lines=(JDIR/f"{int(row.fid)}.src").read_text(errors="replace").splitlines()
            for line in lines:
                v=line.split()
                if len(v)<8 or not v[0][0].isdigit():
                    continue
                cat.append(dict(**key,ra=float(v[0]),dec=float(v[1]),sep=float(v[4]),pa=float(v[5]),
                                jmag=float(v[6]),jerr=float(v[7])))
            continue
        try:
            a,x,y,j,date,yr,seeing=cutout(row,star)
            meta,res,flip=subtract(a,x,y,j,seeing)
        except (KeyError,ValueError,AttributeError) as e:
            fields.append(dict(**key,error=str(e)))
            continue
        fields.append(dict(**key,**meta,date=date,epoch=yr,seeing=seeing*np.sqrt(abs(np.linalg.det(j))),
                           xx=j[0,0],xy=j[0,1],yx=j[1,0],yy=j[1,1]))
        for method,d in [("moffat",res),("rotation",flip)]:
            for r in search(d,meta["x"],meta["y"],j,meta["std"],method):
                peaks.append(dict(**key,**r))
    write(pd.DataFrame(fields),"j_fields")
    write(pd.DataFrame(peaks),"j_peaks")
    write(pd.DataFrame(cat),"j_catalogue")
    print(len(fields),"fields",len(cat),"catalogue rows",pd.DataFrame(peaks).groupby("method").accepted.sum())


if __name__=="__main__":
    main()
