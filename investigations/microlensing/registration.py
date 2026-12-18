"""Measure visit stability and register compact peaks against Gaia DR3."""
import csv
import io
import json
import argparse

from astropy.coordinates import SkyCoord
import numpy as np
import requests
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.optimize import least_squares
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree

from discovery_frames import BASE, HALF, LEDGER, OUT, hashes, terms, write

GAIA = OUT/"gaia_field.json"
URL = "https://gea.esac.esa.int/tap-server/tap/sync"


def catalog(pos, refresh=False):
    ra, dec = pos
    q = ("select source_id,ra,dec,pmra,pmdec,ruwe,phot_g_mean_mag,ref_epoch,parallax,"
         "ra_error,dec_error,pmra_error,pmdec_error,phot_bp_mean_mag,phot_rp_mean_mag "
         "from gaiadr3.gaia_source where 1=contains(point('ICRS',ra,dec),"
         f"circle('ICRS',{ra},{dec},0.006)) order by source_id")
    if refresh or not GAIA.exists():
        response = requests.get(URL,params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),
                                timeout=90)
        response.raise_for_status()
        raw = list(csv.DictReader(io.StringIO(response.text)))
        if len(raw)<20 or "pmra" not in raw[0]:
            raise ValueError("Unexpected Gaia result")
        write(GAIA,dict(query=q,url=URL,records=raw))
    data = json.loads(GAIA.read_text())
    if data["query"] != q:
        raise ValueError("Gaia query mismatch")
    stars = [r for r in data["records"] if r["pmra"] and float(r["ruwe"])<1.4]
    sky = SkyCoord([float(r["ra"]) for r in stars],[float(r["dec"]) for r in stars],unit="deg")
    d = SkyCoord(*pos,unit="deg").spherical_offsets_to(sky)
    pm = np.array([[float(r["pmra"]),float(r["pmdec"])] for r in stars])
    dt = 2026.704 - np.array([float(r["ref_epoch"]) for r in stars])
    return stars,np.column_stack([a.arcsec for a in d])+pm*dt[:,None]/1000


def image(f, base=BASE):
    with np.load(base/(f["dataset"]+".npz"),allow_pickle=False) as a:
        if hashes(a)!=f["hashes"]:
            raise ValueError("Corrupt cached cutout")
        scale = f["microjy_per_dn_s"]
        img, err = a["data"].astype(float)*scale, a["err"].astype(float)*scale
        bad = ~np.isfinite(img) | ~np.isfinite(err) | (err<=0) | ((a["dq"]&3)!=0)
        img[bad] = np.nan
        return img


def highpass(img):
    z = np.log(np.clip(np.nan_to_num(img,nan=2.),1.,15.))
    return gaussian_filter(z,.75)-gaussian_filter(z,5.)


def correlate(a, b):
    z = fftconvolve(a,b[::-1,::-1],mode="same")/np.sqrt((a*a).sum()*(b*b).sum())
    y,x = np.unravel_index(np.argmax(z),z.shape)
    return dict(peak=float(z[y,x]),lag_pixels=[int(x)-HALF,int(y)-HALF],
                half_peak_area=int((z>=z[y,x]/2).sum()))


def transform(frame, xy):
    xy = np.asarray(xy)
    return terms(xy[...,0],xy[...,1])@frame["wcs_east_north_arcsec"]


def invert(frame, en):
    p = np.array([HALF,HALF],dtype=float)
    p0 = transform(frame,p)
    inv = np.linalg.inv(transform(frame,p+np.eye(2))-p0)
    xy = p + (en-p0)@inv
    for _ in range(4):
        xy += (en-transform(frame,xy))@inv
    if np.max(np.abs(transform(frame,xy)-en)) > .0001:
        raise ValueError("Inverse WCS inaccurate")
    return xy


def fit_peak(d, x, y):
    """Circular profile, local tilted sky and robust loss. Flux is a proxy."""
    xx,yy = round(float(x)),round(float(y))
    if min(xx,yy)<4 or max(xx,yy)>len(d)-5:
        return None
    gy,gx = np.mgrid[yy-3:yy+4,xx-3:xx+4]
    patch = d[gy,gx]
    good = np.isfinite(patch)
    if good.sum()<33 or not good[3,3] or good[2:5,2:5].sum()<7:
        return None
    u,v = gx[good]-xx, gy[good]-yy
    val = patch[good]
    bg = np.median(val)
    amp = patch[3,3]-bg
    if amp<.2:
        return None
    def resid(p):
        cx,cy,s,a,b,bx,by = p
        return a*np.exp(-.5*((u-cx)**2+(v-cy)**2)/s**2)+b+bx*u+by*v-val
    fit = least_squares(resid,[0,0,1,amp,bg,0,0],loss="soft_l1",f_scale=max(.12,.05*amp),
                        bounds=([-1.5,-1.5,.45,0,-np.inf,-np.inf,-np.inf],
                                [1.5,1.5,2.5,np.inf,np.inf,np.inf,np.inf]),max_nfev=80)
    cx,cy,s,a,*_ = fit.x
    if not fit.success or a<.25 or np.hypot(cx,cy)>1.4 or not .52<s<1.9:
        return None
    scatter = 1.4826*np.median(abs(fit.fun-np.median(fit.fun)))
    return np.array([cx+xx,cy+yy,s,a,scatter])


def peaks(d, inner=False, near=None):
    valid = np.isfinite(d)
    a = np.nan_to_num(d,nan=-np.inf)
    yy,xx = np.mgrid[:len(d),:len(d)]
    radius = np.hypot(xx-HALF,yy-HALF)
    selected = (radius<14) if inner else (radius>16)
    yy,xx = np.where(selected & valid & (maximum_filter(a,3)==a) & (a>(1.0 if inner else 5.)))
    if near is not None:
        # At most 1.4 pixels of fit motion plus a 0.16 arcsec matching radius.
        possible = cKDTree(near).query(np.column_stack([xx,yy]))[0]<3.25
        xx,yy = xx[possible],yy[possible]
    fits = [fit_peak(d,x,y) for x,y in zip(xx,yy)]
    return np.array([p for p in fits if p is not None and p[3]>2*p[4]]).reshape(-1,5)


def tie(f, d, stars, en):
    candidates = peaks(d,near=invert(f,en))
    sample = candidates[(candidates[:,3]>=5*candidates[:,4]) & (candidates[:,3]>3)]
    if len(sample)<5:
        raise ValueError("Too few field peaks")
    positions = transform(f,sample[:,:2])
    k = cKDTree(positions)
    dist,idx = k.query(en)
    mutual = cKDTree(en).query(positions)[1][idx]==np.arange(len(en))
    ii = np.where((dist<.16) & mutual)[0]
    shifts = positions[idx[ii]]-en[ii]
    keep = np.linalg.norm(shifts-np.median(shifts,axis=0),axis=1)<.08
    ii = ii[keep]
    shifts = shifts[keep]
    if len(ii)<5:
        raise ValueError(f"Only {len(ii)} tie sources")
    offset = np.median(shifts,axis=0)
    loo = np.array([s-np.median(np.delete(shifts,j,axis=0),axis=0) for j,s in enumerate(shifts)])
    return dict(offset=offset.tolist(),n=len(ii),loo_median_arcsec=float(np.median(np.linalg.norm(loo,axis=1))),
                loo_max_arcsec=float(np.max(np.linalg.norm(loo,axis=1))),
                matches=[dict(source_id=stars[i]["source_id"],xy=sample[idx[i],:2].tolist(),
                              residual_arcsec=sh.tolist(),held_out_residual_arcsec=lr.tolist())
                         for i,sh,lr in zip(ii,shifts,loo)])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh-gaia",action="store_true")
    args = parser.parse_args()
    data = json.loads(LEDGER.read_text())
    stars,en = catalog(data["icrs_deg"],args.refresh_gaia)
    frames = data["frames"]
    imgs = [image(f) for f in frames]
    maps = [highpass(d) for d in imgs]
    out = []
    for i,(f,d,m) in enumerate(zip(frames,imgs,maps)):
        row = dict(dataset=f["dataset"],central_quality=f["used"],**correlate(m,maps[3]))
        row["median_other_peak"] = float(np.median([correlate(m,maps[j])["peak"]
                                                    for j in (1,3,7,9) if j!=i]))
        print(i+1, f["used"], round(row["median_other_peak"],3), end=" ")
        if f["used"] and row["median_other_peak"]>.75:
            t = tie(f,d,stars,en)
            row["gaia_tie"] = t
            fits = peaks(d,inner=True)
            pos = transform(f,fits[:,:2])-t["offset"]
            row["peaks"] = [dict(en_arcsec=p.tolist(),xy=fit[:2].tolist(),width_pix=float(fit[2]),
                                  peak_uJy_pixel=float(fit[3]),scatter=float(fit[4]))
                            for p,fit in zip(pos,fits) if np.linalg.norm(p)<=1.]
            print(t["n"],np.round(t["offset"],3),round(t["loo_median_arcsec"],3),
                  [(np.round(s["en_arcsec"],3).tolist(),round(s["peak_uJy_pixel"],2)) for s in row["peaks"]])
        else:
            print("mask or blur")
        out.append(row)
    write(OUT/"discovery_registration.json",dict(
        units="east and north, arcseconds relative to the published event coordinates",
        reference=frames[3]["dataset"],frames=out))


if __name__=="__main__":
    main()
