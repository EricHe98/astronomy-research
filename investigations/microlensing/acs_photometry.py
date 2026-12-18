"""April ACS photometry. Retain all significant local maxima, including ambiguous ones."""
import hashlib
import json

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree

from acs_frames import ACS, LEDGER, OUT, write
from discovery_frames import LEDGER as ROMAN
from registration import catalog

POS = json.loads(ROMAN.read_text())["icrs_deg"]
RADII = (2,3)


def offset(wcs,xy):
    ra,dec = wcs.pixel_to_world_values(*xy.T)
    delta = SkyCoord(*POS,unit="deg").spherical_offsets_to(SkyCoord(ra,dec,unit="deg"))
    return np.column_stack([a.arcsec for a in delta])


def load(row):
    path = ACS/row["product"]
    with path.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=row["sha256"]:
            raise ValueError("HST checksum changed")
    with fits.open(path) as hdus:
        h = hdus["SCI"].header
        if h["BUNIT"]!="ELECTRONS/S":
            raise ValueError("Check units")
        wcs = WCS(h)
        x,y = np.rint(wcs.world_to_pixel_values(*POS)).astype(int)
        start = np.maximum(0,np.array([x,y])-1240)
        sl = np.s_[start[1]:y+1241,start[0]:x+1241]
        d = hdus["SCI"].data[sl].astype(float)
        weight = hdus["WHT"].data[sl].astype(float)
        d[(weight<=0)|~np.isfinite(weight)] = np.nan
        zp = -2.5*np.log10(h["PHOTFLAM"])-5*np.log10(h["PHOTPLAM"])-2.408
    return d,weight,wcs,start,zp


def detect(d):
    """Use small-scale curvature to set a noise floor outside the central region."""
    finite = np.isfinite(d)
    z = np.where(finite,d,0.)
    smooth = gaussian_filter(z,.65)
    signal = smooth-gaussian_filter(z,2.7)
    noise = np.nanmedian(abs(np.where(finite,d-smooth,np.nan)))*1.4826
    y,x = np.where((signal==maximum_filter(signal,3)) & finite & (signal>5*noise))
    ok = (x>=9)&(y>=9)&(x<d.shape[1]-9)&(y<d.shape[0]-9)
    x,y = x[ok],y[ok]
    def shift(left,mid,right):
        return np.clip((left-right)/(2*(left+right-2*mid)-1e-12),-.5,.5)
    dx = shift(smooth[y,x-1],smooth[y,x],smooth[y,x+1])
    dy = shift(smooth[y-1,x],smooth[y,x],smooth[y+1,x])
    return np.column_stack([x+dx,y+dy]),noise


def astrometry(wcs,xy):
    stars,gaia = catalog(POS)
    gaia = gaia+np.array([[float(s["pmra"]),float(s["pmdec"])] for s in stars])*(2025.25-2026.704)/1000
    en = offset(wcs,xy)
    local = en[np.linalg.norm(en,axis=1)<24]
    tree = cKDTree(local)
    pairs = tree.query_ball_point(gaia,1.5)
    differences = np.array([local[j]-p for p,near in zip(gaia,pairs) for j in near])
    if len(differences)<10:
        raise ValueError("No WCS overlap")
    density = cKDTree(differences).query_ball_point(differences,.06,return_length=True)
    delta = differences[np.argmax(density)]
    for _ in range(3):
        distance,index = tree.query(gaia+delta)
        keep = np.flatnonzero((distance<.12)&(cKDTree(gaia+delta).query(local)[1][index]==np.arange(len(gaia))))
        if len(keep)<10:
            raise ValueError("Fewer than ten Gaia matches")
        residuals = local[index[keep]]-gaia[keep]
        delta = np.median(residuals,axis=0)
    loo = np.array([x-np.median(np.delete(residuals,i,axis=0),axis=0)
                    for i,x in enumerate(residuals)])
    err = np.linalg.norm(loo,axis=1)
    summary = dict(n=len(keep),offset_arcsec=delta.tolist(),median_loo_arcsec=float(np.median(err)),
                   p90_arcsec=float(np.percentile(err,90)),
                   matches=[dict(gaia=stars[i]["source_id"],shift=x.tolist())
                            for i,x in zip(keep,residuals)])
    return en-delta,summary


def photometry(d,weight,xy,zp):
    gy,gx = np.mgrid[-8:9,-8:9]
    fluxes = []
    for part in np.array_split(xy,1+len(xy)//1500):
        xx,yy = part.T[:,:,None,None]
        x,y = np.rint(xx).astype(int)+gx,np.rint(yy).astype(int)+gy
        r = np.hypot(x-xx,y-yy)
        a = d[y,x]
        bg = np.nanmedian(np.where((r>=5)&(r<=8),a,np.nan),axis=(1,2))
        values = [bg,np.nanmax(a[:,7:10,7:10],axis=(1,2)),np.min(np.where(r<=3,weight[y,x],np.inf),axis=(1,2))]
        for radius in RADII:
            total = np.sum(np.where(r<=radius,a-bg[:,None,None],0.),axis=(1,2))
            values.append(np.where(total>0,zp-2.5*np.log10(np.maximum(total,1e-12)),np.nan))
        fluxes.append(np.column_stack(values))
    return np.vstack(fluxes)


def fields(row):
    d,w,wcs,origin,zp = load(row)
    xy,noise = detect(d)
    en,solution = astrometry(wcs,xy+origin)
    keep = np.linalg.norm(en,axis=1)<60
    xy,en = xy[keep],en[keep]
    phot = photometry(d,w,xy,zp)
    distance = cKDTree(xy).query(xy,k=2)[0][:,1]
    print(row["product"],len(xy),round(noise,4),solution["n"],solution["offset_arcsec"],
          solution["median_loo_arcsec"],"ZP",zp,flush=True)
    summary = dict(product=row["product"],n=len(xy),noise=float(noise),zeropoint=float(zp),
                   astrometry=solution)
    return dict(en=en,xy=xy+origin,phot=phot,distance=distance,summary=summary)


def combine(i,v):
    dist,idx = cKDTree(v["en"]).query(i["en"])
    unique = cKDTree(i["en"]).query(v["en"])[1][idx]==np.arange(len(dist))
    matched = (dist<.06)&unique
    coords = i["en"]
    radius = np.linalg.norm(coords,axis=1)
    # Keep unmatched F814W peaks even when the V aperture cannot be measured.
    vphot = v["phot"][idx].copy()
    vphot[~matched] = np.nan
    data = dict(en=coords,radius=radius,i_phot=i["phot"],v_phot=vphot,match=matched,
                i_near=i["distance"],v_near=np.where(matched,v["distance"][idx],np.nan))
    np.savez_compressed(ACS/"apr_sources.npz",**data)
    close = []
    for j in np.argsort(radius):
        if radius[j]>1.5:
            break
        def finite(arr):
            return [float(x) if np.isfinite(x) else None for x in arr]
        res = dict(en_arcsec=coords[j].tolist(),radius_arcsec=float(radius[j]),
                   i_xy=i["xy"][j].tolist(),i_phot=finite(i["phot"][j]),
                   i_nearest_pix=float(i["distance"][j]),v_match=bool(matched[j]))
        if matched[j]:
            res.update(v_xy=v["xy"][idx[j]].tolist(),v_phot=finite(vphot[j]),
                       v_nearest_pix=float(v["distance"][idx[j]]),match_arcsec=float(dist[j]))
        close.append(res)
        print(np.round(coords[j],3),np.round(i["phot"][j,3:],2),np.round(vphot[j,3:],2),
              "neighbor",round(i["distance"][j],1),"peak",round(i["phot"][j,1],1))
    return dict(i=i["summary"],v=v["summary"],matched=int(matched.sum()),within_1p5=close,
                columns=["sky","peak_electrons_s","minimum_weight","AB_2pix","AB_3pix"])


if __name__=="__main__":
    rows = json.loads(LEDGER.read_text())
    result = combine(*[fields(r) for r in rows])
    write(OUT/"acs_measurements.json",result)
