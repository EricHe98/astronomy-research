"""Differential photometry in native pixels. Webb fluxes are local excesses in nJy."""
import argparse
import json
import numpy as np
from scipy.optimize import least_squares
from scipy.special import ndtr
from inventory import HERE,CACHE,POS,save
from images import load,native


def prepare(m,p):
    """Register by the foreground nucleus alone. Sky coordinates in arcsec."""
    d = p["data"].astype(float)
    err = p["err"].astype(float)
    bad = ~np.isfinite(d+err) | (err<=0)
    if "dq" in p:
        bad |= (p["dq"] & 3)!=0
    d[bad] = np.nan
    y,x = np.indices(d.shape)
    zero = native(m,0,0)
    matrix = native(m,[1,0],[0,1])-zero
    s = abs(np.linalg.det(matrix))**-.5
    e,n = ((np.stack([x,y],axis=-1)-zero)@np.linalg.inv(matrix)).transpose(2,0,1)
    i = np.unravel_index(np.nanargmax(np.where(np.hypot(e,n)<.8,d,np.nan)),d.shape)
    mask = (np.hypot(e-e[i],n-n[i])<max(.21,3*s)) & ~bad
    z = d[mask]

    def residual(c):
        a,b,k,w,sky = c
        return sky+k*(1+((e[mask]-a)**2+(n[mask]-b)**2)/w**2)**(-1.25)-z

    sol = least_squares(residual,[e[i],n[i],np.ptp(z),max(s,.05),z.min()])
    a,b = sol.x[:2]
    if not sol.success or np.hypot(a,b)>.35:
        raise ValueError("Lens centring failed")
    return d,err,e-a,n-b,s,matrix,[a,b]


def scatter(v):
    return 1.4826*np.median(np.abs(v-np.median(v)))


def aperture(frame,pos,r=.09,order=1,injections=False):
    """Fractional square pixels and an annular polynomial fit, both linear in data."""
    d,err,x,y,s,matrix,_ = frame
    px,py = pos
    near = (np.abs(x-px)<2*r+s)&(np.abs(y-py)<2*r+s)&np.isfinite(d)
    xx,yy = x[near]-px,y[near]-py
    grid = (np.arange(12)+.5)/12-.5
    sub = np.stack(np.meshgrid(grid,grid),axis=-1).reshape(-1,2)@np.linalg.inv(matrix)
    dist = np.hypot(xx[:,None]+sub[:,0],yy[:,None]+sub[:,1])
    inn = (dist<r).mean(1)
    outer = ((dist>1.4*r)&(dist<2*r)).mean(1)
    if inn.sum()*s*s<.975*np.pi*r*r or outer.sum()*s*s<.97*2.04*np.pi*r*r:
        raise ValueError("Incomplete aperture")
    terms = [np.ones_like(xx),xx,yy]
    if order==2:
        terms.extend((xx**2,yy**2,xx*yy))
    A = np.stack(terms,axis=1)
    w = inn-(inn@A)@np.linalg.pinv(A*outer[:,None]**.5)*outer**.5
    # One MJy per steradian times the local solid angle, in nJy.
    weights = w*s*s*1e15/np.rad2deg(1.)**2/3600**2
    rec = dict(flux=weights@d[near],sigma=np.linalg.norm(weights*err[near]))
    if injections:
        # Unit-integral circular Moffat profiles, finite pixel integration.
        rec["responses"] = []
        for fwhm,beta in ((.045,3),(.055,2.5),(.07,2)):
            alpha = fwhm/(2*np.sqrt(2**(1/beta)-1))
            for shift in (0.,.01,-.01):
                rad = np.hypot(xx[:,None]+sub[:,0]-shift,yy[:,None]+sub[:,1])
                model = (beta-1)/(np.pi*alpha**2)*(1+(rad/alpha)**2)**(-beta)
                rec["responses"].append(w@model.mean(1)*s**2)
    return rec


def measure_webb(frame):
    # Use the same array of blank-sky sites even when some are unavailable.
    sky = []
    for i in range(-8,9):
        for j in range(-8,9):
            point = np.array([i,j])*.42
            if np.linalg.norm(point)<2. or np.linalg.norm(point)>3.8:
                continue
            try:
                b = aperture(frame,point)
            except ValueError:
                continue
            sky.append(b["flux"]/b["sigma"])
    if len(sky)<80:
        raise ValueError("Insufficient sky sites")
    factor = max(1.,scatter(np.asarray(sky)))
    control = []
    for angle in np.arange(0,360,10):
        x,y = .727*np.array([np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))])
        if np.linalg.norm(POS-[x,y],axis=1).min()<.27:
            continue
        a = aperture(frame,(x,y))
        control.append([int(angle),a["flux"],a["sigma"]*factor])
    variants = {}
    for key,r,order,dx,dy in [
        ("nominal",.09,1,0,0),("small",.07,1,0,0),("large",.11,1,0,0),
        ("curved",.09,2,0,0),("east",.09,1,.01,0),("west",.09,1,-.01,0),
        ("north",.09,1,0,.01),("south",.09,1,0,-.01)]:
        q = [aperture(frame,p+[dx,dy],r,order,key=="nominal" and i==2) for i,p in enumerate(POS)]
        if key=="nominal":
            responses = q[2]["responses"]
        f = np.array([t["flux"] for t in q])
        err = np.array([t["sigma"] for t in q])*factor
        variants[key] = dict(excess=f.tolist(),err=err.tolist(),ratio=f[2]/f[1],
                             log_err=np.linalg.norm(err[1:3]/f[1:3]))
    return dict(variants=variants,sky_factor=factor,sky_n=len(sky),control=control,responses=responses)


def wfi_fit(frame,width=.068,harmonic=2,offset=(0.,0.),strict=None):
    """Four pixel-integrated templates on a smooth, azimuthally varying foreground."""
    d,err,x,y,s,matrix,_ = frame
    x,y = x-offset[0],y-offset[1]
    r = np.hypot(x,y)
    ok = (r>.38)&(r<1.22)&np.isfinite(d)
    if strict is not None:
        ok &= strict
    v,e,t = d[ok],err[ok],np.arctan2(y[ok],x[ok])
    u = .72/r[ok]-1
    cols = [u**k for k in range(5)]
    for h in range(1,harmonic+1):
        for a in [np.sin(h*t),np.cos(h*t)]:
            cols.extend([a,a*u,a*u*u])
    templates = []
    for px,py in POS:
        xy = np.stack([x[ok]-px,y[ok]-py],axis=1)@matrix
        g = np.prod(ndtr((xy+.5)*s/width)-ndtr((xy-.5)*s/width),axis=1)
        templates.append(g)
    design = np.column_stack(cols+templates)/e[:,None]
    W = np.linalg.pinv(design)[-4:]
    f = W@(v/e)
    cov = W@W.T
    resid = (v/e-design@np.linalg.lstsq(design,v/e,rcond=None)[0])
    inflation = max(1.,scatter(resid))
    cov *= inflation**2
    # Response matrix when the true image is broader or narrower than the template.
    response = []
    for w in (.05,.068,.09):
        signal = []
        for px,py in POS:
            xy = np.stack([x[ok]-px,y[ok]-py],axis=1)@matrix
            signal.append(np.prod(ndtr((xy+.5)*s/w)-ndtr((xy-.5)*s/w),axis=1))
        response.append((W@(np.column_stack(signal)/e[:,None])).tolist())
    return dict(flux=f.tolist(),cov=cov.tolist(),sigma_scale=inflation,
                n_pixels=len(v),response=response)


def measure_roman(frame,p):
    return dict(variants={name:wfi_fit(frame,**kw) for name,kw in (
        ("nominal",{}),("narrow",dict(width=.05)),("wide",dict(width=.09)),
        ("flex",dict(harmonic=4)),("clean",dict(strict=p["dq"]==0)),
        ("east",dict(offset=(.02,0))),("west",dict(offset=(-.02,0))),
        ("north",dict(offset=(0,.02))),("south",dict(offset=(0,-.02))))})


def run(group):
    out = []
    for m in json.loads((HERE/(group+".json")).read_text()):
        _,p = load(m)
        frame = prepare(m,p)
        v = measure_webb(frame) if m["detector"]=="NIRCAM" else measure_roman(frame,p)
        row = {k:m[k] for k in ("dataset","start","detector","band")}
        row.update(centre=frame[-1],pixel_arcsec=frame[4],**v)
        out.append(row)
        t = v["variants"]["nominal"]
        if "ratio" in t:
            print(m["start"][:10],m["band"],np.round([t["ratio"],t["log_err"],v["sky_factor"]],3),
                  np.round(t["excess"],1))
        else:
            print(m["start"][:10],m["band"],np.round(t["flux"],2),np.round(np.sqrt(np.diag(t["cov"])),2))
    save(CACHE/(group+"_measure.json"),out)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("group",choices=["webb1","webb2","roman1","roman2"])
    run(parser.parse_args().group)
