"""DECam forced photometry core (see JOURNAL for frame selection).
Same-CCD differential calibration: robust linear fit of (instrumental - Gaia G)
vs BP-RP for G 15-18.5 field stars, 6-pixel aperture, 11-17 pixel sky annulus,
proper motions propagated to frame MJD. Frames with <20 references or
error >=0.2 mag are rejected in decam.csv, never silently dropped.
The inventory/on-chip queries use the NOIRLab Astro Data Archive API
(https://astroarchive.noirlab.edu/api/): InstCal exposures whose detector
footprint contains the target, one version per EXPNUM."""
import pandas as pd, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
def aperture(img,x,y,r=6,r1=11,r2=17):
    ny,nx=img.shape; x0,x1,y0,y1=int(x-r2-1),int(x+r2+2),int(y-r2-1),int(y+r2+2)
    if x0<0 or y0<0 or x1>nx or y1>ny: return None
    yy,xx=np.mgrid[y0:y1,x0:x1]; d=np.hypot(xx-x,yy-y); z=img[y0:y1,x0:x1].astype(float)
    ann=(d>=r1)&(d<r2); sky=np.median(z[ann]); rms=1.4826*np.median(abs(z[ann]-sky)); m=d<=r
    flux=np.sum(z[m]-sky); err=np.sqrt(rms**2*m.sum()*(1+m.sum()/ann.sum())+max(flux,0)/4.0)
    return flux,err,sky,rms,np.max(z[m])
def measure(path,sid,ra,dec,field):
    with fits.open(path) as h:
        hdr0=h[0].header; ext=None
        for i in range(1,len(h)):
            if not h[i].is_image: continue
            w=WCS(h[i].header)
            if not w.has_celestial: continue
            x,y=w.all_world2pix([[ra,dec]],0,quiet=True)[0]; ny,nx=h[i].shape
            if 30<x<nx-30 and 30<y<ny-30: ext=h[i]; break
        if ext is None: return None,dict(status='offchip')
        img,w,mjd,exptime=ext.data,WCS(ext.header),hdr0['MJD-OBS'],hdr0['EXPTIME']
        dt=(mjd-57936.375)/365.25; field=field.copy()
        field['ra_t']=field.ra+field.pmra.fillna(0)*dt/3600000/np.cos(np.radians(field.dec))
        field['dec_t']=field.dec+field.pmdec.fillna(0)*dt/3600000
        xy=w.all_world2pix(field[['ra_t','dec_t']].values,0,quiet=True); field['x'],field['y']=xy[:,0],xy[:,1]
        ny,nx=img.shape; q=field[(field.x>30)&(field.x<nx-30)&(field.y>30)&(field.y<ny-30)]
        rows=[(r.source_id,r.phot_g_mean_mag,r.bp_rp,r.x,r.y,*aperture(img,r.x,r.y)) for r in q.itertuples() if aperture(img,r.x,r.y)]
        d=pd.DataFrame(rows,columns=['source_id','G','bp_rp','x','y','flux','err','sky','rms','peak'])
        d['inst']=-2.5*np.log10(d.flux/exptime)
        return d,dict(mjd=mjd,exptime=exptime,filter=hdr0.get('FILTER'),ccd=ext.header.get('CCDNUM'))
def calibrated(d,sid):
    ref=d[(d.G>15)&(d.G<18.5)&(d.flux>20*d.err)&d.bp_rp.notna()&(d.source_id!=sid)].copy(); ref['off']=ref.inst-ref.G
    for _ in range(3):
        c=np.polyfit(ref.bp_rp,ref.off,1); ref['res']=ref.off-np.polyval(c,ref.bp_rp); ref=ref[abs(ref.res)<0.15]
    d=d.copy(); d['dm_gaia']=d.inst-np.polyval(c,d.bp_rp.fillna(1.0))-d.G; t=d[d.source_id==sid].iloc[0]
    return dict(dm_gaia=float(t.dm_gaia),cal_err=float(np.sqrt((1.0857*t.err/t.flux)**2+(ref.res.std()/np.sqrt(len(ref)))**2+0.03**2)),
                nref=int(len(ref)),ref_scatter=float(ref.res.std()))

if __name__ == "__main__":
    # Usage: python decam.py <frames_dir> <field_dir>
    # Reads decam.csv EXPNUM/MD5 list; frames are <md5>.fits.fz from
    # https://astroarchive.noirlab.edu/api/retrieve/<md5>/ ; fields are Gaia
    # cone searches saved as <source_id>_field.csv. Rewrites decam.csv.
    import sys, os
    H=os.path.dirname(os.path.abspath(__file__)); t=pd.read_csv(f"{H}/decam.csv",dtype={"source_id":str})
    leads={"6497287883844626688":(358.013537,-54.983463,(58200,58750)),
           "5266565932888683904":(101.644102,-71.131086,(57700,58000)),
           "5411745104625657344":(148.694838,-45.676872,(58300,58700))}
    out=[]
    for _,r in t.iterrows():
        ra,dec,_=leads[r.source_id]; rec=dict(r); fn=f"{sys.argv[1]}/{r.md5}.fits.fz"
        if not os.path.exists(fn): rec["qc"]="reject: frame not downloaded"; out.append(rec); continue
        field=pd.read_csv(f"{sys.argv[2]}/{r.source_id}_field.csv",dtype={"source_id":str})
        try:
            d,meta=measure(fn,r.source_id,ra,dec,field); rec.update(meta); rec.update(calibrated(d,r.source_id))
            rec["qc"]="pass" if rec["nref"]>=20 and rec["cal_err"]<0.2 else "reject: <20 refs, err>=0.2, or failed"
        except Exception as e: rec["qc"]=f"reject: {e!r:.120}"
        out.append(rec)
    d=pd.DataFrame(out); d["dm"]=np.nan
    for sid,q in d.groupby("source_id"):
        ev=leads[sid][2]; o=q[(q.qc=="pass")&((q.mjd<ev[0])|(q.mjd>ev[1]))]
        d.loc[q.index,"dm"]=q.dm_gaia-q.band.map(o.groupby("band").dm_gaia.median())
    d.to_csv(f"{H}/decam.csv",index=False); print(d.qc.value_counts())
