"""Corrected figure + lightcurves.csv. CACHE env points at search cache (default ./cache);
DECam table is decam.csv beside this script. No magnitude clipping: BP is cut only on
flux S/N, and SkyMapper filters without an out-of-event baseline are not self-subtracted."""
import os, pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes, mark_inset
C=os.environ.get('CACHE','cache'); H=os.path.dirname(os.path.abspath(__file__))
leads=[('6497287883844626688','WD J2352-5459 (DZ)',489698094,'6497287888140606080',(58200,58750),(58150,58450)),
('5266565932888683904','WD J0646-7107 (DA)',464185335,'5266565971545776512',(57700,58000),(57650,58050)),
('5411745104625657344','WD J0954-4540 (DA)',434547442,'5411745108930577152',(58300,58700),(58250,58800))]
sm=pd.read_parquet(f'{C}/sm_phot_all.parquet'); im=pd.read_parquet(f'{C}/sm_images.parquet')
sm=sm.merge(im[['image_id','date']],on='image_id',how='left')
de=pd.read_csv(f'{H}/decam.csv',dtype={'source_id':str})
fig,grid=plt.subplots(3,2,figsize=(14,10),gridspec_kw=dict(width_ratios=[1.6,1])); axs=[r[0] for r in grid]; rows=[]
for row,(sid,name,oid,nid,ev,zoom) in zip(grid,leads):
 ax,zi=row
 d=pd.read_csv(f'{C}/EPOCH_PHOTOMETRY_{sid}.csv'); d['mjd']=d.g_obs_time+55197; d=d.dropna(subset=['g_mag']).sort_values('mjd')
 out=d[(d.mjd<ev[0])|(d.mjd>ev[1])]; med=out.g_mag.median()
 b=d.dropna(subset=['bp_mag']); b=b[b.bp_flux_over_error>3]; bmed=b[(b.mjd<ev[0])|(b.mjd>ev[1])].bp_mag.median()
 q=sm[(sm.object_id==oid)&(sm['flags']==0)&(sm.imaflags==0)&sm['filter'].isin(list('gri'))].copy()
 keep=[]
 for f,g in q.groupby('filter'):
  o=g[(g.date<ev[0])|(g.date>ev[1])]
  if len(o)>=1 and len(g)>=2: g=g.copy(); g['dm']=g.mag_psf-o.mag_psf.median(); keep.append(g)
  elif sid=='5411745104625657344' and f=='r': g=g.copy(); g['dm']=g.mag_psf-19.349; keep.append(g)  # Vincent synthetic XP r
 q=pd.concat(keep) if keep else q.iloc[:0]
 e=de[(de.source_id==sid)&(de.qc=='pass')&de.dm.notna()]
 n=pd.read_csv(f'{C}/EPOCH_PHOTOMETRY_{nid}.csv'); n['mjd']=n.g_obs_time+55197
 def draw(a,legend=False):
  a.plot(n.mjd,n.g_mag-n.g_mag.median()-0.3,'.',ms=3,color='0.7',label='Gaia neighbour (-0.3)')
  a.errorbar(d.mjd,d.g_mag-med,yerr=1.0857/d.g_flux_over_error,fmt='o',ms=5,zorder=6,color='#1f4e79',ecolor='#9db8d2',label='Gaia G')
  a.plot(b.mjd,b.bp_mag-bmed,'s',ms=3,alpha=.6,color='#56B4E9',label='Gaia BP (S/N>3)')
  for f,c,m in [('g','#D55E00','D'),('r','#E69F00','^'),('i','#CC79A7','v')]:
   z=q[q['filter']==f]
   if len(z): a.errorbar(z.date,z.dm,yerr=z.e_mag_psf,fmt=m,ms=6,zorder=4,color=c,label=f'SkyMapper {f}')
  g=e[e.cal_err<=0.10]; a.errorbar(g.mjd,g.dm,yerr=g.cal_err,fmt='*',ms=11,zorder=5,color='#009E73',ecolor='#009E73',label='DECam forced')
  h=e[e.cal_err>0.10]; a.errorbar(h.mjd,h.dm,yerr=h.cal_err,fmt='*',ms=8,mfc='none',color='#009E73',ecolor='#009E73')
  a.axhline(0,color='0.3',lw=.8); a.grid(alpha=.2)
 draw(ax); ax.set_title(name,loc='left',fontsize=11); ax.set_ylabel('mag fainter than baseline')
 draw(zi); zi.set_xlim(*zoom); zi.set_ylim(1.9,-0.6) if sid=='5266565932888683904' else zi.set_ylim(0.9,-0.5); zi.tick_params(labelsize=7); zi.set_title('event (grey: 1-hr eclipse, to scale)',fontsize=8); zi.axvspan(zoom[0]+20,zoom[0]+20+1/24,color='0.5'); zi.plot([zoom[0]+20,zoom[0]+20],[0,0.8],color='0.5',lw=3)
 for _,r in d.iterrows(): rows.append(dict(source_id=sid,survey='GaiaG',mjd=r.mjd,dm=r.g_mag-med,err=1.0857/r.g_flux_over_error))
 for _,r in b.iterrows(): rows.append(dict(source_id=sid,survey='GaiaBP',mjd=r.mjd,dm=r.bp_mag-bmed,err=1.0857/r.bp_flux_over_error))
 for _,r in q.iterrows(): rows.append(dict(source_id=sid,survey='SkyMapper_'+r['filter'],mjd=r.date,dm=r.dm,err=r.e_mag_psf))
 for _,r in e.iterrows(): rows.append(dict(source_id=sid,survey='DECam_'+r.band,mjd=r.mjd,dm=r.dm,err=r.cal_err))
axs[0].legend(ncol=2,fontsize=8,loc='lower left')
for a,lim in zip(axs,[(0.9,-0.6),(1.9,-0.6),(1.05,-0.6)]): a.set_ylim(*lim)
for r in grid:
 for a in r: a.set_xlabel('MJD')
for a in axs: a.set_xlim(56500,59700)
# calendar years on top (MJD of Jan 1)
yrs={2014:56658,2015:57023,2016:57388,2017:57754,2018:58119,2019:58484,2020:58849,2021:59215,2022:59580}
t=axs[0].secondary_xaxis('top'); t.set_xticks(list(yrs.values())); t.set_xticklabels(list(yrs))
fig.tight_layout(); fig.savefig(f'{H}/debris.png',dpi=200)
pd.DataFrame(rows).round(5).to_csv(f'{H}/lightcurves.csv',index=False); print(len(rows))
