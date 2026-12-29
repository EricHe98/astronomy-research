"""Serialize optical-only forecasts, one row for each 2018 branch."""
import csv, io
from jet import *
from pathlib import Path

def dates(a):
    return sorted({int(k.split('_')[0]) for k in a if k.endswith('_VIS')})

def predictions(a):
    out=io.StringIO()
    w=csv.writer(out,lineterminator='\n')
    w.writerow('mjd branch precession_z Ha_z Ha_height Ha_sigma_kms Ha_coverage Ha_rival Ha_pass Hb_z Hb_pass Pa_target predicted_nm fixed_nm vis_sha256 uvb_sha256'.split())
    for t in dates(a):
        p,r=survey(a,t,lines=('Ha','Hb'))
        for j,label in enumerate(['low','high']):
            z,score,h,s,f,rival,ok=r['Ha'][j]
            hb=r['Hb'][j]
            fixed=z-np.mean([v[0] for v in r['Ha']])+GAMMA-1
            lab=['Pb','Pa'][j]
            v=[p[j],z,h,s,f,rival]
            w.writerow([t,label,*[round(x,7) for x in v],int(ok),round(hb[0],7),int(hb[-1]),lab,round(LINES[lab]*(1+z),3),round(LINES[lab]*(1+fixed),3),*[a[f'{t}_{arm}_meta'][1] for arm in ['VIS','UVB']]])
    return out.getvalue()
if __name__=='__main__':
    a=np.load(C/'disc.npz')
    text=predictions(a)
    Path('optical.csv').write_text(text,newline='\n')
    for s in text.splitlines():print(s.rsplit(',',2)[0])