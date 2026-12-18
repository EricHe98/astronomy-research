"""Summarize actual detector sampling, and its exposure-weighted orbital response."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from m13_reduce import ROOT,PERIOD,T0


def main():
    dest=ROOT/'evidence'
    d=pd.read_csv(dest/'m13_inventory.csv',dtype={'visit_id':str}).merge(
        pd.read_csv(dest/'m13_headers.csv'),left_on='fileSetName',right_on='dataset',validate='one_to_one')
    assert len(d)==1700
    d['run']=d.utc_start.str[:7]
    output=[]
    fig,axes=plt.subplots(2,1,figsize=(8,5.4),sharex=True,layout='constrained')
    for label,period,epoch in [('G',PERIOD,T0),('E',.11261745834,58397.27621667)]:
        selected=d[d[label].eq(1)].copy()
        selected['phase']=(selected['bmjd_tdb_'+label]-epoch)/period%1
        for (run,band),sub in selected.groupby(['run','optical_element']):
            ph=sub.phase.to_numpy(); w=sub.effective_exposure_time.to_numpy()
            phi=np.sort(ph)
            output.append(dict(target=label,run=run,filter=band,n=len(ph),total_bytes=int(sub['size'].sum()),
                max_phase_gap=float(np.diff(np.r_[phi,phi[0]+1]).max()),
                occupied_tenths=int(np.unique(np.floor(ph*10)).size),
                exposure_response=float(np.mean(np.sinc(w/(86400*period))))))
            if label=='G' and band=='F146':
                ax=axes[0 if run.endswith('10') else 1]
                ax.hist(ph,bins=np.linspace(0,1,31),color='#345f85',edgecolor='white',lw=.5)
                ax.axvline(.75,c='#a4432b',linestyle='--');ax.set_ylabel('Exposures');ax.set_title(f'M13G · {run} · {len(ph)} F146 exposures',loc='left')
    axes[-1].set_xlabel('Radio orbital phase from Roman barycentric midpoints');fig.savefig(dest/'m13_phase_coverage.png',dpi=160);plt.close(fig)
    pd.DataFrame(output).to_csv(dest/'m13_coverage.csv',index=False)
    g=d[d.G.eq(1)&d.optical_element.eq('F146')].copy()
    response=[]
    for visit,sub in g.groupby('visit_id'):
        w=sub.effective_exposure_time.to_numpy(); ph=(sub.bmjd_tdb_G-T0)/PERIOD
        z=np.average(np.sinc(w/(86400*PERIOD))*np.exp(2j*np.pi*ph),weights=w)
        response.append(dict(visit_id=visit,n=len(sub),run=sub.run.iloc[0],response=abs(z),phase_at_max_response=np.angle(z)/(2*np.pi)%1))
    pd.DataFrame(response).to_csv(dest/'m13_visit_response.csv',index=False)
    print(pd.DataFrame(response).query('n==91').response.describe().to_string())


if __name__=='__main__':main()
