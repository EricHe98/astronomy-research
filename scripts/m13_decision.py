"""Evaluate the decision committed at 10f4cac against the saved terminal results."""
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'evidence'


def main():
    d=json.loads((OUT/'m13_G_11_fit.json').read_text());r=json.loads((OUT/'m13_G_11_review.json').read_text())
    df=pd.read_csv(OUT/'m13_nov_stamps.csv');lcs=pd.read_csv(OUT/'m13_G_11_lightcurve.csv')
    headers=pd.read_csv(OUT/'m13_headers.csv'); files=df[['dataset']].merge(headers,on='dataset',validate='one_to_one')
    files['used']=files.dataset.isin(lcs.dataset); files['decision']='used by frozen fit'
    files.loc[files.hga_move,'decision']='high-gain antenna motion in exposure header'
    files.loc[~files.used&~files.hga_move,'decision']='insufficient matches to reference stars'
    files[['dataset','used','decision']].to_csv(OUT/'m13_nov_selection.csv',index=False)
    primary=d['primary']; ap=d['difference_aperture']; n=np.linalg.norm(d['nearest_neighbor_xy_pix'])
    checks=dict(verified_files=len(df)==728,usable_fraction=primary['n']/728>=.8,all_visits=d['n_visits_or_hour_blocks']==8,
                full_phase=r['occupied_phase_tenths']==10,spatial_control=d['empirical_p']<.01,
                training_threshold=primary['snr']>3.151,visit_control=d['block_sign_p']<.01,phase=.65<=primary['phase']<=.85,
                located=d['centroid_mahalanobis2']<5.991 and np.linalg.norm(d['centroid_xy_pix'])<.75,
                separates_neighbor=d['centroid_major95_pix']<.5*n,aperture=ap['heating']>0 and .60<=ap['phase']<=.90,
                harmonic=d['orbital_with_second_harmonic']['heating']>0)
    out=dict(pre_result_commit='10f4cac',checks={k:bool(v) for k,v in checks.items()},all_pass=bool(all(checks.values())))
    (OUT/'m13_nov_decision.json').write_text(json.dumps(out,indent=2)+'\n');print(out)


if __name__=='__main__':main()
