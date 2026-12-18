"""Descriptive check of how a second harmonic changes the fitted light maximum."""
import json
import numpy as np
from m13_validation import load
from m13_reduce import ROOT,PERIOD,orbit


def main():
    out={}
    phase=np.arange(10000)/10000
    grid=np.column_stack([np.cos(2*np.pi*phase),np.sin(2*np.pi*phase),np.cos(4*np.pi*phase),np.sin(4*np.pi*phase)])
    for month in ['10','11']:
        a,ms,z,group,cs=load('G',month); y=a['flux'][0]
        model=np.column_stack([z,cs,orbit(ms,period=PERIOD/2)])
        def curve(mask):
            mask=mask&np.isfinite(y)
            return grid@np.linalg.lstsq(model[mask],y[mask],rcond=None)[0][-4:]
        w=curve(np.ones(len(y),bool));loo=[float(phase[np.argmax(curve(group!=g))]) for g in np.unique(group)]
        out[month]=dict(two_harmonic_peak_phase=float(phase[w.argmax()]),two_harmonic_trough_phase=float(phase[w.argmin()]),
                        peak_to_trough_uJy=float(np.ptp(w)),leave_block_out_peak_range=[min(loo),max(loo)])
    (ROOT/'evidence/m13_waveform_shape.json').write_text(json.dumps(out,indent=2)+'\n');print(out)


if __name__=='__main__':main()
