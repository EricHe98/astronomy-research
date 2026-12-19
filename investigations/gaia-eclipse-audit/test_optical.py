"""Small arithmetic checks independent of the archive cache."""
import numpy as np
from catalogues import read
from optical import CUT,blocks,width,flagged,predict
from models import curve


def main():
    assert CUT==2708.0
    assert flagged("(0,0,0,128,0,64,0,0,192,0,128,128)")==3
    for n in (6,8,17):
        rng=np.random.default_rng(142+n)
        ix=np.repeat(np.arange(n),rng.integers(1,12,n))
        t=90*ix+CUT+.1
        y=rng.normal(size=len(ix))
        actual=blocks(t,y,90,1018,150)
        weights=np.random.default_rng(1018).integers(0,n,(150,n))
        widths=[width(np.concatenate([y[ix==j] for j in w])) for w in weights]
        assert actual[0]==n
        np.testing.assert_allclose(actual[1:],np.quantile(widths,[.025,.975]),rtol=1e-12)
    q=read("targets").merge(read("target_models"),on="source_id")
    for a in q.itertuples():
        p=np.arange(4096)/4096
        assert abs(width(curve(a,p))-a.width)<1e-10
    # Uniform visits cover every phase under circular shifts at nominal frequency.
    u=p[:4096:32]
    grid=predict(a,a.reference_time+u/a.frequency)
    assert np.ptp([grid[2][k] for k in ["p05","p95","minimum","maximum"]])<1e-8
    print("PASS: dates, flags, pooled block percentiles, all model widths and phase cycling")


if __name__=="__main__":
    main()
