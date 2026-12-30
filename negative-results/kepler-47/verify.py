"""Check the failed blind search, narrower forecasts and retrospective diagnostics."""

from pathlib import Path
import os

os.chdir(Path(__file__).resolve().parent)
import numpy as np
import pandas as pd
import bench, measure, depth, stress

bench.run()
for args, n in [
    (("fit",), 4083),
    (("reserve", (4.32181783, 96.0)), 127),
    (("reserve", (4.67634, 87.6694)), 64),
]:
    z, _ = measure.assess(*args)
    assert np.sum(z[1:] >= z[0] - 1e-8) == n
stress.run()
d = pd.read_csv("eclipses.csv")
depth.summary(d)
for mission, n, mean in [(False, 169, 0.005826), (True, 36, 0.01419)]:
    q = d[(d.id.gt(0) == mission) & d.offset.eq(0)]
    assert q.events.sum() == n and abs(q.pdc.mean() - mean) < 0.000005
print("PASS · no independently resolved velocity")
