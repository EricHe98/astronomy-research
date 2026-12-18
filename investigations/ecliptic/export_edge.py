"""Export the frozen photometry samples so the contrast test works offline."""
import numpy as np
import pandas as pd

from inventory import OUT
from measure_edge import load, samples
from target_frames import KINDS


def main():
    offsets = np.r_[0, -np.arange(12,148,3), np.arange(12,148,3)]
    results = []
    for band in ("f146","f106","f158"):
        df, cube = load(band)
        keep = (~df.hga) & (df.inside_x>=5) & (df.outside_x>=5)
        for kind in KINDS:
            flux = samples(df[keep], cube[keep], kind, offsets)
            table = pd.DataFrame(flux, columns=[f"dy_{y}" for y in offsets])
            table.insert(0, "path", kind)
            table.insert(0, "dataset", df[keep].dataset.to_numpy())
            table.insert(0, "band", band)
            results.append(table)
    combined = pd.concat(results, ignore_index=True)
    combined.to_csv(OUT / "nmsr08_samples_uJy.csv",index=False)
    print(len(combined), "frame-path pairs", len(offsets)-1, "control paths")


if __name__ == "__main__":
    main()
