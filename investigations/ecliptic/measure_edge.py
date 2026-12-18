"""Forced photometry along two fixed NMSR08 trajectories near the detector edge."""
import argparse
import hashlib
import json

import numpy as np
import pandas as pd

from inventory import CACHE, OUT
from target_frames import Y0, SIDE, KINDS


def load(band):
    df = pd.read_csv(OUT / f"nmsr08_{band}_positions.csv")
    cube = []
    for r in df.itertuples():
        with np.load(CACHE / "edge" / (r.dataset + ".npz"), allow_pickle=False) as a:
            img, dq = a["data"], a["dq"]
        for arr, expected in ((img, r.data_sha256), (dq, r.dq_sha256)):
            if hashlib.sha256(arr.tobytes()).hexdigest() != expected:
                raise ValueError(f"Corrupt cutout for {r.dataset}")
        img = img.astype(float)*r.microjy_per_dn_s
        img[(dq & 3) != 0] = np.nan
        if r.hga:
            img.fill(np.nan)
        cube.append(img - np.nanmedian(img) if not r.hga else img)
    values = np.stack(cube)
    # Remove persistent light on the undithered detector grid.
    return df, values - np.nanmedian(values, axis=0)


def samples(df, cube, kind, offsets):
    y, x = np.mgrid[-5:6, -5:6]
    stamps = []
    for r, image in zip(df.to_dict("records"), cube):
        cx, cy = r[kind + "_x"], r[kind + "_y"] - Y0
        u, v = round(cx), round(cy)
        gx, gy = u+x, v+y+offsets[:, None, None]
        if min(gx.min(),gy.min()) < 0 or max(gx.max(),gy.max()) >= SIDE:
            raise ValueError("Out of stamp")
        pixels = image[gy, gx]
        model = np.exp(-((gx-cx)**2+(v+y-cy)**2)/(2*1.2**2))
        model /= model.sum()
        ok = np.isfinite(pixels)
        weight = np.where(ok, model, 0.)
        count = ok.sum(axis=(1,2))
        # Common local background and fixed Gaussian amplitude.
        wsum = weight.sum(axis=(1,2))
        centered = weight - ok*(wsum/np.maximum(1,count))[:,None,None]
        num = np.nansum(centered*pixels, axis=(1,2))
        den = np.sum(centered**2, axis=(1,2))
        flux = np.divide(num, den, out=np.full(len(num), np.nan),
                         where=(count>=80)&(wsum>=.75)&(den>0))
        stamps.append(flux)
    return np.stack(stamps)


def summarize(y):
    n = len(y)
    counts = np.isfinite(y).sum(axis=0)
    means = np.nansum(y, axis=0)/np.maximum(1, counts)
    good = counts >= .80*n
    if not good[0] or sum(good[1:]) < 60:
        raise ValueError("Too few usable apertures")
    ctrl = means[1:][good[1:]]
    center = np.median(ctrl)
    scatter = 1.4826 * np.median(np.abs(ctrl-center))
    z = (means[0]-center)/scatter
    rank = int(np.sum(ctrl >= means[0]))
    return dict(valid=int(counts[0]), controls=len(ctrl), control_median_uJy=float(center),
                excess_uJy=float(means[0]-center), control_mad_sigma_uJy=float(scatter),
                robust_score=float(z), controls_at_least_as_high=rank)


def measure(band):
    df, cube = load(band)
    # Use identical frames for the two paths. A 5-pixel border retains the full aperture.
    keep = (~df.hga) & (df.inside_x>=5) & (df.outside_x>=5)
    if keep.sum() < 8:
        raise ValueError("Not enough exposures with usable edge distance")
    offsets = np.r_[0, -np.arange(12,148,3), np.arange(12,148,3)]
    out = {"band":band, "scheduled":len(df), "common_frames":int(keep.sum()),
           "used":df.dataset[keep].tolist(), "paths":{}}
    for kind in KINDS:
        y = samples(df[keep], cube[keep], kind, offsets)
        full = summarize(y)
        halves = [summarize(a) for a in np.array_split(y,2)]
        passed = (full["robust_score"] >= 5 and full["controls_at_least_as_high"] == 0 and
                  all(h["excess_uJy"] > 0 for h in halves))
        out["paths"][kind] = dict(full=full, halves=halves, passes_screen=bool(passed))
        print(band, kind, int(keep.sum()), full, "halves", [round(h["robust_score"],2) for h in halves])
    (OUT / f"nmsr08_{band}_photometry.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--band", choices=["f146", "f106", "f158"], required=True)
    measure(ap.parse_args().band)
