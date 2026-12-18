"""Check NMSR08's apparent drift against compact field sources on the same frames."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json

import numpy as np
from scipy.ndimage import maximum_filter
from scipy.optimize import least_squares

from inventory import CACHE, OUT, RomanImage, save
from measure_edge import load
from target_frames import Y0

BANDS = ("f146", "f106", "f158")
MAPPING = OUT / "nmsr08_field_mapping.json"


def median_image(band):
    df, _ = load(band)  # Verify all pixel and quality hashes.
    df = df[(~df.hga) & (df.inside_x >= 5) & (df.outside_x >= 5)]
    images = []
    for row in df.itertuples():
        with np.load(CACHE / "edge" / (row.dataset + ".npz"), allow_pickle=False) as data:
            a = data["data"].astype(float) * row.microjy_per_dn_s
            a[data["dq"] != 0] = np.nan
            images.append(a - np.nanmedian(a))
    image = np.nanmedian(images, axis=0)
    noise = 1.4826*np.nanmedian(np.abs(image - np.nanmedian(image)))
    return df, image, noise


def compact(image, noise, center):
    """Return center, peak, width, relative RMS of a circular Gaussian, or None."""
    u, v = np.rint(center).astype(int)
    if min(u,v) < 5 or u+5 >= image.shape[1] or v+5 >= image.shape[0]:
        return None
    y, x = np.mgrid[v-4:v+5, u-4:u+5]
    z = image[y,x]
    valid = np.isfinite(z)
    if valid.sum() < 65 or not valid[3:6,3:6].all():
        return None
    x, y, z = x[valid], y[valid], z[valid]
    z = z - np.median(z)
    peak = np.max(z)
    if peak < 15*noise:
        return None
    def residual(p):
        cx, cy, width, amp, sky = p
        return sky + amp*np.exp(-((x-cx)**2+(y-cy)**2)/(2*width**2)) - z/peak
    fit = least_squares(residual, [*center, .9, 1., 0.],
                        bounds=([u-2,v-2,.4,0.,-1.], [u+2,v+2,3.,3.,1.]))
    cx,cy,width,amp,_ = fit.x
    rms = np.sqrt(np.mean(fit.fun**2))
    if (not fit.success or np.linalg.norm(fit.x[:2]-center) > 1.5
            or not .60 < width < 1.55 or rms > .10 or amp < .6):
        return None
    return np.array([cx, cy, peak*amp, width, rms])


def reference_peaks(frames):
    _, image, noise = frames["f146"]
    peaks = maximum_filter(np.nan_to_num(image, nan=-np.inf), size=11)
    y, x = np.where((image == peaks) & (image > 20*noise))
    trail = np.vstack([d[["outside_x","outside_y"]].to_numpy()-[0,Y0] for d,_,_ in frames.values()])
    result = []
    for xy in np.column_stack([x,y]):
        if np.linalg.norm(trail-xy,axis=1).min() < 10:
            continue
        fit = compact(image, noise, xy)
        if fit is not None:
            result.append(fit)
    return np.stack(result)


def mapping(frames, refs, refresh):
    ids = {b: list(df.dataset) for b,(df,_,_) in frames.items()}
    if MAPPING.exists() and not refresh:
        m = json.loads(MAPPING.read_text())
        if ids != m["frames"] or not np.allclose(refs[:,:2], m["anchors"], atol=1e-5, rtol=0):
            raise ValueError("Field changed. Refresh and verify the WCS predictions.")
        return {b: np.array(m["median_xy"][b]) for b in BANDS}
    headers = {h["dataset"]:h for h in json.loads((OUT/"wfi09_headers.json").read_text())}

    def transform(name, sky=None):
        image = RomanImage(name, 1083)
        try:
            if (image.header_hash != headers[name]["header_sha256"]
                    or image.version != headers[name]["version"]):
                raise ValueError(f"Changed archive header for {name}")
            wcs = image.meta["wcs"]
            if sky is None:
                return np.stack(wcs(refs[:,0], refs[:,1]+Y0))
            return np.column_stack(wcs.invert(*sky, with_bounding_box=False)) - [0,Y0]
        finally:
            image.close()

    # An arbitrary common sky anchor cancels in differences between bands.
    anchor = ids["f146"][len(ids["f146"])//2]
    sky = transform(anchor)
    with ThreadPoolExecutor(4) as pool:
        medians = {b:np.median(list(pool.map(lambda name: transform(name, sky), ids[b])), axis=0)
                   for b in BANDS}
    save(MAPPING, dict(anchor_frame=anchor, frames=ids, anchors=refs[:,:2].tolist(),
                       sky_deg=sky.T.tolist(), median_xy={b:a.tolist() for b,a in medians.items()}))
    return medians


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh-wcs", action="store_true")
    args = parser.parse_args()
    frames = {b:median_image(b) for b in BANDS}
    refs = reference_peaks(frames)
    predicted = mapping(frames, refs, args.refresh_wcs)
    matched = []
    for i, ref in enumerate(refs):
        fits = {"f146": ref}
        for b in BANDS[1:]:
            _, image, noise = frames[b]
            fits[b] = compact(image, noise, predicted[b][i])
        if all(f is not None for f in fits.values()):
            matched.append(dict(index=i, fits={b:f.tolist() for b,f in fits.items()}))
    if len(matched) < 10:
        raise ValueError("Fewer than ten compact sources in common")
    idx = [m["index"] for m in matched]
    xy = refs[idx,:2]
    target = frames["f158"][0][["outside_x","outside_y"]].mean().to_numpy()-[0,Y0]
    half = len(idx)//2
    near = np.argsort(np.linalg.norm(xy-target, axis=1))[:half]
    bright = np.argsort(-refs[idx,2])[:half]
    design = np.column_stack([np.ones(len(idx)), (xy-target)/100])
    centers = json.loads((OUT/"nmsr08_secondary.json").read_text())["primary_reference_centers"]
    summary = {}
    for b in BANDS[1:]:
        delta = np.array([m["fits"][b][:2] for m in matched])-xy
        shift = delta - (predicted[b][idx] - predicted["f146"][idx])
        med = np.median(shift,axis=0)
        target_delta = (np.array(centers[b]["centroid_and_width_pix"][:2])
                        - centers["f146"]["centroid_and_width_pix"][:2])
        plane = np.linalg.lstsq(design, shift, rcond=None)[0][0]
        subset = np.stack([med, np.median(shift[near],axis=0), np.median(shift[bright],axis=0), plane])
        consistent = np.all((np.sign(subset[:,0]) == np.sign(target_delta[0])) &
                            (abs(subset[:,0]-target_delta[0]) <= .2))
        summary[b] = dict(target_drift=target_delta.tolist(), field_median=med.tolist(),
                          robust_scatter=(1.4826*np.median(abs(shift-med),axis=0)).tolist(),
                          nearest_half=subset[1].tolist(), brightest_half=subset[2].tolist(),
                          linear_at_target=plane.tolist(), drift_minus_median=(target_delta-med).tolist(),
                          shared_horizontal_drift=bool(consistent))
    output = dict(units="pixels, x then y, relative to F146, image coordinates start at (0,2250)",
                  fit_columns=["x","y","peak_uJy_per_pixel","width_pix","fractional_rms"],
                  compact_references=len(refs), matched=len(idx), target_xy=target.tolist(),
                  closest_distance=float(np.linalg.norm(xy-target,axis=1).min()),
                  summary=summary, sources=matched)
    save(OUT/"nmsr08_field_registration.json",output)
    print(len(idx), "matches out of", len(refs), "closest", output["closest_distance"])
    print(json.dumps(summary,indent=2))


if __name__ == "__main__":
    main()
