"""Secondary checks of the fixed outer path with a separate reference and aperture."""
import itertools
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares

from inventory import CACHE, OUT
from measure_edge import load
from target_frames import Y0


def late_reference(df):
    images = []
    for row in df.itertuples():
        with np.load(CACHE / "edge" / (row.dataset + ".npz"), allow_pickle=False) as stamp:
            a = stamp["data"].astype(float) * row.microjy_per_dn_s
            a[stamp["dq"] & 7 != 0] = np.nan
        images.append(a - np.nanmedian(a))
    cube = np.stack(images)
    if not (df.iloc[32:].inside_x < -5).all() or df.iloc[32:].hga.any():
        raise ValueError("Reference is not free of the predicted target")
    return cube[:12] - np.nanmedian(cube[32:], axis=0)


def aperture_matrix(cube, track):
    """Measure each image at every predicted time, plus parallel edge controls."""
    shifts = np.r_[0, -np.arange(12,148,3), np.arange(12,148,3)]
    results = []
    y,x = np.mgrid[-5:6,-5:6]
    for cx, cy in track:
        gx, gy = round(cx)+x, round(cy)+y
        r = np.hypot(gx-cx, gy-cy)
        data = cube[:, gy+shifts[:,None,None], gx]
        sky = np.nanmedian(data[:,:, (r>=3.2)&(r<=4.8)], axis=-1)
        core = data[:,:,r<=2.0]
        count = np.isfinite(core).sum(axis=-1)
        values = (np.nanmean(core,axis=-1)-sky)*core.shape[-1]
        values[count < .75*core.shape[-1]] = np.nan
        results.append(values)
    return np.stack(results, axis=1)


def contrast(y):
    controls = y[1:][np.isfinite(y[1:])]
    if len(controls)<60 or not np.isfinite(y[0]):
        raise ValueError("Insufficient control positions")
    med = np.median(controls)
    sigma = 1.4826*np.median(abs(controls-med))
    return dict(excess_uJy=float(y[0]-med), scatter_uJy=float(sigma),
                robust_score=float((y[0]-med)/sigma), controls=int(len(controls)),
                at_least_as_high=int((controls>=y[0]).sum()))


def stack(cube, track):
    y,x = np.mgrid[-4:5,-4:5]
    output = []
    for a, (cx,cy) in zip(cube,track):
        valid = np.isfinite(a)
        w = map_coordinates(valid.astype(float), [cy+y,cx+x], order=1)
        s = map_coordinates(np.nan_to_num(a), [cy+y,cx+x], order=1)
        output.append(np.divide(s,w,out=np.full_like(s,np.nan),where=w>.7))
    return np.stack(output)


def center(image):
    y,x = np.mgrid[-4:5,-4:5]
    good = np.isfinite(image)
    def residual(p):
        a,dx,dy,width,constant = p
        return (constant + a*np.exp(-((x-dx)**2+(y-dy)**2)/(2*width**2))-image)[good]
    fit = least_squares(residual,[np.nanmax(image),0,0,1.3,0],
                        bounds=([0,-2.5,-2.5,.7,-np.inf],[np.inf,2.5,2.5,2.5,np.inf]))
    return fit.x[1:4]


def band_centers():
    output = {}
    for band in ("f146","f106","f158"):
        df, cube = load(band)
        keep = (~df.hga) & (df.inside_x>=5) & (df.outside_x>=5)
        path = df.loc[keep,["outside_x","outside_y"]].to_numpy()-[0,Y0]
        images = stack(cube[keep],path)
        halves = np.array_split(images,2)
        output[band] = dict(centroid_and_width_pix=center(np.nanmean(images,axis=0)).tolist(),
                            halves_xy_pix=[center(np.nanmean(h,axis=0))[:2].tolist() for h in halves])
    return output


def main():
    df, _ = load("f158")  # also verify the science and quality hashes
    cube = late_reference(df)
    track = df[["outside_x","outside_y"]].to_numpy()[:12] - [0,Y0]
    matrix = aperture_matrix(cube, track)
    indices = np.arange(12)
    diagonal = matrix[indices,indices]
    if not np.all(np.isfinite(diagonal[:,0])):
        raise ValueError("Missing aperture on the measured trajectory")
    aligned = np.nanmean(diagonal,axis=0)
    reverse = np.nanmean(matrix[indices,indices[::-1]],axis=0)
    fixed = np.nanmean(aperture_matrix(cube,track.mean(axis=0,keepdims=True))[:,0],axis=0)
    scores = []
    # A mask in image 2 obscures three off-trajectory positions. Use only complete
    # time pairs for the permutation comparison so each ordering has equal support.
    complete = np.isfinite(matrix[:,:,0]).all(axis=1).reshape(-1,2).all(axis=1)
    blocks = np.flatnonzero(complete)
    valid_time = (2*blocks[:,None]+np.arange(2)).ravel()
    for perm in itertools.permutations(blocks):
        order = (2*np.array(perm)[:,None]+np.arange(2)).ravel()
        scores.append(float(matrix[valid_time,order,0].mean()))
    aligned_images = stack(cube,track)
    positions = np.stack([center(np.nanmean(np.delete(aligned_images, [i,i+1],axis=0),axis=0))[:2]
                          for i in range(0,12,2)])
    c = center(np.nanmean(aligned_images,axis=0))
    scatter = np.sqrt(5/6*np.sum((positions-positions.mean(axis=0))**2,axis=0))
    output = dict(primary_reference_centers=band_centers(),
                  aperture=contrast(aligned), stationary=contrast(fixed),
                  reverse=contrast(reverse), moving_minus_static=contrast(aligned-fixed),
                  moving_minus_reverse=contrast(aligned-reverse),
                  halves=[contrast(np.nanmean(s,axis=0)) for s in np.array_split(diagonal,2)],
                  leave_one_min_score=min(contrast(np.nanmean(np.delete(diagonal,i,axis=0),axis=0))["robust_score"]
                                          for i in indices),
                  permutation_frames_one_based=(valid_time+1).tolist(), block_permutations=len(scores),
                  at_least_as_high=int(np.sum(np.array(scores)>=scores[0]-1e-12)),
                  centroid_xy_offset_pix=c[:2].tolist(), gaussian_sigma_pix=float(c[2]),
                  jackknife_xy_pix=scatter.tolist(), aperture_series_uJy=diagonal[:,0].tolist())
    (OUT / "nmsr08_secondary.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    print(json.dumps(output,indent=2))
    figure(cube,track,aligned_images)


def figure(cube,track,aligned_images):
    fig,axes=plt.subplots(1,3,figsize=(11,4))
    fig.subplots_adjust(left=.07,right=.97,bottom=.22,top=.8,wspace=.29)
    limit=.005
    for ax,sl,label in zip(axes[:2],[slice(0,6),slice(6,12)],["First six exposures","Next six exposures"]):
        img=np.nanmean(cube[sl],axis=0)
        ax.imshow(img[193:210,:18]*1000,origin="lower",extent=(-.5,17.5,192.5,209.5),
                  vmin=-1000*limit,vmax=1000*limit,cmap="RdBu_r",interpolation="nearest")
        px,py=track[sl].mean(axis=0)
        ax.add_patch(plt.Circle((px,py),2.45,fill=False,lw=1.5,color="#162d3f"))
        ax.set_title(label,pad=10,fontweight="bold",fontsize=11)
        ax.set_xlabel("Detector x (pixels)")
        ax.set_xticks([0,5,10,15])
        ax.set_yticks([195,200,205],["2445","2450","2455"])
    axes[0].set_ylabel("Detector y (pixels)")
    im=axes[2].imshow(np.nanmean(aligned_images,axis=0)*1000,origin="lower",
                      extent=(-4.5,4.5,-4.5,4.5),vmin=-1000*limit,vmax=1000*limit,
                      cmap="RdBu_r",interpolation="nearest")
    axes[2].set_title("All 12, aligned to the path",pad=10,fontweight="bold",fontsize=11)
    axes[2].set_xlabel("Offset from prediction (pixels)")
    axes[2].set_xticks([-4,-2,0,2,4])
    axes[2].set_yticks([-4,-2,0,2,4])
    fig.colorbar(im,ax=axes[2],fraction=.046,pad=.05,label="Residual (nJy per pixel)")
    fig.text(.07,.045,"F158 on WFI09    /    Circles mark the predicted mean position in each half. The left boundary is the detector edge.",
             fontsize=9,color="#365162")
    fig.savefig(OUT / "nmsr08_f158_motion.png",dpi=165)


if __name__ == "__main__":
    main()
