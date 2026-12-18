"""Re-fit by observing block and compare the one- and two-peak alternatives."""
import argparse
import json
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from m13_october import ROOT,E,rows,write
from m13_reduce import PERIOD,T0,orbit
from m13_orbit import fit,design,independent_columns
from m13_validation import modulation_patch


def get(name):
    return json.loads((E/(name+".json")).read_text())


def save(name,d):
    (E/(name+".json")).write_text(json.dumps(d,indent=2,allow_nan=False)+"\n",encoding="utf-8",newline="\n")


def export_november(folder):
    """Only this optional step needs the frozen November pixel replay."""
    with np.load(folder/"data/cache/G_11_registered.npz") as f:
        ms = json.loads(str(f["metas"]))
        z,g = design(ms,f["nuis"],"11")
        cs = orbit(ms)
        signed,_ = modulation_patch(f,z,cs,g,np.ones(len(ms),bool))
        original = rows(E/"m13_G_11_lightcurve.csv")
        assert [m["dataset"] for m in ms]==[r["dataset"] for r in original]
        assert np.allclose(f["flux"][0],[float(r["flux_uJy"]) for r in original])
        # The seven visit indicator columns are regenerated at fit time.
        write(E/"m13_november_basis.csv",
              [dict(dataset=m["dataset"],**{f"z{j}":f"{v:.12g}" for j,v in enumerate(f["nuis"][i])})
               for i,m in enumerate(ms)])
        save("m13_november_map",dict(signed_map=np.where(np.isfinite(signed),signed,None).tolist(),
                                      plate=f["plate"].tolist()))


def solve(y,z,c):
    z = independent_columns(z)
    v = np.linalg.lstsq(np.column_stack([z,c]),y,rcond=None)[0]
    return y-z@v[:z.shape[1]],v[z.shape[1]:]


def jk_error(samples):
    a = np.asarray(samples)
    return np.std(a,axis=0)*np.sqrt(len(a)-1)


def analyze(month):
    octo = month=="10"
    full = get("m13_october_full")
    report = full["full"] if octo else get("m13_november_map")
    nominal = full["full"]["primary"] if octo else full["november"]
    records = rows(E/("m13_october_all.csv" if octo else "m13_G_11_lightcurve.csv"))
    basis = records if octo else rows(E/"m13_november_basis.csv")
    assert [r["dataset"] for r in records]==[r["dataset"] for r in basis]
    ms = [dict(dataset=r["dataset"],bmjd_tdb=float(r["bmjd_tdb"]),
               effective_s=float(r["exposure_s"])) for r in records]
    y = np.array([float(r["flux_uJy"]) for r in records])
    n = np.array([[float(v) for k,v in r.items() if k.startswith("z")] for r in basis])
    z,_ = design(ms,n,month)
    blocks = np.array([int(m["dataset"][14:17]) for m in ms])
    if octo:
        # Two opening frames share the first full observing block.
        blocks[blocks==3] = 4
    phase = ((np.array([m["bmjd_tdb"] for m in ms])-T0)/PERIOD)%1
    bin_id = (10*phase).astype(int)
    c,d = orbit(ms),orbit(ms,PERIOD/2)
    signal,beta = solve(y,z,c)
    _,double = solve(y,z,d)
    _,flexible = solve(y,z,np.column_stack([c,d]))
    main = fit(y,z,c,blocks)
    assert abs(main["phase"]-nominal["phase"])<1e-7 and abs(main["amp"]-nominal["amp"])<1e-7
    def summarize(use):
        corrected,b = solve(y[use],z[use],c[use])
        ids = bin_id[use]
        _,coeff = solve(y[use],z[use],np.column_stack([c[use],d[use]]))
        t = np.arange(10000)/10000
        mat = np.column_stack([fn(j*2*np.pi*t) for j in (1,2) for fn in (np.cos,np.sin)])
        peak = t[(mat@coeff).argmax()]
        return np.r_[np.linalg.norm(b),np.arctan2(b[1],b[0])/(2*np.pi)%1,peak,
                     [corrected[ids==i].mean() for i in range(10)]]
    stats = summarize(np.ones(len(y),bool))
    loo = np.stack([summarize(blocks!=i) for i in np.unique(blocks)])
    assert np.isfinite(loo).all()
    err = jk_error(loo)
    if octo:
        scale = report["control_snr_mad"]
        cal = report["calibration_fraction"]
        extra = [report["fundamental_with_harmonic"]]
    else:
        ratios = np.array([float(r["snr"]) for r in rows(E/"m13_G_11_controls.csv")])
        scale = 1.4826*np.median(abs(ratios-np.median(ratios)))
        cal = get("m13_G_11_review")["calibration_fraction_median"]
        extra = [get("m13_nov_native_fit")["fit"],get("m13_G_11_fit")["orbital_with_second_harmonic"],
                 get("m13_G_11_systematics")["fit_with_psf_shape_centroid_and_registration_terms"]]
    # A conservative sensitivity envelope, not a calibrated probability interval.
    amp_se = max(nominal["se_amp"],main["se_amp"],err[0])*max(1,scale)
    phase_se = max(nominal["se_phase"],main["se_phase"],err[1])*max(1,scale)
    amp_shift = max(abs(v["amp"]-stats[0]) for v in extra)
    phase_shift = max(abs(v["phase"]-stats[1]) for v in extra)
    residual = signal-c@beta
    bin_rms = np.mean([residual[bin_id==i].mean()**2 for i in range(10)])**.5
    # Allow a coherent waveform error at the observed binned-residual scale.
    # A sinusoid of semi-amplitude A has RMS A/sqrt(2). For a small phase
    # rotation the quadrature amplitude is approximately 2*pi*A*dphase.
    amp_half = max(amp_se,np.sqrt(2)*bin_rms)+cal*stats[0]+amp_shift
    phase_half = max(phase_se,np.sqrt(2)*bin_rms/(2*np.pi*stats[0]))+phase_shift
    binned_err = np.maximum(err[3:]*max(1,scale),bin_rms)+abs(stats[3:])*cal+amp_shift
    info = dict(n=len(y),blocks=len(loo),control_scale=scale,calibration_fraction=cal,
                block_jackknife=err[:3].tolist(),amp=stats[0],phase=stats[1],peak=stats[2],
                loo_peak_range=[min(loo[:,2]),max(loo[:,2])],amp_error_floor=amp_se,
                phase_error_floor=phase_se,amp_model_shift=amp_shift,phase_model_shift=phase_shift,
                amp_envelope=amp_half,phase_envelope=phase_half,
                bin_means=stats[3:].tolist(),bin_half_widths=binned_err.tolist(),
                bin_counts=np.bincount(bin_id).tolist(),one=beta.tolist(),two=double.tolist(),
                flexible=flexible.tolist(),bin_rms=bin_rms)
    return info,report


def plot(result):
    navy,teal,rust = "#18344c","#037774","#bc541d"
    fig = plt.figure(figsize=(10,7.1),facecolor="white")
    fig.text(.075,.93,"A similar infrared rhythm a month later",weight="bold",fontsize=19,color=navy)
    fig.text(.075,.883,"M13G    /    Roman F146     •     One orbit takes 2 hours 54 minutes",fontsize=12,color=navy)
    grid = fig.add_gridspec(2,2,left=.105,right=.925,bottom=.19,top=.81,width_ratios=[2.4,1],
                            wspace=.23,hspace=.41)
    limit = max(np.nanmax(np.abs(np.array(b["signed_map"],float))) for _,b in result)
    for j,(v,b) in enumerate(result):
        ax,sky = fig.add_subplot(grid[j,0]),fig.add_subplot(grid[j,1])
        t = np.linspace(0,1,501)
        ax.axhline(0,color="#cad4da",lw=.85)
        for k,name,color,style in [(1,"one",teal,"-"),(2,"two",rust,"--")]:
            a,c = v[name]
            ax.plot(t,a*np.cos(2*k*np.pi*t)+c*np.sin(2*k*np.pi*t),color=color,ls=style,lw=2,
                    label="One peak" if k==1 else "Two peaks only")
        harmonics = np.column_stack([fn(j*2*np.pi*t) for j in (1,2) for fn in (np.cos,np.sin)])
        ax.plot(t,harmonics@v["flexible"],ls=":",color="#63538b",lw=2,label="Both terms")
        ax.errorbar((np.arange(10)+.5)/10,v["bin_means"],yerr=v["bin_half_widths"],fmt="o",
                    color=navy,mfc="white",mew=1.5,ms=5,capsize=3,label="Data")
        title = ("2 October · WFI02" if j==0 else "4–5 November · WFI14")+f"     /     {v['n']} exposures"
        ax.set_title(title,loc="left",color=navy,fontsize=11,weight="bold")
        ax.set(xlim=(0,1),ylim=(-.106,.106),xticks=[0,.25,.5,.75,1],ylabel="Flux change (µJy)")
        ax.spines[["top","right"]].set_visible(False)
        if j:
            ax.set_xlabel("Fraction of one orbit")
        else:
            ax.legend(loc="lower center",bbox_to_anchor=(.5,-.014),ncol=4,frameon=False,fontsize=8,columnspacing=1.1)
        im = sky.imshow(np.array(b["signed_map"],float),origin="lower",cmap="RdBu_r",vmin=-limit,vmax=limit,
                        extent=[-5.5,5.5,-5.5,5.5],interpolation="nearest")
        sky.scatter(0,0,marker="+",s=90,color="black",lw=1.6)
        sky.set_xticks([]); sky.set_yticks([])
        sky.set_title("Variable light",fontsize=11,loc="left",color=navy)
        fig.colorbar(im,ax=sky,shrink=.95,pad=.04,label="µJy / pixel")
    fig.text(.075,.078,"Bars allow for observing blocks, residual scatter, calibration and tested model shifts.",fontsize=10,color=navy)
    fig.text(.075,.043,"Maps use the same scale. The cross marks the radio position. Detector orientations differ.",fontsize=10,color=navy)
    fig.savefig(E/"m13_full_comparison.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--export-november",type=Path,help="Completed directory from reproduce_m13g.py --pixels")
    a = p.parse_args()
    if a.export_november:
        export_november(a.export_november)
    result = [analyze(m) for m in ("10","11")]
    u,v = [q[0] for q in result]
    summary = dict(october=u,november=v,phase_difference_minutes=(v["phase"]-u["phase"])*PERIOD*1440,
                   phase_envelope_minutes=(v["phase_envelope"]+u["phase_envelope"])*PERIOD*1440,
                   two_harmonic_peak_difference_minutes=(v["peak"]-u["peak"])*PERIOD*1440)
    save("m13_error_budget",summary)
    plot(result)
    for t in (u,v):
        print({k:round(float(a),6) for k,a in t.items() if not isinstance(a,list)})
    print({k:a for k,a in summary.items() if not isinstance(a,dict)})
