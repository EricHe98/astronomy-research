# Reproducing J0413+0721

From the repository root, run `cd leads/j0413-debris`.

Run from this directory on Python 3.12. The reference run used Windows, Python 3.12.14 and one BLAS and OpenMP thread. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1 before starting Python. Keep assertions enabled. The scripts write raw and intermediate files only under the ignored data/cache directory, or set J0413_CACHE to an absolute scratch directory. Within it the target directory is wd-debris/gas/j0413.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 astropy==8.0.3 matplotlib==3.11.2 requests==2.34.2 pyarrow==26.0.1 astropy-healpix==2.0.1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python evidence.py --offline
python figure.py
```

The offline verifier starts from the archived profile pixels and the 382 exposure records in the JSON. It repeats the +300 km/s stack with and without the suspect pixel, reconstructs all ten SPHEREx means, recomputes their total error scales from formal noise, scatter and the archived blank, jackknife and profile diagnostics, and matches simultaneous registered exposures by pointing ID and MJD. It then redraws the figure. This checks the reduced measurements. The original pixels, individual Sloan integrations, PSF fits, atmosphere grids and survey selection require the archive workflow below.

Running `figure.py` alone redraws [the figure](debris.png) from [the measurements](evidence.json) offline. It requires no external files. Panels A and B use the wide-sideband absorption pixels and the three calcium windows. Panel C uses the updated helium solution and the older-data predictive mean ± one template standard deviation. D uses absolute positions, the reference floors and a separate last-pass diagnostic. E shows unbinned samples and the full-data profiles, with the excluded region shaded. F compares the eight-band fits. The line stack has 120 km/s bins, inverse diagonal variance weights and full propagated covariance. Models are averaged through the same bins. The open symbol in B drops just the 8554.60 Å sample and recomputes the weighted mean and error. Teal rings in C denote the registered three-band test. The open 4.64 µm point relies entirely on raw Level 2 pointing.

## Just the star

Allow several GB for the original 382 SPHEREx cutouts, 582 NEOWISE cutouts, six X-ray files, Gaia time series and Sloan products. Repeating a download resumes missing files. Use a fresh cache to test acquisition from scratch. Network errors or changed inventories must be investigated before comparing results.

```sh
python source.py
python gas_spx.py
python evidence.py
```

The last command writes target.json in the target cache. Compare it with evidence.json after omitting the latter's survey key. Only the slow line integrations, masked refits and ZTF resampling are memoized by code and input digests. Image extraction is repeated by gas_spx.py. After changing that code rerun extraction before evidence.py. To redraw a changed target, run the full build below or supply the new target.json as evidence.json in a separate working copy.

| Input | Retrieval and checks |
|---|---|
| [Sloan DR20](https://www.sdss.org/dr20/) | BOSS v6_2_1, field 103932, MJD 60615, catalogue 63050395130112188, fibre 234. Both full and lite spectra must identify SDSS 76299650, the expected field, catalogue and MJD, and have identical coadds. Check RACAT/DECCAT within 0.05″ and PLUG_RA/DEC within 1″ of the Gaia position. Primary RA/DEC describe the field. Read the two MJD_EXP extensions separately. Plate controls come from spField. Daily wavelengths are vacuum Å. The DR17 SpecObjAll box includes non-primary spectra. |
| [Gaia DR3](https://gea.esac.esa.int/archive/), [Pan-STARRS DR2](https://catalogs.mast.stsci.edu/panstarrs/), [Data Lab](https://datalab.noirlab.edu/) | Target within 18″ in Gaia, controls within 710″. Require unique PS1 116820633605753453 and UKIDSS DR11+ GCS 442399812861 on frame 442381638589, each within 0.5″ after propagating Gaia DR3 to epochMean (MJD) and 2005.9711 respectively. Legacy Surveys DR10 tractor box ±0.038° for neighbours. |
| [IRSA](https://irsa.ipac.caltech.edu/), [unTimely](https://unwise.me/data/neo7/untimely-catalog/) | Nearest AllWISE source, CatWISE 2020 cross-check and tile 0640p075 in both WISE bands, epochs 000–015. The motion analysis uses neither CatWISE fitted motions nor single-exposure detections. ZTF DR24 light curves, 2″ cone. |
| [SPHEREx](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/SPHEREx_Expsupp.pdf) | SIA collections spherex_dr1 and spherex_qr3, 0.0004° search, 0.055° image cutouts centered at J2016.0. Require 264 and 118 distinct image URLs and no duplicate detector/time pair. No cubes. |
| Stellar and flux standards | [Montréal DA/DB](https://www.astro.umontreal.ca/~bergeron/CoolingModels/), [Pecaut & Mamajek 2013 and online dwarf sequence, 2022.04.16](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt), [SVO filter profiles](https://svo2.cab.inta-csic.es/theory/fps/) and [CALSPEC Vega 011](https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits). Use photon or energy weighting from DetectorType. |
| Retrospective model checks | [Warwick DB/DBA grid](https://warwick.ac.uk/fac/sci/physics/research/astro/people/tremblay/modelgrids/) from the [Montréal atmosphere code](https://warwick.ac.uk/fac/sci/physics/research/astro/theses/elenacukanovaite.phd.pdf#page=64), he-grid_v3.tar. [ATMO 2020](https://arxiv.org/abs/2003.13717) equilibrium 1,100 K, log g 5, [SVO ID 13](https://svo2.cab.inta-csic.es/theory/newov2/ssap.php?model=atmo2020_ceq&fid=13&format=ascii). Both hashes are in `sha256.review`. |
| Earlier work | [VizieR](https://vizier.cfa.harvard.edu/) 6″ all-table query. Preserve the matching A168 row. The all-table response, date headers and order can change. The full search script also queries SIMBAD by name and position. |

The SHA-256 dictionary covers the input products including all cutouts and unTimely catalogues. Dynamic FITS headers and live catalogue ordering may change byte hashes. Compare names, detector, time, wavelength, quality decisions and per-image fluxes before interpreting a mismatch. Every image, including skips, is indexed in spherex.images. Fluxes there have formal errors. Use spherex.bins for the larger empirical errors.

## Entire blind search

The survey code is included to keep this result independently runnable. The same calibration and search underlie [J2307−0002](https://github.com/EricHe98/astronomy-research/pull/22). Allow at least 8 GB extra. The first commands obtain [Gentile Fusillo et al.](https://warwick.ac.uk/fac/sci/physics/research/astro/research/catalogues/), the DR20 Astra 0.8.1 white dwarf summary and the daily trace mask. Use a cache dedicated to this replay if running both investigations. The optional local Montréal White Dwarf Database cross-reference only augments printed names.

```sh
python gas_sample.py
python gas_archive.py legacy
python gas_archive.py pilot
python gas_blind.py pilot
python gas_results.py pilot
python gas_archive.py survey
python gas_blind.py survey
python gas_results.py survey
python gas_prior.py
python evidence.py --full
python figure.py
```

The final two commands require the target steps above. The full build writes evidence.json and debris.png. Compare all six survey.sha256 values. The 16,754-file manifest hash starts cd0ad450f71d and the full score hash starts b75099fd929d. Keep rows with missing coverage. The original search and its full replay yielded identical score tables. The original J0413 build rechecked every input spectrum against that manifest.

## Numerical conventions

- Exact source IDs are strings in the JSON. Survey scores are dimensionless. The native daily measurements carry separate noise and continuum sensitivity. Positive widths have the sign of the named phenomenon. Time stamps are release MJDs, fractional Julian years for UKIDSS, and heliocentric Julian dates for the ZTF period scan. The Sloan date labels a visit. No timestamps are phase connected across instruments.
- For y = F/C − 1, direct noise uses 1/C and continuum noise uses −F/C². Estimate F/C by smoothing the observed ratios separately within each line with a 100 km/s Gaussian and inverse normalized variance weights. Scale the shared continuum covariance and the per-line 2% floor by the outer product of these ratios. Freeze that estimate across profile models and EW calculations. This is first-order propagation. Only the no-line scores (`z`, `wing`, `members`, `gls`) and `sigma_null` use F/C = 1. Blank sky is additive. The main EW error adds the maximum shift under three alternative continuum fits in quadrature with `sigma`.
- The original profile integrals use 2¹⁷ scrambled Sobol draws, increased to 2²¹ for the pair and symmetric three-component shapes. Use the independent scramble to assess integration error. The main and alternate log integrals differ by at most 0.012. The ring's speed arrays contain percentiles 2.5, 16, 50, 84 and 97.5. Inclination is unconstrained. Give each of the six families prior 1/6, or 1% to the ring and 99% shared equally among the others. Include Pa14 with a 2 Å Gaussian nuisance term. The `no_pa14` run excludes its window and recomputes the three-window continuum. The seven-family magnetic extension uses 1/7 each and the analogous 1% stress test.
- The optical fit interpolates magnitude tables in log gravity and temperature. Extinction coefficients in band order appear in gas_sed.py. Dust weights use log-uniform 500–2,500 K and 0.03–1.5 solar radii. Companion weights average complete integer M5–T2 templates with 0.36 mag correlated scatter and 0.16 mag in each colour, using 29 nodes per dimension. Changing from 17 to 47 nodes in the reference test moved the log ratio by 0.006. Models assume no inter-epoch change beyond the stated floors.
- Use retrospective.ir[0] for the displayed prediction. The three older bands are integrated through their passbands. SPHEREx predictions interpolate the stellar continuum in log flux and log wavelength and sample a reddened Planck curve at weighted bin centres. They do not predict individual molecular features. Each red fit uses a common profile-error term and a 7% correlated photosphere term. The `forecast` and `require_bright_reference` checks use the original fixed DR3-based fit. In the latter, `red` retains the registered subset of the 4.05 µm band, while `three` excludes both long bands entirely. The older-band χ² for the illustrative dwarf uses its typical flux at the fitted distance and reddening. The subtype is chosen by the scatter-integrated evidence. Use the scale quantiles in retrospective.ir for the updated result.


## Replaying the retrospective checks

The default acquisition includes all inputs needed below. The target-only run carries a frozen list of 24 comparison IDs. The full run checks that list against the parent survey. A missing spectrum is an acquisition error, never a non-detection. Dynamic archive responses can have a different byte order or header date.

| Product | Input and method |
|---|---|
| Sloan red camera | Match SDSS 76299650 in both spFrame-r1 extractions 00375520 and 00375521. Evaluate each WSET Legendre series on zero-based detector indices mapped to [−1,1], then exponentiate base 10. Store sky, trace, mask and adjacent counts. The spectrum extensions in the full star file are already rebinned. In spike_check set inverse variance to zero in each suspect interval **before** measuring. The replaced interval uses exposure 1 flux and inverse variance scaled by the continuum ratio and its inverse square. |
| Smooth-continuum null | Use log g 8, 12/13/14 kK and He/H = 10³⁰, 10⁵ or 10² from the 1D ML1.25 grid. Multiply air wavelengths by 1.0002747, interpolate Fν/λ² onto the BOSS grid, match the median observed/model ratio away from the triplet and retain native inverse variances and masks. Pass noiseless flux through `region` and `measures` with both normal and strict masks. Only seven samples cover 8400–8770 Å. |
| Methane | Use registered images at 3.0–3.68 µm split at 3.21 and 3.40. Convert ATMO Fλ to relative Fν, approximate each response as Gaussian with the supplied bandwidth as FWHM, and redden both shapes. Subtract the helium photosphere. Propagate the band covariance through a linear interpolation from the two flanks minus the centre. Fit one nonnegative amplitude per shape, with no radius constraint. |
| [Gaia DR4](https://gea.esac.esa.int/archive/) | In a 25″ TAP cone require the exact source ID. Use DataLink EPOCH_PHOTOMETRY, EPOCH_PHOTOMETRY_CCD and EPOCH_SPECTRUM_XP, CSV with VALID_DATA=false. [CCD times](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry_ccd.html) are barycentric TCB days relative to JD 2455197.5. Use only within-instrument differences. Keep AF1–9 readings with zero photometric flags, finite positive flux and error, at least four per transit. The fixed ZTF frequency is tested with a free phase and a 0.5% error floor. Flip residual signs by groups separated by more than one day. Inject random phases with a 40 s boxcar attenuation. |
| Red prism sensitivity | Order eligible non-triggering Sloan matches with RUWE below 1.3 by distance in G and BP−RP scaled by 0.35 and 0.07 mag. Use the nearest 24 and the 21 gas standards. Skip bit 128, masked indices and windows with fewer than nine good samples. Fit an equal-weight quadratic and three equal-area Gaussians at detector coordinates 36.21, 36.66 and 37.55 (approximate GaiaXPy 3 dispersion, σ = 0.85 samples). Scale the ratio of summed area to summed continuum by 123 Å/sample. This is instrumental contrast, not calibrated spectroscopy. Compare the greater of propagated noise and delete-group scatter with the field scatter, adding the field scatter divided by √24 in quadrature as an approximate baseline uncertainty. A slope-only continuum and altered widths are diagnostics. |
| [NEOWISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/) | Use IBE neowiser/p1bm_frm with INTERSECT=CENTER and 0.08° intensity cutouts. Keep signed forced amplitudes on frames with positive quality and central coverage. Fit a Gaussian of FWHM 6.1″ or 6.4″ on 2.75″ pixels, local plane and neighbours within 22″. Recompute with a 12% broader target model. Take medians over 21 passes separated by gaps over 60 days, normalize by each source’s median, and divide by the median relative flux of four bright field stars. Compare passes 14–20 with 0–13 within each scan parity, then average. Take the larger of 11 year-block jackknife error and ten control RMS, then add the larger profile or quality shift in quadrature. No per-pixel artifact masks were used for this auxiliary test. |
| [eROSITA](https://heasarc.gsfc.nasa.gov/FTP/srg/data/erosita/erass1/obs/084/065/) | eRASS1 tile 065084, processing 010, bands 024 (0.2–2.3 keV) and 023 (2.3–5 keV). Evaluate the proper-motion-corrected nested HEALPix index at NSIDE 65536 and 12 checks at 3′. Compare counts and exposure maps. Integrate the Poisson likelihood for nonnegative source counts with a flat prior and fixed background. Divide by 0.75 times exposure to obtain a rate. The 99.87% limit reproduces UL_B. The stored vectors are 90%, 95% and 99.87%. |

The X-ray conversion uses the [survey convention](https://www.aanda.org/articles/aa/pdf/2024/02/aa46773-23.pdf#page=12), an absorbed power law with index 2 and hydrogen column 3 × 10²⁰ cm⁻². Stellar fits give E(B−V) = 0.07–0.22. A [typical Galactic gas-to-dust ratio](https://adsabs.harvard.edu/pdf/1978ApJ...224..132B#page=1) could put the column at roughly 4–13 × 10²⁰ cm⁻². The soft conversion depends on that choice and the unknown plasma spectrum. Use the measured rate limit divided by the appropriate response factor for a different model. The quoted luminosities are conditional, with another approximately 5% distance contribution.

### Comparing physical models

- **Magnetic alternative.** Diagonalize spin–orbit and linear magnetic terms within the Ca II 3d and 4p levels at fixed magnetic quantum number, using [NIST level energies](https://physics.nist.gov/PhysRefData/Handbook/Tables/calciumtable6.htm). Sum squared dipole amplitudes with the unpolarized angular factors. Verify the zero-field wavelengths and 1:9:5 strength ratio before allowing the same factor-of-two outer-line freedoms as the orbital model. Uniform priors span 0–60 T, absolute viewing cosine 0–1, intrinsic Gaussian width 10–155 km/s and common velocity ±120 km/s. The emission model omits the forbidden fourth transition and radiative transfer. Use 2¹⁸ scrambled Sobol points per main run. Halving field spacing from 0.25 to 0.125 T with a new scramble moves log evidence from 10.09 to 10.11 (effective sample sizes 325 and 326). Two additional scrambles with the suspect region removed give ring weights within 0.2 percentage points. The K absorption calculation uses the same upper term. Hydrogen uses normal Zeeman splitting with an optional broad Lorentzian component, independent strength, width, velocity and continuum. These profile comparisons have no correction for trying several lines and fields.
- **Absolute position test.** Align the K frame, both WISE bands and five red SPHEREx channels to the propagated star. Use the average epoch for each WISE band and the signed-flux-weighted mean of red MJD-AVG values (2026.0913 in Julian years, J2016.0 at MJD 57388.5). Require centroid optimizer success, positive curvature and a residual Newton step below 0.0001″. See `spherex.centroid.red` and `red_no6` for each pass with and without detector 6. Keep W1/W2 covariance measured on the same 30 disjoint stars. Include red curvature, pass-deletion covariance and the two held-out stars’ outer products. Add per-axis floors 0.06″ (K) and 0.12″ (others), or 0.15″ and 0.30″. For each measurement a stationary contaminant shifts the centroid by its flux fraction times the contaminant-to-star displacement. Fit one free sky position by generalized least squares with nominal fractions 0.675, 0.886, 0.951 and 0.87, then 0.50, 0.75, 0.80 and 0.75. Do not multiply by the earlier slope or two-epoch odds.
- **Infrared prediction.** Keep DR3 passbands, replace the astrometric prior, and integrate over the K/W1/W2 temperature–area posterior for each of four stellar solutions. For each template, take the Gaussian distribution of the linear scale measured from SPHEREx with its full covariance. Invert the weighted mixture CDF. The template weights use only the older infrared measurements. These intervals describe consistency across instruments, without reweighting the original forecast by how well it did. The separate joint geometry test integrates projected blackbody annuli to one solar radius with T proportional to radius⁻³⁄⁴, at 5° tilt intervals. Compare to a free single temperature and area. Gas edges use the median projected velocities. The grid is illustrative, without a prior on coplanarity or a derived tilt probability. For a projected edge speed v, the minimum inclination to reach radius R is arcsin(v√(R/GM)). Use the stellar radius for the inner gas edge and the 30° dust inner radius for the outer edge. The three-band example uses `photometry.limits`. The eight-band one uses `retrospective.ir[0].geometry.limits`.

### Coverage and audit

At the J2016 coordinate (63.36047639°, +7.35240537°), query ESO and CADC ObsCore by point-in-footprint (exclude TESS and VLASS at CADC), MAST CAOM within 10″, and Keck KOA with 45″ cones in HIRES, LRIS, DEIMOS, NIRES, MOSFIRE, ESI, NIRC2, NIRSPEC and KCWI. Check the exact Gaia ID for mean and epoch RVS. These live inventory queries and the literature search are described separately from the hashed measurement inputs.

The pre-review PR head was 51cdad3. Replaying its existing selection and cached measurements reproduced the original JSON and figure. The later `c4c0413` snapshot precedes the continuum correction, counterpart and registration checks. The cleanup used cached measurements plus two public model inputs. The DR4 TAP retry returned HTTP 503. For this version, check all 46 XP series, both red-camera extractions, 582 NEOWISE and 382 SPHEREx images. Compare every field of target.json with evidence.json except survey. Repeated cached extraction tests implementation consistency. Independent evidence comes from different instruments and epochs.

For a consistency check after both builds, run the following in this directory. It compares the two records, checks that the calibration stars, frames and decisions were retained, and makes sure the mask sensitivity includes both exposures.

```python
from pathlib import Path
import json
from gas_spx import P

full = json.loads(Path("evidence.json").read_text(encoding="utf-8"))
survey = full.pop("survey")
assert json.loads((P / "target.json").read_text(encoding="utf-8")) == full
r = full["retrospective"]
assert (survey["spectra"], survey["usable"], len(survey["flags"])) == (16754, 16666, 17)
assert len(r["xp"]["stars"]) == 1 + 24 + 21
assert len(full["spherex"]["images"]) == len(full["sha256"]["spx"]) == 382
assert {x["name"] for x in r["neowise"]["frames"]} == set(full["sha256"]["neo"])
assert len(r["neowise"]["frames"]) == 582
assert sum(x["usable"] for x in r["neowise"]["bands"].values()) == 562
assert len(r["detector"]) == 2
for name in ("first", "second", "coadd"):
    assert len(r["spike"][name]["deletions"]["edge"]["members"]) == 3

import numpy as np

opt = full["optical"]
assert survey["flags"][5]["sdss_id"] == "70865248"
assert survey["flags"][12]["sdss_id"] == opt["identity"]["sdss"] == "76299650"
m = opt["emission"]
np.testing.assert_allclose(
    [m["total"], m["sigma_null"], m["sigma"], m["combined_error"]],
    [20.61763, 3.47530, 3.77528, 6.58392],
    atol=1e-5,
)
drop = r["spike"]["coadd"]["panel_b"]["dropped"]["measure"]
assert min(drop["members"]) > 0 and round(drop["z"], 2) == 6.53
assert len(opt["atmosphere_null"]) == 9
for grid in opt["atmosphere_null"]:
    for mask in ("normal", "strict"):
        assert abs(grid[mask]["area"]) < 0.01 and abs(grid[mask]["z"]) < 0.002
assert "no_pa14" in opt["profiles"]
for fit in opt["profiles"].values():
    odds = np.exp([v["log_evidence"] for v in fit["fits"].values()])
    assert len(odds) == 6
    np.testing.assert_allclose(odds / odds.sum(), fit["weights"]["nominal"], rtol=1e-7)
s = full["spherex"]
assert [(b["n"], b["unregistered"]) for b in s["bins"][-5:]] == [
    (21, 0),
    (21, 0),
    (23, 0),
    (60, 8),
    (61, 61),
]
three = full["require_bright_reference"]["three"]
assert three["n"] == 3 and round(three["amp"], 2) == 1.02
red = [t for t in s["images"] if t["status"] == "ok" and t["wl"] > 2.45]
for key, subset in (("red", red), ("red_no6", [t for t in red if t["det"] != 6])):
    result = s["centroid"][key]
    assert all(t["success"] for t in [result, *result["passes"]])
    mjd = np.average([t["mjd"] for t in subset], weights=[t["flux"] for t in subset])
    assert abs(result["mean_year"] - 2016 - (mjd - 57388.5) / 365.25) < 1e-6
assert round(s["centroid"]["red"]["passes"][2]["offset"][1], 2) == 0.69
```

Credit belongs to the eROSITA Consortium, HEASARC, Gaia/DPAC, SDSS, Pan-STARRS, UKIDSS, Legacy Surveys, WISE/NEOWISE, unWISE, unTimely, ZTF and SPHEREx teams, their facilities and funding agencies, and to IRSA, MAST, NOIRLab, CDS, SVO and the model providers. Survey products retain their original terms.
