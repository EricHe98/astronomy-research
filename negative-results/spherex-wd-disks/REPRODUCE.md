# Replaying the 52 white dwarfs

Run from the public repository root. The offline replay starts with extracted fluxes, includes rejected measurements and needs no archive credentials or cache. Python 3.12.14, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1 and Matplotlib 3.11.2 were used. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1 for small matrix fits.

~~~sh
cd negative-results/spherex-wd-disks
python -m pip install numpy==2.5.5 pandas==3.1.2 scipy==1.18.1 matplotlib==3.11.2
python verify.py --calibrate
python verify.py
python verify.py --export ../../data/cache/disk-tables
~~~

The first command after installation stops after the identity, exposure, blank, injection, calibration and benchmark checks. The second recomputes the decision table and checks it against [ledger.csv](ledger.csv). The last command writes portable long tables, the complete window scores and a fresh figure into the requested directory. Use `python verify.py --write` to refresh the tracked ledger and figure. The default check compares the computed columns with the ledger before export. Different fonts or compression libraries can change PNG bytes. The verification output includes WD 0145+234’s retrospective difference colours and the 700, 1,115 and 1,950 K injection counts. These diagnostics do not change the ledger.

**Frozen record.** In a clone containing [4ba5553](https://github.com/EricHe98/astronomy-research/commit/4ba5553642596641e0af4b6ff78d876c0ba9664d), run the following separately from the repository root for the original extraction and selection results. It uses the historical path and bundle, including the superseded errors. The current verifier runs the old and corrected endpoint selectors on the new extraction and prints the 400-draw selection check, exact two-statistic recovery counts and sensitivity thresholds.

~~~sh
git worktree add --detach ../atlas-frozen 4ba5553642596641e0af4b6ff78d876c0ba9664d
cd ../atlas-frozen/investigations/spherex-wd-disks
python verify.py
~~~

## Reading the atlas

[atlas.json.gz](atlas.json.gz) contains one record per star keyed by the short name in [sample.csv](sample.csv). The two coordinates in the roster are coarse cutout centres in degrees. **Use the Gaia rows in the atlas for astrometry.** The first row of each release is the WD. The remaining rows cover neighbours within 20″ at 2026.0. Proper motions are mas/yr with cos δ included in the RA component. Use strings for all Gaia IDs.

~~~python
from bundle import load, expand

a = load()
s = a["stars"]["2326+049"]
print(s["dr4"][0])
x = expand(s["exposures"])
print(x.groupby(["release", "status"]).size())
print(expand(s["history"]))
~~~

- Each exposure has the full IRSA product stem, release, detector, UTC MJD start / midpoint / end and rejection status. Accepted rows include effective wavelength and bandwidth (µm), flux and formal error scaled up by reduced χ² scatter (µJy), retained template power, registration offsets in pixels, fit correlation, neighbour transfers, alternative PSF fit and pointing shift envelope. Reference and blank suffixes are zero-based. Missing values stay missing. A blank is a real displaced sky position. A transfer is a recovered increment per unit injected signal. In schema 2, `neighbours` stores each close source as a zero-based fit_sources index, signed response and fitted µJy separated by colons. A vertical bar separates sources. The verifier recomputes `leak_flux` as the sum of absolute products. The exposure table also records FINAST, the count of FULLSAMPLE pixels in the fitting circle and a chip-edge proximity indicator.
- The exported spectra group channels by detector and observing window. The mean time of a bin cannot replace the exposure times. Per-bin errors are marginal. Use the covariance function in [spectra.py](spectra.py) for a joint fit. Paired channels share an exposure ID to the left of the detector token. Their midpoint difference must be below 0.01 s.
- History contains WISE visits with counts, times and two signed fluxes with errors in µJy. The mep and signed fields retain quality and deblending counts as na,nb pairs. A visit needs six accepted measurements per band. Published IRAC fluxes are in µJy. The seip table keeps the 20″ field at nominal epoch 2010 and its IRAC aperture fluxes, separately from the dated observations. External DR1 bins are in **mJy** and are used only for comparison. Synthetic WISE points use an empirical transfer and record the size of the extrapolation term. For each band, use the same response and interpolation coefficients as the synthetic flux to weight bin MJDs. Bin times use the measurement weights. The lo/hi dates encompass exposure starts and ends of all bins with nonzero contribution, including weak response wings. The baseline ends at the last weighted MJD in that band.
- The ledger contains every star. Gates are listed in window order. R is the predicted-total-flux fractional residual at 4–5 µm, err is the median single-window propagated uncertainty, T is the one-temperature dust fit in kelvin, and change is the reduction in χ². For Test C, frozen and common label the two endpoint rules on the updated data. D4–D6 list window numbers, signed contrasts in units of total error and three-error fractional thresholds. In state_tests.csv, clean refers to the SPHEREx scene. Test B also vetoes historical crowding. WISE_predictions.csv includes the local threshold divided by the WISE median. The triggers file is empty when no disk passes. The W1 and W2 lists are in MJD order, separated by vertical bars. An empty cell means unavailable.

## From public images

This separate route needs network access, Astropy 8.0.3 and requests 2.34.2. It downloads many GB. Run it in a fresh checkout to avoid reusing cached responses or fits. The ignored cache is under data/cache/spx. The image reader makes public byte-range requests. No cloud account or job submission is involved.

~~~sh
python -m pip install astropy==8.0.3 requests==2.34.2
python archive.py gaia
python archive.py catalog
python cloud.py
python cloud.py --compare
python extract.py
python bundle.py
python verify.py
~~~

Gaia queries use anonymous asynchronous TAP jobs. IRSA TAP provides AllWISE, NEOWISE-R, 2MASS and the Spitzer Enhanced Imaging Products list. Query strings, radii and columns are in [archive.py](archive.py). Archive snapshots can change. Inspect the input hashes and exposure identifiers before comparing a new release. The original run also used IRSA image-server cutouts for the first three benchmarks. [cloud.py](cloud.py) obtains matching detector rows, including the compressed flag tiles, from the public NASA IRSA bucket. It shares lookup tables only when detector and calibration UUIDs match. The comparison checks all three pixel planes on the common detector footprint, both calibration arrays and the observation time for one image per release and detector. Chip-edge delivery boxes differ. [extract.py](extract.py) uses the same PSF fit for both routes. Reference stars constrain relative repeatability. The independent IBE delivery checks the reader, with the same sky photons.

[ancillary.py](ancillary.py) reads the two-column IRAC appendix from the Paper I TeX source, the Montréal log g = 8 DA and DB grids and WISE photon response tables. [bundle.py](bundle.py) records the catalog and inventory file hashes, stage-one measurements, failed-exposure reasons and a deterministic injection subsample. [model.py](model.py) and [states.py](states.py) perform the three tests. The [journal](JOURNAL.md) records selection, checks and limitations. Source data retain their archive terms.


## Attribution and integrity

The input bundle SHA-256 is c67356407312ab21ea546a0a163f4f474aac4032edbf9d49bdf2928d22b72503. The camera data are from NASA SPHEREx at IRSA, [DR1](https://doi.org/10.26131/IRSA678) and [QR3](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-releases/). Other inputs include ESA Gaia DR3/DR4, NASA/IPAC AllWISE, NEOWISE-R, 2MASS and Spitzer, the [Montréal White Dwarf Database](https://www.montrealwhitedwarfdatabase.org/), [Montréal cooling grids](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) and [WISE response functions](https://wise2.ipac.caltech.edu/docs/release/allsky/expsup/sec4_4h.html).

The comparison columns reproduce a subset of Binned_SPHEREx_Spectra.csv from Anonymous (2026), [Classifying White-Dwarf Infrared Excesses with SPHEREx DR1 Spectra](https://doi.org/10.5281/zenodo.25224938), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected the 49 common Gaia IDs and retained wavelength, flux density and uncertainty. The original deposit uses SPHEREx, Gaia DR3, unWISE, 2MASS and VISTA Hemisphere Survey material. The prior fluxes never enter the photosphere, dust or transfer fits.
