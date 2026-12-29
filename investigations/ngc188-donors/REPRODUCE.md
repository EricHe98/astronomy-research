# Reproduce the NGC 188 measurements

From a clean clone, start in the repository root. Offline replay uses Python 3.12, NumPy and SciPy. Plotting also uses Matplotlib. No network, archive credentials or local cache are needed once the packages are installed.

```bash
cd investigations/ngc188-donors
# Setup only, in a suitable virtual environment
python3 -m pip install numpy==2.5.5 scipy==1.18.1 matplotlib==3.11.2
# Offline from here
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 verify.py --figure /tmp/ngc188.png
```

Omit `--figure` for a numerical replay. Add `--export /tmp/ngc188.csv` to write a fresh decision ledger at an unused path. The verifier checks the compressed input checksum, sky and RV geometry, frozen predictions, selection, masses, mirror-orbit tests, signed RVS predictions, 756 recoverability trials and both CSVs. It never imports the archive client. The reference image was rendered on Windows. A cache-free Linux clone with Python 3.12.14 and the versions above gave identical RGBA pixels, although PNG compression differed.

## Tracked inputs and outputs

- [roster.csv](roster.csv) transcribes [Gosnell et al. Table 1](https://arxiv.org/abs/1510.04290). The historical periods are context. The spectroscopic seeds are from the machine-readable WIYN studies below. For example the 4970 seed is 1002.6 d vs 1002.76 in the historical roster.
- [observations.json.gz](observations.json.gz) contains reduced measurements for 21 historical stars and 42 controls, keyed by WOCS number. Gaia identifiers are strings. `al` rows give barycentric JD(TCB) − 2400000, scan position angle in degrees, along-scan parallax factor, median centroid and adopted uncertainty in mas, CCD count and blend/multipeak flag. `total` counts original field transits. `vel` rows give HJD − 2400000 and WIYN km/s. `precision` is the internal error. `rvs` rows give barycentric JD(TCB) − 2400000, km/s and error for valid Gaia velocities. Flag counts retain all transits. Never interpret a missing velocity as zero.
- `shape` gives P in days, e, ω in degrees and periastron HJD − 2400000. `literature` gives K and uncertainty. `nss` stores the Gaia catalogue solution, with periastron relative to JD 2457936.875. `primary` gives mean, 16th and 84th percentile masses from stellar modeling. `px` is uncorrected DR4 parallax and error in mas. All time conversions neglect the small HJD–BJD and time-scale differences between instruments for long orbits. Do not time short eclipses with these conversions.
- [forecast.csv](forecast.csv) stores the sky fits for 15 systems before the speed comparison. Pass flags refer only to the numerical rule, before applying the independently defined population. [ledger.csv](ledger.csv) includes unconstrained circular scan maxima even for unsuitable targets, assigned comparison waveforms, measured K, ratios, mass functions and selected masses. A blank denotes an unavailable or uninterpretable quantity. The two boundary cases retain their raw forecasts without derived speed ratios. Decimal checks allow 0.00011 absolute plus 1 ppm relative, except the two meaningless speed columns on the unresolved 0.456 d case. At Δχ² = 1.06 a tiny shift in the fitted tilt changes that prediction by 0.054 km/s between platforms against 1,352 km/s RMS. Allow 0.1 km/s there only. Identifiers, counts and decisions must agree exactly.
- [plot.py](plot.py) draws from the same arrays. The first panel projects scan residuals onto the major axis. Both alternative curves hold the other coordinates fixed. The fourth panel uses the published Gaia elements and independently profiled constant velocity for each sign. Do not use its visual fold to infer the period uncertainty.

### Recheck the ordinary-star alternative

[compare.py](compare.py) gives the four 2MASS PSC designations, Kₛ magnitudes and errors in `KS`. From [VizieR II/246/out](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=II/246/out) select Kmag < 15 within 13 arcmin of (11.5°, +85.2°). Match the four DR4 positions within 1″. Each is unique (0.01–0.17″), AAA quality, Cflg 000. Check the mass, M_G and M_Ks columns for M1.5V, M1V, M0.5V and M0V against the [2022.04.16 sequence](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt) accompanying [Pecaut & Mamajek](https://doi.org/10.1088/0067-0049/208/1/9). No external data or dust map is required on the offline path. The verifier prints the predicted G and Kₛ fractions, speed ratio and relative velocity amplitude in this order. `dynamics.same_scale` performs the 4535 common-orbit check with and without the 0.65644 d sinusoid.

## Archive rebuild

```bash
python3 -m pip install pandas==3.1.2 astropy==8.0.3 requests==2.34.2
python3 obtain.py
```

Use a fresh cache for a new retrieval. Products go to `data/cache/ngc188/` under the repository root. The archive script leaves the tracked input intact. For example, compare decoded content from the study directory with the command below. Gzip headers and server ordering can differ. Inspect any changed records before using them. Replacing the evidence requires a deliberate checksum update and a separate audit of both freezes.

```bash
python3 -c "import gzip,json; read=lambda p:json.load(gzip.open(p)); assert read('observations.json.gz')==read('../../data/cache/ngc188/observations.json.gz')"
```

[obtain.py](obtain.py) contains the exact ADQL and DataLink requests. The field match requires positions within 0.3″, |G−V| < 0.25 and agreement with the DR3 IDs in Narayan Table 2. The control pool uses SM and available epoch astrometry. Two rounds of nearest unused matches minimize (ΔG/0.3)² + (ΔBP−RP/0.5)². The maximum target offset was 0.223″. The original three Gaia benchmarks were a separate request.

Public inputs accessed 27 December 2026 UTC

- ESA [Gaia DR4](https://gea.esac.esa.int/archive/), [epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html), [single-transit velocities](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html) and two-body solutions. Credit ESA/Gaia/DPAC and the national institutions supporting DPAC. Both DataLink requests use VALID_DATA=false to retain flags. The script applies the analysis masks.
- WIYN Open Cluster Study via CDS/VizieR [J/AJ/137/3743](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/137/3743), orb1, and [J/AJ/171/102](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/171/102), tables 2, 3 and 6. Use all W-tagged velocities for the fitted orbits. The newer series incorporates the old observations, so the series cannot be concatenated. The 1888 seed is historical, with the revised Table 7 orbit compared in the journal.
- [Linck & Mathieu Table 2](https://content.cld.iop.org/journals/1538-3881/172/1/61/revision1/ajae76cdt2_mrt.txt), matched on WOCS and Gaia identifier. Published measurements retain the credits and terms of their respective sources.

obtain.nss_overlap requeries both main NSS tables. mass_bounds records m1_ref, m1, m2_lower, m2_upper, fluxratio_lower and fluxratio_upper for ORBITAL_M1 rows with null m2. The verifier reports both inclusive high-mass and infinite counts from draws 1–1024 and repeats the local short-period fit.
