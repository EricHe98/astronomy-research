# Replay the evolved-star census

Run from `negative-results/post-agb-dr4` in a clean checkout. Python 3.12.14 with NumPy 2.5.5, pandas 3.1.2 and SciPy 1.18.1 was used. The first command needs only those three packages, no network, archive cache, account or plotting software. Leave assertions on.

```sh
python verify.py
python verify.py --export ../../data/cache/agb-export
```

The export adds Matplotlib 3.11.2. It checks the same results, then writes the figure and four tables to the requested directory. The velocity, brightness and along-scan tables are `vel.csv`, `g.csv` and `al.csv`. The exposure table `coverage.csv` includes 28,218 star–product pairs (26,687 distinct products), including uninspected products and both time bounds. Missing flux is deliberate. Only the crowded P037 has target fluxes for auditing synthetic dates. Its measurements are unusable for dust inference.

The verifier rebuilds 69 ledger rows, the orbit checks, both controls, all matches and balance tests, RV calibration and per-star permutation tails. It checks every selected image ID against its inventory, the start and end times, every stored neighbour term, the full pilot failure and separate synthetic W1/W2 dates. The power calculation enumerates discordant counts with and without shared disc stars. Tests check the five- versus six-pair Holm boundary, unchanged matches across table definitions, a known sinusoid, an undersampled series, aliases, daily grouping, parallax and the mass function. The default run compares the ledger and nested statistics numerically, including hashes of the input data and LF-normalised roster. The verifier also prints the benchmark-only and remaining disc counts, the velocity-constrained lobe sizes for V421 CMa, and the fixed-period fits and conditional minimum stellar semi-amplitude for HD 93662. These retrospective checks leave the frozen ledger intact. The figure is regenerated on export. Font rendering may vary between platforms.

## Products and conventions

- [sample.csv](sample.csv) holds the frozen input. The legacy `wd` field is the row key P plus the source paper's table number. Keep identifiers as strings. Columns include the printed Gaia ID, both releases, DR4 coordinates, literature flags, published distance and bounds in pc, extinction in magnitudes, temperature in kelvin, log₁₀ luminosity in solar units and WISE pilot selectors. The paper's B flags include suspicions. WISE values can be saturated.
- [epochs.json.gz](epochs.json.gz) contains the compact replay data, not raw images. The keys are `stars`, `nss` and `rsr`. For each star, `cat` contains the selected Gaia fields, `products` names the official Parquet files, and `g`, `vel` and `al` are arrays in the order shown in the exports. `ir.inventory` maps filenames without suffix to release and SIA time bounds. `ir.frames` is a split-orientation table keyed by filename. The two response arrays come from the [WISE spectral responses](https://wise2.ipac.caltech.edu/docs/release/allsky/expsup/sec4_4h.html).
- [ledger.csv](ledger.csv) joins the outcomes by `key`. Times and periods are days, velocities km/s, angles mas except for the scan angle (degrees). G amplitudes are magnitudes. `G_alias_peak` and `RV_alias_peak` are the next distinct periodogram peaks beyond one inverse baseline. `G_alias` and `RV_alias` mark agreement within 10% of each catalogue period, half or double, in listed order. Blanks mean no result. The frozen `flag` uses the original three main tables. `full_main` adds `nss_multiple_orbits`, and `with_supp` also counts supplementary two-body and acceleration rows. The added fits have separate orbital and pulsation columns. In PulsationSB1, the second period, eccentricity and amplitude describe the proposed orbit. `base_*` and `balanced_*` identify control mates for disc stars. The six K columns count recoveries per 128 trials. No matching algorithm sees the outcome. Infrared counts refer to frames, including frames with at least one affected pixel. A fit count is an intermediate success before whole-field exclusion.
- [checks.json](checks.json) holds the complete matching and sensitivity results, orbital diagnostics, velocity tests against published data, and response-weighted dates and spans. Infrared wavelengths are µm, fluxes µJy and times UTC MJD. For each WISE response the same linear interpolation coefficients weight flux and time. The reported bounds include every contributing bin, including wings. About 14% of the integrated W2 response weight lies above 5 µm. The endpoint extension is a diagnostic only.

## Rebuild from public archives

This separate workflow downloads public metadata, epoch products and thousands of image cutouts into the ignored `../../data/cache/agb/` directory. It needs requests 2.34.2, Astropy 8.0.3, PyArrow 26.0.1 and the plotting dependencies above. Use a fresh cache for a new snapshot. The roster and write commands replace derived files. Run in a disposable worktree to compare with the released snapshot.

```sh
python roster.py
python gaia.py
python bulk.py
python archive.py gaia
python archive.py catalog
python cloud.py
python extract.py
python cloud.py P113 P024 P014 P018
python extract.py P113 P024 P014 P018
python spectra.py
python sweep.py
python bundle.py
python verify.py
```

The default cloud and extraction calls run only the first five stars. The extra four follow the frozen amendment. The expected pilot decision is false. The sweep refuses a passing pilot and examines flags only in the remaining fields. It interleaves releases and detectors, first 12 then blocks of 32. It stops on the first vetoed block. Preserve the archived snapshot if a service changes. Only after reviewing any changes, `python verify.py --write` regenerates the ledger, checks and PNG.

**Gaia.** [TAP](https://gea.esac.esa.int/tap-server/tap/) supplies DR3/DR4 identities and DR4 catalogue fields. DataLink gives epoch astrometry in batches of eight. [Public bulk products](https://cdn.gea.esac.esa.int/Gaia/gdr4/) provide G and single-source RVS rows via source-ID range selection. Use the [G](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) and [RVS](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html) time columns in TCB days from JD 2455197.5. Require a finite G, positive signal-to-error and at least one CCD. Median-combine adjacent records within 0.001 d. Require valid RVS velocities and positive errors. Group by integer TCB day and use median velocity and median error with a 0.3 km/s floor added in quadrature. G uses uniform weights. Velocity searches use inverse variance. The frequency step is at most 0.1 divided by the baseline, covering 2–3,000 d in G and 60–3,000 d for velocities. Power is fractional weighted variance removed by a sinusoid with a free mean.

Use AGIS-accepted [along-scan samples](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) and add the barycentric correction in ns before day conversion. Fit five parameters to transit medians, with median formal error divided by √N and a 0.05 mas minimum. No attitude covariance is fitted. For [orbital solutions](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html) periastron is relative to the Gaia reference epoch. Project the photocentre with both node choices. The mass function in solar units is 1.036149 × 10⁻⁷ P K³ (1−e²)³ᐟ² for days and km/s. The BTA dates use UT as a sub-day approximation. A timing shift of seconds is negligible here.

**SPHEREx.** [IRSA](https://irsa.ipac.caltech.edu/Missions/spherex.html) SIA queries use a 0.0006° radius. Read the science, flags, variance, instrument PSF and wavelength calibration from the public Level 2 files. Propagate the Gaia positions, proper motions and nonnegative parallax to each exposure. Use a 13-pixel fit radius, tilted sky and joint Gaia, 2MASS, SEIP and AllWISE scene. Reject poor QA, nonzero FINAST and targets within 3.2 pixels of a chip edge. Our choice is stricter than the [standard photometric mask](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/SPHEREx_Expsupp.pdf#page=45). We allow only SOURCE on fitted pixels and exclude a star on any OVERFLOW or BLOOM within 1.5 pixels. The scene, cutout reader and synthetic responses adapt the repository's [earlier white-dwarf study](https://github.com/EricHe98/astronomy-research/pull/30) to these much brighter fields.
