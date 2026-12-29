# Replay the southwest spectra of SN 1987A

## Offline from a clean clone

Use Linux Python 3.12, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2 for the reference rendering. No archive cache, credentials or network are required after package installation. From the repository root run

```sh
cd investigations/sn1987a-ring
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 verify.py
python3 verify.py --audit
python3 figure.py
git diff --check
```

The first command in Python integrates the spectra, checks the reported fluxes, peaks and stress tests and recovers imaging decisions. The audit adds red-centroid shifts, individual angular results, repeat visits, opposite-pair deletions, mask variants, native fluxes and 300 injection trials. Figures use **ring.png**. Text and numerical checks are independent of font rendering.

## Archive extraction

Run in a separate checkout because the following commands replace the reduced products. Add Astropy 8.0.3 and Requests 2.34.2. All versions here refer to the tested environment. Use the same directory and shell variables as above.

```sh
python3 obtain.py off
python3 obtain.py all
python3 reduce.py all
python3 native.py
python3 synthesis.py
python3 tracers.py
python3 verify.py --audit
git diff -- sources.csv native.csv
```

The first two commands check footprint exclusions and prefetch strips. The later commands also fetch missing inputs. Raw files stay in the ignored repository data/cache directory. Use an empty cache to test a new archive reduction. Do not combine a cached header and a new data strip if MAST has reprocessed a product. HTTP byte ranges must return 206 with the requested offsets. A truncation warning on the header-only request is expected. Full images are unnecessary.

**Selection.** On 28 December 2026 we joined dbo.CaomObservation to dbo.CaomPlane by observationTID at [MAST TAP](https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync). We selected public HST and JWST products under SN-1987A, SN1987A, SN 1987A or SN1987-A, then expanded to target or program title containing 1987A for spectroscopy, including the separately named NIRSpec pointings. The exact rows supersede evolving search results.

* [frames.csv](frames.csv) lists 25 WFC3/UVIS visit drizzles (F625W and F657N), 12 usable NIRCam i2d images and eight parallel-field exclusions. Times are archive start MJDs. Filter 657 means F657N. The other five codes are wide bands. The five NIRCam pointings are program visits, not five on-target observations. No averaging of off-source pointings.
* [sources.csv](sources.csv) identifies each of 71 on-source products plus the [SVO F150W profile](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=JWST/NIRCam.F150W). Resolve filenames with [MAST](https://mast.stsci.edu/) as mast:JWST/product/ or mast:HST/product/ followed by the filename. SHA-256 covers big-endian SCI bytes read in row order, excluding headers. For G140M concatenate the velocity slice and then the broad slice, including overlap. For SVO hash the returned XML. The same 27 individual F150W exposures feed the three F150W mosaics. Count them once as observations.
* For exact stage order see [JOURNAL.md](JOURNAL.md). The original stages used cal, test and hold subsets. Running all now only replays the frozen measurements. The catalogue times come from the archive, spectral dates from DATE-BEG. Data from NASA/ESA Hubble and NASA/ESA/CSA Webb obtained at STScI's Mikulski Archive for Space Telescopes, including [GO 7575](https://www.stsci.edu/jwst-program-info/program/?program=7575) and [GO 7806](https://www.stsci.edu/jwst-program-info/program/?program=7806).

## Products and conventions

* **images.npz** holds name, sky-grid scene (0.020″ sampling), local PSF, star centroid, translation offset and accepted anchor mask per visit image. Hubble values are electrons/s resampled as surface values, compared only within a filter. Webb values are MJy/sr. The WCS anchor is 83.8667°, −69.26975°. Center at +0.070″ west, −0.015″ north relative to this position in the September 2022 Hubble reference. Use median translations from stars within 45 mas of the median offset, requiring at least three. The two very bright stars do not enter mosaic registration. Median normalized, sky-subtracted reference stamps give PSFs. Cross-convolve dates within each filter.
* **native.csv** follows the three visits in native.py, nine exposures in sequence per visit, then the three corresponding mosaics. Columns give anchor count, W/N shift in arcsec, eight nonoverlapping arc fluxes and ten local-star aperture fluxes in µJy. Invalid or off-array stellar stamps can be blank or NaN. This diagnostic uses local SIP Jacobians, median repair for missing pixels, no PSF matching and no pixel-level DQ refit. Use whole-visit medians. The diagnostic does not calibrate the mosaics by a universal factor.
* Disk azimuth starts 6.24° south of west and increases counterclockwise on the north-up, east-left image. Sector numbers are zero-based. For the flux ledger, arc index 6 means sectors 19–21. In the wider half-ring test shift the origin of the triples from sector 1 to 0 and sum indices 4–7. The masks define projected sky regions only.
* **lines.npz** prefixes keys 0–6 in the order of the seven s3d products in sources.csv. The v grid is 299792.458(λ/λ₀ − 1) − 286.7 km/s, λ₀ = 1.6440 or 5.3401693 µm. Barycentric cube wavelengths are already corrected. The historical systemic convention is heliocentric, a negligible difference here. The arc, wide and half arrays store continuum-subtracted flux **per native channel** and angular bin in 10⁻²³ W/cm². Sum directly. For each spaxel interpolate linearly between the two median sidebands at |v| = 4,050–5,000 km/s. Convert MJy/sr with the WCS pixel solid angle and |dν/dv| at each channel. The step check doubles the 16 × 16 aperture quadrature. Coverage arrays record minimum finite area over all three line windows.
* For MIRI, synthesis.py also prints an alternative registration to the Hubble F657N scenes at the same endpoint choices. It leaves the original F444W-based result intact. The offline 200 mas stress extends the original 50 and 100 mas shifts and uses the saved fast maps.
* The maps are continuum-subtracted mean surface brightness in the red, central and blue intervals. valid requires finite residuals throughout the windows. m maps pixel displacement into west and north arcsec. xy is the WCS reference pixel for the nominal coordinate. Subtract offset in sky coordinates. Registration is normalized correlation with an optical slow-line or infrared continuum reference. For the photometric check wideband contains wavelength in µm, raw µJy in the aperture, coverage and photon response divided by wavelength. microJy converts individual continuum-subtracted spectral bins to contributions to F150W.
* For the retrospective expansion check, red_flux holds the fast-window integral per native spaxel with the same units as arc. red_moment sums channel flux times velocity in km/s. The offline verifier reconstructs all seven original arc sums and moments from these maps, checks every contributing spaxel against valid and uses each UTC start in sources.csv to carry aperture boundaries back or forward from the explosion. For the velocity of newly received light, divide the change in summed red_moment by the change in summed red_flux at fixed aperture. The conservative all-directions comparison includes the entire central ellipse out to a deprojected 1.30″. No inference depends on missing spaxels filled with zero. The audit also compares sums at eight shifted centers against the archive extraction. Finite cube data can still include pipeline interpolation or residual detector artifacts.
* **tracers.npz** adds a retrospective extraction. Running tracers.py independently downloads missing header, SCI and DQ ranges and checks them against this file. Each transition and epoch has product, two inclusive byte ranges, SHA-256 for header/SCI/DQ, optical velocity, summed MJy/sr values and a factor converting those sums to original flux units per channel. All 22 strips require finite, unflagged spaxels in their full aperture union. Stock s3d background and residual-fringe steps were skipped. The primary extraction does not use ERR or DQ. A successful cube check does not certify detector pixels.
* Columns 0–7 cover the original sectors, 8 the full ellipse, then alternating southwest and full at eight bearings and each of 50 and 100 mas, using 8×8 subpixels for the shifts. Subtract a line between median bands **after** summing, hence small differences from the primary table. At 1.257 µm and for paired hydrogen use +600…1,100 and +3,650…4,200 km/s by default. Other lines use the original symmetric bands. Paα uses the wavelength ratio 1.87561/1.28216 to predict where the alternative Paβ velocities would fall. The alternate silicon template shifts the 1.257 profile by the exact 1.6459/1.6440 wavelength ratio. For each line independently the stress uses relative early/late scales 0.9/1.1, 1 and 1.1/0.9.
* shift stores all eight bearings at 50 mas then 100 mas. continuum, step, blur and wave are extraction variants, not independent data. See synthesis.py for the archive-only work. The offline verifier starts at reduced spectra, maps and these variants. It cannot redo detector calibration or establish independent astrometry from scratch.
