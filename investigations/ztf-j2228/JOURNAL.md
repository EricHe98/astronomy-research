# Research record · probable change in J2228’s light cycle

**21 December 2026 UTC.** This record separates how the target was found from the timing test a reader can repeat. It summarizes local decisions and files made during the search. It is not a public preregistration.

## Before opening this target's Gaia measurements

We were looking for sub-hour white dwarf pairs whose light changes twice per orbit. The survey filter saw times, relative brightness, uncertainties and series indices without names, positions or reference periods. It swept 8–60 minutes, refined up to 12 peaks and required support across years. A recovery meant a retained peak within one frequency resolution element of twice the orbital frequency. The additional shape test sought significant power in other harmonics. A period alone cannot classify a binary.

| Blind test in the original ZTF search | Usable | Result |
|---|---:|---|
| Seven reference binaries | 7/7 | All seven recovered. J0640, J2130, J1946 and J2055 also passed shape. J0526, J0533 and J2320 missed shape. |
| Other stars, including ordinary variables | 534/624 | 11 wave triggers, two with structure. Shifting the nights gave four triggers and none with structure. |
| Occultation-free tidal models in comparison stars | 305/336 per band | Correct frequencies in 138, 147 and 145 of 305 for periods of 16–30, 30–45 and 45–60 minutes. |
| Separate accelerating-clock exercise | 5 references, 74 usable controls | J1539, J2243, J0651, J0526 and J0533 recovered at the orbital or double frequency. No real or shifted comparison triggered. J0533 supplied no evidence for a nonzero acceleration. |

The original selection used aggregate Gaia colors and variability. It did **not** reserve variability amplitude for confirmation. Of 10,634 targets in the initial northern group, 4,662 were usable for waves. The screen gave 447 triggers including 91 with additional structure. Moving whole nights within the observing window left 59 and zero, respectively. Of 75 competitive with other periods, 53 had waves under 30 minutes and seven improved omitted-year predictions with curvature under both one and three harmonics. We also inspected 86 competitive waves in an erupting-star comparison group. Seven is a selected count, not seven detections of changing orbits. Long cycles, pulsation and spin also produce short waves.

J2228 was chosen on ZTF evidence. Its main 14.27987-minute wave alternates in depth. Both colors favor a positive period derivative at twice that period. A comparison with J0640 gave (+4 ± 4) × 10⁻¹² s/s and no gain. The public analysis reproduces the selected-object measurement. [calibration.py](calibration.py) repeats the seven named tests plus J2228, with additional shifted and injected cases. The repeat recovered all eight periods at twice the frequency. **Four of eight** night-shifted binaries still produced false peaks, on J0640, J2130, J1946 and J2055. None recovered its actual frequency. Shifts retain real within-night structure. In each injection band six of eight triggered but just three recovered the injected clock. The full 40-row output is written to the ignored cache as `controls.csv`. These deliberately difficult cases show why the initial filter cannot validate a period.

The larger population tallies above describe where we looked, and are not needed to fit this system or to interpret the held-out tests.

## Timing decisions

1. **ZTF only.** Match within 1.15″ of the moving position, keep g and r series with ≥12 good epochs. Use flag zero and remove airmass >2, image-fit χ >2, absolute sharpness >0.3, zero-point RMS >0.06 mag or offset >0.5″. A check on the original search input found a worst time difference of 0.451 s from rounded heliocentric dates. Normalize by median per series and per year when ≥10 points, clip at four robust scales and include an extra 0.65 times the series scale in the flux errors. Cap inverse standard errors at three times their median. Nights with more than ten points have their total weight reduced by 10/N. Fit two through six harmonics. Four were fixed for the predictions.
2. **Freeze.** The [forecast file](forecasts.json) SHA-256 is `2ce7cd492caefd935b5473ac99dccdd6246648cdf89dcf6d5b9d1b1ff46099c6`. Its frequencies, shapes, omitted-year solutions and best jump and break dates were saved before scoring Gaia. The choice between a break and a smooth change was open. The training losses differed by only 0.09.
3. **Gaia first.** Use only detector visits before the first ZTF point as primary. Normalize each detector by its median, weight usable exposures within each visit and group consecutive visits separated by at most a day. Require 12 groups, a positive scale at ≥3 times its largest uncertainty, ≥9 gain against constant, positive gain on dropping each season and the same direction including flagged data. All passed. The separate equal-weight and DR4 error-correction tests were added later. Within each group rotate all predicted phases together for both clocks. Separately change residual signs by group about the steady forecast.
4. **Pan-STARRS next.** After Gaia, commit to the identical ZTF predictions before reading the PS1 fluxes. Require ≥12 nights, a scale ≥3 errors above zero and gain ≥9 against **both** the constant and broken periods. Only the night count passed. Use PSF coverage ≥0.9, unmasked fraction ≥0.85, offset <0.6″, positive flux, fractional error <20%, one row per exposure and ≥3 visits per filter. Remove a separate mean per band. Add 4% noise in quadrature before empirical inflation. PS1's 12 excluded rows increase the gain if included. The detection table omits exposures with no cataloged detection. That can bias the depth at the faintest phases. We did not substitute fluxes extracted from the images. No cataloged PTF light curve within 2″ supplied a fourth timing series.

**Time correction on 21 December.** The first version used UTC for the PS1 midpoint. The [PS1 FAQ](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812205/PS1%2BFAQ%2B-%2BFrequently%2Basked%2Bquestions) specifies TAI. Converting to UTC first subtracts 34 or 35 seconds. The strict scale fell from 1.03 ± 0.32 to 0.93 ± 0.36, and the gains from 10.96 each to 8.32 and 7.65. We retained the original thresholds, observations, forecasts and phase draws. The test for smooth change back to the PS1 years failed. The passing primary Gaia test against a steady clock stands independently. No target was substituted.

Trials use the same random phase shift for all observations in a group, preserving the between-visit timing inside it. The scale error is the maximum of the weighted least-squares value and the delete-group and delete-year jackknife errors. The latter use the population standard deviation of the leave-one-out estimates times √(N−1). Negative best amplitudes are reported where relevant but contribute zero improvement over flat. The plots order observations by forecast, never by observed brightness. The shaded ranges include waveform and timing covariance from annual omissions and a 0.005-cycle calibration allowance per telescope.

## After the two tests

The [simultaneous fits](profiles.csv) use a local search around the identified frequency. Each passband in the “free bands” variant means ZTF g, ZTF r, Gaia G or pooled PS1 with separate filter zero points. These fits approximate Gaia's integration by matching the time variance of its live CCDs. The earlier predictions integrate them individually. The [broken-period alternative](models.csv) can move its transition continuously in the refit. Phase jumps try gaps between years. The weighted losses use empirical noise and are descriptive. They are not a global significance for a selected signal.

The [conditional comparison](weights.csv) uses the two earlier samples. Allow a baseline per Gaia season and PS1 filter, 3% shared noise per group, independent positive scales drawn from a normal with mean 1 and width 0.45 truncated at zero, and joint Gaussian perturbations of the ZTF fit from annual omissions. The stochastic alternatives add a shared random walk in phase going back from the first training visit, equally mixing 0.02, 0.06 and 0.15 cycles per square root year. The half-period alternative drops odd harmonics. These are finite examples, especially for the disk.

| Prediction family | Nominal prior | Skeptical prior |
|---|---:|---:|
| Smooth, with and without phase noise | 12.5% each | 0.5% each |
| Steady | 12.5% | 20% |
| One frequency break | 12.5% | 15% |
| One phase jump | 12.5% | 9% |
| Steady plus phase noise | 12.5% | 40% |
| Half-period only | 12.5% | 10% |
| Flat | 12.5% | 5% |

Monte Carlo integration is least reliable for steady plus phase noise. The effective count there is about 87 in 524,288 draws at the original errors, and the two halves differ by 0.17 in log evidence. With 40% more noise it rises to about 3,135. These are sensitivity calculations under chosen priors. Conditioning on the same smooth light curve gives identical likelihoods for an orbit, disk drift or light-travel delay. Their relative odds then stay at whatever prior odds one chooses.

## What would change the interpretation

We searched by coordinates, Gaia and VSX identifiers, name variants and the published 1,713.58282 s value, including 2026 preprints. We found no previous derivative measurement for J2228. This is provisional. A [contemporaneous, unreviewed analysis](https://skydex.org/lisa-dwd-15yr-gr-orbital-decay-gaia-dr4-9ccd) uses the same three archives for detached binaries. Its published summary also calls out TAI midpoints. J2228 is a feeding system. It is absent from the four new rate claims in that summary. The DESI DR1 white dwarf sample yielded no nearby primary spectrum. No usable phase-resolved stellar velocities were recovered. Some online Sloan queries timed out. We do not infer that spectroscopy is absent everywhere.

The main physical objection is that a gas stream's bright impact point can move. The light cycle supplies no reliable conjunction. Compare stellar motion and light over multiple epochs, look for phase motion of the helium line profiles and monitor for curvature reversing over a longer baseline. A timing paper in *MNRAS* would need independent reduction, deeper checks for disk state changes and phase-resolved spectroscopy for any orbital claim. No submission or outside contact has been made.
