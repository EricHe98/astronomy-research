# White dwarf searches

Only setting this goal activates the exception to the [charter](AGENTS.md).

## Goal to paste

```text
/goal Hunt for undiscovered white dwarf binaries with orbits under an hour and white dwarfs consuming rocky planetary debris. Follow WHITE_DWARFS.md and AGENTS.md in EricHe98/astronomy-research (chore/reset-research-charter until merged).

I approve both searches and free public data access. Skip the pitch and approval step for these two searches only. Choose and adapt the methods yourself, work on one search at a time, and pursue both. Require blind recovery of known systems and independent evidence for every lead.

Open one small, reproducible PR per genuinely new result that passes the charter. Log failures briefly and keep going until both searches are exhausted or I pause you. Never merge, spend money, contact researchers or submit findings. Notify me only of meaningful results, major changes of direction or blockers requiring my input.
```

## Two questions

**Can two dead stars circle each other in minutes?** A [prior search](https://arxiv.org/abs/2612.20959) tested 1.64 billion Gaia light curves for periodic signals. Use [individual Gaia DR4 measurements](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry_ccd.html) to catch narrow eclipses lost in visit averages. Model gaps across the 66 months.

- Blind benchmarks include ZTF J1539+5027, ZTF J2243+5242 and SDSS J0651+2844.
- Predict eclipse times in withheld ZTF or suitably fast TESS observations. Account for exposure length, time standards, missed cycles and possible orbital decay. Test pulsations, magnetic rotation, blends and alternative periods. Seek orbital velocities where spectra permit.
- Estimate period, separation and distance. Report merger time and gravitational-wave strength with mass assumptions when constrained. Claim decay only if a constant period fails across independent epochs.

**Can we catch a white dwarf swallowing the remains of a rocky world?** Look for irregular dips, months-long fades and changing warm dust emission. Compare stars with atmospheric metals to matched stars with similar detection limits. Allow for intermittent activity across Gaia, ZTF and TESS.

- Blind benchmarks include [WD 1145+017, ZTF J0328−1219 and ZTF J0923+4236](https://arxiv.org/abs/2404.04422), [SBSS 1232+563](https://arxiv.org/abs/2501.02050) for prolonged fading and [WD 0145+234](https://arxiv.org/abs/1910.04314) for infrared brightening.
- Reserve independent optical observations, [DESI DR1 spectra](https://data.desi.lbl.gov/doc/releases/dr1/) or [WISE infrared measurements](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/) for the deciding test. Check eclipsing stars, background sources, proper motion and contamination. A spectrum used for selection cannot independently validate the same feature.
- Separate evidence for past accretion, dust in orbit and ongoing destruction. Account for metal settling times. Estimate composition, dust temperature or orbital scales only where supported.

## Decision rules

1. Check prior work by name, coordinates and identifiers. Define the eligible sample, controls, thresholds and reserved evidence before inspecting it. Record blind benchmark misses and coverage gaps. Measure recovery with realistic injections and false alarms with matched controls.
2. Search the full eligible sample. Model survey sampling, correlated errors and the number of trials. Test the strongest competing explanation for each of the top one to five leads under nominal and skeptical priors.
3. Follow the charter’s PR gate. Keep bulk data outside Git and record rejections in [LOG.md](LOG.md). For each null result, quantify sensitivity and say what could reopen the search.
