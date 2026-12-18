# Reproducing the event-field tests

From the repository root run these checks with standard Python.

```sh
python investigations/microlensing/check_coverage.py
python investigations/microlensing/check_source.py
```

These recompute counts, offsets, leave-one-out residuals, split-sample decisions, matches and photometric windows from the saved measurements. They do not download images or refit individual stars.

For the full analysis use a clean Python 3.12 environment with [the locked dependencies](../../requirements.lock). The [journal](JOURNAL.md) gives the separate coverage queries. Run the following commands in order from the repository root. The scripts read public archive products and use the ignored cache under `data/cache/microlensing/`. The Hubble images alone occupy 719 MB. Roman uses byte ranges. A partial transfer can be resumed by repeating the relevant acquisition command.

```sh
python -m pip install -r requirements.lock
python investigations/microlensing/discovery_frames.py
python investigations/microlensing/registration.py
python investigations/microlensing/discovery_frames.py --guided
python investigations/microlensing/guided_test.py
python investigations/microlensing/mask_registration.py
python investigations/microlensing/event_astrometry.py
python investigations/microlensing/acs_frames.py
python investigations/microlensing/acs_photometry.py
python investigations/microlensing/acs_frames.py --may
python investigations/microlensing/optical_checks.py
python investigations/microlensing/control_scatter.py
python investigations/microlensing/field_figure.py
python investigations/microlensing/check_source.py
```

The discovery-frame scripts check header versions and raw array SHA-256 digests. The tangent-plane conversion uses cubic interpolation tested on a disjoint half-grid to 0.1 milliarcsecond. A fully masked area around a bright star causes an expected all-NaN warning while constructing the display image. All source fitting uses the original pixel grids. The ACS products are pipeline-drizzled images. Their headers omit native FITS checksums (status 2). The [April](evidence/acs_frames.json) and [May](evidence/acs_may.json) ledgers give file sizes, exposure times, identifiers and SHA-256 digests for exact comparison.

The two Gaia queries are stored in [the local field snapshot](evidence/gaia_field.json) and [the MOA comparison cones](evidence/moa_gaia_query.json). To refresh, use `--refresh-gaia` on the registration and event-astrometry commands. The latter downloads the two published MOA-II tables and the 2011–2014 OGLE alert lists. It retains crossmatches within 2.5 arcseconds and five days and reports a separate calculation excluding multiple alerts per event. OGLE pages can be revised. The [comparison ledger](evidence/event_astrometry.json) records the inputs used here.

The original [discovery](PLAN.md), [guided](GUIDED_TEST.md) and [source](SOURCE_TEST.md) decisions are separate. The first two tests have insufficient samples. The replacement calibration uses 4-connected groups of 5–89 saturated pixels away from the target. It matches their centroids to Gaia DR3 and uses the median translation. Aperture magnitudes in the ACS tables are on the AB system without aperture corrections. The clump windows are diagnostic only. The optical comparison uses a 0.06-arcsecond reciprocal match between April filters, then a 0.10-arcsecond persistence test between April and May. The display interpolates both telescopes onto one coordinate grid with a 3.15-arcsecond field.
