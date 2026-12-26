# Negative result · no second HD 166191, and one dusty lead that won't settle

**Why this stopped:** An all-sky Gaia DR4 search for main-sequence stars that stayed faint for months recovered the known collision HD 166191 at the top, and the only other real dip-plus-brightening signal sits in a disk so bright that ordinary disk variability can't be separated from a collision in these archives.
Spectroscopy of that lead, or a search that starts from infrared brightening instead of Gaia dips, could reopen the question.

When two young planetary embryos collide, hot dust glows in the infrared for years, and some of it drifts in front of the star and dims it for months. Astronomers know only a handful of these events, so we asked whether Gaia's DR4 light curves hide another one. The search had to prove itself on the known cases first, and an independent review then caught a missing chunk of sky and a lead we'd overlooked, so the numbers below come from the corrected, full-sky run.

HD 166191 stands alone at the top. One other star, Gaia 2995576720721521280, really did dim for months while its infrared light rose, but it already carried an enormous dusty disk in 2010. That makes it a lead for a telescope rather than a discovery, and it's the reason this report claims a bounded null rather than a clean one.

![HD 166191's Gaia dip and infrared brightening, every scored dip in WISE with HD 166191 and the dusty lead marked, and SPHEREx spectra](figure.png)

## What the search did

Gaia's variability table made the first cut across the whole sky: at least 40 visits, a deepest point 0.18 mag or more below the median, almost no bright-side excursion, and a skewed, otherwise quiet curve, with catalogued eclipsing binaries, young objects, and long-period variables dropped. A main-sequence cut requiring a good parallax, G < 16, and an absolute magnitude consistent with colour removed R Coronae Borealis giants and red giants. Trimmed range, depth, and colour–magnitude band cuts then left 5,243 stars, and we measured every epoch light curve.

A qualifying dip had to stay faint through two or more visits spanning at least 30 days, with every transit in those visits faint, because single-transit glitches turned out to be common. We kept every qualifying run rather than only the longest. The infrared test compares NEOWISE visits from two years before each dip through a year after it against a baseline that ends two years before the dip begins, so the baseline can't contain the event it's measuring.

| Stage | Stars |
|---|---:|
| Gaia variability dippers, all sky | 124,775 |
| Main-sequence colour–magnitude cut | 12,834 |
| Epoch light curves measured | 5,243 |
| Stars with a sustained dip | 1,556 |
| Scored in NEOWISE (a two-year baseline exists) | 960 |

## Benchmarks, and what they forced us to change

HD 166191 fell 0.23 mag and stayed faint for at least 157 days while NEOWISE brightened by 0.48 mag in W2 and 0.32 mag in W1. But it wasn't dust-free beforehand: its 2010 colours (W1−W2 = 0.76, K−W2 = 1.23) show a bright debris disk, so a strict clean-baseline rule would reject the best-known example. We keep clean and dusty hosts in separate tiers, where clean means bare-star colours and a flat pre-dip NEOWISE series. ASASSN-21qj shows the clean pattern, brightening 0.83 mag in W2 from 2017 and fading back by 2023, though its optical dip came after Gaia. Gaia-GIC-1 ([arXiv:2603.10952](https://arxiv.org/abs/2603.10952)) would pass the dip classifier; the G < 16 brightness cut is what excludes it.

Injections through the full pipeline, preselection included, recover 90% of 0.20-mag dips lasting 400 days but only 52% at 150 days and 16% of deep 90-day dips. The trimmed-range cut does most of that damage. This search was never sensitive to brief collisions, and the report shouldn't be read as though it were.

## The lead, and why the archives can't settle it

Gaia 2995576720721521280 is an A/F-type main-sequence star about 2,160 light-years away. It sat within 0.01 mag of baseline for roughly forty Gaia visits, dropped 0.11–0.20 mag across five visits spanning 131 days in 2019, and recovered. NEOWISE moved at the same time: seven baseline W2 visits sit between 9.665 and 9.733, while the dip-era visits read 9.576, 9.585, and 9.613, with W1 brightening too and clean quality flags throughout. SPHEREx still sees warm dust in 2025–26, about 1.7 times the photosphere near 4.3 µm.

The problem is the host. Its 2010 W3 and W4 magnitudes reveal a disk far brighter than HD 166191's, and disks like that dim and brighten on their own as dust structures orbit, warp, and collide at low speed. A genuine embryo collision inside such a disk would look much like this, and so would unremarkable disk weather. Nothing in Gaia, WISE, ZTF, or SPHEREx separates those two stories. A spectrum could: gas emission, accretion signatures, or a young age would favour the disk, while a mature, gas-poor star would make the collision reading serious.

Everything else died more cleanly. The median scored dip changed by −0.002 mag in W2, and the 99th percentile reached only 0.051 mag, against HD 166191's 0.408 on the same second-brightest-visit statistic. The runners-up were a saturated bright binary whose NEOWISE visits span 1.8 mag, a crowded Galactic-plane field where W1 moves opposite to W2, and scan-direction contamination that flips W2 between two levels while W1 stays flat. ZTF confirms those stars show no recurring optical variability, though its coverage starts too late to judge the original dips themselves.

## Limits

This null covers bright main-sequence stars within about a kiloparsec whose dip Gaia sampled at least twice and whose infrared baseline NEOWISE recorded. Some 596 sustained dips happened too early to score that way, and we don't claim them. Catalogued eclipsing binaries and young objects were dropped upstream without knowing exactly what those classifiers do to a long dust dip, 11% of variability rows had no source counterpart, and a restless star can raise the dip threshold above HD 166191's depth. Our SPHEREx fits use one point source plus a local plane, without a full neighbour scene, so they support dust-versus-photosphere comparisons and nothing finer. The archive wouldn't return an exact denominator either, so we don't quote a collision rate.

## External Handoff

Gaia 2995576720721521280 is the one object worth sending onward.
The natural recipients are the ASASSN-21qj and Gaia-GIC-1 collision teams, who can judge the disk-versus-collision question quickly.
One optical spectrum, plus a check of archival ASAS-SN photometry, would do more than any further catalogue work.
The decision ledger in `leads.csv` may also save infrared-first searches from re-vetting these dips.
We haven't contacted anyone or submitted anything.
