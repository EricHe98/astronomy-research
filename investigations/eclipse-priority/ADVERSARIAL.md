# Adversarial review before drafting the report

**19 December 2026, after opening the comparisons.** The practical warning is **probable** for the selected population. The primary trial of a new ranking rule is **inconclusive**. Keep both decisions visible.

## Strongest objection

“You started with an unusually fast orbit in the older catalogue. A slow orbit that was measured correctly then could never get in. When a new solution changes, of course it often changes towards a longer period. You may have measured the way you chose the stars.”

That objection rules out a general comparison of the releases’ accuracy. It also rules out a claim that non-contact binaries intrinsically have worse clocks. It leaves a useful, narrower question for someone who already has a list of rapid DR3 candidates. Among those with a conflicting DR4 period, how often does the old prediction also conflict with the ground data, and can the replacement be taken at face value?

- [Selection effects](selection_effects.csv) show that 932/964 changes in the full matched sample are in systems whose current ground periods exceed 17 hours. All 964 are labelled non-contact in the current OGLE list. No such change appears in 1,375 contact candidates with two solutions. There is a counterexample under an earlier classification. OGLE-SMC-ECL-03953 was classified EC in the earlier survey and is now NC. Even matching on area, brightness, old period and rank leaves a large contrast, but [requiring both ground periods to be short](type_sensitivity.csv) reduces it to two versus zero in 595 matched pairs. A measurement of the mix entering the short-period list cannot diagnose the cause of those errors.
- If DR4 still says less than 17 hours but disagrees with DR3, **all 56** in the steady-reference set have an incompatible old period. The replacement is itself incompatible in **41 of those 56**. Even a change between two short clocks can be a warning. [The total denominators](catalogue_counts.csv) include 497 without a comparable solution. Do not pool them with agreement, or claim that a change catches every dispute.

## Could the reference be circular?

Every pre-existing system appears in Gaia's literature compilation. OGLE inspected Gaia positions. The same telescope supplied both recent ground lists. Membership, detection and classification are entangled. Compare periods among identified systems only. Gaia's [documented period search](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_eb/ssec_cu7var_eb_processing.html) uses the G series. The older optical archive predates Gaia. There are 531 old-clock disagreements among 532 flags with pre-Gaia periods, without requiring agreement between the two later lists. In the 2,085 added systems absent from the DR3 literature table, the count is 183/186. Those checks change the epoch or the selection, without making all samples independent.

[The pre-Gaia light curves](ground_counts.csv) favour the current ground clock over the old Gaia clock and a constant for 495 of 501 flagged systems with distinct optical epochs. Do not equate this with 495 independently proven orbital periods. Even where the periods are compatible, the present OGLE clock wins 489/662 times. Precision and drift help OGLE. The typical absolute-error advantage there is 0.0021 mag versus 0.0219 mag for the changed group. The less-sampled V series are much less decisive. Keep the weaker band visible. The older files sometimes include measurements before 2001. [Removing those dates](early_dates.csv) changes neither affected main I verdict.

The practical question also calls for a check of the new solution. The [additional comparison](replacement_summary.csv) uses the same early I observations after seeing the catalogue numbers. In the 125 cases where the new period still disagrees, the ground family beats the new one and a constant in 120. Its two losses, OGLE-LMC-ECL-02140 and 09282, reverse or become unresolved on dropping at least one prediction year. The latter is a half-period match to DR3 and a factor of 1.5 from DR4. Both are instructive exceptions. No new independent mission was added to this follow-up.

## What about the promising score comparison?

The formal test failed a condition in the pre-outcome code. The written retention specification allows a small fraction of unusable draws. The extra guard does not. A resample that selects the same semester six times cannot estimate the shared slope under the two-block requirement. The failure is mathematically expected, and [the adverse bounds](adverse_limits.csv) give the size of its possible effect. Keep the original [failed decision](decision.csv). A fresh comparison with the empty-draw convention stated beforehand could test the method. Even absent this problem, the simpler new-catalogue policy falls within the crossed uncertainty of the new-visit policy in each area.

## Decision

Report a **probable** warning for users of this older, short-period list, supported by an explicit catalogue comparison, all missed cases, different-era photometry and unequal follow-up risk. Preserve the **inconclusive** ranking result. The proposed reuse is a priority list for verifying periods. It does not support an automatic replacement, a claim of physical period change, a classification benchmark, a present-day eclipse timetable or any individual discovery claim. The next decisive test is an independently selected region with unrelated cadence and an explicit check of orbital harmonics.
