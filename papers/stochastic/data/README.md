# Cleaned adherence data (aggregate tables)

The adherence model (`R/adherence.R`) is fitted to **aggregate count tables only**.
The person-level source data are unpublished tertiary-hospital attendance data.
They are held by the authors and are not public.
The scripts that build the tables from them are kept outside this repository.
The cleaning rules are implemented in `R/adherence_data.R` and unit-tested in
`tests/testthat/test-adherence-data.R`.

## Tables

| File | Contents |
|------|----------|
| `adherence_counts.csv` | Base analysis: pre-COVID cohort, follow-up capped at 2020-03-01 |
| `adherence_counts_withcovid.csv` | Sensitivity: follow-up to the 2022-03-18 census (no cap) |
| `adherence_counts_diagscan.csv` | Sensitivity: count the diagnostic scan |
| `adherence_counts_noshift.csv` | Sensitivity: no shift, ignore in-gap scans |
| `adherence_counts_floor.csv` | Sensitivity: `floor()` month conversion |
| `gap_counts.csv` | Gaps between consecutive scans before the shift rule, base (pre-COVID) cohort (descriptive only) |

Every `adherence_counts*` table has exactly the columns `A`, `F`, `T`, `n`, one row per distinct triple:

- `A`: number of scans attended while due;
- `F`: number of months due without a scan;
- `T`: the person's follow-up in whole months **after the shift rule** (the shifted end month; for `noshift`, the unshifted rounded end month). It is not calendar follow-up: merges and pushes move the end. `due_exposure(scans, T)` gives that person's (A, F), and `simulate_adherence_people(par, exposure_months = T)` is consistent with it. It satisfies 0 <= F <= T, and F + 6A exceeds T by 0 to 6 months (the not-due period after the last scan can run past the end);
- `n`: number of people with that triple.

`sum(n)` is the cohort size, N = 108.
The likelihood does not use `T`
(l = sum n log sum_c pi_c q_c^A (1 - q_c)^F), so the table aggregated over `T` is a sufficient statistic and reproduces the fit exactly. `T` is used for simulation (posterior-predictive checks, parametric bootstrap).
It holds no dates or identifiers.
Single-person cells exist (minimum cell count 1) and are covered by the approval to release.

`gap_counts.csv` (columns `gap_months`, `n`) counts the gaps between consecutive
in-window scans, in whole months, **before** the shift rule (236 gaps, 108 people).
The start-to-first-scan interval is not a gap.
Gaps of 0 to 12 months are always listed; longer gaps are listed only where present.
The counts after the rule follow from it:
gaps of 0 to 2 months are merged away, gaps of 3 to 5 months become 6, and gaps of
6 months or more are unchanged.

## Cohort (aggregate CONSORT counts)

The cohort follows the original attendance analysis (Cumming 2024, Supplement Sec. 3.1), with follow-up capped at 2020-03-01 as in paper 1 (see Dates).
Rows (= people) after each step:

| Step | Rows | Excluded |
|------|------|----------|
| Joins of the four source files | 218 | |
| Cirrhosis recorded as "No" | 215 | 3 |
| SVR recorded as "No" | 196 | 19 |
| Lost to follow-up | 152 | 44 |
| HCC diagnosed before 2016-07-02 | 139 | 13 |
| Fewer than 3 expected scans (see below; end capped at 2020-03-01) | 118 | 21 |
| No scan history available (missing attendance rate) | 108 | 10 |

Rows with a missing value in the screening variable are kept at the cirrhosis, SVR and lost-to-follow-up steps.
Expected scans = floor((end - start) / 183 days), with the capped end; people with 2 or fewer are excluded.
The step counts are the same as for follow-up to the census (only the Exp_US step uses the capped end).

## Dates

- Start = max(SVR date, completion of antiviral therapy + 84 days).
  If neither exists, start = max(earliest scan - 183 days, 2016-07-01).
- End = earliest of death (any source) and HCC diagnosis (any source).
  If neither, end = the census date, 2022-03-18 (or the registry consensus date if later).
  The end is then capped at 2020-03-01, as in paper 1, **before** the expected-scans filter.
- Scan window: scans strictly after the start and strictly before the end.
  Scans outside it (mostly before the start) are discarded.
- Scan dates are sorted and de-duplicated within a person.

## Making A and F

1. **Month conversion first**: month = round(days / 30.4375), for every scan and for the end of follow-up.
2. **Shift rule** (`regularise_us_months`) on the integer months, applied one scan at a time in date order, each scan compared with the previous *kept* scan after earlier shifts.
   With g the gap in whole months:
   - g < 3: the scan is merged into the previous one (dropped), and every later scan and the end shift earlier by g;
   - 3 <= g < 6: the scan moves to previous + 6, and every later scan and the end shift later by 6 - g (cascading);
   - g >= 6: unchanged.
   The first scan is never shifted. Two scans in the same month have g = 0 and merge.
   Worked examples (scans in calendar months, start in month 0):
   - Jan, Feb, Aug becomes Jan, Jul, and the end of follow-up moves 1 month earlier;
   - Jan, Jun, Dec becomes Jan, Jul, Jan (next year), and the end moves 1 month later.
   Converting to months before shifting avoids drift from fractional months.
3. **Due at start** (`due_exposure`): a person is due at month 0.
   Walk the scan months s in order: F += s - d, A += 1, d = s + 6 (six months not due after an attended scan).
   After the last scan, F += max(0, end - d).

## Variants

All variants except `withcovid` are built on the pre-COVID base cohort.

- `withcovid`: no 2020-03-01 cap; follow-up runs to the census (the cohort is rebuilt on that end date). Its (A, F) content, aggregated over `T`, equals the base table used before the switch to pre-COVID.
- `diagscan`: when follow-up ends at an HCC diagnosis, a scan on the diagnosis date is also counted (window `u <= end`).
  A tie between death and diagnosis is treated as an HCC end.
- `noshift`: no shift rule. Scans are converted to integer months, then a scan less than 6 months after the previous kept scan is ignored: it neither counts nor resets the clock (`drop_in_gap`), and the end is not moved.
- `floor`: as the base, but month = floor(days / 30.4375) before the same integer rule.

## Stage-at-diagnosis targets (stage_mix_targets.csv)

One row per (dataset, group, stage category).
Columns:

- `dataset`, `group`: source (author-year) and group (S = surveillance, NS = non-surveillance, or the adherence group).
- `stage_set`: the collapsing used for the group (`0/A/B/C/D`, `0AB/CD`, `0A/rest`, `0A/B/C/D`).
- `stage`: category label within the set.
- `count`: people in that category.
- `n`: group total (the same on every row of the group; counts sum to n).
- `regime`, `modality`: see below.
- `use`: `fit` or `validate`.
- `weight`: likelihood weight (1 unless stated).
- `target_ids`: semicolon-separated ids from `literature/calibration_targets.csv`.
- `note`: reconstruction, bias and provenance notes.

Regimes (how the group's attendance is modelled):

- `none`: attendance q = 0 (symptomatic or incidental detection only).
- `consistent6`: attends every 6-monthly scan (q = 1 in the due engine, interval 6).
- `programme`: the fitted Att_Med and Att_High classes, renormalised by Pi_Med and Pi_High.
  Uncertain: the external programmes' adherence is unknown.
- `mixedNS`: a share s = 0.2 follows the programme regime and 1 - s follows `none`.
  Uncertain (sensitivity 0 to 0.4), because non-surveillance groups mix never and inconsistently screened people (MODEL_NOTES N-06).

Modality: `US`, or `US_AFP` with Sens_X,AFP = 1 - (1 - Sens_X)(1 - a), a = 1 - 0.37/0.53 = 0.302, so that the pooled early-stage US sensitivity 0.47 (TZA18-sensEarly) becomes the US + AFP value 0.63 (TZA18-sensUSAFP).
inferred: a is our own derivation. Tzartzeva pools the two figures over partly different studies (not paired comparisons), so a is uncertain; a = 0 (no AFP gain) is the sensitivity bound.

Huang counts are rebuilt from the rounded percentages (22/59/8/6/5 and 6/41/24/18/11) by largest-remainder (Hamilton) rounding to n: floor each n*p, then give the remaining units to the largest fractional parts.

Bias notes (MODEL_NOTES N-08):

- Non-surveillance groups include non-cirrhotic people and undiagnosed cirrhosis, which likely biases Sym_X low.
- Hong has no BCLC 0 category, so stage 0 sits in A/B.

Use (MODEL_NOTES N-08): Huang and Hong are fitted.
Cheng (HCV only; thesis, US + AFP, liberal D staging) is held out for validation: the fit could not reproduce its stage mix (8% stage 0, 20% D) and it pulled the stage-0 sojourn to 7.6 months against Nathani's 16.2.
Lim 2025 (Asia-Pacific, mixed aetiology, only the 0/A share reported), Haq 2021 (UK) and Hui 2024 (single network, high uptake) are also held out for validation.

The mixedNS share s needs s > 0: with s = 0 and Sym_0 = 0 the model cannot produce the stage-0 diagnoses seen in Huang NS, so the sensitivity range for s is about 0.1-0.4, not 0-0.4.

## Tumour volume doubling time studies (tvdt_studies.csv)

One row per study cohort, with its own band cut-offs.
Sources are Nathani 2021 (Tables 1 and 2) and Rich 2020.
Blank cells are `NA`; logical columns are `TRUE` or `FALSE`.
Columns:

- `id`, `source` (`nathani_2021` or `rich_2020`), `site`, `western`, `modality` (imaging used), `year`.
- `cut1`, `cut2`, `cut3`: band cut-offs for tumour volume doubling time (TVDT), in months, strictly increasing.
  A cohort with k cut-offs has k + 1 bands.
- `n1` to `n4`: tumours per band, `n1` the fastest band (TVDT up to `cut1`).
  The last band is open-ended.
- `median`, `mean`, `sd`: reported TVDT summaries in months.
- `hcv`, `hbv`: percent of patients with hepatitis C or B; blank where the source gives no figure for that virus.
- `hcv_majority`: `TRUE` when `hcv` is at least 50.
- `include`: `TRUE` for rows in the fitting set.
  `rowe_2014` is excluded because its cut-off unit is not stated.
  The two `rich_2020_primary_*` rows are subsets of `rich_2020_primary` and are never fitted together with it.
- `note`: provenance, source misprints and corrections.
  Entries starting `inferred:` are our own assumptions; entries starting `uncertain:` are unresolved points.

Counts for `rich_2020_primary` combine Rich's bands at 90 days and 365 days with Nathani's count above 9 months.
Cut-offs given in days in the source are converted to months by dividing by 30.4375.

## Growth-type fits (growth_types_fit.csv)

One row per variant of the growth-type fit, written by `tools/fit_growth_types.R` at full numeric precision.
Columns:

- `variant`: `base`, `V1` to `V11`, and `validation_no_rich`.
- `family` (`lognormal` on TVDT or `gamma` on the growth rate 1/TVDT), `study_set`, `n_studies`, `n_tumours`.
- `loc`, `tau`, `sigma`: fitted location (log median TVDT in months; log rate parameter for gamma), between-study SD, within-study spread (shape for gamma).
- `kappa`, `shift`: length-bias exponent and location multiplier applied to the fitted distribution. The base shift is 15.4 / 5.3 = 2.906, the ratio of the median TVDT of non-viral to viral tumours in the T1 subgroup of Rich 2020; V5 uses the whole-cohort ratio 11.7 / 6.9 = 1.696.
- `Pi_Fast`, `Pi_Int`, `Pi_Slow`, `Theta_Fast`, `Theta_Slow`: growth types (TVDT up to 3, 3 to 9, over 9 months).
- `sojourn_mult`: mean stage-0 sojourn multiplier, the sum over types of `Pi / Theta`.
- `nll`: negative log-likelihood of the fit.

## Sensitivity of the natural-history fit (nh_fit_sensitivity.csv)

One row per run of `tools/fit_p2_sensitivity.R` (fit stage only), deterministic and without timestamps.
Columns:

- `label`, `description`, `variant` (row of `growth_types_fit.csv` that supplies the growth types), `terms` (likelihood terms, comma list), `nathani_centre` (months).
- `nll`: negative log-likelihood at the optimum; comparable only between runs with the same terms and growth types.
- `p_0` to `p_D`, `Sens_0`, `Sens_A`, `Sym_A`, `Sym_B`, `Sym_C`: the ten estimates.
- `soj0_Fast`, `soj0_Int`, `soj0_Slow`, `soj0_mixture`: stage-0 sojourn in months (1 / `p_0` of each growth type, and the Pi-weighted sum).
- `n_starts`, `start_agreement` (starts within 1e-4 NLL of the best), `nll_start_max` (worst start).
