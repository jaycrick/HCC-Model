# Confirmatory-test compartment: design specification (S1, no code)

Status: design only. Nothing in `R/` is changed by this document.
Anything marked "uncertain:" is a judgement or an unverified fact to be settled
in S2-S5 (evidence) or S6 (implementation).

## 1. Purpose

The current engines have no false positives. In `screen_cohort_mat()` and
`screen_cohort_due_mat()` the ultrasound (US) "detection" vector is
`US_probs = cbind(0, Sens_0..Sens_D, 1)`, so the Cirrhosis column is 0: US
specificity is effectively 1, and a positive US is the same event as a
diagnosis. Paper 2 needs a work-up step: a positive surveillance US triggers
recall for confirmatory imaging (multiphase CT or MRI), in the same month or
the next. This makes false-positive recalls (a cost and harm driver) and missed
cancers at work-up (a benefit driver) representable.

Design aims: (a) a single extra compartment, Recall; (b) every new parameter
optional, with defaults that reproduce current outputs exactly; (c) the same
monthly order of operations in the deterministic and stochastic engines.

## 2. State flow

Disease states (columns of the N x 7 matrices, `stage_list`):
1 Cirrhosis, 2 BCLC 0, 3 A, 4 B, 5 C, 6 D, 7 Mortality. "Diagnosed" is an
absorbing bookkeeping state (the `dx` matrix, by true stage at diagnosis).
New: Recall, a second N x 7 matrix `rec` of positive-US people awaiting
confirmatory imaging.

```
                 progression, Sym_X (every month, every undiagnosed or Recall person)
                                 |
 Undiagnosed (vec, cols 1-6) --attend US--> US positive? --no--> stays undiagnosed
        ^                                       | yes
        |                                       v
        |  Cirrhosis: prob 1-Spec_US      RECALL (rec)  [Conf_delay months]
        |  HCC stage X: prob Sens_X             | progression + Sym_X still apply
        |                                       v
        |                          confirmatory test (CT/MRI)
        |      HCC stage X:  Sens_Conf_X  -> DIAGNOSED in stage X (dx[,X])
        |                    1-Sens_Conf_X -> missed_at_conf, back to undiagnosed
        |      Cirrhosis:    1-Spec_Conf  -> FALSE DIAGNOSIS (false_dx only, not dx)
        |                    Spec_Conf    -> false-positive recall cleared
        +----------------------------------<-- returns to surveillance
```

### 2.1 Order of operations per month

Existing order is kept; steps marked NEW are inserted. `Conf_delay` is 0 or 1.

Scheduled engine (`screen_cohort_mat`, `simulate_cohort`), month i = 1..t:

1. Progression on `vec` (undiagnosed). NEW: also on `rec`.
2. Symptomatic detection Sym_X on `vec` (existing). NEW: also on `rec`; a
   Recall person who becomes symptomatic is diagnosed (by true stage) and
   leaves Recall; they do not also take the confirmatory test.
3. NEW (only if `Conf_delay = 1`): confirmatory test for everyone in `rec`
   (those recalled in month i-1 and still undiagnosed). Outcomes as in the
   diagram. Missed and cleared people return to `vec` (see 2.3 for timing
   against the US in this month).
4. If `i %% m == 0`: attended US on `vec`. Attenders are positive with
   probability `pos = cbind(1 - Spec_US, Sens_0..Sens_D)`.
   - `Conf_delay = 0`: positives take the confirmatory test immediately (same
     month). Outcomes as in the diagram; missed and cleared people stay in
     `vec` (never leave it, so no new bookkeeping beyond subtracting the
     diagnosed).
   - `Conf_delay = 1`: positives move from `vec` to `rec`.

Due-until-attend engine (`screen_cohort_due_mat`, `simulate_cohort_due`), per
month:

1. For each clock slot k = 1..m: progression, then Sym_X (existing). NEW: same
   two steps on `rec`.
2. NEW (only if `Conf_delay = 1`): confirmatory test on `rec`; diagnosed and
   false-diagnosed people leave; missed and cleared people go to slot 1 of the
   `new` list (see 2.3 for the clock).
3. Due slot m attends with probability `q` (existing). `att = due * q`.
   Attenders are positive with `pos` as above.
   - `Conf_delay = 0`: positives take the confirmatory test immediately.
     Missed and cleared go to `new[[1]]` exactly as undetected attenders do
     today (`att - us` becomes `att - diagnosed`).
   - `Conf_delay = 1`: positives go to `rec`; only negative attenders go to
     `new[[1]]`. Due non-attenders stay in slot m (existing).
4. Clock shift (existing): slots move on, `new[[m]]` also receives
   `due - att`.

`scans` (expected attended US scans) is unchanged: it counts the US
attendance `att`, once per attendance, whatever happens next.

### 2.2 Where Recall people sit during Conf_delay = 1

They are in `rec`, outside the clock slots. They cannot attend a surveillance
US (they are in work-up), they progress (step 1), and they can be diagnosed
symptomatically (step 2). Recall people are not "due": they do not occupy slot
m.

### 2.3 Which slot they return to (due engine)

Decision: people who leave Recall undiagnosed (missed or cleared) go to
`new[[1]]` of the month in which the confirmatory test happens, i.e. the clock
restarts from the work-up month. With `Conf_delay = 0` this is the month of the
US, identical to today's treatment of an attended-but-undetected person. With
`Conf_delay = 1` the next possible surveillance US is m months after the CT
month, i.e. m + 1 months after the positive US.
Resolved decision: the clock restarts at the CT (slot 1 of the CT month).
(Footnote: the alternative, slot 2, would keep the next scan at US + m; not in v1.)
Scheduled engine: no slots; the next US is the next month with `i %% m == 0`.
Timing detail: with `Conf_delay = 1` and `m = 1`, a person returning at step 3
of month i would be eligible for the US at step 4 of the same month. To avoid
re-screening in the CT month, returners are added to `vec` after step 4 of
that month (they are held in a temporary matrix until then).
uncertain: `m = 1` is unlikely in practice; the rule is stated for
completeness.

### 2.4 Edge cases

- Mortality (column 7). Today `US_probs[, 7] = 1` and `attend[, 7] = 1` are a
  bookkeeping device, and in fact inert: `sym_prob[, 7] = 1` removes every
  Mortality person into `dx[, 7]` in step 2, before the US step, so `vec[, 7]`
  is 0 at the US step. Proposal: Recall and Spec logic apply only to columns
  1-6; `pos[, 7] = 0` in the new path and `rec[, 7]` is always 0. Mortality
  handling is therefore unchanged: Mortality is still removed by Sym_7 = 1 in
  step 2. A Recall person who progresses to column 7 during the delay is
  removed to `dx[, 7]` in step 2 of that month, as everyone else in column 7.
  (Progression is applied to `rec` before step 2, so this works without a
  special case.)
- Symptomatic diagnosis in the delay month: yes. Recall people keep Sym_X;
  they are diagnosed at their true stage at that month, and do not take the
  confirmatory test (it only runs on those still in `rec` after step 2).
  Cirrhosis people in Recall have Sym_1 = 0, so they are never symptomatic.
- False-positive recall cleared: it counts as an attended US scan (it is in
  `scans` by construction, the US was attended) and as one `recalls`, one
  `fp_recalls` and one `conf_tests`. It is not a diagnosis. The person returns
  to surveillance with no lasting state change.
- Recall at the end of the horizon: people still in `rec` at month t are
  reported in the extra element `in_recall` so that conservation holds:
  `sum(dx) + sum(undiagnosed) + sum(in_recall) + sum(false_dx) = n`.
- False diagnoses are NOT put in `dx`. `dx` stays "true HCC diagnoses by
  stage" (sum(dx) is used downstream as a count of diagnoses). False-diagnosed
  people leave the undiagnosed pool and are recorded only in `false_dx`
  (N-vector). `dx[, 1]` remains 0, `life_add_vec()` is unchanged.
- A person with HCC in Recall who is missed at CT is not "cured of recall":
  they return to surveillance and can be recalled again at the next attended
  US.
- Pr_Att, q, the hypergeometric adherence likelihood and `Pi_*`/`Att_*` are
  untouched: attendance is defined for the surveillance US only.
  Decision: CT attendance = 1 in v1 (non-attendance is in section 9).

## 3. Parameters

All optional. If a name is absent from `params` (the paper-1 CSV never has
them), the default below applies. Note `modify_params()` errors on unknown
names, so S6 needs a small `conf_params(params)` helper that fills defaults
and is called inside the engines; adding the names to the paper-2
`Parameters.csv` makes overrides work through the usual path.
Name groups for `R/setup.R` (S6): `STAGE_CONF_NAMES <- paste0("Sens_Conf_",
STAGE_IDS)` next to `STAGE_SENS_NAMES`; scalar names `Spec_US`, `Spec_Conf`,
`Conf_delay`.

| Name | Meaning | Default (current behaviour) | Range (provisional, to be set from S4 evidence) | Data needed |
|---|---|---|---|---|
| `Spec_US` | P(US negative given no HCC, i.e. Cirrhosis state) per attended US | 1 | 0.85-1 (uncertain: literature values near 0.9 to be confirmed) | Per-scan US specificity or recall rate in cirrhosis surveillance cohorts; Australian recall rate and proportion of recalls with no HCC; definition of "positive" (LI-RADS US-3 or any lesion, AFP-triggered recalls included or not) |
| `Sens_Conf_0` .. `Sens_Conf_D` | P(confirmatory CT/MRI diagnoses HCC given a positive US in true stage X) | 1 each | 0.7-1 for small lesions (uncertain), near 1 for B-D | CT/MRI sensitivity by lesion size or BCLC stage (0 = single < 2 cm), per-lesion vs per-patient, indeterminate (LR-3/LR-4) fraction and how it is handled |
| `Spec_Conf` | P(confirmatory test clears a Cirrhosis person) | 1 | 0.9-1 (uncertain) | CT/MRI specificity for HCC diagnosis in cirrhosis; fraction of false-positive recalls given an LR-4/LR-M or biopsy |
| `Conf_delay` | Months from positive US to confirmatory test | 0 | {0, 1} only (integer) | Time from positive US to confirmatory imaging (median, IQR, share within the same calendar month), Australian and guideline targets |

Note (2026-12-03): base value is now 0.99 (0.97-0.995) per attended scan, replacing the earlier 0.85-1 working range; see recommendations.md R6.

Identifiability constraint (section 5): in paper 2, `Sens_Conf_X = 1` until a
recalibration.
Default-equivalence check: with `Spec_US = Spec_Conf = 1`, `Sens_Conf_X = 1`
and `Conf_delay = 0` no one is recalled falsely, every positive US is
diagnosed in the same month, and the flows are identical to today's.

## 4. Outputs

Added as extra list elements; existing elements keep names, types and shapes.

| Output | Definition | Shape |
|---|---|---|
| `recalls` | all positive-US attendances entering work-up (true + false positives) | N x 7 by true state |
| `fp_recalls` | recalls from Cirrhosis (column 1) | N-vector |
| `conf_tests` | confirmatory tests actually run (recalls minus those symptomatic-diagnosed in the delay month) | N-vector |
| `false_dx` | Cirrhosis people given a false diagnosis (recorded only here, not in `dx`) | N-vector |
| `missed_at_conf` | HCC people missed at the confirmatory test, by stage | N x 5 (stages 0..D) |
| `in_recall` | people still in Recall at month t | N x 7 |

Existing outputs: `dx` (N x 7), `undiagnosed` (N x 7, summed over slots in the
due engine), `scans` (due engine). Conservation: `sum(dx) + sum(undiagnosed) +
sum(in_recall) + sum(false_dx) = n`.
Stochastic engine: the same elements as integer counts, returned only when
`detail = TRUE`; with `detail = FALSE` (default) the return is the unchanged
length-7 vector (the contract that `simulate_by_adherence()` and its tests
rely on).
`screen_by_adherence_mat()` sums groups; the new counts are summed the same
way, in the same group order (non- + partial + complete) so that rounding
matches the existing element-wise convention.

## 5. Identifiability note

The calibrated `Sens_0` and `Sens_A` (Parameters.csv) are fitted to the stage
at diagnosis in Khalili's surveillance cohort. A stage-at-diagnosis outcome
reflects the whole programme: US detection followed by work-up. They are
therefore end-to-end programme sensitivities (US x confirmatory), not US-only
sensitivities. If `Sens_Conf_X < 1` were switched on while `Sens_X` kept its
calibrated value, work-up misses would be counted twice. Rule: until the S5
recalibration (Sens_X split into US and confirmatory components), paper-2
parameters keep `Sens_Conf_X = 1`, and only `Spec_US` and `Spec_Conf` are
switched on. `Spec_US < 1` does not disturb the calibration of Sens_X: it
only adds recalls from the Cirrhosis column, which the stage-at-diagnosis data
cannot see (except through `Spec_Conf < 1`, which creates false diagnoses
that are not in the Khalili cohort's stage counts).
uncertain: whether `Conf_delay = 1` alters the calibration. It shifts
diagnoses to later stages, so with `Conf_delay = 1` the calibrated Sens_X are
also an end-to-end quantity including the delay. Treat `Conf_delay = 0` as the
only value consistent with the calibrated Sens_X; use `Conf_delay = 1` in
scenarios, not in the fit, until the recalibration.
Also note that the likelihood code (`R/bootstrap.R`, hypergeometric chain) does
not call the cohort engines, so the new compartment cannot change the fit by
construction.
uncertain: confirm this by grep in S6 before relying on it.

## 6. Engine functions to change

| Function (file) | Change |
|---|---|
| `screen_cohort_mat` (`R/model_core.R`) | Add optional `conf` argument (list from `conf_params()`; NULL means defaults). Add `rec` matrix; steps 1-4 of 2.1; return extra elements (section 4). When all defaults, take the existing code path unchanged (no extra multiplications), to guarantee identical doubles. |
| `screen_cohort_due_mat` (`R/model_core.R`) | Same, per 2.1 and 2.3; extra elements as above; `scans` unchanged. |
| `screen_by_adherence_mat` (`R/model_core.R`) | Return stays the N x 7 `dx` matrix. Add `detail = FALSE`: when TRUE return `list(dx, recalls, ...)` summed over groups. Stack the new parameters like the others (`lapply(params, ...)`, already generic). |
| `life_add_vec` (`R/model_core.R`) | No numerical change (L has 0 for columns 1 and 7). Pass through unchanged; document that false diagnoses add no life-years. |
| `due_class_params` (`R/model_core.R`) | No change (adherence only); add a sibling `conf_params()` helper, not folded in. |
| `simulate_cohort` (`R/simulation.R`) | Binomial analogue: rbinom for positives, work-up outcomes, rec vector. New argument `detail = FALSE`. Draws at defaults must be the same sequence as now (see contract): do not draw extra random numbers when all conf parameters are at defaults (uncertain: needed to keep seeded outputs; check which tests use `set.seed`). |
| `simulate_cohort_due` (`R/simulation.R`) | Same, due slots plus `rec`. |
| `simulate_by_adherence` (`R/simulation.R`) | Pass the conf parameters and `detail` through; sum group results. |
| `R/setup.R` | `STAGE_CONF_NAMES`, scalar names, `param_group()` entries, `.variable_labels`; ensure `NON_MODIFIABLE_PARAMS` and the sensitivity plots handle optional names (uncertain: plotting code that loops over `names(params_def)` may need to skip absent names). |
| `papers/stochastic/data/Parameters.csv`, `Parameters_sources.csv` | New rows (S6) with S4 evidence; paper-1 CSV untouched. |

## 7. Backward-compatibility contract

1. Defaults exactly reproduce existing outputs: `Spec_US = 1`, `Sens_Conf_X =
   1`, `Spec_Conf = 1`, `Conf_delay = 0` take the unchanged code path, so
   `test-golden.R`, `test-ledger.R`, `test-likelihood-golden.R`,
   `test-vectorised.R`, `test-simulation.R` and the adherence golden tests
   pass without edits and without tolerance changes (the engines are
   element-wise, see the memory note on element-wise vs BLAS rounding; the
   vectorised engine is already ~1e-16 off `%*%`, which this change must not
   widen).
2. The new parameters are optional and absent from paper 1's `Parameters.csv`.
   `modify_params` and `params_def` for paper 1 are unchanged.
3. Return shapes are preserved: `screen_cohort_mat` and `screen_cohort_due_mat`
   still return `dx` and `undiagnosed` (N x 7, same colnames), and `scans` for
   the due engine; new quantities are added as extra list elements.
   `screen_by_adherence_mat`, `life_add_vec`, `screen_cohort`, the scalar
   wrappers: unchanged return types.
4. Stochastic engine: new counts are returned only when `detail = TRUE`;
   the default `detail = FALSE` keeps the old return.
5. Reuse `progress_step`, `param_matrix`, `n_cohorts`; Recall is one extra
   N x 7 matrix.
6. No hospital name or raw data file name appears anywhere in the spec or the
   repo.

## 8. Test plan (from S6)

1. Defaults: all existing golden and ledger tests unchanged (`test-golden.R`,
   `test-ledger.R`, `test-likelihood-golden.R`, `test-vectorised.R`,
   `test-simulation.R`); `identical()` against the old output for both
   engines, both `init` values.
2. Conservation, Recall included: `sum(dx) + sum(undiagnosed) + sum(in_recall)
   + sum(false_dx) = n` for random parameter draws, `Conf_delay` in {0, 1}, both engines.
3. `Spec_US < 1`: `fp_recalls` equals the analytic expectation for a
   pure-cirrhosis cohort. With `p_HCC = 0` all people stay in Cirrhosis; in the
   due engine with `Conf_delay = 0` the expected `fp_recalls` equals
   `(1 - Spec_US) * scans` exactly (each attended scan is a trial). With
   `Spec_Conf < 1`: `false_dx = fp_recalls * (1 - Spec_Conf)`.
4. `Conf_delay = 1`: progression during the delay shifts diagnoses toward later
   stages (mean stage at diagnosis higher than with `Conf_delay = 0`, with
   `Sens_Conf_X = 1`), and Recall people can be diagnosed symptomatically
   (dx from Recall > 0 when Sym_X > 0).
5. Mortality guard: `rec[, 7]` is 0 throughout; `dx[, 7]` equals the baseline
   run when conf parameters are at defaults and `Conf_delay = 1` has no effect
   with `Spec_US = 1` and `Sens_X` = 0 (nobody recalled).
6. Stochastic mean equals deterministic output within Monte Carlo error (the
   existing `test-simulation.R` pattern), including `recalls`, `fp_recalls`,
   `missed_at_conf` with `detail = TRUE`.
7. Return shapes and column names preserved; `detail = FALSE` returns the
   length-7 vector.
8. `Sens_Conf_X < 1`: `missed_at_conf[X] = recalls[X] * (1 - Sens_Conf_X)`
   (Conf_delay 0).
9. Gates: `Rscript -e 'testthat::test_dir("tests/testthat")'`, `tools/lint.R`
   zero lints, `tools/check_globals.R` clean (testthat edition 3 via
   `.Renviron`), confidentiality grep clean.

## 9. Out of scope for v1 / possible extensions

- LI-RADS 3/4 short-interval follow-up loops (indeterminate observations
  repeated at 3-6 months).
- Biopsy as a further confirmatory step (FNA/core sensitivity and
  specificity, non-diagnostic rate).
- AFP- or biomarker-triggered recall and multi-modality surveillance
  (US + AFP, abbreviated MRI).
- Non-attendance at the confirmatory test (v1 assumes attendance 1); delays longer than one month
  (would need a recall queue of length > 1, i.e. a list of `rec` matrices).
- Costs and utilities of recalls (this spec only produces counts).
- Time-varying `Spec_US` (e.g. worse with steatosis, or with operator).
