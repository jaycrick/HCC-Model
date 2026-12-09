# Design notes for the paper-2 model and its calibration

Each note records one design decision that code, tests, data tables or reports
point to as `MODEL_NOTES N-xx`.
A note gives the decision, the reason, the evidence (a literature key, a file,
a test or a report section in this repository) and what is inferred or
uncertain.
`inferred:` marks a value or step we derive ourselves; `uncertain:` marks an
unverified judgement.
The README of this folder describes structure and usage; the reports
`analysis/02_growth_types.qmd` and `analysis/03_validate_natural_history.qmd`
compute the fitted numbers.

| Id | Topic |
|----|-------|
| N-01 | Growth types are fixed at onset; progression rates scale by type |
| N-02 | Growth-type shares and speed ratios come from per-study doubling times |
| N-03 | The base length-bias exponent is a scripted fixed point |
| N-04 | Likelihood terms are mixtures over the growth types |
| N-05 | The exact discrete median pmf is a sensitivity analysis |
| N-06 | Stage-at-diagnosis data are modelled by attendance regime |
| N-07 | The AFP gain constant |
| N-08 | Which stage-mix groups are fitted, which validated |
| N-09 | The stage-0 sojourn penalty |
| N-10 | Detection parameters are ordered by stage |
| N-11 | Fixed parameters; weak identification of `p_B` and `p_C` |
| N-12 | Bootstrap design |
| N-13 | Interval convention of `Parameters.csv` |
| N-14 | Sensitivity of the fit to the growth types and to the penalty |
| N-15 | The slow tail rests on one study |
| N-16 | Competing mortality |
| N-17 | Geometric work-up time |
| N-18 | Validation design |
| N-19 | The "due until attend" adherence likelihood |
| N-20 | Adherence class ordering |
| N-21 | Whole-month scan-gap rule and its variants |
| N-22 | The "due" engine (shared engine) |
| N-23 | Optional paper-2 parameters with neutral defaults (shared engine) |
| N-24 | Reports are thin documents over functions in `R/` |

## N-01. Growth types are fixed at onset; progression rates scale by type

**Decision.**
A person who develops HCC is drawn into one of three types, Fast, Int or Slow,
with shares `Pi_Fast`, `Pi_Int`, `Pi_Slow` (sum 1), and keeps the type to the
end of the model.
The monthly progression probability of type k is
`p_X,k = 1 - (1 - p_X)^theta_k` for stages 0 to C, with `Theta_Int = 1` as the
reference type.
`p_D` is not scaled.

**Reason.**
The multiplier acts on the rate `lambda_X = -ln(1 - p_X)`, so the result is a
probability for every `theta_k`; a multiplier applied to the probability itself
can leave [0, 1].
Stage D is driven by liver function, not by tumour growth, so it keeps one
rate.
A fixed type keeps the mixture a weighted sum of per-type cohorts in the
deterministic engine; the stochastic engine draws the type once at onset.

**Evidence.**
`types_params()` and `scale_type_p()` in `R/model_core.R`;
`tests/testthat/test-growth-types.R` (one type is bit-identical to no mixture;
all `theta = 1` equals no mixture; people are conserved; the stochastic mean
matches the deterministic engine).

**Inferred / uncertain.**
uncertain: persistence of the type across stages; the growth studies give no
direct evidence on it.
uncertain: growth slows with tumour size while the engine has one `theta` per
type.

## N-02. Growth-type shares and speed ratios come from per-study doubling times

**Decision.**
`Pi_*` and `Theta_*` come from a random-effects lognormal fit to per-study
tumour volume doubling time (TVDT) band counts (`R/tvdt_fit.R`), mapped from the
observed distribution to the onset distribution by a length-bias exponent
`kappa` and an aetiology shift, and cut into three bands (up to 3 months, 3 to
9 months, above 9 months).
They are fixed in the natural-history fit; they are not fitted jointly with
`p_0`..`p_D`.

**Reason.**
The observed shares come from untreated, repeatedly imaged tumours.
Nathani 2021 names two selection effects that act in opposite directions:
selection by treatment (aggressive tumours are less likely to be imaged twice)
and exclusion of stable tumours in some older studies.
Neither is quantified, so the correction is a single exponent `kappa` (observed
density proportional to onset density times `TVDT^kappa`), with `kappa = 0` (as
observed) and `kappa = 1` (full sojourn-proportional sampling) as variants.
The target population is cirrhosis after cure of hepatitis C, so the location is
multiplied by the ratio of Rich's non-viral to viral median TVDT in the
small-tumour subgroup.
`Theta` and `Pi` are fixed because the calibration targets do not identify them
(see N-11).

**Evidence.**
`data/tvdt_studies.csv`, `data/growth_types_fit.csv` (one row per variant),
`data/README.md`, report `analysis/02_growth_types.qmd`,
`literature/evidence/nathani_2021.md` and `literature/evidence/rich_2020.md`.

**Inferred / uncertain.**
inferred: cured hepatitis C grows like Rich's non-viral group.
inferred: tumours enter the model at stage 0, so the small-tumour subgroup is
the one that matches onset (the whole-cohort ratio is variant V5).
uncertain: the small-tumour medians rest on few tumours.
uncertain: the selection by treatment is not corrected; the exponent `kappa`
does not identify it.

## N-03. The base length-bias exponent is a scripted fixed point

**Decision.**
The base `kappa` stored in the `base` row of `data/growth_types_fit.csv` is the
fixed point of the chain: growth types at `kappa`, then the natural-history fit
of `p_0`..`p_D` given those types, then `kappa_model`, the exponent implied by
the fitted model (`growth_kappa_model()` in `R/growth_types.R`: the exponent at
which ultrasound detections in BCLC 0 and A, run through the deterministic
engine, reproduce the observed type shares).
`tools/fit_kappa_fixed_point.R` iterates the chain until two successive values
differ by less than 0.005 (at most 6 rounds), prints the path, and changes
`growth_types_fit.csv` only with `--write`.

**Reason.**
The TVDT data do not identify `kappa`, and it moves the slow share most
(`Pi_Slow` is 0.59, 0.47 and 0.24 at `kappa` 0, 0.313 and 1).
The fitted detection process implies a value, so the base is the one at which
the exponent used to derive the types equals the exponent the fitted model
implies.
A script, not a hand iteration, makes the value reproducible.

**Evidence.**
`tools/fit_kappa_fixed_point.R`; `tests/testthat/test-tvdt-fit.R` checks that
the recomputed `kappa_model` is within 0.02 of the stored `kappa`;
`kappa_fixed_point()` is tested with a stub fit in
`tests/testthat/test-tvdt-fit.R`.
One round from the stored 0.313 returns 0.3135, inside the tolerance.

**Inferred / uncertain.**
uncertain: `kappa_model` depends on the assumed surveillance regime (0.48 at
attendance 0.5, 0.49 at a 12-month interval).
The multi-round path and `--write` are exercised only by the stub test; the stored value was checked by one round that started at the fixed point.

## N-04. Likelihood terms are mixtures over the growth types

**Decision.**
The Giannini stage-median terms and the Khalili terms use a mixture over the
growth types, with weights `Pi_*`; type k has progression probabilities
`1 - (1 - p)^theta_k` for stages 0 to C and an unscaled `p_D`.
All ten parameters are refitted under the types.
The mixture density and distribution of the hypogeometric time
(`dmixhypogeom()`, `pmixhypogeom()` in `R/calibration_p2.R`) are weighted sums of
`hypogeom::dhypogeom()` and `hypogeom::phypogeom()`, passed to
`DescTools::dOrder()` through its `densfun` and `distnfun` arguments.
With one type and weight 1 the result is bit-identical to the paper-1
`loglik_medians()`.

**Reason.**
Adding types changes what the fitted `p_X` mean: they become the rates of the
reference type.
The paper-1 medians and the Khalili terms assume one homogeneous type, so
keeping the old `p_X` under a mixture engine is inconsistent.
The `hypogeom` package is not modified: a mixture is linear in the density and
the distribution, so a wrapper is enough, needs no package change and leaves the
likelihood golden fixture pinned.

**Evidence.**
`R/calibration_p2.R`; `tests/testthat/test-calibration-p2.R` (one type equals
`neg_log_lik()` on the paper-1 basis with Hong 52/156).

**Inferred / uncertain.**
inferred: the weights for the Giannini medians are the incidence shares; the
diagnosed untreated patients are not length-unbiased, so this is an
approximation.

## N-05. The exact discrete median pmf is a sensitivity analysis

**Decision.**
`median_lik = "dOrder"` is the base (the paper-1 form).
`median_lik = "exact"` uses the exact discrete pmf in place of the
order-statistic density:
`pbeta(F(x), k, n - k + 1) - pbeta(F(x - 1), k, n - k + 1)` for the k-th
smallest.

**Reason.**
`DescTools::dOrder()` applies the order-statistic density of a continuous
distribution to a discrete hypogeometric distribution, which is an approximation.
The base keeps the paper-1 form so that paper 1 and paper 2 stay comparable;
the exact form is switchable and its effect is reported.

**Evidence.**
`loglik_medians_p2()` in `R/calibration_p2.R`; the exact-median refit in report
`analysis/03_validate_natural_history.qmd`: it moves `p_D` by +13% (0.159 to
0.180, more than its bootstrap SD of 0.016) and the other parameters by 2% or
less.

**Inferred / uncertain.**
uncertain: whether the approximation or the exact form better describes the
published medians, which are integer months.

## N-06. Stage-at-diagnosis data are modelled by attendance regime

**Decision.**
Each stage-mix dataset in `data/stage_mix_targets.csv` has a `regime` and a
`modality`.
Regimes: `none` (nobody attends); `consistent6` (attendance every 6 months);
`programme` (the fitted Med and High adherence classes, renormalised);
`mixedNS` (a share `s = 0.2` of programme behaviour and `1 - s` none).
The model prediction is one call of `screen_cohort_due_mat()` per regime
(`R/calibration_p2.R`).

**Reason.**
Stage at diagnosis depends jointly on sensitivity, symptomatic presentation,
progression, adherence, interval and test modality, and the surveillance groups
differ: Huang is consistent 6-monthly ultrasound for at least a year, Hong is
undefined, Cheng is a prospective 6-monthly ultrasound and AFP protocol.
Each non-surveillance group mixes never-screened and inconsistently screened
people.
Treating these groups as perfect or none would bias `Sens_X` and `Sym_X`.
`s = 0` is infeasible because Huang non-surveillance has stage-0 diagnoses while
`Sym_0 = 0`, so the plausible range is about 0.1 to 0.4.

**Evidence.**
`data/README.md` (regimes), `data/stage_mix_targets.csv`, `P2_MIXED_S` in
`R/calibration_p2.R`, `tests/testthat/test-calibration-p2.R`.

**Inferred / uncertain.**
uncertain: `s = 0.2` and the programme regime; the external programmes'
adherence is unknown and the Hong surveillance definition is not stated.
The fitted `Sens_X` and `Sym_X` depend on these choices; they are modelling
choices, not data.

## N-07. The AFP gain constant

**Decision.**
For US + AFP the sensitivity is `Sens_X,AFP = 1 - (1 - Sens_X)(1 - a)` with
`a = 1 - 0.37/0.53 = 0.302` (`P2_AFP_A` in `R/calibration_p2.R`).

**Reason.**
It maps the pooled early-stage ultrasound sensitivity 0.47 to the US + AFP value
0.63, both from Tzartzeva 2018 (`TZA18-sensEarly`, `TZA18-sensUSAFP`).

**Evidence.**
`literature/evidence/tzartzeva_2018.md`, `data/README.md` (modality).

**Inferred / uncertain.**
inferred: `a` is our own derivation.
Tzartzeva pools the two figures over partly different studies, so they are not
paired comparisons; `a = 0` (no AFP gain) is the sensitivity bound.

## N-08. Which stage-mix groups are fitted, which validated

**Decision.**
Huang surveillance and non-surveillance and Hong surveillance and
non-surveillance are fitted (`use = fit`).
Cheng (hepatitis C only), Lim, Haq and Hui are held out for validation
(`use = validate`).
Hong non-surveillance (52 of 156) is a stage-mix term and is used instead of the
analytic Hong term of paper 1, so it is not counted twice.
Huang counts are rebuilt from the rounded percentages by largest-remainder
(Hamilton) rounding to n; Hong has no BCLC 0 category, so its stages are 0AB and
CD.

**Reason.**
Cheng is a thesis (not peer reviewed), stages liberally (stage D 20%) and used
ultrasound with AFP.
With Cheng in the fit, `p_0` doubles and the mean stage-0 sojourn falls to 7.6
months against 16.2 in Nathani, while the model still predicts about 36% stage 0
against 8% observed and 4% stage D against 20%; so the conflict is more likely
staging practice than biology.
Lim is Asia-Pacific with mixed aetiology and reports only the 0/A share.
The Hong 52/156 basis reconciles with the published counts when 4 patients lack
surveillance status and 4 lack stage (documented in `R/bootstrap.R`).

**Evidence.**
`data/stage_mix_targets.csv` and `data/README.md` (rebuild rule and bias notes);
`R/bootstrap.R` (`n_sym`); the validation of the held-out groups in report
`analysis/03_validate_natural_history.qmd`.

**Inferred / uncertain.**
uncertain: staging practice, not biology, explains the Cheng conflict.
The non-surveillance groups include non-cirrhotic people and people with
undiagnosed cirrhosis, which biases `Sym_X` low.
uncertain: the Huang and Hong non-surveillance groups conflict (70% and 33% at
stage 0 to B), so one `Sym` set cannot fit both.

## N-09. The stage-0 sojourn penalty

**Decision.**
The likelihood has a lognormal penalty on the mixture-mean stage-0 sojourn with
centre 16.2 months and log-scale SD 0.35 (`P2_NATHANI_CENTRE`,
`P2_NATHANI_SD` in `R/calibration_p2.R`).
It is the only use of the Nathani sojourn; no other stage is penalised.

**Reason.**
BCLC A against B is not a size boundary: a single nodule of any size with
preserved liver function is A, and B is multinodular, so doubling times between
2 and 3 cm cannot calibrate `p_A`.
BCLC 0 is a single nodule up to 2 cm, so the 1 to 2 cm doubling time bears on
`p_0`.
The centre is 3 volume doublings (1 to 2 cm) times the pooled Western (USA and
Europe) TVDT of 5.4 months, 16.2 months (`NAT21-sojourn0West` in
`literature/calibration_targets.csv`).
Nathani 2021 reports no sojourn time; the centre is an in-house derivation.
It draws on the same doubling-time literature as the growth types (N-02) and
applies neither the aetiology shift nor the length-bias correction that the
growth types use.

**Evidence.**
`data/nh_fit_sensitivity.csv`, report `analysis/03_validate_natural_history.qmd`
(section on the growth types and the sojourn penalty).
The fitted stage-0 sojourn and stage-0 sensitivity follow the centre
(fit stage, 16 starts each):

| Run | Penalty | Centre (months) | NLL | `p_0` | `Sens_0` | Mixture stage-0 sojourn (months) |
|-----|---------|-----------------|-----|-------|----------|-----------------------------------|
| base | yes | 16.2 | 58.499 | 0.1475 | 0.1654 | 14.9 |
| no penalty | no | not applicable | 57.389 | 0.5049 | 0.6206 | 3.8 |
| centre times shift | yes | 47.07 | 59.321 | 0.0552 | 0.0615 | 41.1 |

Without the penalty `Sens_0` sits on its ordering bound (N-10).
NLL is comparable only between runs with the same terms and growth types.
The data terms alone barely distinguish the three runs, so stage-0 progression
and sensitivity are set by the penalty, not by the data.

**Inferred / uncertain.**
inferred: the centre (the number of doublings and the pooled TVDT are from the
literature; their product is ours).
uncertain: the SD of 0.35 is a judgement.
uncertain: whether the penalty belongs in the base fit.
The base keeps the penalty at 16.2 months as an interim choice: of the three
runs it gives the stage-0 parameters closest to the fit with the pooled growth
classes (mixture stage-0 sojourn 14.7 months; see `CHANGES.md`). The choice is
open in `TODO.md` pending expert input.

## N-10. Detection parameters are ordered by stage

**Decision.**
`Sens_0 <= Sens_A <= Sens_B <= Sens_C <= Sens_D` and
`Sym_A <= Sym_B <= Sym_C <= Sym_D = 1`.
The `p_X` are not ordered.
In the fit the chains are a downward ratio chain on unconstrained coordinates
(`p2_z_to_par()`), for example `Sens_A = Sens_B * plogis(z)`.
`nll_p2()` works on the natural scale; profiles, bootstrap percentiles and
`Parameters.csv` are on the natural scale too.
Profiling a chain member pins it; members above it are mapped into
(pinned, upper) and members below into (0, pinned).

**Reason.**
Ultrasound sensitivity and symptomatic presentation rise with tumour burden.
The constraint stops bootstrap and profile fits from wandering into
`Sens_0 > Sens_A` on the weakly identified surface.
The ratio form keeps every value inside (0, upper) without extra bounds.
No biological reason orders the `p_X`.

**Evidence.**
`P2_CHAINS`, `p2_par_to_z()`, `p2_z_to_par()` in `R/calibration_p2.R`;
`tests/testthat/test-fit-p2.R` (round trip).
`Sens_A` UPPER in `Parameters.csv` (0.84) is the ordering bound.

**Inferred / uncertain.**
uncertain: with the penalty removed, `Sens_0` reaches the bound (N-09).

## N-11. Fixed parameters; weak identification of `p_B` and `p_C`

**Decision.**
Free: `p_0`..`p_D`, `Sens_0`, `Sens_A`, `Sym_A`, `Sym_B`, `Sym_C`.
Fixed: `Sens_B = 0.84`, `Sens_C`, `Sens_D`, `Sym_0 = 0`, `Sym_D = 1`, the growth
types (`Pi_*`, `Theta_*`), `Mu_bg`, `Mu_0`..`Mu_C` and `Conf_p`.

**Reason.**
There are about 11 free parameters against about 20 data degrees of freedom.
The profile of `Sens_B` is flat over the whole of [0, 1], so it is fixed.
The types and the stage-D and stage-0 detection values have no independent
data in the targets.
`p_B` and `p_C` are weakly identified: the smallest Hessian eigenvalue loads on
`p_B`, `p_C`, `Sym_B` and `Sym_C` (condition number about 4,800 on the natural
scale), their intervals are wide, and their upper limits are near 1 under the
monthly time step.
A stage cannot last less than one month, and the Fast type then moves with
probability about 0.95 per month, so the limit may be set by the step.

**Evidence.**
`data/Parameters.csv` and `data/Parameters_sources.csv`
(`p_B` UPPER 0.999998 is the parameter bound; 25 of 500 bootstrap refits lie
within 1e-4 of it); the Hessian and profiles in `data-derived/p2_nh_fit.rds`;
`data/nh_fit_sensitivity.csv`.

**Inferred / uncertain.**
uncertain: how far the upper limits of `p_B` and `p_C` would fall with a finer
time step; no finer-step fit exists.
A finer step is outside the scope of the paper.

## N-12. Bootstrap design

**Decision.**
The intervals come from a parametric bootstrap of B = 500 (seed `P2_NH_SEED`).
Each replicate draws the Giannini medians from the fitted mixture, Khalili's
counts and the stage-mix counts from the fitted multinomials, and also draws the
sojourn-penalty centre, `exp(N(log S_hat, 0.35))` with `S_hat` the fitted mixture
sojourn, after all other draws.
Each replicate is refitted from the MLE (one start).

**Reason.**
With the centre fixed at 16.2 months every replicate is pulled to the same
sojourn and the intervals are too narrow.
The centre is drawn after the other draws so the medians, Khalili and stage-mix
draws match the fixed-centre run.
The growth types are fixed in every replicate, so the intervals are conditional
on them (N-14).

**Evidence.**
`draw_p2_datasets()` in `R/fit_p2.R` and the `nathani_centre` argument of
`nll_p2()` in `R/calibration_p2.R`; `tests/testthat/test-fit-p2-build.R`;
`data-derived/p2_nh_fit.rds`.

**Inferred / uncertain.**
uncertain: the effect of single-start refits on the intervals.
The 16-start fit finds a local optimum (NLL 62.139, `p_B` near 1) that 15 of 16
starts avoid (`start_agreement` in `data/nh_fit_sensitivity.csv`), so a
single-start refit could end in one.
38 of the 500 bootstrap draws have `p_B` above 0.99; they have not been refitted
from several starts, so whether they belong to that local optimum is unknown.

## N-13. Interval convention of `Parameters.csv`

**Decision.**
`POINT` is the multi-start MLE.
`LOWER` and `UPPER` are the 2.5% and 97.5% percentiles of the bootstrap, except
`p_D`, whose limits are the profile-likelihood interval (change in NLL of 1.92).
`Sens_A` UPPER is the ordering bound and `p_B` UPPER the parameter bound
(N-10, N-11).
`p2_param_rows()` in `R/fit_p2.R` builds the rows, the `rows` stage of
`tools/fit_p2_natural_history.R` rebuilds them without refitting, and
`--write-csv` writes them.

**Reason.**
The stage-D median sits on the 4 and 5 month integer boundary of the monthly
step, so the bootstrap distribution of `p_D` is bimodal and one-sided and its
percentiles do not describe the likelihood.
A profile interval does.

**Evidence.**
`P2_PROFILE_INTERVAL_PARAMS` and `p2_param_rows()` in `R/fit_p2.R`;
`tests/testthat/test-fit-p2-rows.R` (the CSV equals the rows built from the
stored fit).

**Inferred / uncertain.**
uncertain: the bootstrap percentiles inherit the limits named in N-12 (single
start) and N-14 (conditional on the growth types).

## N-14. Sensitivity of the fit to the growth types and to the penalty

**Decision.**
`tools/fit_p2_sensitivity.R` repeats the fit stage (no profile, no bootstrap)
for the base, the growth-type variants V1, V2, V3, V5 and V6, the base without
the sojourn penalty, and the base with the penalty centre multiplied by the
shift of the growth types.
The results are in `data/nh_fit_sensitivity.csv`.

**Reason.**
The calibration targets do not identify the growth types, and the intervals in
`Parameters.csv` are conditional on them: the types are fixed in every fit and
in every bootstrap replicate.
The spread across variants shows how much the point estimates depend on the
types.
Across the base and V1 to V6, `p_0` runs from 0.058 to 0.190, `p_A` from 0.030 to
0.115, `p_B` from 0.27 to 0.72, `p_C` from 0.27 to 0.71 and `Sens_A` from 0.60 to
0.70, while `p_D` stays at 0.159 and `Sens_0` at 0.16 to 0.17.
The mixture stage-0 sojourn stays at 14.6 to 15.2 months in all of them because
the penalty pins it (N-09).

**Evidence.**
`data/nh_fit_sensitivity.csv`; report `analysis/03_validate_natural_history.qmd`
(section on the growth types and the sojourn penalty);
`tests/testthat/test-fit-p2-sensitivity.R`.
`nll` is comparable only between runs with the same terms and growth types.

**Inferred / uncertain.**
uncertain: the intervals of `p_0`..`p_D` do not include uncertainty in the types;
a nested bootstrap over the types is outlined in `analysis/S1_bayesian_model.qmd`
and not implemented.

## N-15. The slow tail rests on one study

**Decision.**
The share of slow tumours (above 9 months) and the aetiology shift are taken from
the Rich 2020 cohort; the fits report variants that drop it.

**Reason.**
The shift is the ratio of two small-tumour subgroup medians from one study, and
the share above 365 days is checked only against Rich's non-viral group.
The base's slow tail is therefore a check, not a validation.

**Evidence.**
Report `analysis/02_growth_types.qmd` (section on the target population);
variant V6 and the row `validation_no_rich` in `data/growth_types_fit.csv`;
the V6 run in `data/nh_fit_sensitivity.csv`.

**Inferred / uncertain.**
uncertain: the slow tail is at the limit of measurement, and the T1 medians rest
on few tumours.

## N-16. Competing mortality

**Decision.**
`Mu_bg` is the monthly probability of non-HCC death from every undiagnosed state
(including Cirrhosis and Recall); the base is 0.00168 per month, about 2% per
year, with range 1 to 3.4% per year.
`Mu_0`..`Mu_C` are the monthly probabilities of HCC death from undiagnosed stages
0 to C and are 0 in the base.
The risks compete, so a person survives a month with probability
`1 - Mu_bg - Mu_X`.
In each month deaths come first, then progression, screening and detection.
The engines return a `deaths` element split by cause and stage.

**Reason.**
Paper 1 has no death other than D to Mortality, but cirrhosis carries a
competing risk of non-HCC death, and a third of deaths after an HCC diagnosis in
the Cheng cohort were not from the tumour.
No source gives HCC death before stage D.
The order of events within a month is a convention; deaths first means a person
who dies in a month does not progress or attend in it.

**Evidence.**
D'Amico 2006 and Cheng 2018 (`literature/evidence/damico_2006.md`,
`literature/evidence/cheng_2018.md`); `mort_params()` and `mort_step()` in
`R/model_core.R`; `tests/testthat/test-mortality.R` (conservation; deterministic
and stochastic agree; a hand-computed two-month check).

**Inferred / uncertain.**
uncertain: the stage lengths `L_X` of paper 1 may already include some
competing death, so adding `Mu_bg` risks double counting; redefining `L_X` is
not done.
`Mu_0`..`Mu_C = 0` is an assumption.

## N-17. Geometric work-up time

**Decision.**
`Conf_p` is the monthly probability that a person in Recall has the confirmatory
test (`Conf_delay = 1`); otherwise the person stays in Recall, can progress and
can present symptomatically.
The mean time in Recall is `1 / Conf_p` months, and `Conf_p = 1` is the
one-month delay.
The base is `Conf_p = 1`; 0.36 is a scenario.

**Reason.**
Huang's median of 1.6 months from a positive ultrasound to diagnosis implies
about 0.36 per month (0.35 by the continuous conversion).
The base follows the author decision `Conf_delay = 1`, which gives `Conf_p = 1`.

**Evidence.**
`conf_params()` in `R/model_core.R`; `tests/testthat/test-confirm.R`
(`Conf_p = 1` equals absent `Conf_p`; mean months in Recall equal `1 / Conf_p`;
people are conserved); `HUA18-diagInt` in `literature/calibration_targets.csv`;
`literature/confirmatory_test_spec.md`.

**Inferred / uncertain.**
uncertain: Huang's mean of 5.8 months under surveillance shows a heavy tail tied
to small lesions, so the work-up time is probably not independent of stage;
a stage-dependent delay is not modelled.
The calibrated `Sens_X` were fitted without a delay.

## N-18. Validation design

**Decision.**
`nh_validation_table()` (`R/validate_nh.R`) compares the fit with data it does
not use or uses only partly: stage mixes of the held-out groups and, in-sample,
of the fitted groups; the fitted `Sym_X` against Worthington's detection hazards;
the per-person probability of at least one false-positive ultrasound against
Cheng (8%) and Hui (18%); the stage-0 sojourn by type against Nathani; and the
exact-median refit (N-05).
Each row has a pass or flag status.

**Reason.**
The band is natural-history parameter uncertainty only: the growth types and the
other fixed values are not resampled, so a pass is weak evidence.
Worthington's hazards were calibrated to Huang, so that comparison is a
consistency check, not an independent validation, and their unit (per year) is
inferred.
Worthington pools stages C and D, so the `Sym_C` comparison is not like-for-like.
The false-positive share does not depend on the fitted parameters, so its band
is the `Spec_US` range at the MLE; a point band could pass only on an exact
match.
The per-type stage-0 sojourns are context only: Nathani gives one pooled figure.

**Evidence.**
`R/validate_nh.R`; `tests/testthat/test-validate-nh.R`; report
`analysis/03_validate_natural_history.qmd`.

**Inferred / uncertain.**
inferred: the Worthington unit.
uncertain: Hui counts any new non-HCC lesion, which is broader than a positive
scan, so the model is expected to be below it; how far is unknown.
The literature specificities are per patient over years of follow-up, not per
scan; the per-scan value of `Spec_US` is inferred.

## N-19. The "due until attend" adherence likelihood

**Decision.**
Each person has a latent class Low, Med or High with attendance probability
`Att_<class>` per month while due.
The likelihood depends on a person only through A (scans attended while due) and
F (months due without a scan):
`l = sum n log sum_c pi_c q_c^A (1 - q_c)^F`.
It is fitted by EM (closed-form M step) or direct optimisation, multi-start,
on the logit scale for the `q` and the softmax scale for the shares, following
`fit_mle()` in `R/bootstrap.R`.
Confidence intervals come from profile likelihood and from a bootstrap that
resamples people.

**Reason.**
The table of (A, F, n) counts is exactly sufficient, so releasing it allows an
exact reproduction of the fit without dates or identifiers.
EM has closed-form updates and agrees with direct optimisation.
The sample is 108 people, so the profile and bootstrap intervals are reported.

**Evidence.**
`R/adherence.R`; `tests/testthat/test-adherence.R` (EM and optim agree; recovery
on a simulated table; the likelihood matches a brute-force per-person path
likelihood); `data/adherence_counts.csv`; `data/README.md`.

**Inferred / uncertain.**
uncertain: whether three classes are supported by 108 people (see the model
selection table in `README.md`).
Scans at other hospitals are not observed, so "never attends" means never
attends here.

## N-20. Adherence class ordering

**Decision.**
The classes are ordered `Att_Low <= Att_Med <= Att_High`, in the fit and in the
profile refits.
Fixed values keep their slot; the free classes are sorted among the free slots,
permuting shares and `q` together.

**Reason.**
Without an order the labels switch between fits.
In a profile that pins one class's value, the other classes can take values on
either side of it, so the labels swap; the profile then measures "some class has
`q = v`" instead of the named class, and the intervals collapse to 0 or come out
the same for two parameters.
With the ordering and the pinned value as the bound for the neighbouring
classes, the profile refers to the named class.

**Evidence.**
`adh_order_classes()` and `adherence_profile_ci()` in `R/adherence.R`;
`tests/testthat/test-adherence.R`.

**Inferred / uncertain.**
uncertain: estimates can sit on a boundary (a `q` near 0 or 1) with 108 people;
the chosen model fixes `Att_Low = 0` for this reason (see `README.md`).

## N-21. Whole-month scan-gap rule and its variants

**Decision.**
Scans and the end of follow-up are converted to whole months
(`round(days / 30.4375)`), then scans are processed in order, each compared with
the previous kept scan: a gap below 3 months merges the scan into the previous
one and shifts every later scan and the end earlier by the gap; a gap of 3 to 5
months moves the scan to the previous one plus 6 months and shifts every later
scan and the end later by the difference; a gap of 6 or more is unchanged.
People are due at the start.
Sensitivity variants: `noshift` (scans closer than 6 months to the previous kept
scan are ignored; the end is not moved), `floor` (floor instead of round),
`diagscan` (the diagnostic scan counts) and `withcovid` (follow-up to the census
date).

**Reason.**
About 10% of the in-window scan gaps are shorter than 5 months, and under a
strict 6-month gap they have probability 0.
The shift rule makes them admissible.

**Evidence.**
`regularise_us_months()`, `drop_in_gap()` and `due_exposure()` in
`R/adherence_data.R`; `data/gap_counts.csv`; `data/README.md`;
`tests/testthat/test-adherence-data.R` (synthetic sequences, including
cascading shifts).

**Inferred / uncertain.**
uncertain: moving early scans treats early attenders as attending on time, and
merging scans shortens exposure; both are deliberate, and the `noshift` variant
shows their effect (`README.md`).

## N-22. The "due" engine (shared engine)

**Decision.**
`screen_cohort_due_mat()` in `R/model_core.R` and its stochastic analogue in
`R/simulation.R` implement `adherence = "due"`.
The state is a list of `m` matrices indexed by a clock slot: slot k holds people
who attended k months earlier (not due) and slot m holds the due people.
Each month, in the order of the scheduled engine: progression on every slot,
symptomatic detection on every slot, then due people attend with probability `q`
and attenders are detected with `Sens_X`.
`init = "due"` makes everyone due in month 1; `init = "gap"` makes everyone just
scanned at month 0.
A person with data exposure T months corresponds to `t = T` model months.

**Reason.**
The fitted model has no scan calendar: a due person attends with probability `q`
each month until they attend and is next due `m` months later.
The monthly order follows the paper-1 model (Cumming 2024, Fig. 1), so with
`q = 1` and `init = "gap"` the scan months equal those of the scheduled engine
with `Pr_Att = 1`, which the tests use as a check.

**Evidence.**
`tests/testthat/test-adherence-model.R` (equivalences at `q = 0` and `q = 1`,
conservation, the stochastic mean against the deterministic engine, person-level
scan counts).

**Inferred / uncertain.**
uncertain: `init = "due"` is off by one: the data fit counts month 0 as the first
due month, the first model step is month 1.

## N-23. Optional paper-2 parameters with neutral defaults (shared engine)

**Decision.**
The growth types (`Pi_*`, `Theta_*`), the mortality parameters (`Mu_*`), the
confirmatory test (`Spec_US`, `Sens_Conf_*`, `Spec_Conf`, `Conf_delay`,
`Conf_p`) and the "due" adherence parameters are optional in the shared engine
(`R/model_core.R`, `R/simulation.R`, `R/setup.R`).
Absent names, `Pi_Int = 1`, or all `Theta = 1` take the original code path, which
draws no extra random numbers in the stochastic engine.

**Reason.**
Paper 1 stays a special case of the extended model, and its golden fixtures stay
bit-identical.
Changes to the model belong in the shared core, not in paper copies.
A guard such as `conf_is_default()` keeps the fast path at the defaults.

**Evidence.**
`tests/testthat/test-golden.R`, `tests/testthat/test-growth-types.R`,
`tests/testthat/test-mortality.R`, `tests/testthat/test-confirm.R`.

**Inferred / uncertain.**
None.

## N-24. Reports are thin documents over functions in `R/`

**Decision.**
The Quarto reports load, compute and present; their logic sits in `R/`
(`R/growth_types.R`, `R/validate_nh.R`), so the test suite, the formatter, the
linter and the globals check cover it.
`papers/stochastic/run_all.R` writes `output/validate_natural_history.csv`
through an R function, without Quarto, and renders the reports to
self-contained HTML and PDF through `R/render_reports.R`, which skips with a
message when `quarto` or `rmarkdown` is missing; a failed render is an error.
Numbers in the prose are computed inline.

**Reason.**
A number typed into prose goes stale; a table computed by the report cannot.
The validation table is an output other scripts read, so it must not depend on a
rendering tool.

**Evidence.**
`R/render_reports.R`, `R/validate_nh.R`, `papers/stochastic/run_all.R`.

**Inferred / uncertain.**
None.
