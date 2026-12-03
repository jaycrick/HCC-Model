# Recommendations for the stochastic model (S5)

Scope rule: the model cohort already has known cirrhosis at entry and is under surveillance. No cirrhosis-diagnosis parameter or compartment is recommended. Undiagnosed-cirrhosis data appear only as bias notes on calibration proxies.
Conventions: target_ids (in backticks) refer to `calibration_targets.csv`; "audit" rows refer to `calibration_audit.md` (parameter table, H1-H8, gaps G-1 to G-14). "inferred:" is my own reasoning; "uncertain:" is an unverified judgement.
Addendum: four more papers (Huang 2018, Haq 2021, Low 2021, Lim 2025) and the Worthington, Nguyen and Hui-price appendices were read after the first version; passages changed by that evidence are marked "(updated with addendum evidence)". Haq is 2021 (earlier drafts gave a wrong year).
Refit evidence is from the scratch results `s3_refits_results.csv` (reported in the audit, section 2). Nothing in `R/`, `data/` or `Parameters.csv` was changed.

## Summary

- The outcome (life-years gained per 100) is driven by `L_X` and `p_HCC`, not by the calibrated progression parameters. A +-25% change in L_0..L_C moves it from 51.0 to 85.0; p_HCC 0.004 to 0.04 moves it from 13.3 to 115.1 (audit rows L_0, p_HCC). Every other fixed or disputed input moves it by about 1% or less (Sym ratio 4 or 16: 68.80 or 67.31 against 68.03; Hong count choices: +0.08 to +0.24; m_D = 6: -0.23).
- `L_X` (Lee 2019) cannot be reproduced and has arbitrary +-25% bounds (`LEE19-L0`..`LEE19-LD`, `LEE19-RM0`..`LEE19-RMD`). inferred: L_0 = 12.5 y plus a Giannini-implied untreated mean of about 4.6 y (38 months / ln 2) would mean about 17 y of treated survival after a stage-0 diagnosis in a cirrhotic cohort, which looks implausible. Re-deriving L_X is the single highest-value evidence task. (Updated with addendum evidence: the addendum papers still contain no treated-minus-untreated life expectancy by BCLC stage, so L_X cannot be re-derived; a bracketing reconstruction (R2) suggests L_A 3.6, L_B 1.7 and L_C 0.25 are plausible in order of magnitude, while L_0 = 12.5 looks about 3-4 times too high; inferred, uncertain.)
- Data-entry issues (m_D, Hong 52/158, Lee year label, TODO bounds) should be settled with the author before any refit. They are cheap, and most have small outcome effects. m_D is the exception for the individual p_X values: m_D = 6 raises NLL by 0.96 and forces p_C from 0.352 to 0.820.
- uncertain: m_D = 4 may have been a deliberate fix to keep stage medians additive in the likelihood (the C median 7 is treated as time in C plus D). Do not call it a typo until the author confirms.
- (Updated with addendum evidence.) Nguyen's appendix stage inputs equal 52/156 and 75/110 of Hong 2018 (A+B 0.333), supporting the text-basis pair in H2; Huang 2018 and Haq 2021 give outside-surveillance stage mixes for validation; Huang gives a median time to confirmation of 1.6 months, which favours `Conf_delay` = 1 as the paper-2 central value; Worthington's appendix gives the first stage-specific clinical-detection hazards (G-2).
- Khalili interval (H3) is a real bias in the direction of too-low Sens_0/Sens_A: about half of the "regular surveillance" group was scanned at 7-12 months (`KHA15-i6`, `KHA15-i12`). Generalising the likelihood to an interval mix is moderate work and closes the audit's H3 finding. inferred: Sens_0 near 0.28 with a 54/46 mix of 6- and 12-month intervals.
- The new confirmatory parameters have usable evidence for `Spec_US` (centre 0.95, range 0.88-0.98 (superseded 2026-12-03: 0.99, 0.97-0.995 per scan; see R6)) and `Spec_Conf`, thinner evidence for `Sens_Conf_X`, and none for `Conf_delay`. Keep `Sens_Conf_X = 1` and `Conf_delay = 0` in the base case (spec section 5).
- Bayesian calibration is feasible with the existing hypergeometric-chain likelihood (it does not call the cohort engines) and is the natural way to handle weakly identified parameters (Sens_0 CI reaches 0.999999; Sym_A/Sym_B split). It is a larger piece of work, so do it before the paper 2 fit, not now.
- Held-out validation targets exist from Australian data (Hui 2024 stage mix, recall rate, adherence) and cost no refit; they should be set up before the paper 2 fit.

## Ranked recommendations

Ranking is by expected benefit per unit cost, with cheap blocking items first. I re-ranked the draft order and demoted R5 and R8; reasons are in each item.

### 1. R1. Resolve data-entry issues before any refit

- **What.** (a) m_D: ask the original author whether 4 was chosen on purpose; Giannini reports 6 (`GIA15-mD`; best supportive care `GIA15-sBSC-D` 6, tamoxifen `GIA15-sTAM-D` 5). (b) Hong: the code uses 52 of 158, a mix of the text numerator (127 - 75 = 52) and the Box 1 denominator; consistent pairs are 52/156 (text) or 54/158 (Box 1) (`HON18-AB-ns52`, `HON18-nosurv`, `HON18-nsstaged`, `HON18-AB-box`, `HON18-AB-tot`, `HON18-AB-s`). Check with the author or Hong's data which is right. (Resolved 2026-12-01: 52/156 in paper 2, see audit H2.) (c) Relabel Lee 2017 as Lee 2019 in `Parameters_sources.csv` (ref 17). (d) Fill the LOWER/UPPER TODOs (p_HCC, L_X, Sens_B-D, Sym_0, Sym_C, Sym_D; audit G-12).
- **Why.** Audit rows p_D, Sym_A, L_0; H1, H2; G-12, G-13.
- **Expected benefit.** Removes avoidable inconsistency in the published provenance. Outcome effect is small: 52/156 gives +0.08 life-years and 54/158 gives +0.24 (Sym_A +1.7% or +5.0%; the other seven parameters do not move); m_D = 6 gives -0.23 life-years but changes p_C (0.352 to 0.820), p_D (0.161 to 0.112), p_B (0.343 to 0.362), p_A (0.055 to 0.059).
- **Cost.** Low. One author query, CSV label and bounds edits, and one refit script already exists in the scratchpad.
- **Risk / uncertainty.** uncertain: m_D = 4 may be a deliberate fix. With m_D = 6 the fit is worse (NLL 12.55 to 13.51) and p_C = 0.82 is a structural symptom of H4 (medians treated as additive times), not a clean correction. inferred: the likelihood treats the stage C median as time in C plus D. Adopting 6 without also addressing H4 would trade one distortion for another. Fit (e) (m_D = 6 and 54/158) had one L-BFGS-B code 52 termination; the other start reached the same NLL, so the optimum is credible.
- **Addendum evidence (updated with addendum evidence).** Nguyen 2023 Appendix Table A1 (source Hong 2018) lists no-surveillance stage shares 0.096, 0.237, 0.500, 0.167 (`NGU23A-sq0A`..`NGU23A-sqD`), so A+B = 0.333 = 52/156 and C+D = 0.667 = 104/156, and under US A+B = 0.682 = 75/110 (`NGU23A-us0A`..). Another published model therefore read Hong's text counts as 52/156 (a second reading of one paper, not independent data); this supports 52/156 over 52/158 and 54/158. The bounds in G-12 can partly be filled: Tzartzeva CIs for Sens_B-D (0.67-0.92, `WOR25A-usSensBCD`), competing death and HCC incidence ranges (`NGU23A-deathComp`, `NGU23A-compMass`).
- **Verdict.** Do now (questions to the author; no refit adopted until answered). Bounds and label edits are safe to do now.

### 2. R2. Re-derive L_X from a Western or Australian treated-versus-untreated source (updated with addendum evidence)

- **What.** L_X is "life-years gained per diagnosis by stage". Define L_X = treated minus untreated expected survival, with the same horizon and the same treatment of competing mortality as the model, and propagate it as an uncertain parameter (the +-25% bounds are not data). The candidate sources named earlier (Huang 2018, Haq 2021, Worthington Appendix A) are now read; none gives a treated-minus-untreated life expectancy by stage, so a point re-derivation is not possible. A bracketing reconstruction (inferred, below) is possible and should replace the arbitrary +-25% bounds as a prior or tornado range.
- **Why.** Audit rows L_0..L_D; H7; G-3. Evidence now available is treated or mixed survival only:
  - Haq 2021: 5-y survival with curative-intent therapy about 0.53 versus palliative about 0.03-0.08, pooled over stage and lead-time adjusted (`HAQ21-km5yCur`, graph read, uncertain); curative share by stage 0/A 61%, B 7%, C 6%, D 3% (`HAQ21-curStage-*`); stage-specific KM in 985 patients (`HAQ21-km5y-*`, 5-y survival about 0.40, 0.12, 0.05, 0.01 for 0/A, B, C, D, graph read, uncertain; mostly untreated in the never-enrolled group).
  - Worthington Appendix: registry 5-y survival 47.7% (0/A/B) and 20.6% (C/D) (`WOR25-surv0AB`, `WOR25-survCD`), hazard ratios 0.508 and 0.841 (`WOR25-HRB`, `WOR25-HRD`; not found in Haq's main text); no treated-versus-untreated contrast.
  - Nguyen Appendix: untreated HCC death 0.338 per 6 months (`NGU23A-deathBSC`; exponential mean about 14.5 months, all stages pooled, inferred); observed 5-y HCC survival 0.209 (`NGU23A-valHCC5y`).
  - Hui price Supplement: BSC death 0.566 or 0.434 per cycle (`HUI25PS-bscDeath`, unit and stage unclear) and post-treatment deaths per cycle (`HUI25PS-ablDeath`, `-tace`, `-ltx`).
  - Giannini medians (untreated; `GIA15-m0`..`GIA15-mD`), Lee RMST (`LEE19-RM0`..), Huang medians 54.5 versus 18.8 months (`HUA18-medEarly`, `-medAdv`), Lim 5-y RMST gain from surveillance 0.96 y (`LIM25-rmst5`).
- **Bracketing reconstruction (inferred; own arithmetic; uncertain).** Using exponential mean survival: untreated from Giannini medians 38, 25, 10, 7 months gives means of 4.6, 3.0, 1.2, 0.84 y. Treated early disease: a 5-y survival of 0.53 gives a constant hazard of 0.127 per year and a mean of 7.9 y. Then L_0 is about 3.3 y and L_A about 4.9 y (about 3-5 y; compare model 12.5 and 3.6). For B and C, mixed-treatment KM 5-y survival (0.12, 0.05) gives exponential means of about 2.4 and 1.7 y, so L_B about 1.2 y and L_C about 0.8 y (model 1.7 and 0.25), but mixed treatment understates the treated survival and exponentials fit stage C and D badly, so this is order-of-magnitude only. A 6-y restricted horizon gives a smaller 0/A gain still (about 0.9 to 1.6 y: treated RMST 4.2 minus untreated 3.3 or 2.6). Reverse check: a gain of 12.5 y over an untreated mean of 4.6 y needs a treated mean of about 17 y, a 5-y survival of about 0.75, far above the 0.5 seen with curative-intent therapy in Haq and the registry 5-y survival in Worthington, unless competing mortality is excluded; with competing mortality of about 4-5% per year (R7) it is not attainable. So L_A, L_B, L_C are plausible in magnitude (3.6, 1.7, 0.25 inside or near the bracket), and L_0 = 12.5 looks 3-4 times too high (inferred).
- **Expected benefit.** Largest of any item: +-25% on L_X is 51.0 to 85.0 life-years per 100. If L_0 were 3.3-4.9 instead of 12.5 the headline would fall materially (not recomputed here; run `life_add()` on a scratch copy before any claim).
- **Cost.** Low to medium now. A tornado with L_X ranges from the bracket (L_0 3-5, L_A 3.6 +-1, L_B 1-2, L_C 0.25-0.8) needs only a run of the existing scenario code; no engine change. Obtaining a source with explicit treated-versus-untreated survival by stage would still be better (see the follow-up list in `new_papers_summary.md`).
- **Risk / uncertainty.** uncertain: Lee (Korean, mainly HBV) may have computed L_X with a different definition (QALYs, discounting, or from the supplement), so a mismatch may reflect definition, not error (Open question 3). Untreated survival in Giannini is selected (H4). Do not edit `Parameters.csv`; the author must confirm.
- **Verdict.** Do before paper 2 fit: run a tornado on L_X using the bracket, ask the author how 12.5 was derived; retrieval of a stage-specific treated-versus-untreated source remains open.

### 3. R6. Confirmatory-step parameters from evidence

- **What.** (a) `Spec_US` prior centre 0.95, range 0.88-0.98 (superseded 2026-12-03: 0.99, 0.97-0.995 per scan; see R6). (b) `Spec_Conf` near 0.98 (0.92-1.0). (c) `Sens_Conf_X` by lesion size from Roberts as a scenario only (base 1). (d) `Conf_delay` in {0, 1}: base 1 for paper 2 with 0 as the sensitivity scenario (updated with addendum evidence: Huang 2018 gives a median of 1.6 months from suspicious lesion to diagnosis, `HUA18-diagInt`, mean 5.8 under surveillance, `HUA18-diagIntS`), not fitted; the code default stays 0 for backward compatibility. (e) Add recall rate as a validation target (Hui 2024). Values and ids are in the table below.
- **Why.** Spec_US: `HUI24-newlesC`, `HUI24-recallC`, `HUI24-specinf` (0.976, uncertain), `YOO20-usSpec` (0.877 per participant), `YOO20-usSpecScan` (0.95, inferred), `EAS25-usSpec` (0.879), `TZA18-specProsp` (0.92), `TZA18-srocAnySpec` (0.94), `FAR19-usspec`, `UYE19-spec` (0.96), `MAR18-fp` (0.056 per exam, so 0.944), `WOR25-specUS` (0.91). Confirmatory: `ROB18-*`, `EAS25-lr5`, `HUI24-noID`, `HUI24-workup`, `UYE19-workup`, `NGU23-indet`. Audit G-9, G-10; spec sections 3 and 5.
- **Expected benefit.** Makes false-positive recalls and false diagnoses representable (the main new output of paper 2). Switching on `Spec_US` and `Spec_Conf` does not disturb the Sens_X calibration (spec section 5).
- **Cost.** Low for values; the engine work is S6.
- **Risk / uncertainty.** Per-scan specificity is inferred from per-participant or per-cohort figures (Yoon, Hui) and spans 0.88-0.98 by definition of "positive" (AFP-triggered recall included or not). Roberts' specificity is per lesion, not per recalled patient, and many non-HCC lesions are cleared or looped (LR-1 to LR-4) rather than falsely diagnosed, so 1 - Spec_Conf = 8-12% (`ROB18-ctSpec`, `ROB18-mriSpec`) is an upper bound for false diagnosis (inferred). Double-counting risk: Khalili stages at the detection US scan, and excluded CT/MRI-detected and symptomatic HCC (audit H3, Khalili issues; reviewer finding). inferred: therefore the calibrated Sens_X is closer to a US-only sensitivity in a cohort that went on to be diagnosed than to an end-to-end programme sensitivity, so the spec's section 5 description as "US x work-up" may overstate the work-up component. Still keep `Sens_Conf_X = 1` in the base until the R3 refit, because the point cannot be settled from the data (uncertain).
- **Addendum evidence (updated with addendum evidence).** `Spec_US` is unchanged: Worthington and Nguyen appendices give 0.91 (0.86-0.94 and 0.865-0.955), Tzartzeva again (`WOR25A-usSpec`, `NGU23A-spUS`), inside the 0.88-0.98 range (superseded 2026-12-03: 0.99, 0.97-0.995 per scan; see R6). `Spec_Conf` is unchanged: the appendices add per-mass benign share 16.7% in cirrhosis (`NGU23A-benign`, lesions outside surveillance) and a biopsy share 5-10% (`HUI25PS-bx`, `WOR25A-bx`), nothing per patient. `Sens_Conf_X` base 1 is now better justified as an end-to-end value: Hui price models CT for all, MRI for 50% and biopsy for 5% of diagnoses (`HUI25PS-mriDx`, `-bx`), i.e. a sequential work-up that reaches a diagnosis in nearly all true HCC, provided the delay is modelled. `Conf_delay`: change the paper-2 central value from 0 to 1 (Huang: median 1.6 months; the mean 5.8 months under surveillance is dominated by a long tail, so scenario 0 and a longer-delay sensitivity run are both informative; uncertain: Perth 2006-2014, includes MRI-first and non-recalled lesions).
- **Verdict.** Do now for `Spec_US`, `Spec_Conf` (S6 values) and for `Conf_delay` = 1 as the paper-2 base (updated); `Sens_Conf_X` as sensitivity analysis only until recalibration.

### 4. R10. Stochastic-engine specifics

- **What.** Two-level uncertainty: an outer loop over parameter draws (bootstrap now, posterior later) and an inner Monte Carlo loop, reporting the Monte Carlo standard error separately from parameter uncertainty. Use common random numbers across scenarios when comparing them (otherwise differences between scenarios carry MC noise). Optional per-person heterogeneity in p_HCC. Add a check that the `simulate_*` mean equals the deterministic engine within MC error (already planned in S6 test 5; extend it to the new count outputs with `detail = TRUE`).
- **Why.** Spec sections 4 and 8; audit "Effect on fit" notes (bootstrap SD of life-years not computed for the refits).
- **Expected benefit.** Makes scenario differences interpretable; avoids reporting MC noise as an effect.
- **Cost.** Low to medium. Mostly wrapper code and seed handling.
- **Risk / uncertainty.** Common random numbers conflict with the spec's rule that draws at defaults keep the old sequence (spec section 6); needs a design decision in S6 (uncertain). Per-person heterogeneity needs data that do not exist here; leave optional.
- **Verdict.** Do now (MC SE and mean-versus-deterministic check); common random numbers before paper 2 fit.

### 5. R9. Held-out validation targets

- **What.** Compare simulated outputs with data not used in the fit: Australian stage at diagnosis under surveillance, 75% BCLC 0/A overall and 71% in cirrhosis (`HUI24-earlyShare`, `HUI24-earlyC`, `HUI24-earlyHCVC`), versus 47% early without surveillance (`WOR25-earlyNone`, bias-flagged, see R11) and 79.6% under 6-monthly US with perfect adherence (`WOR25-earlyUS`). Recall rate: `HUI24-newlesC` (0.183 with a new non-HCC lesion) and `HUI24-recallC` (0.151 needing contrast imaging or a procedure) over 4.7 y (`HUI24-fu`). Adherence: PTUDS 78-87% (`HUI24-ptuds`, `HUI24-ptudsC`, `HUI25T-ptudsStd`, `HUI25T-ptuds75`, `HUI25T-ptuds25`). Survival by surveillance: `HON18-aHR`, `HON18-surv12`. (Updated with addendum evidence.) Stage mix outside surveillance for known-cirrhosis lapsers and never-screened (`HAQ21-stage-notadh-*`: 0/A 16%, B 34%, C 30%, D 20%; `HAQ21-stage-none-*`: 13/22/40/26%; `HUA18-NS-*`: 6/41/24/18/11%) against the model's implied no-surveillance mix of about A 16%, B 17%, C 38%, D 29% (inferred); stage 0 share under surveillance `HUA18-S-0` (22%) and `HUA18-S-A` (59%); time to confirmation (`HUA18-diagInt`, median 1.6 months) for `Conf_delay`; per-patient PTUDS bands `LOW21-ptudsBin-*` (3.9, 9.2, 22.2, 64.8%) and median 84.2% (`LOW21-ptuds`); Worthington detection hazards (`WOR25A-detEarly`, `-detB`, `-detCD`); stage-specific KM (`HAQ21-km5y-*`).
- **Why.** Audit G-11, G-14; new-papers summary section 3.
- **Expected benefit.** An external check of the whole chain (Sens_X, Sym_X, adherence, Spec_US) with no refit.
- **Cost.** Low to medium: a validation script, and a mapping from model output (stage mix, scans per person, PTUDS) to each target.
- **Risk / uncertainty.** Hui data are one tertiary-centre series with high uptake, so they are not representative of general Australian practice. inferred: the Att_High class gives PTUDS of about 72% and Att_Med about 25%, so a PTUDS comparison is class-level, not population-level (new-papers summary G-11). The 4.7-year cohort is a prevalent-plus-incident mix, not an SVR cohort (HCC incidence 1.6%/y, `HUI24-hccCann`, is all-aetiology). (Updated with addendum evidence.) The stage-mix targets span 13-47% early without surveillance across countries and definitions, so compare against the range and the known-cirrhosis lapsed group, not a single point; Low's PTUDS bands exclude never-attenders (index-scan selection), so compare among simulated ever-attenders; the Haq adherent group is circular (adherence defined by a scan within 9 months before diagnosis).
- **Verdict.** Do before paper 2 fit (design now, run after S6).

### 6. R4. Khalili likelihood with the observed interval mix

- **What.** Generalise `likelihood_matrix` (`R/bootstrap.R`, fixed 6-state cycle) to a screening interval I, and mix over the observed intervals: 59 at under 7 months and 50 at 7-12 months (`KHA15-i6`, `KHA15-i12`, `KHA15-i6frac` = 0.54). Khalili Fig 1 gives 47 and 50 (a table-versus-figure discrepancy; resolve first). Keep the data likelihood (`KHA15-k`, `KHA15-D0`, `KHA15-DA`) otherwise unchanged. Treat 7-12 months as an interval of about 9-12 months (uncertain; the mean within the bin is not reported).
- **Why.** H3; audit rows Sens_0, Sens_A; G-5. Cross-checks: `SIN09-int6` (0.701) versus `SIN09-int12` (0.501) for early HCC; `KHA15-OR` (2.76 for Milan detection, interval <=12 vs >12 months).
- **Expected benefit.** Moves Sens_0 from 0.21 toward about 0.28 (inferred, 54/46 mix; 0.21 at 6 months, 0.30 at 9, 0.39 at 12 with p_0 held fixed). Consequence for paper 2: higher Sens means earlier diagnoses at a given interval. The Sens_0 CI is 0.078-0.999999 (almost unidentified), so the shift is within current uncertainty.
- **Cost.** Medium. Code change in `R/bootstrap.R`, and the likelihood golden fixture (`test-likelihood-golden.R`) must stay valid for the 6-month special case.
- **Risk / uncertainty.** Khalili staged at the detection scan and excluded symptomatic and CT/MRI-detected HCC (audit H3), so even an interval-corrected value is a conditional quantity. The mapping from "interval" to model clock is approximate. uncertain: only 109 patients, so a modest gain in precision.
- **Verdict.** Do before paper 2 fit.

### 7. R3. Bayesian calibration with informative priors

- **What.** Replace MLE plus parametric bootstrap with posterior sampling. The likelihood is tractable (hypergeometric chain on 8 parameters; it does not call the cohort engines), so use MCMC (Stan, or adaptive Metropolis-Hastings on the existing `neg_log_lik`). Use ABC or SMC only if likelihood terms from the stochastic engine (for example recall counts) are added. Posterior draws replace the bootstrap draws for the outer loop in R10.
  Priors:
  - `Spec_US`: Beta centred 0.95 (see table; superseded 2026-12-03: Beta(198, 2), mean 0.99).
  - Sym: a prior on the ratio Sym_B/Sym_A instead of the fixed 8x (the data fix only the product share: refits at ratio 4, 8, 16 gave identical NLL 12.550 and identical other parameters; life-years 68.80, 68.03, 67.31).
  - p_0 and p_A: informed by Rich 2020 doubling times. inferred: median doubling time 229 days (`RIC20-tdt`, 89-627), 182 days for lesions under 2 cm (`RIC20-T1`); growing 1 to 2 cm takes three volume doublings, about 18 months, against a stage-0 sojourn of about 12.5 months at p_0 = 0.08. The mapping from "stage 0 sojourn" to "growth between size thresholds" is inferred and crude (lesions enter stage 0 below 1 cm, stage 0 is also defined by performance and number), so use it as a weak prior with wide spread, not a target. Doubling-time distribution: `RIC20-indol` (0.38), `RIC20-interm` (0.368), `RIC20-rapid` (0.252).
  - p_HCC: from Lockart, 2.1 per 100 PY (`LOC22-cirr`, 1.9-2.4), 2.5 for DAA-only (`LOC22-daacirr`), 1.3 in no prior decompensation (`LOC22-comp`). Between-study heterogeneity is larger than the pooled CI, so widen it.
  - L_X: from R2.
- **Why.** Audit G-12 (bounds not data-derived), H6 (non-identifiability), Sens_0 CI; plan S5 candidate list.
- **Expected benefit.** Principled propagation of uncertainty (including from priors on fixed parameters), replaces ad hoc bounds, and handles Sens_0 and Sym weak identification. It also lets Spec_US and L_X be uncertain parameters in the same framework.
- **Cost.** High. New fitting code, convergence diagnostics, new reproducibility tests; the paper 1 bootstrap path must remain intact.
- **Risk / uncertainty.** Priors drive the answer for weakly identified parameters, so prior choices must be documented and a prior-sensitivity run is required. The `hypogeom` likelihood evaluation time should be checked before choosing a sampler (uncertain: not measured here). Dropping the published MLE changes headline paper 2 numbers relative to paper 1 (needs the author's consent).
- **Verdict.** Do before paper 2 fit (staged: priors table now, sampler later).

### 8. R7. Competing non-HCC mortality (updated with addendum evidence)

- **What.** Add a monthly non-HCC death hazard in the engines (all undiagnosed and diagnosed states), with the level treated as an uncertain parameter. Evidence now spans a factor of 4: inferred about 1.1% per year from Hui 2024 (20 of 278 cirrhotic deaths in 4.7 y, 7.2%, of which about 15 non-HCC; `HUI24-deathC`, `HUI24-ncirr`, `HUI24-fu`; column reading likely, not verified) up to about 4.0-5.0% per year from the D'Amico family: Worthington targets 3.97% at 1 y and 39.4% at 10 y (`WOR25A-death1y`, `WOR25A-death10y`; constant-hazard equivalents about 4.1% and 5.0% per year, inferred), Nguyen 0.020 per 6 months (`NGU23A-deathComp`, about 4.0% per year, inferred, range 0.005-0.050 per 6 months), Hui price 0.02 (`HUI25PS-deathComp`, unit unstated). Nguyen's validation shows observed 1-y survival 0.873 against 0.95 predicted for incident cirrhosis (`NGU23A-valSurv1y`). Three of the four values are one D'Amico 2006 source and none is post-SVR, so they overstate mortality for a post-SVR HCV cirrhosis cohort (inferred direction).
- **Why.** H4 (liver failure 16% of Giannini deaths, `GIA15-dHCC`); G-7.
- **Expected benefit.** Lowers L_X-weighted gains realistically and removes the implicit assumption that cirrhosis people only die of HCC. Direction: reduces life-years gained (inferred). It also bounds L_0 (R2): at 4-5% per year a gain of 12.5 y is not attainable.
- **Cost.** Medium. Engine change (a new absorbing flow in both engines) plus an interaction with the L_X definition (R2): L_X must be net of competing mortality or it is counted twice.
- **Risk / uncertainty.** Level uncertain by a factor of 4; none post-SVR; Hui 2024's deaths split is inferred. Mixed with R2 it must be done together to avoid double counting. Suggested treatment: a prior or scenario range of about 1-4% per year with a central value near 2% (uncertain; judgement, not a data estimate).
- **Verdict.** Do before paper 2 fit, together with R2.

### 9. R5. Use more of the Giannini data than five medians

- **What.** Reconstruct individual patient data from the Kaplan-Meier figure (Guyot algorithm, Fig 1), model left-truncation (diagnosis mid-stage), treat BCLC D as a liver-function state (H4), consider competing non-HCC death.
- **Why.** H1, H4; G-4, G-14 (stage 0 has n = 12, `GIA15-n0`; n by stage `GIA15-nA`..`GIA15-nD`; 72 lost, `GIA15-lost`).
- **Expected benefit.** Would address the structural cause of the p_C/m_D conflict. Benefit to the headline outcome is small (progression parameters are second-order to L_X and p_HCC; m_D alone moves life-years by -0.23).
- **Cost.** High. Digitising curves, a new survival-sojourn likelihood, validation.
- **Risk / uncertainty.** Reconstructed IPD from stage-wise KM curves is only as good as the figure and the number-at-risk tables; uncertain whether Giannini Fig 1 gives per-stage curves with usable numbers at risk (not checked). A cheaper step: use the reported quantiles and the overall survival `GIA15-mall` (9.0, 7.9-10.2) as additional targets.
- **Verdict.** Sensitivity analysis only (demoted from the draft); revisit if R3 shows posterior p_C/p_D strongly prior-dependent.

### 10. R8. Time-varying p_HCC since SVR

- **What.** Allow the HCC hazard to depend on years since SVR (rate ratio 0.87 per year of follow-up from Lockart, `LOC22-fu`, 0.79-0.96; Ioannou FIB-4-high trend 3.8% in year 1 to 2.4% in year 4, `IOA19-trend1`). Run as a sensitivity analysis.
- **Why.** H8; G-8. Counter-evidence: `KAN20-qCirr` (1.3-2.3, no trend, P = 0.19); `KAN20-cumCirr` 2.2% at 1 y.
- **Expected benefit.** Reduces late-horizon HCC incidence if the trend is real; at 0.87 per year over 10 years the late hazard is about 25% of year 1 (inferred arithmetic), so the effect could be large over a long horizon.
- **Cost.** Medium (needs a time-since-entry index in the monthly engines, or tunnel states).
- **Risk / uncertainty.** Evidence is mixed. Lockart's per-year ratio is a between-study meta-regression on mean follow-up, not an individual hazard (inferred: ecological). The model cohort's time since SVR at entry is unknown (Open question 6).
- (Updated with addendum evidence.) Worthington's targets for HCC development in compensated cirrhosis (1.53% at 1 y, 15.6% at 10 y; `WOR25A-hcc1y`, `WOR25A-hcc10y`) give constant-hazard equivalents of 1.5% and 1.7% per year (a flat to slightly rising hazard), and Nguyen and Hui price use constant hazards (`NGU23A-compMass`, `HUI25PS`). These are mixed-aetiology, not post-SVR, so they do not contradict the falling post-SVR trend; G-8 stays open and the verdict is unchanged.
- **Verdict.** Sensitivity analysis only (demoted: mixed evidence, and the cohort entry time since SVR is unknown).

### 11. R11. Sym_A proxy (G-6) (updated with addendum evidence)

- **What.** The proxy search is no longer blocked by a missing source. Huang 2018 (Australian primary source of the 47/24/29 target) and Haq 2021 (UK, with a known-cirrhosis lapsed group) are now read. Recommended: (a) keep Hong 2018 as the calibration target for Sym_A until the author decides (H2 pair), (b) treat Huang, Haq and Lim as held-out validation of the implied no-surveillance stage mix (R9), (c) give Sym_A a wide prior and make Sym_B/Sym_A a prior centred on the Worthington-implied ratio of about 5.4 (0.093 / 0.0173 per month, units inferred) with a range of 4-8, instead of the fixed 8x (R3), and (d) widen the Sym_C and Sym_D priors downward: Worthington's pooled C/D detection hazard corresponds to about 0.117 per month (inferred) against Sym_C 0.319 and the lower bound 0.17.
- **Why.** H5; G-6; G-2; `HON18-noncirr` (38 overall), `HON18-cirrNS` (120), `HON18-cirrdx` (72 first diagnosed with cirrhosis at HCC diagnosis). New: `HAQ21-stage-notadh-*` (known cirrhosis, lapsed, n = 92: 16/34/30/20%), `HAQ21-stage-none-*` (13/22/40/26%), `HUA18-NS-*` (6/41/24/18/11%), `HUA18-noDxOR` (OR 1.28, 0.66-2.47 for advanced HCC with no prior liver diagnosis inside the non-surveillance group), `WOR25A-detEarly`, `-detB`, `-detCD`, `LIM25-early-NS` (38% 0/A), `NGU23A-sq0A`..`-sqD` (Hong). Bias note only: undiagnosed cirrhosis in the proxy groups (47% of Huang's non-surveillance group, 24% non-cirrhotic in Haq's never-enrolled group) most likely lowers the early-stage share (inferred direction), but Huang's Table 3 shows no clear effect inside the non-surveillance group. Related: `FAR19-sym` (annual 60%) and Nguyen `NGU23A-sym` (0.368 per 6 months) imply 0.074 per month for any mass, 7 times Sym_A; `HUI25PS-detNoScr` (80% per year) is attributed to the same paper and conflicts with its card (uncertain).
- **Expected benefit.** Small direct outcome effect (Sym_A changes life-years by about 1% per ratio-4 or ratio-16 step) but a clear gain in credibility for low-adherence scenarios where symptomatic detection is the main route to diagnosis (inferred). The model's implied stage mix at the fitted values (A 16%, B 17%, C 38%, D 29%; inferred) lies within the evidence range 13-47% early, close to Haq.
- **Cost.** Low now (validation script and prior table); medium for the Bayesian handling (R3).
- **Risk / uncertainty.** Stage mixes span 13-47% early across settings (UK vs Perth) with different definitions of surveillance; Worthington's rates are calibrated to Huang, so they are not independent of it; the Worthington unit is inferred per year; Haq's lapsed group is small (n = 92). No known-cirrhosis-only Australian split exists.
- **Verdict.** Validation and priors now; refit only after the author's decision on H2 and R3.

## Proposed parameter values and priors for the new confirmatory-test parameters

For S6 (`papers/stochastic/data/Parameters.csv`). Base-case "point" values are the conservative defaults; "range" is for sensitivity or priors.

| Parameter | Point (base) | Range | Distribution suggestion | target_ids | Confidence |
|---|---|---|---|---|---|
| `Spec_US` (updated 2026-12-03, S10) | 0.99 per attended scan (was 0.95) | 0.97-0.995 (was 0.88-0.98) | Beta, mean 0.99 (Beta(198, 2): 95% interval 0.972-0.9988, computed with `qbeta` in R; the lower end matches the range, the upper end is wider than 0.995) | per-scan values only: `HUI24-specinf` (0.976), `CHE18-usSpecScan` (0.993), `TZA18-specScanInf` (0.99), `YOO20-usSpecScan` (0.95) | uncertain: per-patient literature values (Tzartzeva, Cheng, Yoon) were converted to per-scan, so all per-scan values are inferred; assumes independent scans |
| `Sens_Conf_0` | 1 (base) | scenario 0.65; range 0.58-0.76 | Beta, scenario only | `ROB18-ct12Sens` (0.64), `ROB18-ecmri12Sens` (0.70), `ROB18-gdLt2Sens` (0.76), `EAS25-multi` | uncertain: per-lesion, 1-2 cm; also see identifiability |
| `Sens_Conf_A` | 1 (base) | scenario 0.79; range 0.70-0.88 | Beta, scenario only | `ROB18-ctGt2Sens` (0.79), `ROB18-ecmriGt2Sens` (0.88) | likely |
| `Sens_Conf_B` | 1 (base) | scenario 0.90; range 0.80-1.0 | uniform, scenario only | no direct source; inferred: larger lesions, so at least the over-2 cm value (`ROB18-ctGt2Sens`, `ROB18-ecmriGt2Sens`) | uncertain: extrapolated, not data |
| `Sens_Conf_C` | 1 (base) | scenario 0.95; range 0.85-1.0 | uniform, scenario only | as `Sens_Conf_B` (no source) | uncertain |
| `Sens_Conf_D` | 1 (base) | scenario 0.95; range 0.85-1.0 | uniform, scenario only | as `Sens_Conf_B` (no source) | uncertain |
| `Spec_Conf` | 0.98 | 0.92-1.0 | Beta, mean 0.98 | `EAS25-lr5` (0.97 of LR-5 confirmed, so about 0.03 false among calls), `ROB18-ctSpec` (0.92), `ROB18-mriSpec` (0.91), `ROB18-ct12Spec` (0.88), `ROB18-ctLt2Spec` (0.98), `GOO17-dmrispec` (0.94), `HUI24-noID` (0.294 cleared) | uncertain: per-lesion specificity is a lower bound for per-patient false diagnosis; the mapping is inferred |
| `Conf_delay` (updated with addendum evidence) | 1 for paper 2 (code default 0) | {0, 1}; longer delay as an extra sensitivity | scenario only, not fitted | `HUA18-diagInt` (median 1.6 months, range 0-67), `HUA18-diagIntS` (mean 5.8 under surveillance); `UYE19-workup` 0.8 gives completion only; `EAS25-loop` 3-month loop is out of scope | uncertain: median from one Perth centre 2006-2014, skewed |

Notes for S6: (1) `Sens_Conf_X = 1` in the base follows spec section 5. The identifiability argument cuts both ways (see R6): because Khalili stages at the detection US, `Sens_X` may be nearer US-only sensitivity, so a non-unity `Sens_Conf_X` might not double count; this cannot be resolved from the data, so treat the scenario values as a sensitivity analysis. (2) Do not set `Spec_US` below 0.97 or above 0.995 without a new source (updated 2026-12-03; was 0.88-0.98). Reason: the per-patient literature values (0.91-0.94) cover whole follow-up and convert to about 0.99 per scan; the floor 0.97 allows clustering of false positives (Kim 2016, about 0.966 per scan). (3) `UYE19-workup` (0.8) and `NGU23-ct` (0.9 CT), `NGU23-indet` (0.1 to biopsy) are pathway assumptions, not estimates; they are not used in the table.

## Open questions for the author

1. m_D: was 4 months chosen deliberately instead of Giannini's 6 (`GIA15-mD`) to keep stage medians additive in the likelihood (m_C = 7 is the time in C plus D)? If yes, where is it documented? Is p_C = 0.82 under m_D = 6 acceptable to report?
2. (Resolved 2026-12-01: both are right once 2 non-participants and 2 of unknown status are counted as unstaged; paper 2 uses 52/156, paper 1 keeps 158; see audit H2.) Hong 2018: which counts are correct, 52/156 (text) or 54/158 (Box 1) (`HON18-AB-ns52`, `HON18-nosurv`, `HON18-AB-tot`, `HON18-AB-box`)? Is 52/158 deliberate (published MLE reproduction)? (Updated with addendum evidence: Nguyen's appendix inputs equal 52/156 and 75/110, `NGU23A-sq0A`..`-sqD`, `NGU23A-us0A`..; a second reading of the same paper that favours the text basis.)
3. L_X: how were 12.5, 3.6, 1.7, 0.25 derived from Lee 2019 (RMST to 6 y is 5.14 to 1.7 y, `LEE19-RM0`..`LEE19-RMC`)? Horizon, treated-minus-untreated definition, and was competing mortality included? (Updated with addendum evidence: a bracketing reconstruction gives L_0 about 3-5 y and L_A about 3-5 y (R2), so L_0 = 12.5 looks 3-4 times too high; is there a different definition, such as undiscounted life expectancy of a younger cohort, that explains it?)
4. Is a Bayesian refit acceptable for paper 2, given that it replaces the published MLE and bootstrap from paper 1 (R3)? Is the G9 refit date (2026-11-20) the baseline to keep?
5. Does the model cohort scan at 6-month intervals when attending, or should the Khalili interval mix (up to 12 months) be taken as the realistic surveillance interval for the likelihood (R4)?
6. What is the time since SVR at cohort entry, and is time-varying p_HCC (R8) in scope for paper 2?
7. May `Sens_Conf_X = 1` be kept in the base case, given that Khalili staged at the detection scan (US-only sensitivity)? Or should the Sens_X split be done before the paper 2 fit?
8. Is there Australian data (local or published) on the time from a positive US to CT/MRI (`Conf_delay`), and on the proportion cleared versus falsely diagnosed? (Updated with addendum evidence: Huang 2018 gives a median of 1.6 months from suspicious lesion to diagnosis, `HUA18-diagInt`, Perth 2006-2014; is the author content with `Conf_delay` = 1 as the paper-2 base, with 0 as sensitivity? Nothing yet on the proportion cleared versus falsely diagnosed per patient.)
9. Which source is intended for the symptomatic-detection proxy (Sym_A) in a known-cirrhosis cohort (R11)? (Updated with addendum evidence: Huang 2018 and Haq 2021 are now read; the Haq lapsed known-cirrhosis group (n = 92, UK) and Huang's non-surveillance group (Perth, 47% early) disagree. Should they be validation targets rather than calibration inputs?)
10. Should Spec_US count AFP-triggered recalls as positives (this changes the range from about 0.88-0.98 depending on definition)?
11. (Updated with addendum evidence.) Competing non-HCC mortality: which level should be used for post-SVR HCV cirrhosis, given a range of about 1.1% (Hui 2024, inferred) to about 4-5% per year (D'Amico family: Worthington, Nguyen, Hui price)? Is a post-SVR source available?
12. (Updated with addendum evidence.) Worthington's appendix detection hazards imply Sym_B/Sym_A about 5.4 and lower Sym_C and Sym_D than ours (unit inferred per year). May the Sym ratio and the Sym_C/Sym_D bounds be re-set from this, or would the author prefer to keep them as published?

## Author decisions, 2026-11-25

- H1 / m_D: keep 4 months. Source found: end-stage median survival "3-4 months" (EASL 2018, paper ref 3; EASL-EORTC 2012; Lubel 2021). It is not Giannini's value (6), and it is still paired with Giannini n_D = 210; see `author_notes_2026-11-25.md`.
- Conf_delay: 1 month is the paper 2 base case (Huang 2018, `HUA18-diagInt`); 0 is the sensitivity scenario.
- Lee citation relabelled to Lee 2019 in `Parameters_sources.csv`.
- H2 (Hong 52/158): the author believes the mix was deliberate; to be documented (see `author_notes_2026-11-25.md`, section 3).
  - Update 2026-12-01: resolved; paper 2 uses 52/156, paper 1 keeps 158 (audit H2).

## Update, 2026-11-26 (Lee 2019 supplement; D'Amico 2006)

- **R2 (L_X).** Treatment-specific survival is now available (Lee S4/S5; `LEE19S-*`; card `evidence/lee_2019.md`, supplement section).
  - Treated-minus-best-supportive-care gains for stage A are about 1.4, 3.0 and 4.6 y at 5, 10 and 20 y horizons (inferred). L_A = 3.6 corresponds to a horizon of about 10-15 y.
  - Stage 0 has no usable untreated arm (BSC n = 10).
  - The stage 0 lifetime treated mean is about 12.2 y (inferred), close to L_0 = 12.5. That points to a definitional difference for L_0 (treated life expectancy, not a gain); this is unconfirmed.
  - Recommendation unchanged: define L_X explicitly (horizon, comparator, competing mortality) and re-derive all stages from S4 with one rule. Use the stage A BSC arm, or Giannini, as the stage 0 comparator, and state the confounding by indication.
- **R7 (competing mortality).** The primary source D'Amico 2006 is now read (`DAM06-*`).
  - Compensated-stage annual mortality is 1% (no varices) and 3.4% (varices).
  - The 4-5% per year figures in the derived models pool compensated and decompensated patients.
  - This supports a central value near 2% per year, range about 1-3.4%, for compensated post-SVR cirrhosis (inferred; still pre-DAA data).

## Update, 2026-12-01 (Cheng 2018 thesis, chapter 3)

Card `evidence/cheng_2018.md`, rows `CHE18-*`. Sydney prospective cohort, 838 patients under 6-monthly US + AFP, 95 HCC.
- **R6 (`Spec_US`).** Per-patient US specificity 0.92 over about 5.9 y implies about 0.993 per scan (inferred, uncertain: scans actually done are not reported). At the base 0.95 per scan, about 45% of people would have at least one false positive over 12 scans, against 8% observed (inferred).
  - Hui 2024 (18.3% with a new non-HCC lesion over 4.7 y) also points above 0.95.
  - **Update 2026-12-03 (S10).** Tzartzeva 2018 is also per patient over each study's whole follow-up (Methods p.1708; Table 1: 18-148 months), so the same conversion applies: 0.92-0.94 over about 8-10 scans gives about 0.990-0.992 per scan (inferred, assuming independent scans). Base is now `Spec_US` = 0.99 per attended scan, range 0.97-0.995 (`TZA18-specScanInf`). The lower end allows clustering of false positives and follows Kim 2016 (90.1% over about 3 scans, about 0.966 per scan). The earlier reading of 0.91-0.94 as a per-scan rate was wrong. uncertain: verification bias; Tzartzeva does not say how a positive was defined.
  - Recommendation: before fixing the `Spec_US` prior, simulate the per-person false-positive share over follow-up and compare it with Cheng (8%) and Hui 2024 (18%). Consider raising the upper end of the range to about 0.99. Not changed yet: Cheng's definition of a positive (once per person or per scan) is unclear.
- **R9 (validation).** Stage mix at diagnosis under 6-monthly surveillance: 0/A/B/C/D 15/46/13/8/18% (HCV only 8/51/15/6/20%).
  - This is under US + AFP, which detected 89% vs 65% for US alone, so it is an upper reference for a US-only model.
  - BCLC D at 18% is high and was often treated, which suggests liberal staging.
- **Death routes.** 33% of deaths after an HCC diagnosis were not from tumour progression: liver failure 12%, trauma-related intracerebral bleed 10%, sepsis 6%. This supports adding a cirrhosis-linked direct death rate during HCC stages.
- **R7 (competing mortality).** About 2.1 non-HCC deaths per 100 person-years (crude, inferred, mixed cohort), inside the 1-3.4% range from D'Amico.
- No change to `Sens_X` by stage (G-1) or to the interval question (G-5).

## Update, 2026-12-01 (Nathani 2021, TVDT meta-analysis)

Card `evidence/nathani_2021.md`, rows `NAT21-*`.
- **p_0, p_A plausibility.** The pooled TVDT of 4.59 months (USA and Europe 5.4) implies about 13.8 months from 1 to 2 cm and 18.2 months from 2 to 5 cm (inferred, exponential growth). The calibrated mean times are 12.5 and 18.0 months, so the Giannini/Khalili calibration agrees with independent growth data for stages 0 and A. It cannot check B-D, which are not defined by size alone.
- **Mixture extension.** 35% rapid (TVDT under 3 months), 27% intermediate and 38% indolent (over 9 months). This supports a two-type mixture with a slow share of about 0.4-0.65 and a speed ratio θ of at least 3 as priors (inferred).
  - The indolent share is probably overstated: untreated, repeatedly imaged tumours are selected towards slow growth (selection by treatment, authors' limitation 1). Some older studies excluded stable tumours (limitation 2, opposite direction). The authors quantify neither, so the observed shares are the base and a theta-weighted length-bias correction is a sensitivity variant only.
  - The studies give no direct evidence on whether the type persists across stages (ρ).
- **Surveillance interval.** The authors note the 6-month interval rests on older TVDT estimates of 70-120 days. The pooled 4.6 months, and slower growth in Western and non-viral cohorts, are relevant to the interval scenarios.

## Update, 2026-12-03 (natural-history extension, plan NH-v1, S1-S8)

Implementation: branch `stochastic/natural-history-mixture`, steps S1-S8 (growth types, mixture engines, competing mortality, geometric work-up, stage-mix targets, paper-2 likelihood, fit, validation). Model and parameters are in `papers/stochastic/README.md`; validation flags are in `output/validate_natural_history.csv`. Severity: Critical, High, Medium, Low. "uncertain:" is an unverified judgement.

### Findings F1-F15

| ID | Sev. | Finding | Status |
|---|---|---|---|
| F1 | Critical | Stage mix depends jointly on sensitivity, symptomatic presentation, progression, adherence, interval and modality; the surveillance groups differ | Done (S5 `regime` and `modality` columns, S6 likelihood). The regime assumptions (`mixedNS` with s = 0.2) are uncertain |
| F2 | High | BCLC A to B is not a size boundary | Done: Nathani is only a penalty on the stage-0 sojourn (S6) |
| F3 | High | Nathani shares are subject to selection bias (selection by treatment; some studies excluded stable tumours; neither quantified) | Done: observed shares in the base; length-bias correction is a sensitivity variant only (S1, Amendments 1 and 3) |
| F4 | High | Wrong-sign rate multiplier | Done: `p_X,k = 1 - (1 - p_X)^theta_k` for stages 0-C, `p_D` unscaled (S2) |
| F5 | High | Types change the meaning of the fitted `p_X` | Done: mixture medians and Khalili terms, full refit (S6, S7) |
| F6 | Medium | Time-varying incidence has no cited source | Deferred (plan section 6): constant `p_HCC` kept |
| F7 | Medium | Work-up time is heavy-tailed | Done: `Conf_p` (S4); base stays `Conf_p = 1`, 0.36 is a scenario |
| F8 | Medium | No competing death or HCC death before stage D | Done: `Mu_bg`, `Mu_0`..`Mu_C` (S3). Redefining `L_X` is deferred (plan section 6) |
| F9 | Medium | Cheng and Lim are weaker evidence | Done: Huang, Hong in the fit; Cheng moved to validation (R-S7-4); Lim, Haq, Hui validated (S8) |
| F10 | Medium | Huang counts rebuilt from rounded percentages; Hong has no BCLC 0 | Done: rule recorded (S5), bias note in the README |
| F11 | Medium | Weak identifiability | Partly done: theta and pi fixed, profiles for every free parameter (S7); `Sens_B` fixed; `p_B` and `p_C` remain weakly identified (R-S7-9) |
| F12 | Medium | Worthington hazards were calibrated to Huang | Done: S8 labels the comparison as a consistency check, not independent |
| F13 | Low | Detection counted after the confirmatory test | Done: no change, documented |
| F14 | Low | Adherence already implemented | Done: regime assumptions (S5) |
| F15 | Medium | `loglik_medians()` uses a continuous order-statistic density on a discrete distribution | Done as a sensitivity (`median_lik = "exact"`, S6); S8 reports that it moves `p_D` by +13% (0.159 to 0.180), the rest by 2% or less. Paper-1 form kept in the base |

### Review findings

| ID | Sev. | Finding | Status |
|---|---|---|---|
| R-S7-4 | High | Cheng in the fit gave p_0 = 0.148 and a stage-0 sojourn of 7.6 months | Closed: Cheng moved to validation (Amendment 6) |
| R-S7-5 | Medium | `s = 0` is infeasible (Huang NS has stage-0 diagnoses, `Sym_0` = 0) | Documented; plausible range of s about 0.1-0.4 |
| R-S7-7 | High | Fixed Nathani centre made the bootstrap too narrow | Closed: centre resampled per replicate (Amendment 7) |
| R-S7-8 | Medium | `p_D` integer-median bimodality | Profile interval used for `p_D` |
| R-S7-9 | Medium | `p_B` and `p_C` weakly identified; 6.2% of `p_B` refits at the bound | Documented (`Parameters_sources.csv`, README) |
| R-S7-11 | High | `run_all.R` reverted the CSVs | Fixed |
| R-S8-2 | Medium (addressed; residual uncertainty) | `Spec_US` 0.95 per scan gives 21-41% of people with at least one false positive, against 8% (Cheng) and 18% (Hui) | Addressed in S10: Spec_US 0.99 per scan. Validation after S10: shares 10%/6% (Cheng, 8%: inside the band, pass) and 9%/5% (Hui, 18%: programme flagged); Hui counts any new non-HCC lesion, so the model is expected to be below it (uncertain how far). Point refit at 0.99: NLL 58.291 (was 58.448), every parameter under 0.1 bootstrap SD, so the fit was kept. Cause: per-patient values used as per-scan (calibration audit G-9; inferred) |
| R-S8-3 | Medium (open) | Early-stage detection transfers poorly between cohorts (Lim S under-predicted, Haq adherent over-predicted) | Open |
| R-S8-4 | Medium (open) | The non-surveillance groups conflict (Huang NS vs Hong NS) | Open: consider overdispersion, for example a Dirichlet-multinomial |

### Papers possibly missing (from memory: verify before citing)

None is in `evidence/`.
- Singal 2022, J Hepatol (meta-analysis: surveillance, early detection, survival); pooled early-stage odds as a stage-mix target. High value.
- Singal 2014, PLoS Med (earlier version of the same meta-analysis).
- Trinchet 2011, Hepatology (RCT of 3- vs 6-monthly US); stage at detection with an interval contrast, relevant to G-5. High value.
- Santi 2010, J Hepatol (ITA.LI.CA, semiannual vs annual).
- Khalaf 2017, Clin Gastroenterol Hepatol (untreated HCC survival in US veterans, by stage); death rates by stage (F8). High value.
- Cabibbo 2010, Hepatology (meta-analysis of untreated HCC survival in RCT control arms).
- Barbara 1992, Hepatology (natural history of small untreated HCC); growth and survival for `p_0` and `p_A`.
- Atiq 2017, Hepatology (harms of surveillance, false positives); `Spec_US` validation.
- Konerman 2019 (frequency and outcomes of abnormal imaging in cirrhosis); `Spec_US` and recalls.
- Cucchetti (ITA.LI.CA lead-time and sojourn estimates). uncertain: exact papers.
- Duffy 2008, J Med Screen (lead-time correction method); needed if survival by detection route is compared.
- Already listed as missing in the README: Singal GALAD 2022 and Flores HOMER-2 2022.
