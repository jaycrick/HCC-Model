# Worthington 2025 (Policy1-Liver health economic model; new paper)

## Citation
Worthington J, He E, Caruana M, Wade S, de Graaff B, Nguyen ALT, George J, Canfell K, Feletto E. A health economic evaluation of routine hepatocellular carcinoma surveillance for people with compensated cirrhosis to support Australian clinical guidelines. MDM Policy Pract 2025;10(1):1-15.

## Design and population
Sojourn-density model (Policy1-Liver) calibrated to published data: compensated cirrhosis with decompensation, HCC development, stage progression and stage-at-diagnosis, with 6-monthly US with or without AFP (perfect adherence in the base case), lifetime horizon, mean age 51. Stage groups: early (BCLC 0/A), intermediate (B), late (C/D). Confirmation by CT or MRI with biopsy, false positives costed. Appendix A (parameter tables and calibration targets) was obtained separately and is summarised in the Appendix section below.

## Data presented
Table 1 selected parameters: decompensation and HCC hazards (formula), progression hazards per stage (two sets with the same labels), 5-y survival 47.7% (0/A/B) and 20.6% (C/D) from NSW Cancer Registry, HR B vs 0/A 0.508, HR D vs C 0.841, US sensitivity 53% (0/A) and 84% (B/C/D), specificity 91%, US+AFP 63%, 97%, 84% (Tzartzeva 2018). Table 2: early-stage share 47.0% none, 79.6% US, 81.3% US+AFP; HCC incidence 21,541 per 100,000; HCC mortality 14,918 vs 11,680 (-21.7%); ICER A$28,423/QALY (US) vs none, A$79,042 for US+AFP. Fig 2 calibration targets (cumulative decompensation and HCC incidence over 10 y, survival, stage at diagnosis vs Huang 2018). Fig 3 tornado (stage A survival and share diagnosed early dominate; US specificity and early sensitivity minor). Figs 5-7: interval (12-monthly US ICER A$38,400) and adherence scenarios.

## Parameters it informs
`Sens_X` and `Spec_US` (all taken from Tzartzeva 2018, the same primary as ours; not independent), `Sens_B-D` = 0.84 (supports the inference that our 0.84 comes from the Tzartzeva any-stage value), `L_X` context (stage survival 5-y), `p_X` (hazards, labelling unclear), `Sym_X` stage-at-diagnosis validation (47% early with no surveillance, Huang 2018), `p_HCC` (lifetime 21.5%; 10-y cumulative about 15%).

## Applicability to post-SVR HCV cirrhosis in Australia
Moderate. Australian cirrhosis population (all aetiologies pooled, not post-SVR); confirms how others in Australia parameterised US (53/84/91). The no-surveillance stage distribution (47/24/29) is not restricted to known cirrhosis (cohort composition not given in the main text), so use as a bias-flagged validation, not a Sym_A proxy.

## Biases
Parameters mostly taken from international meta-analyses; Tzartzeva Milan-based 'early' is mapped to BCLC 0/A; adherence assumed perfect; treatment not modelled by modality; survival by stage at diagnosis from a registry (population, mixed treatment); Table 1 labelling of progression hazards is ambiguous and the HCC hazard formula as printed (0.0102 x tau^1.377) appears inconsistent with Fig 2B. Appendix A is now available; Table 4 as printed lists US surveillance stage shares identical to no surveillance (probable copy error).

## Appendix / supplement (Appendix A, read from a text conversion of the docx; values verified where the table is unambiguous, units inferred)
Appendix A has 8 tables; Tables 1-5 hold model inputs, 6-8 hold costs, a discount-rate sensitivity and the CHEERS checklist. Distributions for the probabilistic analysis appear only as relative-risk multipliers on baseline hazards (their parameters were lost in the conversion); all value-and-95%-CI pairs below are calibration targets.

| Input (Appendix table) | Model value | Target (95% CI) | Source named | Gap |
|---|---|---|---|---|
| Cirrhosis decompensation, 1 y / 10 y (T1) | 1.03% / 34.5% | 1.59% (0.17-3.01) / 33.7% (28.4-39.1) | Vilar-Gomez 2018 (NAFLD cohort) | G-7 context |
| HCC development, compensated cirrhosis, 1 y / 10 y (T1) | 0.99% / 15.2% | 1.53% (0.14-2.93) / 15.6% (11.5-19.7) | Vilar-Gomez 2018 | G-8 |
| Death, compensated cirrhosis, 1 y / 10 y (T1) | 4.72% / 39.4% | 3.97% (2.62-5.31) / 39.4% (36.1-42.8) | D'Amico 2006 | G-7 |
| Death, decompensated cirrhosis, 1 y / 10 y (T1) | 37.8% / 90.6% | 38.3% (35.0-41.6) / 91.1% (89.2-93.0) | D'Amico 2006 | - |
| Early (0/A) progression hazard (T2) | 0.2049 | - | calibrated | p_X |
| Early (0/A) detection hazard (T2) | 0.2091 | - | calibrated | G-2, G-6 |
| Stage B progression / detection hazard (T2) | 1.0259 / 1.1727 | - | calibrated | G-2 |
| Stage C/D detection hazard (T2) | 1.4887 | - | calibrated | G-2 |
| 5-y survival 0/A/B, C/D (T2) | 47.7%, 20.6% | same | NSW Cancer Registry (unpublished data request) | G-3 |
| 5-y survival hazard ratios, B vs 0/A, D vs C (T2) | 0.508, 0.841 | same | cited as Haq 2021; not found in that paper's main text | G-4 |
| US sensitivity 0/A; B/C/D (T3) | 53%; 84% | 35-70; 67-92 | Tzartzeva 2018 | G-1 |
| US specificity (T3) | 91% | 86-94 | Tzartzeva 2018 | G-9 |
| US + AFP sensitivity 0/A; B/C/D; specificity (T3) | 63%; 97%; 84% | 48-75; 91-99; 77-89 | Tzartzeva 2018 | - |
| Stage 0/A, B, C/D share without surveillance (T4) | 47, 24, 29% | 39-55; 17-31; 18-40 | Huang 2018 | G-6 |
| Stage mix with US surveillance (T4, as printed) | 47, 24, 29% | same | printed identically to no surveillance, which contradicts the 79.6% in the main text (probable copy error) | - |
| Stage mix with US + AFP (T4) | 83, 7, 10% | - | model output (main text says 81.3% early) | - |
| Work-up: CT 80%, MRI 20%, biopsy 10% (T5) | same | - | cited to Nguyen 2023 | G-10 |
| Early-stage treatment mix: transplant 19%, resection 13.8%, ablation 25.6%, TACE 34.8% (T5) | same | - | Cheng thesis (cited) | G-3 context |

Key readings:
- **Detection and progression hazards are now unambiguous** (Appendix Table 2 lists them as separate rows). The main-text table printed two sets of values under the same labels; the second set (0.2091, 1.1727) is detection. With a competing-risks reading, progression 0.2049 and detection 0.2091 give 50.5% of cases found while still early, then B 26.4% and C/D 23.1% (inferred, unit-free), against the 47/24/29 target; so the calibration is reproduced to within its CI.
- **Symptomatic rates by stage (G-2) exist for the first time.** If the unit is per year (inferred: stated as a hazard, not stated per what; the annual reading is the only one consistent with 6-month cycles and sojourns of years), monthly equivalents are about 0.0173 (0/A), 0.093 (B) and 0.117 (C/D). Against our fixed values Sym_A 0.0102 (fitted), Sym_B 0.0813 (8 x Sym_A) and Sym_C 0.319, Sym_D 1: the early and B rates agree within a factor of 1.7 and 1.15, and the ratio B/early is 5.4 against our 8; C/D is lower than ours by a factor of 2.7 (C) and 8.6 (D). It supports Sym_B/Sym_A near 5 to 8 and a wider prior on Sym_C and Sym_D (lower values). Same-source caveat: calibrated to Huang 2018, so not independent of Hong-type evidence on stage mix.
- **L_X cannot be re-derived from this appendix.** It gives only registry 5-y survival by stage group and hazard ratios; no treated-versus-untreated life expectancy; treatment mix and cost tables only. See recommendations R2 for the reconstruction attempt.
- **Competing mortality (G-7):** compensated cirrhosis death 1-y 3.97% and 10-y 39.4% (constant-hazard equivalents about 4.1% and 5.0% per year), vs about 1.1% per year non-HCC in Hui 2024 (inferred): a factor of 4 apart. Neither is post-SVR; both include cirrhosis-related death.
- **Time-varying HCC incidence (G-8):** the 1-y and 10-y targets give constant-hazard equivalents of 1.5% and 1.7% per year, i.e. a flat to slightly rising hazard (the model uses a rising Weibull-type hazard, exponent above 1 in the main text), opposite to the falling post-SVR trend (LOC22-fu, IOA19-trend1). Mixed aetiology, not post-SVR.
- **Adherence (G-11):** none in the appendix (perfect adherence in the base case).
- **Double counting:** US sensitivity and specificity are Tzartzeva 2018 (our TZA18-* rows), stage mix is Huang 2018 (Hong-type evidence), mortality is D'Amico 2006 (also used by Nguyen 2023 and Hui 2025 price), decompensation and HCC development targets are from one NAFLD-heavy cohort. Do not count Worthington as independent support for any of these.

## Extracted rows
WOR25-sens0A, -sensBCD, -specUS, -sensAFP0A, -sensAFPBCD, -specAFP, -surv0AB, -survCD, -HRB, -HRD, -prog0A, -progB, -progCD, -earlyNone, -earlyUS, -inc, -cum10, -haz, -events, -conf, -icer12.
Appendix rows: WOR25A-decomp1y, -decomp10y, -hcc1y, -hcc10y, -death1y, -death10y, -ddeath1y, -ddeath10y, -progEarly, -detEarly, -progB, -detB, -detCD, -usSens0A, -usSensBCD, -usSpec, -usAfpSens0A, -usAfpSensBCD, -usAfpSpec, -tgt0A, -tgtB, -tgtCD, -usTabErr, -usAfpMix, -ct, -bx.

Gaps addressed: G-1 (partial: Appendix Table 3 gives the Tzartzeva CIs, 0.67-0.92 for B/C/D, same primary, not independent), G-2 (partial: first stage-specific detection hazards, early 0.2091, B 1.1727, C/D 1.4887, unit inferred per year), G-3 (registry 5-y survival by stage group; no treated-minus-untreated survival, so L_X is not reproducible), G-4 (hazard labelling resolved; hazard ratios not found in Haq 2021), G-6 (target 47/24/29 traced to Huang 2018), G-7 (partial: competing death targets), G-8 (partial: HCC 1-y 1.53% and 10-y 15.6% targets), G-9 (US spec 0.91, 0.86-0.94, same source), G-10 (work-up shares CT 80, MRI 20, biopsy 10, assumed).
