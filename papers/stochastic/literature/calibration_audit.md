# Calibration audit (S3)

Scope: every row of `papers/stochastic/data/Parameters.csv`, checked against the evidence cards and `calibration_targets.csv` (target ids in the Evidence column).
Verdict scale: correct, defensible-with-caveat, likely error, cannot verify.
"inferred:" marks my own reasoning, not a number from a paper.
Findings already in `papers/2024-cancers/README.md` (P1-P7, G8, G9) are not re-reported as new, except where the audit adds a new effect (P3 is cited for H2).

Refit and sensitivity scripts (scratch only, nothing written to `R/`, `tests/`, `data/` or `data-derived/`):
`/private/tmp/claude-503/-Users-jccum-git-repos-HCC-Model/09e91e10-ab6f-4db1-becc-db15f209aef6/scratchpad/s3_refits.R` (results in `.../s3_refits_results.csv`) and `.../s3_extra.R`.
All use `fit_mle()` with two starts (`NM_START` and `PUBLISHED_MLE`), data overrides through its arguments, and `life_add()` with the 2024-cancers `Parameters.csv` as the base.
Baseline `life_add()` in this session is 68.034 life-years per 100 (README anchor says about 68.023; inferred: difference from the refitted CSV values after G9).

## 1. Parameter table

| Parameter | Source | How used | Verdict | Evidence | Effect on fit |
|---|---|---|---|---|---|
| p_HCC (0.022; 0.004-0.04) | Refs 18-22 (Sangiovanni 2021, Ioannou 2019, Nahon 2017, El-Serag 2016, van der Meer 2017). LOWER/UPPER marked TODO in `Parameters_sources.csv` | Annual risk converted to a monthly rate in cirrhosis | defensible-with-caveat | Post-SVR cirrhosis: LOC22-cirr 2.1 (1.9-2.4) per 100 PY, LOC22-daacirr 2.5, LOC22-comp 1.3 (no prior decompensation), IOA19-DAAcirr 2.79 (inferred), IOA18-cirrsvr 1.97, ELS16-cirr 1.39, KAN20-cumCirr 2.2 at 1 y, MUE22-pcirr 1.95, NAH17-annSVR 1.4 (inferred). SAN21-c1cirr (2.2) is the cited secondary figure; its primary source is not in the folder. Not constant in time: KAN20-qCirr (1.3-2.3, no trend), IOA19-trend1 (3.8 falling to 2.4 over 4 y), LOC22-fu (rate ratio 0.87 per year of follow-up) | Not a likelihood input. Scales life-years almost proportionally (0.004 gives 13.3, 0.04 gives 115.1 life-years per 100, versus 68.0 at 0.022). Bounds: lower 0.004 is below every cirrhosis estimate found (inferred: it matches an F3-type or threshold figure, CHH24-thr150 0.4); upper 0.04 is near the year-1 high-FIB-4 value (IOA19-trend1 3.8) |
| p_0 | Calibrated from Giannini 2015 median in stage 0 (38 mo) | Monthly progression 0 to A; first order statistic in the likelihood | defensible-with-caveat | GIA15-n0 (n = 12), GIA15-m0 (38, no CI in paper). Medians are time from diagnosis to death in an untreated cohort (H4). CI 0.030-0.48 reflects n = 12 | Wide CI; interacts with Sens_0 (Pr(d_0) depends on both) |
| p_A | Giannini 2015 (A: 25 mo) | as above, with Sens_A | defensible-with-caveat | GIA15-nA, GIA15-mA. Hong has no BCLC 0 and is not used for p_A (H5) | Tight CI (0.043-0.082) |
| p_B | Giannini 2015 (B: 10 mo) | as above | defensible-with-caveat | GIA15-nB, GIA15-mB (10; BSC subgroup also 10: GIA15-sBSC-D) | Wide upper bound (0.89) |
| p_C | Giannini 2015 (C: 7 mo) | as above | defensible-with-caveat | GIA15-nC, GIA15-mC. Highly coupled to m_D in the likelihood (H1: p_C moves 0.35 to 0.82 when m_D = 6) | Sensitive to m_D |
| p_D | Giannini 2015 (D: model 4 mo; paper 6 mo) | as above; D is the absorbing end stage | likely error (transcription not documented), with a structural caveat | GIA15-mD = 6 (abstract and Results); GIA15-sBSC-D 6; GIA15-sTAM-D 5. Model value 4 has no matching number in the card. Structural caveat: the likelihood treats the median in stage C as time in C plus time in D, so m_C = 7 with m_D = 6 forces a near-instant stage C (p_C 0.82); m_D = 4 may have been chosen to keep the medians additive (inferred; undocumented) | m_D = 6: NLL +0.96, p_C 0.35 to 0.82, p_D 0.161 to 0.112, p_A 0.055 to 0.059, life-years -0.23 (section 2, H1) |
| Sens_0 | Calibrated from Khalili 2015 stage at detection (36 of 109 at BCLC 0) | Per-scan US sensitivity in stage 0 | defensible-with-caveat | KHA15-k, -D0, -DA. Interval is not 6-monthly: KHA15-i6 (59 at under 7 mo), KHA15-i12 (50 at 7-12 mo), Fig 1 says 47/50 (KHA15-i6frac). Khalili staged at the detection scan, excluded symptomatic presentations and CT/MRI-detected HCC. Cross-check: SIN09-int6 70.1% vs SIN09-int12 50.1% for early HCC; TZA18-sensEarly 47% (33-61) | CI 0.078-0.999999 (almost unidentified). Holding p_0 fixed, solving Pr(d_0) = 36/109 gives Sens_0 = 0.21 at a 6-month interval, 0.30 at 9, 0.39 at 12 (inferred; my own arithmetic with the closed form generalised to interval I) |
| Sens_A | Khalili 2015 (51 of 73 non-0 early) | Per-scan sensitivity in stage A | defensible-with-caveat | As Sens_0. TZA18-srocEarlySens 0.53 matches 0.531 numerically, but Tzartzeva uses Milan criteria, not BCLC A (coincidence, not a validation) | Moves with interval assumption (H3) |
| Sens_B | "Informed by" Hong 2018, Khalili 2015, Tzartzeva 2018; bounds TODO | Fixed 0.84 | cannot verify | Hong and Khalili give no US sensitivity by stage B. Khalili B-D: KHA15-DBD 13 of 109 with no B/C/D split. 0.84 equals the Tzartzeva any-stage pooled value TZA18-sensAny (0.84, 0.76-0.92) (inferred: likely the source); the bounds 0.62-1 do not match its CI. SIN09-sensAny 0.94 | Sens_B, C, D jointly at bounds: 67.75 to 68.24 (set to 0.5: 67.59); small |
| Sens_C | as Sens_B | Fixed 0.90 | cannot verify | No stage-C sensitivity in any card. Bounds 0.76-1 | as above |
| Sens_D | as Sens_B | Fixed 0.95 | cannot verify | No stage-D sensitivity in any card. Bounds 0.84-1 | as above |
| Pi_Low, Pi_Med, Pi_High | Unpublished aggregate attendance data (3-class latent-class fit, EM, bootstrap CI) | Class shares of the cohort | cannot verify (method only) | Source is not published, so the numbers cannot be checked against the literature. Method is sound in principle (latent classes of attendance behaviour; BIC/AICc/ICL model selection; bootstrap CIs). Caveats: single-centre attendance, not representative of Australian practice (inferred); surveillance-adherent patients in published series range from 7% semi-annual to 52% (SIN19O-uc 0.073, SIN12-all 0.184, SIN12-sub 0.517, SIN21-semi 0.275) | Drives the adherence-group weights in all scenarios |
| Att_Low | same | Fixed at 0 (never attends) | cannot verify (method only) | Chosen by information criteria; boundary LRT p = 0.14 and bootstrap LRT p = 0.095, so not strongly supported. Interpretation of a class that never attends at this hospital as never attending anywhere is an assumption (inferred: they may attend elsewhere) | Removes a free parameter; shifts mass between Pi_Low and Att_Med |
| Att_Med, Att_High | same | Monthly probability of attending while due | cannot verify (method only) | Monthly "due-until-attend" hazard is a different construct from the paper-1 per-scheduled-scan rate; no external number to compare with. SIN19O-ptcnav (0.44 of time covered) is the closest published analogue | Directly sets coverage |
| L_0 | "Derived from Lee 2017 (ref 17)": wrong year, should be Lee 2019 | Life-years gained per diagnosis at stage 0 (12.5) | cannot verify | LEE19-L0. Lee 2019 has no treated-minus-untreated life-expectancy table in the main text; restricted mean survival to 6 y is 5.1 y for stage 0 (LEE19-RM0). Korean, mainly HBV registry. Bounds are exactly 75% and 125% of the point value (inferred: arbitrary, not an interval from data) | +-25% on all of L_0..L_C gives 51.0 to 85.0 life-years per 100 (L_D is 0 and has no effect) |
| L_A | as L_0 | 3.6 | cannot verify | LEE19-LA; RMST 4.3 y (LEE19-RMA), which is all-treatment, not a gain over untreated | as above |
| L_B | as L_0 | 1.7 | cannot verify | LEE19-LB; RMST 2.9 y (LEE19-RMB) | as above |
| L_C | as L_0 | 0.25 | cannot verify | LEE19-LC; RMST 1.7 y (LEE19-RMC) | as above |
| L_D | as L_0 | 0 (0-0.1) | defensible-with-caveat | LEE19-LD. No benefit from treatment in BCLC D is consistent with guidelines (best supportive care). Not testable | None (diagnosis in D contributes nothing) |
| Sym_0 | "Informed by" Hong 2018 | Fixed 0 (0-0.005) | defensible-with-caveat | Hong has no BCLC 0 category (HON16-bclcA, -bclcB; HON18-AB-box). BCLC 0 is asymptomatic by definition (ECOG 0, single small nodule), so 0 is reasonable | None to negligible |
| Sym_A | Calibrated from Hong 2018: 52 of 158 non-surveillance cases at A or B | Monthly rate of symptomatic detection in A (Sym_B = 8 x Sym_A) | defensible-with-caveat | HON18-AB-ns52, HON18-nosurv, HON18-nsstaged. The counts conflict (H2): 52 of 158 versus 52 of 156 (paper) versus 54 of 158 (Box 1). The group includes non-cirrhotic and newly diagnosed cirrhosis patients (H5). FAR19-sym (annual 60%, range 10-75%) implies a far higher rate than 0.010/month | Only the product with the ratio is identified (section 2, H6); H2 changes Sym_A by +1.7% to +5.0% and life-years by +0.08 to +0.24 |
| Sym_B | 8 x Sym_A (fixed ratio) | Derived, not fitted | defensible-with-caveat (documented assumption) | No data give the ratio (H6). Ratio 4 and 16 refit | Ratio 4: 68.80, ratio 16: 67.31 life-years per 100 (baseline 68.03); NLL unchanged |
| Sym_C | "Informed by" Hong 2018; bounds TODO | Fixed 0.3187 (0.17-1) | cannot verify | No extracted number supports 0.3187. Hong provides only 104 non-surveillance C/D cases with no stage split (HON18-CD-ns, inferred); not enough to get a per-month rate | Sym_C at 0.17 or 1: 67.80 to 68.56 |
| Sym_D | "Informed by" Hong 2018 | Fixed 1 (1-1) | defensible-with-caveat | Assumption that BCLC D is always detected by symptoms within a month. Plausible (Child-Pugh C or ECOG above 2) but not verifiable | Negligible while L_D = 0 |

## 2. Hypotheses

Refit table (best of two starts per fit; Sens and Sym as MLE; life-years = `life_add()` with the refitted 8 values and Sym_B = ratio x Sym_A; all other parameters at `Parameters.csv`).

| Fit | NLL | p_0 | p_A | p_B | p_C | p_D | Sens_0 | Sens_A | Sym_A | Life-years per 100 |
|---|---|---|---|---|---|---|---|---|---|---|
| a. baseline (m_D 4, 52/158) | 12.550 | 0.0799 | 0.0554 | 0.3431 | 0.3521 | 0.1606 | 0.2096 | 0.5315 | 0.010157 | 68.034 |
| b. m_D = 6 | 13.507 | 0.0799 | 0.0595 | 0.3625 | 0.8201 | 0.1116 | 0.2095 | 0.5583 | 0.010767 | 67.805 |
| c. 52/156 | 12.546 | 0.0799 | 0.0554 | 0.3431 | 0.3521 | 0.1606 | 0.2096 | 0.5315 | 0.010325 | 68.115 |
| d. 54/158 | 12.559 | 0.0799 | 0.0554 | 0.3431 | 0.3521 | 0.1606 | 0.2096 | 0.5315 | 0.010666 | 68.277 |
| e. m_D = 6 and 54/158 | 13.516 | 0.0799 | 0.0595 | 0.3625 | 0.8201 | 0.1116 | 0.2095 | 0.5583 | 0.011304 | 68.054 |
| f1. Sym ratio 4 | 12.550 | 0.0799 | 0.0554 | 0.3431 | 0.3521 | 0.1606 | 0.2096 | 0.5315 | 0.014451 | 68.799 |
| f2. Sym ratio 16 | 12.550 | 0.0799 | 0.0554 | 0.3431 | 0.3521 | 0.1606 | 0.2096 | 0.5315 | 0.006436 | 67.314 |

Notes on the refits:
- Fit (b) and (e): the polish of start 1 stopped with L-BFGS-B code 52 (abnormal termination in the line search); the other start reached the same NLL 13.516 with code 0, so the optimum is credible. Both are reported in the CSV (`conv` column).
- In (c), (d), (f) only Sym_A changes: it is fitted exactly to the symptomatic share, independent of the other seven parameters.
- Warnings "NaNs produced in dbinom" came from Nelder-Mead steps outside the feasible region (Sym_B above 1 at ratio 16 or large Sym_A); fits still finished.
- Life-years for (c)-(f) are a point estimate only, with no bootstrap; the bootstrap SD of this outcome is not computed here.

### H1. m_D (4 versus 6): partially confirmed
- Confirmed: Giannini reports BCLC D median 6 months (GIA15-mD, abstract and Results; BSC 6, tamoxifen 5), the code uses 4. No document explains 4.
- Refit with m_D = 6: NLL 12.55 to 13.51 (+0.96), p_C 0.352 to 0.820, p_D 0.161 to 0.112, p_B 0.343 to 0.362, p_A 0.055 to 0.059, Sens_A 0.531 to 0.558. Life-years 68.03 to 67.81 (-0.23, -0.3%).
- Not confirmed as "just a typo": inferred: the likelihood makes the median in stage C the sum of the times in C and D, so medians of 7 (C) and 6 (D) leave about one month for stage C; the fit compensates with p_C = 0.82. With m_D = 4 the gap is 3 months. This is a structural symptom of H4, not only a transcription issue.
- Impact on headline outcome is small; impact on individual p_C is large. Flag for the author.

### H2. n_sym (158 versus 156): resolved 2026-12-01, paper 2 uses 52/156
- Hong text: 75 of 127 A/B and 35 of 139 C/D in surveillance (HON18-AB-s, -CD-s). Box 1: A 70 + B 59 = 129 (HON18-AB-box), C 98 + D 41 = 139, 4 unstaged.
- Text basis: non-surveillance A/B = 127 - 75 = 52, C/D = 139 - 35 = 104, so 52 of 156 (HON18-nsstaged, inferred).
- Box 1 basis: A/B = 129 - 75 = 54, so 54 of 158. The code's 52 of 158 mixes the text numerator with the Box 1 denominator, so neither version is internally consistent (inferred). The paper's 52/156 uses the text numbers.
- Effect: 52/156 raises Sym_A by 1.7% (0.01016 to 0.01033), life-years +0.08; 54/158 raises Sym_A by 5.0%, life-years +0.24. Other seven parameters do not move. Immaterial next to the bootstrap CI (Sym_A 0.0067-0.0159).
- Superseded: this bullet said the correct pair was 54/158 if the text "127" was a typo. The reconciliation below shows it is not a typo.
- Reconciliation (author, 2026-12-01): every Hong count fits if 4 patients lack surveillance status and 4 lack stage, with 2 lacking both. A/B: 75 surveillance / 52 not / 2 unknown = 129 (Box 1); C/D: 35 / 104 / 0 = 139; unstaged: 0 / 2 / 2 = 4; totals 110 / 158 / 4 = 272. The text's 127 and 139 count only patients with known surveillance status (75/127 = 59%, as printed), so neither the text nor Box 1 is in error. The 2 unstaged non-participants are missing data, not "not early", so the correct binomial is 52/156. Paper 2 uses 52/156 (`CALIBRATION_N_SYM` in `R/bootstrap.R`), with new reproducible bootstrap resamples and a full refit of `papers/stochastic/data/Parameters.csv` (see `papers/stochastic/README.md`, Calibration). Paper 1 keeps 52/158 so its published results and the G9 refit are unchanged.

- (Updated with addendum evidence.) Nguyen 2023 Appendix Table A1 uses Hong's stage shares as A+B 0.333 = 52/156, C+D 0.667 and, under US, A+B 0.682 = 75/110: another published reading of the same paper that supports the text-basis pair (not independent data).

### H3. Khalili interval: confirmed (direction), magnitude uncertain
- Khalili's regular surveillance includes intervals up to 12 months: Table 1 gives 59 at under 7 months and 50 at 7-12 months (KHA15-i6, -i12), Fig 1 gives 47 and 50 (KHA15-i6frac); the paper does not state which is right. Roughly half of the "regular" group was at 7-12 months.
- The likelihood assumes exact 6-monthly scans, so Sens_0 and Sens_A are per-6-monthly-scan values that are too low for a population scanned less often. Singal 2009 supports a strong interval effect (SIN09-int6 70.1%, SIN09-int12 50.1%, P = 0.001).
- Inferred magnitude (p_0 held fixed): Sens_0 0.21 at a 6-month interval, 0.30 at 9, 0.39 at 12; a 54/46 mix of 6 and 12 months would give about 0.28 (inferred, not refit). This was not run through `fit_mle()` because the likelihood matrix has a fixed 6-month cycle; implementing it needs a code change (S5 recommendation).
- Further Khalili issues: stage is taken at the detection scan (not by when a tumour first became visible); symptomatic and CT/MRI-detected HCC were excluded; 9 "missed" tumours are in k = 109 but in neither D0 nor DA.

### H4. Median-time interpretation: confirmed (qualitative; not quantified)
- Giannini medians are time from diagnosis in stage X to death in an untreated cohort (GIA15-n*, -m*), which was selected (those not suitable for treatment; 600 patients). The model uses them as stage sojourn times from entry.
- Left-truncation: diagnosis happens part-way through a stage, so observed residual times exceed true sojourn times for early stages (inferred; direction, not size).
- Competing deaths: liver failure 97 of 600 (16.2%) and 68 unknown (GIA15-dHCC); the pure-tumour progression model has no non-HCC death during stages.
- BCLC D is defined by liver function (Child-Pugh C, ECOG above 2), so m_D is a liver-failure survival, not tumour progression (inferred from BCLC definitions, not from a Giannini table).
- Lost to follow-up 72 (12%) (GIA15-lost): medians may be biased upward by censoring (inferred).
- Not quantifiable here without individual patient data; S5 should consider KM reconstruction.

### H5. Hong non-surveillance group: confirmed (direction unknown)
- Non-surveillance group (158) includes non-cirrhotic patients (HON18-noncirr: 38 overall, 6 in surveillance and 32 not) and cirrhotic patients not known as such (HON18-cirrNS 120; 72 first diagnosed with cirrhosis at HCC diagnosis, HON18-cirrdx).
- Hong has no BCLC 0 (HON16-bclcA: A 26%); the model's stage 0 is lumped with A in "A/B". 52/156 therefore bundles stage 0 and A and includes people not in the model's cirrhosis-after-SVR cohort.
- Direction of bias: inferred: people not known to have cirrhosis are less likely to be under any imaging, so their share of early-stage cases is lower (so Sym_A is biased downward in a post-SVR cirrhosis cohort). Not testable here.
- Hong is 2018, mixed aetiology (HCV 41%, alcohol 39%, HBV 22%, HON16-cirr); post-SVR HCV is a small fraction.

### H6. Fixed parameters: confirmed
- Sym_B = 8 x Sym_A is a non-identifiability fix. Refit at ratios 4, 8, 16 give identical NLL (12.550) and identical other seven parameters; only Sym_A changes (0.01445, 0.01016, 0.00644). The likelihood determines only the share of symptomatic cases at A or B, not their split.
- Sensitivity of life-years: ratio 4 gives 68.80, ratio 16 gives 67.31, versus 68.03 at ratio 8 (+1.1% and -1.1%): small.
- Sens_B-D: no extractable number (rows in section 1). Jointly set to bounds, life-years move 67.75 to 68.24; set to 0.5, 67.59: small.
- Sym_C: 0.3187 has no source; bounds 0.17-1 move life-years 67.80 to 68.56. LOWER/UPPER for p_HCC, L_X, Sens_B-D, Sym_0, Sym_C, Sym_D are TODO in `Parameters_sources.csv`.
- Overall the fixed parameters are second-order to the headline outcome (about 1% each), well below L_X (about 25%) and p_HCC.

### H7. L_X: unresolvable (not reproducible), partly confirmed
- `Parameters_sources.csv` cites "Lee 2017"; the paper is Lee 2019 (ref 17).
- Lee 2019 main text has no treated-minus-untreated life expectancy table; treatment-specific tables are in an electronic supplement not in the card. The L_X values 12.5, 3.6, 1.7, 0.25, 0 cannot be reproduced from the data in the card (LEE19-L*, with LEE19-RM* as the nearest figures: RMST to 6 y 5.1/4.3/2.9/1.7 and 1.25 for D).
- The pattern (large gain at 0, none at D) is plausible: the ordering of the RMST (5.1, 4.3, 2.9, 1.7, 1.25) is the same but the L_0 gain of 12.5 years greatly exceeds the 6-year horizon, so a different (extrapolated or life-table) method was used (inferred).
- Population: Korean registry, mostly HBV (cohort A n = 4,063, LEE19-n*). Whether the gain applies to Australian post-SVR HCV cirrhosis is unknown; competing cirrhosis mortality likely lowers it (inferred).
- L_X is the dominant outcome driver: +-25% gives 51.0 to 85.0 life-years per 100.

- (Updated with addendum evidence.) The Worthington and Nguyen appendices and the Haq, Huang and Lim papers contain no treated-minus-untreated life expectancy by stage, so L_X is still not reproducible. An order-of-magnitude bracket (inferred, recommendations R2) puts L_A, L_B, L_C near the model values but L_0 = 12.5 about 3-4 times too high.

### H8. p_HCC: confirmed (consistent), with time-variation caveat
- 2.2%/yr is consistent with the Lockart 2022 pooled value for cirrhosis after cure (2.1 per 100 PY, 1.9-2.4, LOC22-cirr), DAA-only 2.5 (LOC22-daacirr), Kanwal 2020 year-1 2.2% (KAN20-cumCirr), and Ioannou 2019 DAA cirrhosis 2.79 (inferred pooled, IOA19-DAAcirr). Lower in compensated-only cohorts (LOC22-comp 1.3) and in El-Serag 2016 (1.39) and Nahon 2017 (about 1.4/yr, inferred).
- Time-varying: yes. IOA19-trend1 shows FIB-4 above 3.25 falling from 3.8% (year 1) to 2.4% (year 4); LOC22-fu gives a rate ratio of 0.87 per year of follow-up (0.79-0.96); Kanwal 2020 shows no significant trend (P = 0.19, KAN20-qCirr). Evidence is mixed; a constant 2.2% is defensible for a first 5-10 years, slightly high beyond that (inferred).
- The range 0.4-4% is much wider than the pooled CI (1.9-2.4); the bounds are not data-derived (see row).

## 3. Gap list (status updated with addendum evidence)

Status: closed = adequate for the paper-2 parameter value or prior; partial = new evidence but not sufficient or not independent; open = no usable new evidence. Evidence from the main S4 scan and the addendum (Huang 2018, Haq 2021, Low 2021, Lim 2025, and the Worthington, Nguyen and Hui-price appendices) is combined; details in `new_papers_summary.md`.

| # | Gap | Status | Evidence after the addendum |
|---|---|---|---|
| G-1 | No source for US sensitivity in BCLC B, C and D (Sens_B-D fixed at 0.84/0.90/0.95; bounds TODO). Need stage-specific US detection data. | open | Worthington Appendix Table 3 adds Tzartzeva CIs (B/C/D 0.84, 0.67-0.92; 0/A 0.53, 0.35-0.70), same primary, not independent. No independent B-D source in any addendum paper. |
| G-2 | Sym_C bounds and value (0.3187; 0.17-1) have no supporting number; Sym_D = 1 and Sym_0 = 0 are assumptions. Need stage-specific symptomatic presentation rates. | partial | Worthington Appendix Table 2: detection hazards 0/A 0.2091, B 1.1727, C/D 1.4887 (unit inferred per year: about 0.017, 0.093, 0.117 per month). B/early ratio about 5.4 vs fixed 8; C/D lower than Sym_C and Sym_D. C and D pooled, no CIs, calibrated to Huang 2018. |
| G-3 | L_X provenance: treated-minus-untreated life expectancy by BCLC stage for an Australian or Western post-SVR cirrhosis population; Lee 2019 not reproducible. | partial | No new treated-minus-untreated source. Bracket (inferred, recommendations R2): L_0 about 3-5 y, L_A about 3-5, L_B about 1-2, L_C about 0.3-0.8; L_0 = 12.5 looks 3-4 times too high. Haq 2021 curative vs palliative 5-y survival about 0.53 vs 0.03-0.08. |
| G-4 | m_D and the median-time interpretation (H1, H4): need individual-level survival by stage, or sojourn-time data, including left-truncation and competing mortality. | partial | Haq 2021 Fig 1: stage-specific KM in 985 patients with numbers at risk (3 time points), a rough Guyot input. Worthington hazard labelling resolved; hazard ratios 0.508 and 0.841 not found in Haq's main text. Nathani 2021 (2026-12-01): pooled TVDT 4.59 months; implied 1-2 cm and 2-5 cm times 13.8 and 18.2 months, close to 1/p_0 and 1/p_A (inferred). |
| G-5 | Khalili interval: need sensitivity of US by screening interval (6-month versus 12-month) in cirrhosis, or interval distribution in an Australian programme. | partial | Unchanged. Low 2021 PTUDS distribution (coverage, not sensitivity); no interval-specific sensitivity. |
| G-6 | Hong non-surveillance proxy for Sym_A: need Western or Australian data on stage at presentation outside surveillance in cirrhosis only (including BCLC 0). | partial | Haq 2021 lapsed known-cirrhosis n = 92: 0/A 16%, B 34%, C 30%, D 20%; never enrolled 13/22/40/26%; Huang 2018 (Perth) 6/41/24/18/11% with BCLC 0 split and OR 1.28 (0.66-2.47) for no prior diagnosis. Sources disagree (13-47% early); no Australian known-cirrhosis-only split. |
| G-7 | Non-HCC (competing) mortality in cirrhosis after SVR is absent from the model. | partial | Targets 3.97% at 1 y and 39.4% at 10 y (Worthington), 0.020 per 6 months (Nguyen), about 1.1% per year (Hui 2024, inferred). Range about 1.1-5% per year; D'Amico-based and not post-SVR. Cheng 2018 (2026-12-01): crude non-HCC death about 2.1 per 100 person-years in a Sydney surveillance cohort, half cirrhotic (inferred, uncertain). |
| G-8 | Time-varying p_HCC after SVR: need annual hazard by years since SVR in cirrhosis. | open | Worthington targets (1.53% at 1 y, 15.6% at 10 y) imply a flat to slightly rising hazard in mixed cirrhosis; Nguyen and Hui price constant. No post-SVR time pattern. |
| G-9 | US specificity is absent from the model (Cirrhosis column of the US probabilities is 0): need false-positive rate per scan in post-SVR cirrhosis (Tzartzeva 0.91-0.94 is the only value so far). | closed for S6; reopened 2026-12-03 (see the status update below) | Adequate for S6: central 0.95, range 0.88-0.98 (Hui 2024, Yoon, EASL, Tzartzeva; appendices add 0.91 with CI 0.86-0.94, same source). Per-scan values remain inferred. Cheng 2018 (2026-12-01): per-patient US specificity 0.92 over about 5.9 y, about 0.993 per scan (inferred, uncertain); above the 0.88-0.98 range. |
| G-10 | Confirmatory test sensitivity and specificity (CT/MRI) and work-up delay; the Sens_X calibration is an end-to-end programme sensitivity, so these must not be counted twice. | partial | Delay now informed: Huang 2018 median 1.6 months (range 0-67; mean 5.8 under surveillance). Pathway shares (CT for all, MRI 50%, biopsy 5%: Hui price supplement; CT 80/90%, MRI 10/20%: Worthington, Nguyen) are assumptions. Supports Sens_Conf_X = 1 end-to-end with Conf_delay = 1. |
| G-11 | Adherence: only unpublished single-centre data; need published surveillance-completion data and their time pattern in Australian or comparable HCV cohorts (to validate Pi, Att). | partial | Added Low 2021 PTUDS bands (3.9/9.2/22.2/64.8%, median 84.2%, index-scan selection), Haq 2021 (40% ever enrolled; 76.6% adherent), Nguyen retention 0.67/0.47/0.40/0.24 at 1/2/5/10 y (US HBV). |
| G-12 | LOWER/UPPER TODO for p_HCC, L_X, Sens_B-D, Sym_0, Sym_C, Sym_D in `Parameters_sources.csv`. | partial | Sens_B-D from Tzartzeva CI (0.67-0.92, via Worthington); competing death and HCC-incidence ranges (Nguyen); Sym_C lower bound could drop below 0.17 (Worthington-implied C/D about 0.117 per month, inferred). Still none for L_X beyond the R2 bracket. |
| G-13 | Hong 2018 count inconsistency (127 versus 129 A/B; 156 versus 158): need author data or erratum; also Khalili Fig 1 versus Table 1 (47 versus 59). | partial (Hong resolved 2026-12-01, see H2; Khalili open) | Nguyen's appendix uses Hong as 52/156 (A+B 0.333) and 75/110 (0.682), a second reading favouring the text basis; not independent data. Khalili not addressed. |
| G-14 | BCLC 0 data: n = 12 in Giannini and no BCLC 0 in Hong; need more data on BCLC 0 sojourn time and Sens_0. | partial | Huang 2018: BCLC 0 share 22% under surveillance (0:A about 0.37) vs 6% without (about 0.15); Yoon US sensitivity 18% at BCLC 0 (small n). No sojourn data. Cheng 2018 (2026-12-01): BCLC 0 15% under 6-monthly US + AFP (0:A about 0.32, n = 95). |

## Author decisions, 2026-11-25

- H1 / m_D: keep 4 months. Source found: end-stage median survival "3-4 months" (EASL 2018, paper ref 3; EASL-EORTC 2012; Lubel 2021). It is not Giannini's value (6), and it is still paired with Giannini n_D = 210; see `author_notes_2026-11-25.md`.
- Conf_delay: 1 month is the paper 2 base case (Huang 2018, `HUA18-diagInt`); 0 is the sensitivity scenario.
- Lee citation relabelled to Lee 2019 in `Parameters_sources.csv`.
- H2 (Hong 52/158): the author believes the mix was deliberate; to be documented (see `author_notes_2026-11-25.md`, section 3).
  - Update 2026-12-01: the counts reconcile with 2 non-participants unstaged. Paper 2 uses 52/156; paper 1 keeps 158 (see H2).

## Status update, 2026-12-03 (natural-history extension, plan NH-v1, S1-S8)

Statuses use the scale above (closed, partial, open). Each line points to the step; the code is on branch `stochastic/natural-history-mixture`. Gaps not listed are unchanged.

| Item | Status now | What changed |
|---|---|---|
| G-1 (Sens_B-D) | open | `Sens_B` (0.84) is fixed because its profile is flat (S7); `Sens_0` and `Sens_A` are now fitted. No independent B-D source |
| G-2 (Sym_C and bounds) | partly addressed | `Sym_A`, `Sym_B`, `Sym_C` fitted with bootstrap bounds (S7: 0.015, 0.116, 0.414). S8 compares them with Worthington: `Sym_A` and `Sym_B` pass, `Sym_C` (0.414 vs 0.117) is flagged but Worthington pools C and D and is not independent (F12). `Sym_0`, `Sym_D` stay assumptions |
| G-4 (m_D and median interpretation) | partly addressed | Medians now use a mixture over growth types (S6); the exact discrete median pmf is a sensitivity and moves `p_D` by +13% (S8, F15). Nathani sojourn used as a penalty (S6) |
| G-5 (Khalili interval) | open | Not addressed (the interval mix is deferred, plan section 6). Trinchet 2011 may help (from memory: verify; see `recommendations.md`) |
| G-6 (Hong non-surveillance proxy) | partly addressed | Huang NS and Hong NS enter the fit with the `mixedNS` regime (s = 0.2, uncertain; S5-S7). The two groups conflict (R-S8-4), so the gap stays open for independent Western data |
| G-7 (competing mortality) | partly addressed | `Mu_bg` = 0.00168 per month (range 0.00084-0.0029), `Mu_0`..`Mu_C` = 0 (S3, S7). Redefining `L_X` to avoid double counting is deferred (R2, R7) |
| G-9 (US specificity) | addressed in S10 (residual: per-scan value inferred; wide band; Hui programme flagged) | `Spec_US` 0.95 per scan gave 21-41% with at least one false positive, against 8% (Cheng) and 18% (Hui) (S8, R-S8-2). Cause: per-patient specificity values over whole follow-up (Tzartzeva, Cheng, Yoon) were used as per-scan values. Spec_US changed to 0.99 per scan (range 0.97-0.995) in S10 (inferred conversion, assumes independent scans; see recommendations R6). Validation result (S10): false-positive shares 10%/6% (Cheng, 8%, pass) and 9%/5% (Hui, 18%; consistent6 pass, programme flag); Hui counts any new non-HCC lesion, so below is expected (uncertain how far). A point refit at 0.99 gave NLL 58.291 (was 58.448); every parameter moved by under 0.1 bootstrap SD (largest Sens_0, 0.021 SD), so the fit and intervals were kept. |
| G-10 (work-up delay) | partly addressed | `Conf_p` (geometric work-up time) added (S4, S7); base 1, scenario 0.36. `Sens_Conf_X` stay 1 |
| G-12 (TODO bounds) | partly addressed | Fitted rows now have bootstrap or profile bounds (S7). Unchanged for `p_HCC`, `L_X`, `Sens_B`-`Sens_D`, `Sym_0`, `Sym_D` |
| G-14 (BCLC 0 data) | partly addressed | Stage-0 sojourn penalised towards 16.2 months (Nathani, S6); fitted mixture 14.7 months (S8). Cheng stage-0 share (8% HCV only) is not reproduced and is held out (Amendment 6) |
| H1 (m_D) | unchanged | `p_D` is refitted (0.159) with the integer-boundary caveat: profile interval, bimodal bootstrap (S7) |
| H2 (n_sym 52/156) | closed | Paper 2 fit uses 52/156 for Hong NS (S6, S7). The Hong NS term replaces the analytic term, so it is not double counted |
