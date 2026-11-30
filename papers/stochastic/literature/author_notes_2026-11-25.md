# Author notes and decisions, 2026-11-25

Explanations requested by the author at the end of the literature and calibration review. All arithmetic marked "inferred" is our own and is not reported in any paper.

## Decisions recorded today

| Item | Decision | Where it is applied |
|---|---|---|
| Delay to confirmatory test | `Conf_delay = 1` month is the paper 2 base case; 0 is the sensitivity scenario. Source: Huang 2018, median 1.6 months from positive surveillance to diagnosis (`HUA18-diagInt`) | `papers/stochastic/analysis/01_fit_adherence.R`, `data/Parameters*.csv`, `papers/stochastic/README.md` |
| m_D (BCLC D median survival) | Keep 4 months. The source was found: end-stage HCC median survival of "3-4 months" in EASL 2018 (paper ref 3), EASL-EORTC 2012 and Lubel 2021. Giannini 2015 reports 6. The likelihood still pairs this 4 with Giannini's n_D = 210, which is an inconsistency (see caveat below). | Comment in `R/bootstrap.R::calibration_data`; audit H1 |
| Lee citation | The source label is Lee 2019 (Cancer Res Treat 51:1347), not "Lee 2017" | `papers/2024-cancers/data/Parameters_sources.csv`, which feeds the paper 2 copy |

**Caveat on m_D = 4.**
- The EASL figure describes patients with ECOG 3-4, i.e. a performance-status definition, and gives no sample size.
- The likelihood treats 4 as the median of 210 untreated Giannini patients, so the bootstrap spread for p_D (0.128-0.163) reflects Giannini's n, not the EASL source.
- If 6 were used, p_C would rise to 0.82 (see the audit refit table).

## 1. Lee 2019: what it contains and how it might be used

**What it is.** Lee JS et al., Cancer Res Treat 2019;51(4):1347-56. Korean Central Cancer Registry, random-sample audit.
- Cohort A: 4,063 patients diagnosed 2008-10, median follow-up 33 months.
- Cohort B: 2,721 patients diagnosed 2011-12.
- Aetiology: 73% viral, mostly HBV.
- Patients surviving less than 1 month, or with no BCLC stage, were excluded.
- BCLC distribution in cohort A: 0 8.4%, A 42.6%, B 10.9%, C 33.2%, D 5.0%.

**What it reports.**
- Table 2: overall survival and 1-year conditional survival by BCLC stage, at 1-6 years.
- Figs 2-5: conditional survival by initial treatment (surgery, ablation, transarterial, best supportive care), for stages 0, A and B only.
- Treatment-specific survival tables are in electronic supplements S4/S5. These are **not in our folder**.
- Stages C and D are not analysed by treatment.
- There is **no life-expectancy table**, so treated-minus-untreated life expectancy cannot be read off directly.

**Why the model's L_X cannot be reproduced from it.**
- Model values: L_0..L_D = 12.5, 3.6, 1.7, 0.25, 0 years.
- Restricted mean survival to 6 years from Table 2 (all treatments, trapezoid rule; inferred) is 5.1, 4.3, 2.9, 1.7 and 1.25 years for stages 0, A, B, C and D.
- 66% of stage 0 patients are still alive at 6 years. A 12.5-year *gain* therefore needs extrapolation well beyond the data and an untreated comparator, neither of which the PDF provides.

**Ways to use it (options for tomorrow).**
1. Get supplements S4/S5 from the journal site. With best supportive care as the untreated arm, compute treated-minus-untreated restricted mean survival by stage for 0, A and B over an explicit horizon (e.g. 10 years, matching the model). This is the closest to the paper's stated definition.
2. Extrapolate the Table 2 curves beyond 6 years using the 1-year conditional survival. In later years this is roughly constant, so apply a constant hazard after year 6. Then subtract untreated means from Giannini, which is Italian and untreated. This mixes two populations: state it as a limitation.
3. Use it only as an upper bound for treated survival. Take L_X from a Western source instead (Haq 2021 UK curves; the Worthington 2025 appendix survival inputs), with Lee as a cross-check.
4. Whatever is chosen, run a tornado on L_X before the paper 2 analysis. L_X is the largest driver of the result: plus or minus 25% moves life-years per 100 from 51 to 85.

## 2. How the rough L_X re-derivation was done (inferred, order of magnitude only)

The assumption throughout is exponential survival, so mean = median / ln 2, and mean = 1 / hazard.

1. **Untreated means from Giannini's medians.**
   - Stage 0: 38 / 0.693 = 54.8 months = 4.6 years.
   - Stage A: 25 / 0.693 = 36 months = 3.0 years.
   - Stage B: 10 / 0.693 = 1.2 years.
   - Stage C: 7 / 0.693 = 0.84 years.
2. **Treated early disease (0/A).**
   - Haq 2021 shows 5-year survival with curative-intent therapy of about 0.53. This is a graph read, uncertain (`HAQ21-km5yCur`).
   - Hazard = -ln(0.53) / 5 = 0.127 per year, so the mean is 1 / 0.127 = 7.9 years.
   - L_0 ≈ 7.9 - 4.6 = **3.3 years**; L_A ≈ 7.9 - 3.0 = **4.9 years**.
3. **Stages B and C.**
   - Haq's mixed-treatment 5-year survival of about 0.12 (B) and 0.05 (C) gives means of 2.4 and 1.7 years.
   - L_B ≈ 2.4 - 1.2 = **1.2 years**; L_C ≈ 1.7 - 0.84 = **0.8 years**.
   - Mixed treatment understates treated survival, and exponentials fit C and D poorly.
4. **Reverse check on L_0 = 12.5.**
   - A gain of 12.5 years over an untreated mean of 4.6 needs a treated mean of about 17 years.
   - That is a constant hazard of about 0.058 per year, i.e. 5-year survival of about 0.75.
   - That is far above the roughly 0.5 seen with curative-intent therapy, and not attainable alongside 4-5% per year competing mortality in cirrhosis.
5. **Conclusion (inferred).** L_A, L_B and L_C are plausible in magnitude, but L_0 = 12.5 looks 3-4 times too high. Before changing anything, check whether L_0 used a different definition, e.g. no competing mortality or a lifetime extrapolation.

## 3. Hong 2018 numerator and denominator (resolved 2026-12-01)

**What the paper says, and where.**

| Where | A/B total | A/B in surveillance | Not in surveillance, A/B | C/D total | C/D in surveillance | Not in surveillance, C/D | Total not in surveillance |
|---|---|---|---|---|---|---|---|
| Text, p. 3 | 127 | 75 | 52 | 139 | 35 | 104 | 156 |
| Box 1 table | 70 + 59 = 129 | 75 | 54 | 98 + 41 = 139 | 35 | 104 | 158 |

The 158 total in the Box 1 row matches Box 3's participant count, 110 yes vs 158 no.

**What the code uses.** 52/158 (`R/bootstrap.R::calibration_data`, `Dx_sym_early = 52`, `n_sym = 158`).
- The numerator 52 comes from the text basis (127 - 75).
- The denominator 158 comes from the table basis.
- On a single consistent basis the pair is either **52/156** (text) or **54/158** (table).
- The paper's own Sec. 2.2.2 says "52 of n = 156", and the supplement says 158. Paper 1's README records this as finding P3.

**Why it matters (small).** Refits change only Sym_A:
- 52/156: Sym_A +1.7%, life-years +0.08.
- 54/158: Sym_A +5.0%, life-years +0.24.

**Resolution (2026-12-01).** Reconciliation (author, 2026-12-01): every Hong count fits if 4 patients lack surveillance status and 4 lack stage, with 2 lacking both. A/B: 75 surveillance / 52 not / 2 unknown = 129 (Box 1); C/D: 35 / 104 / 0 = 139; unstaged: 0 / 2 / 2 = 4; totals 110 / 158 / 4 = 272. The text's 127 and 139 count only patients with known surveillance status (75/127 = 59%, as printed), so neither the text nor Box 1 is in error.

| | Surveillance | Not | Unknown | Total |
|---|---|---|---|---|
| A/B | 75 | 52 | 2 | 129 |
| C/D | 35 | 104 | 0 | 139 |
| Unstaged | 0 | 2 | 2 | 4 |
| Total | 110 | 158 | 4 | 272 |

The correct binomial is therefore 52/156: the 2 unstaged non-participants are dropped as missing. Paper 2 uses `n_sym = 156` (`CALIBRATION_N_SYM` in `R/bootstrap.R`, with this table in a comment), with new reproducible bootstrap resamples and a full refit. Paper 1 keeps 158.

**Your note (superseded by the resolution above).** You think the mix was deliberate, because the quantity you were testing differed from the reported split. If so, write down what the 158 denominator represents, e.g. "all non-participants including 2 with unrecorded stage, counted as not early". Record it in `R/bootstrap.R` next to the existing P3 comment, so the choice is documented, not just reproduced.

## 4. How Sens_0 = 0.28 (instead of 0.21) was reached (inferred, not a refit)

The model's probability that a regularly surveilled HCC is found in BCLC 0 has a closed form (Supplement, "Exact Solution"), generalised here from 6 months to a scan interval of I months:

    Pr(d0) = Sens0 * (1 - (1 - p0)^I) / ( I * p0 * (1 - (1 - Sens0) * (1 - p0)^I) )

Steps:
1. Hold p0 at its MLE (0.0799) and set Pr(d0) to Khalili's observed 36/109 = 0.330.
2. Solve for Sens0 at fixed intervals:

   | Interval I | Sens0 |
   |---|---|
   | 6 months | 0.210 (reproduces the MLE) |
   | 9 months | 0.302 |
   | 12 months | 0.388 |

   With longer intervals, tumours spend longer undetected, so a higher Sens0 is needed to produce the same 33% found at stage 0.
3. Khalili Table 1 splits the "regular" group into 59 at under 7 months and 50 at 7-12 months. Mix the two and solve:

   | Interval mix | Sens0 |
   |---|---|
   | 59 × 6-month + 50 × 12-month | **0.274** |
   | Fig 1 counts instead, 47 / 50 | 0.284 |
   | 7-12 group treated as 9-month | 0.246 |

So the plausible range is about 0.25-0.28, against 0.21 now.

**Caveats.**
- This holds p0 and Sens_A fixed. A proper fit would generalise `likelihood_matrix()` to a mixture of intervals and refit all 8 parameters (recommendation R4).
- Khalili's Table 1 and Fig 1 disagree (59 vs 47 patients under 7 months).

## 5. Update, 2026-11-26: Lee 2019 supplement and D'Amico 2006

**Lee supplement S1-S7 is now in the folder.**
- S4 (cohort A, 1-6 y) and S5 (cohort B, to 4 y) give overall survival by BCLC stage × initial treatment, including best supportive care (BSC). S4 was checked against the PDF image.
- This corrects section 1: the treatment-specific tables exist. Option 1 there is now possible.

Re-derivation from S4 (inferred; own arithmetic). The treated curve is all patients minus BSC, weighted by n:

| Stage | BSC n | 5-y RMST gain, treated − BSC | 10-y gain vs Giannini untreated | Lifetime treated mean | Model L_X |
|---|---|---|---|---|---|
| 0 | 10 | not estimable | 3.3 | 12.2 | 12.5 |
| A | 123 | 1.4 | 3.1 | 8.8 | 3.6 |
| B | 72 | 1.3 | 2.7 | 4.7 | 1.7 |
| C | 367 | 0.9 | 1.6 | 2.9 | 0.25 |
| D | 110 | 1.4 | 2.2 | 3.1 | 0 |

What this suggests (all inferred, to check against your original working):
- **L_0 = 12.5 may be the treated life expectancy for stage 0, not a gain.** The extrapolated lifetime mean of treated stage 0 patients is 12.2 y: a constant hazard from the year 3-5 slope, undiscounted, with no separate competing mortality.
- L_A = 3.6 is consistent with a treated-minus-BSC gain over a horizon of about 10-15 y. L_B = 1.7 sits between the 5-y and 10-y gains.
- L_C = 0.25 is below every reading. Possibly it was taken from a different comparison or from the main-text Table 2.
- No single rule reproduces all four values. Re-derive all stages with one stated definition.
- Caveats:
  - BSC patients are selected, so gains are overstated (confounding by indication).
  - The stage 0 BSC arm is 10 patients.
  - The stage D treated arm includes 7 transplants.
  - The subtraction ignores censoring differences.
  - Script: `scratchpad/lee_s4.R` (not committed).

**D'Amico 2006 (new card `evidence/damico_2006.md`)** is the primary source behind the 4-5% per year competing-death targets in Worthington, Nguyen and Hui price.
- Stage-specific annual mortality: 1% for compensated without varices, 3.4% with varices, 20% with ascites, 57% within a year after bleeding.
- HCC about 3% per year; compensated median survival more than 12 y.
- For a compensated post-SVR cohort this supports background mortality of about 1-3.4% per year (central about 2%), lower than the derived models' 4-5% (inferred).
- It also weakens the "reverse check" argument in section 2: at about 2% per year, a long treated life expectancy is less implausible than it looked at 4-5%.
