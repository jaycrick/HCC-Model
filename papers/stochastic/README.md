# Paper 2: stochastic model with additional compartments (in preparation)

Working folder for the second paper. It uses the stochastic version of the model
(`R/simulation.R`) and extends the model structure with additional compartments.
Rename the folder (for example `papers/2027-<journal>/`) once the target is known,
and update the tables in the root README.

Status: the adherence model and the natural-history parameters are fitted
(`analysis/01_fit_adherence.R`, `tools/fit_p2_natural_history.R`) and validated
(`analysis/03_validate_natural_history.qmd`, helpers in `R/validate_nh.R`); the scenario analyses are still to
come.

Layout, following [`papers/2024-cancers`](../2024-cancers):

```
papers/stochastic/
├── README.md
├── run_all.R          # options(hcc.paper = "stochastic"), then the analyses in order
├── analysis/
│   ├── 01_fit_adherence.R   # adherence fit, CIs, bootstrap, GOF, sensitivity
│   ├── 01_adherence_report.qmd   # adherence report (reads the 01 outputs)
│   ├── 02_growth_types.qmd       # growth-type shares and multipliers (Nathani 2021)
│   └── 03_validate_natural_history.qmd   # validation report (R/validate_nh.R)
├── data/              # this paper's Parameters CSVs and the aggregate adherence tables
│   └── README.md      # how the tables were cleaned
├── data-derived/      # adherence_bootstrap.rds, calibration_resamples.rds, resampled_pars.rds,
│                      # bootstrap_fit_diagnostics.rds (all regenerable, Git LFS)
├── output/            # git-ignored (ledger, model comparison, sensitivity,
│                      # validate_natural_history.csv, reports/ with HTML and PDF)
└── figures/           # git-ignored
```

Run from the repository root: `Rscript papers/stochastic/run_all.R`
(`--bootstrap` reruns the bootstrap instead of reusing the stored draws).

## Adherence model ("due until attend")

Paper 1 cut the observed attendance rate into three groups, and each group
attended every scheduled 6-monthly scan with a fixed probability. Paper 2 uses
a latent-class model instead (`adherence = "due"` in `R/model_core.R` and
`R/simulation.R`):

- each person belongs to a latent class Low, Med or High with shares
  `Pi_Low`, `Pi_Med`, `Pi_High` (sum 1);
- a person starts **due**; each month while due they attend with probability
  `Att_<class>`; after an attended scan they are not due for m = 6 months, then
  due again.

The likelihood depends on each person only through A (scans attended while due)
and F (months due without a scan):
l = sum n log sum_c pi_c q_c^A (1 - q_c)^F. It is fitted by EM (R/adherence.R),
with classes ordered Att_Low < Att_Med < Att_High. **The chosen model has 3
classes with Att_Low fixed at 0** (see "Chosen model" below). Intervals in
`data/Parameters.csv` are nonparametric bootstrap percentile 95% CIs (people
resampled, B = 1000, each resample refitted with Att_Low = 0). Profile-likelihood
CIs for the four free parameters (Pi_Low, Pi_High, Att_Med, Att_High; computed
under the ordering Att_Low <= Att_Med <= Att_High so classes cannot swap labels)
are recorded in the ledger. Only 2 of 1000 resamples have a free parameter at a
bound (it was 330 of 1000 under the free model).

**Base cohort.** The base analysis follows people to 2020-03-01 at most (as in
paper 1), N = 108. Follow-up to the 2022-03-18 census is the sensitivity
variant `withcovid`. The tables carry the exposure T (months of follow-up after
the shift rule) next to A and F; the likelihood ignores T, which is used for
simulation (goodness of fit, parametric bootstrap) with each person's exact
follow-up.

### Model selection (number of classes)

K = 1 to 5 classes, with and without the lowest class's q fixed at 0.
df = 2K - 1 (K - 1 shares + K q's), or 2K - 2 with the zero class.
For every criterion n = number of **people** (108), never person-months or
cells, because people are the independent units. BIC is the primary criterion
for the number of classes (Keribin 2000); AICc and ICL are shown alongside, and
AIC alone overfits mixtures. Singular BIC (Drton & Plummer 2017) is
theoretically better suited to mixtures but is not used: its learning
coefficients for this geometric-type mixture are not readily available.

Base (pre-COVID) table; `0` = lowest class q fixed at 0; `deg` = degenerate fit
(a share < 1e-4, two q's within 1e-4, or a q on the boundary):

| K | zero | loglik | df | AIC | AICc | BIC | ICL | deg |
|---|---|---|---|---|---|---|---|---|
| 1 |  | -968.7 | 1 | 1939.5 | 1939.5 | 1942.2 | 1942.2 |  |
| 2 |  | -805.8 | 3 | 1617.7 | 1617.9 | 1625.7 | 1637.9 |  |
| 2 | 0 | -846.3 | 2 | 1696.5 | 1696.7 | 1701.9 | 1703.2 |  |
| 3 |  | -796.6 | 5 | 1603.3 | 1603.9 | 1616.7 | 1664.3 |  |
| 3 | 0 | -797.2 | 4 | 1602.5 | 1602.8 | 1613.2 | 1655.0 |  |
| 4 |  | -795.9 | 7 | 1605.8 | 1606.9 | 1624.6 | 1700.9 |  |
| 4 | 0 | -796.3 | 6 | 1604.6 | 1605.4 | 1620.6 | 1694.1 |  |
| 5 |  | -795.9 | 9 | 1609.8 | 1611.7 | 1634.0 | 1743.4 | deg |
| 5 | 0 | -795.9 | 8 | 1607.8 | 1609.3 | 1629.3 | 1717.3 |  |

With-COVID table:

| K | zero | loglik | df | AIC | AICc | BIC | ICL | deg |
|---|---|---|---|---|---|---|---|---|
| 1 |  | -1342.4 | 1 | 2686.8 | 2686.8 | 2689.5 | 2689.5 |  |
| 2 |  | -1108.9 | 3 | 2223.9 | 2224.1 | 2231.9 | 2239.4 |  |
| 2 | 0 | -1175.4 | 2 | 2354.9 | 2355.0 | 2360.2 | 2361.7 |  |
| 3 |  | -1089.5 | 5 | 2188.9 | 2189.5 | 2202.3 | 2236.5 |  |
| 3 | 0 | -1095.4 | 4 | 2198.8 | 2199.2 | 2209.5 | 2241.2 |  |
| 4 |  | -1081.6 | 7 | 2177.2 | 2178.3 | 2196.0 | 2253.4 |  |
| 4 | 0 | -1081.6 | 6 | 2175.2 | 2176.1 | 2191.3 | 2245.2 |  |
| 5 |  | -1081.1 | 9 | 2180.3 | 2182.1 | 2204.4 | 2296.4 | deg |
| 5 | 0 | -1081.1 | 8 | 2178.3 | 2179.7 | 2199.7 | 2291.7 |  |

On the base table BIC is lowest for K = 3 with Att_Low = 0 (BIC 1613.2),
3.5 below the free 3-class model (1616.7); K = 3 is clearly supported over K = 1
and K = 2 (BIC differences 329 and 12.6), and K = 4 and K = 5 are worse on BIC,
AICc and ICL (the free K = 5 fit is degenerate).
AIC, AICc and ICL also prefer Att_Low = 0 (AICc 1602.8 vs 1603.9; ICL 1655.0 vs 1664.3).
So **under the pre-COVID base Att_Low = 0 is preferred and is not rejected**:
LR = 1.178, boundary p = 0.139 (0.5 * P(chi2_1 > LR), Self & Liang 1987; valid
here because the other two classes stay identifiable under the null), parametric
bootstrap LRT p = 0.095 (B = 200, simulated from the Att_Low = 0 fit with each
person's exact T). The two p-values disagree mildly; neither rejects at 5%.
Only one person has A >= 1 and a posterior probability above 0.5 of the low class
under the free fit (A = 1, F = 72); occasional scans by such people drive
Att_Low > 0. On the with-COVID table the free 3-class model is preferred to
Att_Low = 0 (BIC 2202.3 vs 2209.5), but K = 4 with a zero class has the lowest BIC
(2191.3), so with COVID-era follow-up K = 3 is not the BIC choice.

### Chosen model: 3 classes, Att_Low fixed at 0

`Parameters.csv` carries the 3-class model with Att_Low = 0 (POINT = LOWER =
UPPER = 0). The free 3-class model is a sensitivity analysis. Reasons:

- BIC, AICc and ICL all prefer it (table above);
- the LRTs do not reject Att_Low = 0 (boundary p = 0.14, parametric bootstrap
  p = 0.095);
- under the free model only 1 person with A >= 1 (A = 1, F = 72) has a
  posterior probability above 0.5 of the low class, so Att_Low > 0 rests on one
  occasional scan;
- the low class (Pi_Low = 0.27) matches paper 1's non-adherent group
  (p_NA = 0.31, attendance rate < 0.1, "never attend");
- the free fit's Att_Low is 0.0025 and its interval reaches the bound, and
  resamples hit a bound in 330 of 1000 draws versus 2 of 1000 here.

Caveat: scans at other hospitals are not observed, so "never attends" means
"never attends at this hospital"; those people may be scanned elsewhere.

| Parameter | Estimate | Bootstrap 95% CI | Profile 95% CI |
|---|---|---|---|
| Pi_Low | 0.266 | 0.148 to 0.362 | 0.165 to 0.366 |
| Pi_Med | 0.275 | 0.181 to 0.396 | (derived) |
| Pi_High | 0.460 | 0.361 to 0.568 | 0.357 to 0.563 |
| Att_Low | 0 (fixed) | 0 to 0 | |
| Att_Med | 0.0516 | 0.0244 to 0.0796 | 0.0311 to 0.0764 |
| Att_High | 0.299 | 0.260 to 0.347 | 0.263 to 0.339 |

Sensitivity (all Att_Low = 0 except the last row; shares and monthly
attendance probabilities):

| Variant | Pi_Low | Pi_Med | Pi_High | Att_Med | Att_High | loglik |
|---|---|---|---|---|---|---|
| base | 0.266 | 0.275 | 0.460 | 0.0516 | 0.299 | -797.2 |
| withcovid | 0.278 | 0.265 | 0.457 | 0.0464 | 0.268 | -1095.4 |
| diagscan | 0.266 | 0.275 | 0.459 | 0.0518 | 0.301 | -798.4 |
| noshift | 0.235 | 0.271 | 0.495 | 0.0354 | 0.230 | -786.5 |
| floor | 0.263 | 0.280 | 0.457 | 0.0511 | 0.311 | -785.5 |
| free Att_Low | 0.318 | 0.236 | 0.446 | 0.0668 | 0.304 | -796.6 |

(free Att_Low also has Att_Low = 0.0025.) Goodness of fit (plug-in posterior
predictive, 500 replicates): p = 0.95 (A bins), p = 0.84 (rate bins).

### Parameter names

Paper 2 `Parameters.csv` has **no** `p_NA`, `p_CA` or `p_Att`, so the two
adherence models cannot be mixed. Scripts pass `adherence = "due"` explicitly.

| Name | Used by | Meaning |
|------|---------|---------|
| `p_NA` | `"scheduled"` (paper 1) | Share with attendance rate < 0.1 (never attend) |
| `p_CA` | `"scheduled"` | Share with attendance rate >= 0.8 (attend every scan) |
| `p_Att` | `"scheduled"` | Probability a middle-group person attends a scheduled scan |
| `Pi_Low`, `Pi_Med`, `Pi_High` | `"due"` (paper 2) | Latent-class shares (sum 1) |
| `Att_Low`, `Att_Med`, `Att_High` | `"due"` | Monthly probability of attending while due |

The values are therefore not comparable between papers: `Att_*` are monthly
rates while due, not probabilities per scheduled scan.

## Natural-history model structure (plan NH-v1)

Paper 2 extends the 7-state model (Cirrhosis, BCLC 0-D, Mortality) in three
ways. All additions are optional parameters with neutral defaults, so paper 1
stays a special case (bit-identical at the defaults).

**Growth types** (`growth_types()` in `R/growth_types.R`; report `analysis/02_growth_types.qmd`; both
engines). A person who develops HCC is drawn into one of three types, Fast,
Int or Slow, with shares `Pi_Fast`, `Pi_Int`, `Pi_Slow` (sum 1), and keeps that
type until the end of the model (the type is fixed at onset). The base is the
midpoint of the Nathani 2021 doubling-time classes with the observed shares
(plan Amendment 1): `Theta_Fast` = 3, `Theta_Int` = 1 (the reference, implied),
`Theta_Slow` = 0.5, with shares 0.349, 0.274 and 0.376. The monthly progression
probability of type k is `p_X,k = 1 - (1 - p_X)^theta_k` for stages 0 to C, so
the rate scales by `theta_k`. `p_D` is not scaled, because the D stage is
driven by liver function. In the deterministic engine the mixture is the
`Pi`-weighted sum of per-type cohorts; the stochastic engine draws the type
once at onset.

**Competing and stage-specific mortality.** `Mu_bg` is the monthly probability
of non-HCC death from every undiagnosed state (including Cirrhosis and
Recall). `Mu_0`..`Mu_C` are the monthly probabilities of HCC death from the
undiagnosed stages 0 to C (base 0). The risks compete, so a person survives the
month with probability `1 - Mu_bg - Mu_X`. **Deaths come before progression
each month**, then screening and detection. The engines return a `deaths`
element split by cause and stage.

**Geometric work-up time.** With `Conf_delay = 1`, each month in Recall the
confirmatory test happens with probability `Conf_p`. Otherwise the person
stays in Recall, can progress and can present symptomatically. The mean time in
Recall is `1 / Conf_p` months; `Conf_p = 1` is the earlier one-month delay. The
base is `Conf_p = 1` (author decision, 2026-11-25); 0.36 comes from Huang's
median of 1.6 months and is a scenario.

### New parameters

Values are from `data/Parameters.csv` (POINT, LOWER-UPPER) and
`data/Parameters_sources.csv`. "Fit" is the paper 2 likelihood
(`tools/fit_p2_natural_history.R`, see below); "fixed" is not fitted.

| Name | Base | Range | Source |
|------|------|-------|--------|
| `p_0` | 0.0773 | 0.0441-0.150 | Fit (bootstrap) |
| `p_A` | 0.0456 | 0.0324-0.0708 | Fit (bootstrap) |
| `p_B` | 0.380 | 0.230-0.999998 | Fit; weakly identified, upper limit one-sided |
| `p_C` | 0.375 | 0.240-0.643 | Fit; weakly identified |
| `p_D` | 0.159 | 0.134-0.187 | Fit (profile interval, not bootstrap) |
| `Sens_0` | 0.162 | 0.084-0.327 | Fit (bootstrap) |
| `Sens_A` | 0.643 | 0.448-0.840 | Fit; upper limit is the ordering bound |
| `Sym_A` | 0.0151 | 0.0081-0.0299 | Fit (bootstrap) |
| `Sym_B` | 0.116 | 0.061-0.270 | Fit (bootstrap) |
| `Sym_C` | 0.414 | 0.266-0.583 | Fit (bootstrap) |
| `Pi_Fast`, `Pi_Int`, `Pi_Slow` | 0.349, 0.274, 0.376 | fixed | Nathani 2021 observed shares (S1) |
| `Theta_Fast`, `Theta_Slow` | 3, 0.5 | fixed | Nathani 2021 class midpoints (S1) |
| `Mu_bg` | 0.00168 per month | 0.00084-0.0029 | D'Amico 2006 and Cheng 2018, about 2% per year (1-3.4%) |
| `Mu_0`..`Mu_C` | 0 | fixed | Assumption: no HCC death from undiagnosed stages |
| `Conf_p` | 1 | 0.36-1 | Assumption; 0.36 from Huang 2018 (median 1.6 months) |

`Sens_B` (0.84), `Sens_C` (0.90), `Sens_D` (0.95), `Sym_0` (0) and `Sym_D` (1)
stay fixed. Intervals for the fitted rows are the parametric bootstrap
percentiles described under "Estimates and intervals".

### Regime assumptions for the stage-at-diagnosis data

Each dataset in `data/stage_mix_targets.csv` has a `regime` and a `modality`,
because stage at diagnosis depends jointly on attendance, interval and test
(finding F1). The attendance regimes are:

- `none`: nobody attends (q = 0);
- `consistent6`: attendance every 6 months (Huang S, Cheng);
- `programme`: the fitted Med and High classes, renormalised (Hong S;
  uncertain: the Hong surveillance definition is not stated);
- `mixedNS`: a share `s` of programme behaviour and `1 - s` none, for the
  non-surveillance groups, which mix never-screened and inconsistently screened
  people. `s = 0.2` (uncertain: plausible range about 0.1-0.4; `s = 0` is
  infeasible because Huang NS has stage-0 diagnoses).

Modality is `US` or `US_AFP`. For US + AFP the sensitivity is
`Sens_X,AFP = 1 - (1 - Sens_X)(1 - a)` with `a = 1 - 0.37/0.53 = 0.302`, so that
early-stage sensitivity moves from 0.47 (US) to 0.63 (US + AFP), both from
Tzartzeva 2018 (plan Amendment 4; `P2_AFP_A` in `R/calibration_p2.R`).

### Bias notes

- **F1 (regime).** The surveillance groups differ (Huang: consistent 6-monthly
  US for at least a year; Hong: undefined; Cheng: a prospective 6-monthly US +
  AFP protocol), and each non-surveillance group mixes never-screened and
  inconsistently screened people. The regime assumptions above are modelling
  choices, not data, and the fitted `Sens_X` and `Sym_X` depend on them.
- **F3 (growth-type shares).** Nathani's 35/27/38 split comes from untreated
  tumours imaged more than once. The authors name two selection effects:
  selection by treatment (aggressive tumours are less likely to be imaged
  twice) and exclusion of stable tumours in some older studies, which act in
  opposite directions. Neither is quantified. The base therefore uses the
  observed shares. A length-bias correction (`pi_inc` proportional to
  `pi_obs x theta`) assumes sojourn-proportional sampling and is only a
  sensitivity variant (`growth_types(debias = TRUE)`).
- **F10 (reconstructed counts).** Huang counts are rebuilt from rounded
  percentages (the rule is in `data/README.md`). Hong has no BCLC 0 stage. The
  non-surveillance groups include non-cirrhotic people and people with
  undiagnosed cirrhosis, which biases `Sym` low (scope rule).

## Calibration of progression and detection parameters

Paper 2 fits ten parameters (`p_0`..`p_D`, `Sens_0`, `Sens_A`, `Sym_A`,
`Sym_B`, `Sym_C`) by maximum likelihood with `nll_p2()` (`R/calibration_p2.R`).
The growth-type mixture, the competing mortality and the stage-at-diagnosis
data are part of the likelihood, so the values are not comparable with
paper 1's eight-parameter fit (plan NH-v1, S6 and S7).

### Likelihood terms

1. **Stage medians (Giannini 2015).** Order-statistic likelihood of the five
   stage medians, as in paper 1, but each stage's time distribution is a
   mixture of hypo-geometric distributions over the three growth types
   (weights `Pi_*`, progression rates `p_0`..`p_C` scaled by `Theta_*`).
   `median_lik = "dOrder"` is the paper-1 form; `"exact"` is the exact discrete
   order-statistic pmf (finding F15). Refitting with `"exact"` moves `p_D` by
   about +0.02 and the others by 0.01 or less.
2. **Khalili 2015.** The two binomials for stage 0 and A at diagnosis under
   surveillance, with absorption probabilities mixed over the types.
3. **Stage at diagnosis.** Weighted multinomials of the stage mix in the
   studies in `data/stage_mix_targets.csv` (rows with `use = fit`: Huang S and
   NS, Hong S and NS). The model prediction comes from one call of
   `screen_cohort_due_mat()` per regime: none, consistent 6-monthly US (with
   and without AFP), the adherence-class programme, and `mixedNS`, a share
   `s = P2_MIXED_S` (0.2) of programme behaviour among non-participants. Hong
   non-surveillance replaces paper 1's analytic Hong term. The plausible range
   of `s` is about 0.1 to 0.4; `s = 0` is infeasible because Huang NS has
   stage-0 diagnoses while `Sym_0 = 0`.
4. **Nathani 2021 penalty.** A lognormal penalty on the mixture-mean stage-0
   sojourn, centre 16.2 months, log-scale SD 0.35.

Cheng 2018 (thesis) is held out of the fit and used for validation, together
with Lim, Haq and Hui (plan Amendment 6): with it in the fit, `p_0` doubles
and the mean stage-0 sojourn falls to 7.6 months against 16.2 in Nathani,
while the model still misses its stage mix, so the conflict is more likely
staging practice than biology (uncertain).

### Free and fixed parameters

- Free: `p_0`..`p_D`, `Sens_0`, `Sens_A`, `Sym_A`, `Sym_B`, `Sym_C`.
- Fixed: `Sens_B = 0.84` (the profile is flat over the whole of [0, 1]; plan
  F11), `Sens_C`, `Sens_D`, `Sym_0 = 0`, `Sym_D = 1`, the growth types
  (`Pi_*`, `Theta_*`, from `growth_types()`), `Mu_bg = 0.00168` per month,
  `Mu_0..Mu_C = 0`, `Conf_p = 1`.
- The natural-history fit was run at `Spec_US` 0.95. A point refit at 0.99
  moves every estimate by under 0.1 bootstrap SD (largest `Sens_0`, 0.021 SD),
  so the fit and intervals were not rerun (plan NH-v1 S10).
- **Ordering (plan Amendment 5).** `Sens_0 <= Sens_A <= Sens_B <= Sens_C <=
  Sens_D` and `Sym_A <= Sym_B <= Sym_C <= Sym_D = 1`. In the fit these are a
  downward ratio chain on unconstrained coordinates (`p2_z_to_par()`), for
  example `Sens_A = Sens_B * plogis(z)`. `nll_p2()` itself works on the natural
  scale. The `p_X` are not ordered.

### Estimates and intervals

`tools/fit_p2_natural_history.R` writes `data-derived/p2_nh_fit.rds` (Git LFS,
regenerable). POINT is the multi-start MLE (8 starts, Nelder-Mead then
L-BFGS-B, all to the same optimum). LOWER and UPPER in `data/Parameters.csv`
are the 2.5% and 97.5% percentiles of a parametric bootstrap of B = 500
(seed `P2_NH_SEED` = 20261202, `RESAMPLE_RNG_KIND`): each replicate draws
the Giannini medians from the fitted mixture, Khalili's counts, and the
stage-mix counts from the fitted multinomials, and refits from the MLE. The
Nathani centre is also resampled per replicate, `exp(N(log S_hat, 0.35))`
with `S_hat` the fitted sojourn (plan Amendment 7); with it fixed, every
replicate was pulled to the same sojourn and the intervals were too narrow.

Exceptions to the bootstrap percentile:

- `p_D`: the stage-D median sits on the 4/5-month integer boundary, so the
  bootstrap is bimodal and one-sided; LOWER and UPPER are the profile
  interval (change in NLL of 1.92).
- `Sens_A` UPPER (0.84) is the ordering bound `Sens_A <= Sens_B`.
- `p_B` UPPER (0.999998) is the upper bound; 6.2% of refits sit at it.

Identification: the Hessian condition number is about 3,300 on the natural
scale (180 on the unconstrained scale). The smallest eigenvalue loads on
`p_B`, `p_C`, `Sym_B` and `Sym_C`, so `p_B` and `p_C` are weakly identified;
they have wide profile intervals (0.23-0.93 and 0.24-0.71), and `Sens_B` is
not identified at all (hence fixed). The stage-mix part of the likelihood
depends on `s`, whose plausible range is 0.1 to 0.4.

### Rerunning

    Rscript tools/fit_p2_natural_history.R --cores 8          # all stages
    Rscript tools/fit_p2_natural_history.R --stage fit|profile|bootstrap

Options: `--free`, `--exclude "dataset|group"`, `--mixed-s`, `--B`,
`--pilot`, `--out`. On 8 cores the multi-start fit takes about 12 minutes,
the profiles (9 points plus both ends of each range) about 42 minutes, and
the B = 500 bootstrap about 4.5 hours. A rerun with the same flags gives a
byte-identical file. Copy the fitted values into `data/Parameters.csv` by
hand (`param_rows` in the file); the previous rows are in
`data/Parameters_nh_previous.csv`. The earlier paper-1-form calibration
(`tools/make_calibration_resamples.R`, `tools/refit_calibration.R`) remains
for the paper 1 comparison and the `calibration_resamples.rds` regression
tests, but no longer produces the paper 2 parameters.

## Validation

`nh_write_validation()` (`R/validate_nh.R`, called by `run_all.R`) writes
`output/validate_natural_history.csv` (git-ignored),
with a pass or flag status per comparison: stage mixes for the held-out groups
(Cheng, Lim, Haq, Hui) and in-sample, the fitted `Sym_X` against Worthington's
detection hazards, the false-positive share, the stage-0 sojourn by type, and
the exact-median refit (F15). The band is natural-history parameter
uncertainty only. Flags, not hidden:

- **The non-surveillance groups conflict.** Huang NS (70% at stage 0-B) and Hong NS
  (33% at stage 0-B) cannot both be fitted well by one `Sym` set: both are flagged
  in-sample (chi-square predictive p = 0.006 and 0).
- **Cheng is badly missed** and is held out (chi-square p = 0). The model
  predicts 47% stage 0 against 8% observed, and 3% stage D against 20%.
  uncertain: more likely staging practice than biology.
- **Early-stage detection transfers poorly.** Lim S is under-predicted (model
  0/A 64% against 78% observed), while Haq adherent is over-predicted (78%
  against 53%).
- **False positives.** The per-person probability of at least one
  false-positive US is 10% (consistent6) and 6% (programme) against 8% (Cheng),
  and 9% and 5% against 18% (Hui). The band is the `Spec_US` range 0.97 to
  0.995 per scan at the MLE (5-27% for Cheng, consistent6), because the share
  does not depend on the fitted parameters. Cheng passes in both regimes, but the band is wide, so a pass is weak evidence; Hui
  programme is flagged. Hui counts any new non-HCC lesion, broader than a
  positive scan, so the model is expected to be below it (uncertain: how far).
  Before S10 `Spec_US` was 0.95 per scan and the shares were 21-41%. The
  literature values were per patient over years of follow-up, not per scan.
- **Sym_C against Worthington** is flagged (0.414 against 0.117 per month),
  but Worthington pools C and D, so it is not like-for-like. The comparison
  is also not independent: Worthington was calibrated to Huang (F12), and
  the unit (per year) is inferred. `Sym_A` and `Sym_B` pass.
- **Exact-median refit.** Using the exact discrete order-statistic pmf
  (`median_lik = "exact"`, F15) moves `p_D` by +13% (0.159 to 0.180, more than
  its bootstrap SD of 0.015). The other parameters move by 2% or less.
- The pooled stage-0 sojourn (14.7 months) is inside the band around
  Nathani's 16.2 months. The per-type values (4.7, 12.9 and 25.4 months) are
  context only.

Passing in-sample rows are not independent evidence, because those groups were
fitted. The follow-up items (overdispersion in the non-surveillance
groups) are listed in `literature/recommendations.md` (update 2026-12-03).

## Confirmatory test after a positive ultrasound

In paper 1 a positive surveillance ultrasound (US) is a diagnosis, and the
specificity of the US is 1. Paper 2 adds a work-up step: a positive US sends the
person to confirmatory imaging (CT or MRI) in the same month or the next. This
makes false-positive recalls (a cost and harm driver) and cancers missed at
work-up representable. The design is in
[`literature/confirmatory_test_spec.md`](literature/confirmatory_test_spec.md);
the evidence for the values is in [`literature/`](literature/README.md), see
`recommendations.md` ("Proposed parameter values"). It is not in the publication.

All parameters are optional in the model code (absent names take the default,
`conf_params()` in `R/model_core.R`), so paper 1 is unaffected. At the defaults
the original code path runs and results are bit-identical.

| Name | Default | Paper 2 base | Meaning |
|------|---------|--------------|---------|
| `Spec_US` | 1 | 0.99 (0.97-0.995) | P(US negative) per attended US in a person without HCC (per attended scan, not per patient) |
| `Sens_Conf_0` .. `Sens_Conf_D` | 1 | 1 | P(confirmatory test diagnoses HCC), by true stage |
| `Spec_Conf` | 1 | 0.98 (0.92-1) | P(confirmatory test clears a person without HCC) |
| `Conf_delay` | 0 | 1 (0 or 1) | Months from positive US to the confirmatory test (Huang 2018: median 1.6 months) |

`Sens_Conf_X` stay 1 in the base case: the calibrated `Sens_X` are
end-to-end (US and work-up) sensitivities, so lowering `Sens_Conf_X` would
count work-up misses twice until `Sens_X` is recalibrated (spec Sec. 5). The
scenario values (0.65, 0.79, 0.90, 0.95, 0.95) are for sensitivity analysis only.
`Conf_delay = 1` is the paper 2 base case (author decision, 2026-11-25; Huang
2018 median 1.6 months to confirmation); `Conf_delay = 0` is the sensitivity
scenario. Caveat: the calibrated `Sens_X` were fitted without a delay, so they
should be revisited at the planned recalibration. The likelihood and the adherence fit do not call the
cohort engines and are unaffected.

How it works: positives go to a Recall compartment (`Conf_delay = 1`; people
there still progress and can present symptomatically) or are tested at once
(`Conf_delay = 0`). At the test, HCC of stage X is diagnosed with `Sens_Conf_X`
(else missed, and back to surveillance); a person without HCC is falsely
diagnosed with `1 - Spec_Conf` (recorded only in `false_dx`, never in `dx`) or
cleared. Mortality never enters Recall. In the "due" engine people leaving
work-up undiagnosed restart the scan clock at the month of the test.

New outputs, as extra list elements of `screen_cohort_mat()`,
`screen_cohort_due_mat()` (and `screen_by_adherence_mat(detail = TRUE)`):
`recalls` (by true state), `fp_recalls`, `conf_tests`, `false_dx`,
`missed_at_conf` (stages 0-D) and `in_recall`. People are conserved:
`sum(dx) + sum(undiagnosed) + sum(in_recall) + sum(false_dx) = n`. The
stochastic engines return the same counts with `detail = TRUE` (default
`FALSE`: the length-7 vector, with no extra random draws at the defaults).
Tests: `tests/testthat/test-confirm.R`.

### Data provenance

The model is fitted to unpublished tertiary-hospital attendance data. The raw
person-level data are held by the authors and are **not public**. Only the
aggregate tables `data/adherence_counts*.csv` (columns A, F, T, n; no dates or
identifiers) are committed, and `01_fit_adherence.R` reads only those, so the
analysis runs from a fresh clone. How the tables are built is documented in
[`data/README.md`](data/README.md). The authors regenerate them with a private
preparation script (kept outside the repository) that reads the raw folder
named by the environment variable `HCC_ADH_DATA_DIR`, using the file manifest in
that folder, and reuses the cleaning functions in `R/adherence_data.R`.

Ground rules (see "Adding a paper" in the root README):

- Change the model in the shared core (`R/`), not in copies here.
- Paper 1 must stay a special case of the extended model: the test suite checks
  its published values on every push.
