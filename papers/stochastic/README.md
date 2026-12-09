# Paper 2: stochastic model with additional compartments (in preparation)

Working folder for the second paper. The model extends the paper 1 structure
with additional compartments, growth types, competing mortality and a
confirmatory work-up step (`R/model_core.R`, `R/simulation.R`).
Rename the folder (for example `papers/2027-<journal>/`) once the target is known,
and update the tables in the root README.

Status: the adherence model and the natural-history parameters are fitted and
validated; the scenario analyses are open work ([`TODO.md`](TODO.md)).

All fitted values, intervals, likelihood values and validation counts are in
files that scripts write; this README does not repeat them. Where to look:

| Question | File |
|----------|------|
| Parameter values and intervals | [`data/Parameters.csv`](data/Parameters.csv) |
| Growth types and variants | [`data/growth_types_fit.csv`](data/growth_types_fit.csv), report `02_growth_types` |
| Fit under other growth types and without the sojourn penalty | [`data/nh_fit_sensitivity.csv`](data/nh_fit_sensitivity.csv), report `03_validate_natural_history` |
| Validation results | report `03_validate_natural_history`, `output/validate_natural_history.csv` |
| Adherence fit, model selection, goodness of fit | report `01_adherence_report`, `output/` ledger |
| Why each design choice was made, with evidence and uncertainty | [`MODEL_NOTES.md`](MODEL_NOTES.md) (notes N-01 to N-24) |
| Open work | [`TODO.md`](TODO.md) |

Layout, following [`papers/2024-cancers`](../2024-cancers):

```
papers/stochastic/
├── README.md
├── MODEL_NOTES.md     # design decisions with reasons, evidence and uncertainty (N-01, ...)
├── TODO.md            # open work
├── run_all.R          # options(hcc.paper = "stochastic"), then the analyses in order
├── analysis/
│   ├── 00_quickstart.qmd         # quickstart guide to running the model in R
│   ├── 01_fit_adherence.R        # adherence fit, CIs, bootstrap, GOF, sensitivity
│   ├── 01_adherence_report.qmd   # adherence report (reads the 01 outputs)
│   ├── 02_growth_types.qmd       # growth-type fit from per-study doubling times
│   ├── 03_validate_natural_history.qmd   # validation and sensitivity report (R/validate_nh.R)
│   └── S1_bayesian_model.qmd     # outline of a full Bayesian version of the calibration; not implemented
├── data/              # this paper's Parameters CSVs, the aggregate adherence tables,
│   │                  # tvdt_studies.csv, growth_types_fit.csv, nh_fit_sensitivity.csv
│   └── README.md      # how the tables were built, column descriptions
├── data-derived/      # adherence_bootstrap.rds, calibration_resamples.rds, resampled_pars.rds,
│                      # bootstrap_fit_diagnostics.rds, p2_nh_fit.rds (all regenerable, Git LFS)
├── literature/        # evidence notes and calibration targets
├── output/            # git-ignored (ledger, model comparison, sensitivity,
│                      # validate_natural_history.csv, reports/ with HTML and PDF)
└── figures/           # git-ignored
```

The scripts for this paper that live outside this folder:

- `tools/fit_growth_types.R`: growth-type fits to `data/growth_types_fit.csv`.
- `tools/fit_p2_natural_history.R`: natural-history fit, profiles and bootstrap to `data-derived/p2_nh_fit.rds`.
- `tools/fit_kappa_fixed_point.R`: fixed point of the length-bias exponent.
- `tools/fit_p2_sensitivity.R`: sensitivity fits to `data/nh_fit_sensitivity.csv`.
- `tools/make_calibration_resamples.R` and `tools/refit_calibration.R`: the paper 1 form of the calibration, kept for comparison and regression tests.

Run from the repository root: `Rscript papers/stochastic/run_all.R`
(`--bootstrap` reruns the adherence bootstrap instead of reusing the stored draws).

## Which engine produces which results

The package has a deterministic engine (`screen_cohort_mat()`,
`screen_cohort_due_mat()`, `screen_by_adherence_mat()`, which propagate
probabilities) and a stochastic engine (`simulate_cohort()`,
`simulate_cohort_due()`, `simulate_by_adherence()`, which follow individual
people).

- The natural-history calibration (`nll_p2()` in `R/calibration_p2.R`), the
  growth-type consistency check (`growth_kappa_model()` in `R/growth_types.R`),
  the validation tables (`R/validate_nh.R`) and the sensitivity fits all use the
  deterministic engine, through `screen_cohort_due_mat()` and
  `screen_cohort_core_mat()`. No fitted value or validation row is produced by
  the stochastic engine.
- The adherence fit (`analysis/01_fit_adherence.R`) does not call a cohort
  engine. Its goodness-of-fit and bootstrap simulate attendance histories with
  `simulate_adherence_people()` (`R/adherence.R`).
- The stochastic cohort engine is called only in `analysis/00_quickstart.qmd`
  (a demonstration with replicate runs) and in the test suite, where it is
  checked against the deterministic engine in expectation. No analysis script
  for the paper results calls it yet; the scenario analyses are the planned use
  ([`TODO.md`](TODO.md)).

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
l = sum n log sum_c pi_c q_c^A (1 - q_c)^F. It is fitted by EM (`R/adherence.R`),
with classes ordered Att_Low < Att_Med < Att_High (MODEL_NOTES N-19, N-20).
**The chosen model has 3 classes with Att_Low fixed at 0.** Intervals in
`data/Parameters.csv` are nonparametric bootstrap percentile 95% CIs (people
resampled, each resample refitted with Att_Low = 0). Profile-likelihood
CIs for the four free parameters (Pi_Low, Pi_High, Att_Med, Att_High; computed
under the ordering Att_Low <= Att_Med <= Att_High so classes cannot swap labels)
are recorded in the ledger.

**Base cohort.** The base analysis follows people to 2020-03-01 at most (as in
paper 1). Follow-up to the 2022-03-18 census is the sensitivity
variant `withcovid`. The tables carry the exposure T (months of follow-up after
the shift rule) next to A and F; the likelihood ignores T, which is used for
simulation (goodness of fit, parametric bootstrap) with each person's exact
follow-up. The other sensitivity variants (`diagscan`, `noshift`, `floor`, and
the free Att_Low model) are described in `data/README.md` and MODEL_NOTES N-21.

### Model selection (number of classes)

K = 1 to 5 classes are compared, with and without the lowest class's q fixed at 0.
df = 2K - 1 (K - 1 shares + K q's), or 2K - 2 with the zero class.
For every criterion n = number of **people**, never person-months or
cells, because people are the independent units. BIC is the primary criterion
for the number of classes (Keribin 2000); AICc and ICL are shown alongside, and
AIC alone overfits mixtures. Singular BIC (Drton & Plummer 2017) is
theoretically better suited to mixtures but is not used: its learning
coefficients for this geometric-type mixture are not readily available.
The model-selection tables (loglik, df, AIC, AICc, BIC, ICL, degeneracy flag),
for the base and the with-COVID follow-up, are in report `01_adherence_report`.

### Chosen model: 3 classes, Att_Low fixed at 0

`Parameters.csv` carries the 3-class model with Att_Low = 0 (POINT = LOWER =
UPPER = 0). The free 3-class model is a sensitivity analysis. Reasons:

- BIC, AICc and ICL prefer it on the base cohort;
- the likelihood-ratio tests (boundary chi-square and parametric bootstrap)
  do not reject Att_Low = 0 at 5%;
- under the free model a single person with one occasional scan drives
  Att_Low above 0;
- the low class matches paper 1's non-adherent group ("never attend");
- the free fit's Att_Low interval reaches the bound, and far more resamples hit
  a bound under the free model than with Att_Low fixed.

On the with-COVID table the free 3-class model is preferred to Att_Low = 0 and a
4-class model has the lowest BIC, so with COVID-era follow-up K = 3 is not the
BIC choice. Caveat: scans at other hospitals are not observed, so "never
attends" means "never attends at this hospital"; those people may be scanned
elsewhere.

The estimates, bootstrap and profile intervals, the sensitivity table and the
goodness-of-fit p-values are in report `01_adherence_report` and the ledger.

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

## Natural-history model structure

Paper 2 extends the 7-state model (Cirrhosis, BCLC 0-D, Mortality) in three
ways. All additions are optional parameters with neutral defaults, so paper 1
stays a special case (bit-identical at the defaults). The reason for each
design choice, its evidence and what is inferred or uncertain are in
[`MODEL_NOTES.md`](MODEL_NOTES.md); other sections cite its notes as
`MODEL_NOTES N-xx`.

**Growth types** (`growth_types()` in `R/growth_types.R`; fit in `R/tvdt_fit.R`; report
`analysis/02_growth_types.qmd`; both engines). A person who develops HCC is drawn into one of three
types, Fast, Int or Slow, with shares `Pi_Fast`, `Pi_Int`, `Pi_Slow` (sum 1), and keeps that type
until the end of the model (the type is fixed at onset). The monthly progression probability of
type k is `p_X,k = 1 - (1 - p_X)^theta_k` for stages 0 to C, so the rate scales by `theta_k`
(`Theta_Int` = 1 is the reference, implied). `p_D` is not scaled, because the D stage is driven by
liver function. In the deterministic engine the mixture is the `Pi`-weighted sum of per-type
cohorts; the stochastic engine draws the type once at onset.

The types come from per-study tumour volume doubling time (TVDT) data, in two stages:

1. **Per-study data.** `data/tvdt_studies.csv` has one row per cohort from Nathani 2021 (Tables 1
   and 2) and Rich 2020: band counts with each study's own cut-offs, the reported median where
   there is one, and the hepatitis C and B shares. The base set is the rows with a hepatitis C
   majority.
2. **Random-effects lognormal fit.** `log TVDT` is normal within a study, with a study location
   that is normal around a pooled location. The likelihood is multinomial in the band counts plus
   a term for the reported median, integrated over the study location by Gauss-Hermite quadrature
   (`fit_tvdt()`). Profile-likelihood intervals are in report 02. A
   gamma distribution on the growth rate and other study sets are sensitivity variants.

The fitted distribution is the observed one. It is mapped to the onset distribution by:

- **Debiasing exponent kappa.** The observed density is proportional to the onset density times
  `TVDT^kappa`. `kappa` = 0 is the observed distribution and `kappa` = 1 is full
  sojourn-proportional sampling. The base `kappa` is the fixed point of the chain `kappa` -> growth
  types -> fit of `p_0`..`p_D` -> `kappa_model`: it is the value at which the exponent implied by the
  fitted model (`growth_kappa_model()`: the exponent at which ultrasound detections in BCLC 0 and
  A, run through the deterministic engine, reproduce the observed type shares) equals the exponent
  used to derive the growth types. It is stored in the `base` row of `growth_types_fit.csv`. A test
  checks that the recomputed value is within 0.02 of the stored one, and
  `tools/fit_kappa_fixed_point.R` iterates the chain to the fixed point (MODEL_NOTES N-03). It is
  not identified by the TVDT data and moves the slow share most (see the variants in report 02).
- **Cured-HCV shift.** The target is cirrhosis after cure of hepatitis C. The location is
  multiplied by `shift` = 15.4 / 5.3 (Rich's non-viral against viral median TVDT in the T1,
  small-tumour subgroup), with sigma unchanged. inferred: cured hepatitis C grows like Rich's
  non-viral group. inferred: tumours enter the model at stage 0, so the T1 subgroup is the one that
  matches onset. The whole-cohort ratio 11.7 / 6.9 is variant V5. The shifted fit is compared with
  Rich's non-viral median and share above 365 days in report 02.
  uncertain: the T1 medians rest on few tumours.
- **Three bands.** TVDT up to 3 months is Fast, 3 to 9 months Int and above 9 months Slow.
  `Pi_k` is the share of the onset distribution in each band and `Theta_k` is the band-mean TVDT of
  Int divided by that of type k.

The mean stage-0 sojourn is the `Pi`-weighted sum of `1 / Theta_k` times that of Int.
`tools/fit_growth_types.R` runs every fit and writes
`data/growth_types_fit.csv` (one row per variant: `base`, V1-V11 and `validation_no_rich`; columns in
`data/README.md`); `growth_types()` reads the `base` row, so no fit
runs at call time. The natural-history
parameters `p_0`..`p_D`, `Sens_0`, `Sens_A` and `Sym_A`..`Sym_C` are fitted given these types.
Limits of the types: growth slows with tumour size while the engine has one `theta` per type; the
cured-HCV shift rests on one study's univariate contrast in a small-tumour subgroup; the slow tail is at the
limit of measurement; the stage-0 sojourn penalty is an in-house derivation from
the same doubling-time literature (MODEL_NOTES N-09); and treatment-selection
bias is not corrected.

**Competing and stage-specific mortality.** `Mu_bg` is the monthly probability
of non-HCC death from every undiagnosed state (including Cirrhosis and
Recall). `Mu_0`..`Mu_C` are the monthly probabilities of HCC death from the
undiagnosed stages 0 to C (base 0). The risks compete, so a person survives the
month with probability `1 - Mu_bg - Mu_X`. **Deaths come before progression
each month**, then screening and detection. The engines return a `deaths`
element split by cause and stage (MODEL_NOTES N-16).

**Geometric work-up time.** With `Conf_delay = 1`, each month in Recall the
confirmatory test happens with probability `Conf_p`. Otherwise the person
stays in Recall, can progress and can present symptomatically. The mean time in
Recall is `1 / Conf_p` months; `Conf_p = 1` is the one-month delay (MODEL_NOTES N-17). The
base is `Conf_p = 1` (author decision, 2026-11-25); a smaller value, taken
from Huang's median work-up time, is a scenario.

### Parameters

The values, with their ranges, are in `data/Parameters.csv` and the source of
each row is in `data/Parameters_sources.csv`. "Fit" is the paper 2 likelihood
(`tools/fit_p2_natural_history.R`, see below); "fixed" is not fitted.

| Name | Status | Source |
|------|--------|--------|
| `p_0`, `p_A` | Fit | Bootstrap percentile interval |
| `p_B`, `p_C` | Fit; weakly identified | Bootstrap percentile; `p_B` upper limit is the parameter bound |
| `p_D` | Fit | Profile interval |
| `Sens_0` | Fit | Bootstrap percentile |
| `Sens_A` | Fit | Bootstrap percentile; upper limit is the ordering bound |
| `Sym_A`, `Sym_B`, `Sym_C` | Fit | Bootstrap percentile |
| `Pi_Fast`, `Pi_Int`, `Pi_Slow`, `Theta_Fast`, `Theta_Slow` | Fixed | Per-study TVDT fit (`growth_types_fit.csv`, base row) |
| `Mu_bg` | Fixed, with range | D'Amico 2006 and Cheng 2018, about 2% per year (range 1-3.4%) |
| `Mu_0`..`Mu_C` | Fixed at 0 | Assumption: no HCC death from undiagnosed stages |
| `Conf_p` | Fixed at 1, range 0.36-1 | Assumption; 0.36 from Huang 2018 (median 1.6 months) |

`Sens_B` (0.84), `Sens_C` (0.90), `Sens_D` (0.95), `Sym_0` (0) and `Sym_D` (1)
stay fixed. Intervals for the fitted rows follow the conventions described under
"Estimates and intervals".

### Regime assumptions for the stage-at-diagnosis data

Each dataset in `data/stage_mix_targets.csv` has a `regime` and a `modality`,
because stage at diagnosis depends jointly on attendance, interval and test
(MODEL_NOTES N-06). The attendance regimes are:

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
Tzartzeva 2018 (`P2_AFP_A` in `R/calibration_p2.R`; MODEL_NOTES N-07).

### Bias notes

- **Regime.** The surveillance groups differ (Huang: consistent 6-monthly
  US for at least a year; Hong: undefined; Cheng: a prospective 6-monthly US +
  AFP protocol), and each non-surveillance group mixes never-screened and
  inconsistently screened people. The regime assumptions above are modelling
  choices, not data, and the fitted `Sens_X` and `Sym_X` depend on them.
- **Growth-type shares.** The doubling-time studies follow untreated
  tumours imaged more than once. Nathani names two selection effects:
  selection by treatment (aggressive tumours are less likely to be imaged
  twice) and exclusion of stable tumours in some older studies, which act in
  opposite directions. Neither is quantified, and the selection by treatment
  is not corrected. The length-bias correction is the exponent `kappa`
  (observed density proportional to onset density times `TVDT^kappa`). The
  base uses the self-consistent value implied by the model's detection process
  (stored in `growth_types_fit.csv`), which depends on the assumed
  surveillance regime. `kappa` = 0
  (observed) and `kappa` = 1 (full sojourn-proportional sampling) are
  variants in the same file; the slow share falls as `kappa` rises (report 02).
- **Reconstructed counts.** Huang counts are rebuilt from rounded
  percentages (the rule is in `data/README.md`). Hong has no BCLC 0 stage. The
  non-surveillance groups include non-cirrhotic people and people with
  undiagnosed cirrhosis, which biases `Sym` low (scope rule).

## Calibration of progression and detection parameters

Paper 2 fits ten parameters (`p_0`..`p_D`, `Sens_0`, `Sens_A`, `Sym_A`,
`Sym_B`, `Sym_C`) by maximum likelihood with `nll_p2()` (`R/calibration_p2.R`).
The growth-type mixture, the competing mortality and the stage-at-diagnosis
data are part of the likelihood, so the values are not comparable with
paper 1's eight-parameter fit (MODEL_NOTES N-04). The calibration uses the
deterministic engine.

### Likelihood terms

1. **Stage medians (Giannini 2015).** Order-statistic likelihood of the five
   stage medians, as in paper 1, but each stage's time distribution is a
   mixture of hypo-geometric distributions over the three growth types
   (weights `Pi_*`, progression rates `p_0`..`p_C` scaled by `Theta_*`).
   `median_lik = "dOrder"` is the paper-1 form; `"exact"` is the exact discrete
   order-statistic pmf (MODEL_NOTES N-05), a sensitivity analysis reported in
   report 03.
2. **Khalili 2015.** The two binomials for stage 0 and A at diagnosis under
   surveillance, with absorption probabilities mixed over the types.
3. **Stage at diagnosis.** Weighted multinomials of the stage mix in the
   studies in `data/stage_mix_targets.csv` (rows with `use = fit`: Huang S and
   NS, Hong S and NS). The model prediction comes from one call of
   `screen_cohort_due_mat()` per regime: none, consistent 6-monthly US (with
   and without AFP), the adherence-class programme, and `mixedNS`, a share
   `s = P2_MIXED_S` (0.2) of programme behaviour among non-participants. Hong
   non-surveillance is used instead of paper 1's analytic Hong term. The plausible range
   of `s` is about 0.1 to 0.4; `s = 0` is infeasible because Huang NS has
   stage-0 diagnoses while `Sym_0 = 0`.
4. **Nathani 2021 penalty.** A lognormal penalty on the mixture-mean stage-0
   sojourn, centre 16.2 months (3 volume doublings times the pooled Western TVDT),
   log-scale SD 0.35 (MODEL_NOTES N-09).

Cheng 2018 (thesis) is held out of the fit and used for validation, together
with Lim, Haq and Hui (MODEL_NOTES N-08): with it in the fit, `p_0` roughly
doubles and the mean stage-0 sojourn falls well below the Nathani centre,
while the model still misses its stage mix, so the conflict is more likely
staging practice than biology (uncertain).

### Free and fixed parameters

- Free: `p_0`..`p_D`, `Sens_0`, `Sens_A`, `Sym_A`, `Sym_B`, `Sym_C`.
- Fixed: `Sens_B = 0.84` (the profile is flat over the whole of [0, 1]; MODEL_NOTES
  N-11), `Sens_C`, `Sens_D`, `Sym_0 = 0`, `Sym_D = 1`, the growth types
  (`Pi_*`, `Theta_*`, from `growth_types()`), `Mu_bg`, `Mu_0..Mu_C = 0`, `Conf_p = 1`.
- **Ordering (MODEL_NOTES N-10).** `Sens_0 <= Sens_A <= Sens_B <= Sens_C <=
  Sens_D` and `Sym_A <= Sym_B <= Sym_C <= Sym_D = 1`. In the fit these are a
  downward ratio chain on unconstrained coordinates (`p2_z_to_par()`), for
  example `Sens_A = Sens_B * plogis(z)`. `nll_p2()` itself works on the natural
  scale. The `p_X` are not ordered.

### Estimates and intervals

`tools/fit_p2_natural_history.R` writes `data-derived/p2_nh_fit.rds` (Git LFS,
regenerable): the multi-start fit with its likelihood terms, the profiles, the
Hessian and the bootstrap draws. POINT in `data/Parameters.csv` is the
multi-start MLE (Nelder-Mead then L-BFGS-B from 16 starts). LOWER and UPPER are
the 2.5% and 97.5% percentiles of a parametric bootstrap (seed `P2_NH_SEED`,
`RESAMPLE_RNG_KIND`). Each replicate draws the Giannini medians from the fitted
mixture, Khalili's counts, and the stage-mix counts from the fitted
multinomials, and refits from the MLE. The Nathani centre is also resampled per
replicate, `exp(N(log S_hat, 0.35))` with `S_hat` the fitted sojourn; with it
fixed, every replicate is pulled to the same sojourn and the intervals are too
narrow (MODEL_NOTES N-12). The number of bootstrap draws, the convergence and
fallback counts and the start agreement are stored in the fit file and shown in
report 03.

Exceptions to the bootstrap percentile (MODEL_NOTES N-13):

- `p_D`: the stage-D median sits on an integer-month boundary, so the
  bootstrap is bimodal and one-sided; LOWER and UPPER are the profile interval
  (change in NLL of 1.92).
- `Sens_A` UPPER is the ordering bound `Sens_A <= Sens_B`.
- `p_B` UPPER is the upper parameter bound, and a few bootstrap refits lie
  within 1e-4 of it.

Identification: the smallest Hessian eigenvalue loads on `p_B`, `p_C`, `Sym_B`
and `Sym_C`, so `p_B` and `p_C` are weakly identified and have wide intervals,
and `Sens_B` is not identified at all (hence fixed; MODEL_NOTES N-11). The
stage-mix part of the likelihood depends on `s`, whose plausible range is 0.1
to 0.4.

### Rerunning

    Rscript tools/fit_growth_types.R                          # growth_types_fit.csv
    Rscript tools/fit_kappa_fixed_point.R --cores 8 [--dispersed 0] [--write]   # base kappa

    Rscript tools/fit_p2_natural_history.R --cores 8          # all stages
    Rscript tools/fit_p2_natural_history.R --stage fit|profile|bootstrap|rows
    Rscript tools/fit_p2_natural_history.R --stage rows --write-csv

    Rscript tools/fit_p2_sensitivity.R --dir <work dir> --cores 8   # nh_fit_sensitivity.csv

Options of `fit_p2_natural_history.R`: `--free`, `--exclude "dataset|group"`,
`--mixed-s`, `--B`, `--pilot`, `--out`, `--write-csv`, `--csv`, `--params-csv`,
`--growth-csv`, `--growth-variant`, `--terms`, `--nathani-centre`,
`--dispersed`. The fit stage starts from 16 points: the Parameters.csv values,
seven deterministic perturbations of them and eight points of a Halton sequence
over the unconstrained box (`p2_start_design()` in `R/fit_p2.R`).
`tools/fit_kappa_fixed_point.R` loops growth types at kappa, the fit stage (in a
temporary directory, on a temporary copy of the parameters, with the 8 starts
around the current values) and `growth_kappa_model()` until two successive kappa
differ by less than 0.005 (at most 6 rounds), prints the path, and changes
`growth_types_fit.csv` only with `--write`. The `rows` stage rebuilds
`param_rows` from the stored fit, profile and bootstrap without refitting.
A rerun with the same flags gives a byte-identical file. `--write-csv` writes
the ten fitted rows of `param_rows` into `data/Parameters.csv` (every other row
stays byte-identical); `param_rows` follows the interval convention above
(`p2_param_rows()`; MODEL_NOTES N-13). `tools/fit_p2_sensitivity.R` runs the fit
stage under other growth types (`--growth-variant`), without the sojourn
penalty (`--terms`) and with a different penalty centre (`--nathani-centre`).
`data/Parameters_nh_previous.csv` holds the natural-history rows fitted under
growth types from pooled class counts, for comparison. The paper-1-form
calibration (`tools/make_calibration_resamples.R`,
`tools/refit_calibration.R`) remains for the paper 1 comparison and the
`calibration_resamples.rds` regression tests, but does not produce the paper 2
parameters.

### Results and scripts

Run times are approximate, on 8 cores, from the last run on the development
machine. Commands run from the repository root. Fits and bootstraps are
deterministic given their seeds.

| Result | Command | Approximate run time |
|--------|---------|----------------------|
| `data/growth_types_fit.csv` | `Rscript tools/fit_growth_types.R` | 30 seconds |
| Base `kappa` (check, or `--write`) | `Rscript tools/fit_kappa_fixed_point.R --cores 8` | about 17 minutes per round |
| `data-derived/p2_nh_fit.rds`: fit | `Rscript tools/fit_p2_natural_history.R --stage fit --cores 8` | about 30 minutes |
| `data-derived/p2_nh_fit.rds`: profiles | `Rscript tools/fit_p2_natural_history.R --stage profile --cores 8` | about 1 to 1.5 hours |
| `data-derived/p2_nh_fit.rds`: bootstrap | `Rscript tools/fit_p2_natural_history.R --stage bootstrap --cores 8` | about 5.5 hours |
| `data/Parameters.csv` (ten fitted rows) | `Rscript tools/fit_p2_natural_history.R --stage rows --write-csv` | seconds |
| `data/nh_fit_sensitivity.csv` | `Rscript tools/fit_p2_sensitivity.R --dir <work dir> --cores 8` | 8 fits, about 4.5 hours |
| `data-derived/adherence_bootstrap.rds`, ledger, model comparison, sensitivity in `output/` | `Rscript papers/stochastic/run_all.R` (`--bootstrap` reruns the bootstrap) | see `run_all.R` |
| `output/validate_natural_history.csv` | `Rscript papers/stochastic/run_all.R`, or `nh_write_validation()` | 40 seconds |
| Report `00_quickstart` (HTML, PDF) | `quarto render papers/stochastic/analysis/00_quickstart.qmd --to html,pdf --output-dir papers/stochastic/output/reports` | under 1 minute |
| Report `01_adherence_report` | the same command for `01_adherence_report.qmd` (needs the outputs of `01_fit_adherence.R`) | under 1 minute |
| Report `02_growth_types` | the same command for `02_growth_types.qmd` | 1 minute |
| Report `03_validate_natural_history` | the same command for `03_validate_natural_history.qmd` | 2 minutes |
| Report `S1_bayesian_model` | the same command for `S1_bayesian_model.qmd` | under 1 minute |
| All five reports | `render_reports()` (`R/render_reports.R`, called by `run_all.R`) | 4 minutes |

## Validation

`nh_write_validation()` (`R/validate_nh.R`, called by `run_all.R`) writes
`output/validate_natural_history.csv` (git-ignored; it needs the bootstrap
draws), with a pass or flag status per comparison: stage mixes for the held-out groups
(Cheng, Lim, Haq, Hui) and in-sample, the fitted `Sym_X` against Worthington's
detection hazards, the false-positive share, the stage-0 sojourn by type, and
the exact-median refit (MODEL_NOTES N-05). The band is natural-history parameter
uncertainty only. The counts of pass, flag and information rows and every
comparison are in report `03_validate_natural_history` (MODEL_NOTES N-18).
Passing in-sample rows are not independent evidence, because those groups were
fitted. Flags are not hidden. The recurring ones:

- **The non-surveillance groups conflict.** Huang NS and Hong NS differ in how
  early they are diagnosed, so one `Sym` set cannot fit both well; both are
  flagged in-sample.
- **Cheng is badly missed** and is held out. The model predicts far more stage 0
  and far less stage D than observed. uncertain: more likely staging practice
  than biology.
- **Early-stage detection transfers poorly.** Lim S is under-predicted, while
  Haq adherent is over-predicted.
- **False positives.** The per-person probability of at least one
  false-positive US is compared with Cheng and Hui. The band is the `Spec_US`
  range at the MLE, because the share does not depend on the fitted parameters,
  so a pass is weak evidence. Hui counts any new non-HCC lesion, broader than a
  positive scan, so the model is expected to be below it (uncertain: how far).
  The literature values for specificity are per patient over years of
  follow-up, not per scan.
- **Sym_C against Worthington** is flagged, but Worthington pools C and D, so it
  is not like-for-like. The comparison is also not independent: Worthington was
  calibrated to Huang (MODEL_NOTES N-18), and the unit (per year) is inferred.
- **Exact-median refit.** Using the exact discrete order-statistic pmf
  (`median_lik = "exact"`, MODEL_NOTES N-05) moves `p_D` by more than its
  bootstrap SD; the other parameters move little.
- The pooled stage-0 sojourn is compared with Nathani's centre. The per-type
  values are context only.

The follow-up items (overdispersion in the non-surveillance groups) are listed
in `literature/recommendations.md`.

### Limitations of the fitted intervals

- The intervals of `p_0` to `p_D` are conditional on the growth types, which are
  fixed in every fit and in the bootstrap. `tools/fit_p2_sensitivity.R` refits
  under other growth types and without the sojourn penalty
  (`data/nh_fit_sensitivity.csv`, report 03; MODEL_NOTES N-14).
- The stage-0 progression and sensitivity are set mainly by the sojourn penalty
  rather than by the data (MODEL_NOTES N-09, N-14). The penalty centre is 3
  volume doublings times the pooled Western TVDT, an in-house derivation
  (inferred; Nathani 2021 reports no sojourn time). It draws on the same
  doubling-time literature as the growth types and applies neither the aetiology
  shift nor the length-bias correction.
- `p_B` and `p_C` are weakly identified, with upper limits near 1 under the
  monthly time step (uncertain; MODEL_NOTES N-11).
- Bootstrap refits start from the MLE only; refits near the `p_B` bound are not
  rerun from several starts (MODEL_NOTES N-12).
- The slow tail of the growth types rests on one study (MODEL_NOTES N-15).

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
stochastic cohort engines and are unaffected.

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
