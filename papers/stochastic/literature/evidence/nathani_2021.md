# Nathani 2021 (HCC tumour volume doubling time: systematic review and meta-analysis)

## Citation
Nathani P, Gopal P, Rich N, Yopp A, Yokoo T, John B, Marrero J, Parikh N, Singal AG. Hepatocellular carcinoma tumour volume doubling time: a systematic review and meta-analysis. Gut 2021;70:401-407 (online first 12 May 2020). doi:10.1136/gutjnl-2020-321040. This is the primary source of Sangiovanni 2021's pooled 4.6 months (`SAN21-tvdt`) and includes the Rich 2020 cohorts (`RIC20-*`).

## Design and population
Systematic review of Medline and EMBASE to 1 December 2019, plus meeting abstracts 2010-2018.
- Included cohorts reporting tumour volume doubling time (TVDT) or growth patterns without intervening treatment: 20 studies with TVDT or growth-pattern estimates (1,334 patients, 1,374 lesions), plus 5 with correlates only (1,572 patients in total).
- Most studies are small (median 28 patients), retrospective (16 of 20) and Asian (15 of 20). Pre-2000 studies mostly used US; later ones used CT or MRI.
- TVDT was computed with Schwartz's formula where needed and pooled with a random-effects model. Growth patterns were defined a priori: rapid under 3 months, intermediate 3-9, indolent over 9.

## Data presented
- Fig 2 forest plot (p.405, page image checked): pooled TVDT 4.59 months (3.87-5.31), I2 94%; study means range from 2.2 to 11.3 months.
  - The abstract gives 3.9-5.3 and the Results 3.9-5.4.
  - Rich 2019 primary cohort 7.53 (6.70-8.36), validation 4.46.
- Subgroups (p.403):
  - Asia 4.1 (3.4-4.8) vs USA and Europe 5.4 (4.0-6.9). The abstract says 5.8 for USA and Europe, an internal inconsistency.
  - US 4.7 (3.7-5.7) vs CT/MRI 4.6 (3.5-5.5).
  - Before 2000: 5.2 (4.0-6.5) vs after: 4.1 (3.2-5.1).
  - Under 50 patients: 4.8 (3.9-5.7) vs over 50: 4.3 (3.0-5.6).
- Table 2 (p.405, page image checked): growth patterns in 1,196 lesions: rapid 418 (35.0%), intermediate 328 (27.4%), indolent 450 (37.6%). Rapid growth is more common in Asian studies (43.8% vs 25.5%, p < 0.001).
  - Four studies used their own cut-offs and have no intermediate group.
  - Table errors: Saito 1998 indolent prints 6 (2.9), which should be 28.6%; Rowe 2014 has 66 lesions in Table 2 against 57 patients in Table 1. Further misprints and the per-study rows are in the section below.
- Table 1 (p.404, page image checked): study characteristics and study-level mean or median TVDT. HCV-predominant studies range from a 1.9-month median (Matsuhashi, HCV with alcohol) to 9.8 months (Saitoh, 93% HCV).
- Correlates (pp.403, 405, text):
  - Faster growth: HBV (3 studies, with 2 null), smaller diameter (consistent; log-type growth, fast early and slower as tumours enlarge), AFP doubling time (r 0.70-0.97), poor differentiation, proliferation indices and microvascular invasion.
  - Not associated: age, sex, Child-Pugh score.
- Funnel plot: possible publication bias; small studies report longer TVDT.

## Per-study data used by the growth-type fit
`data/tvdt_studies.csv` holds one row per cohort. The 19 Nathani rows below are transcribed from Table 1 (p.404) and Table 2 (p.405); the Rich rows are in `rich_2020.md`. Cut-offs and medians are in months, `n` are the band counts from the fastest band, mean and SD are as printed, HCV and HBV are percent of patients (blank where Table 1 gives no figure).

| Study | Cut-offs | Band counts | Median | Mean | SD | HCV | HBV |
|---|---|---|---|---|---|---|---|
| ebara_1986 | 3 / 9 | 9 / 5 / 8 | 5.6 | 6.5 | 5.7 |  | 14 |
| sheu_1985 | 3 / 9 | 10 / 17 / 4 | 3.7 | 4.5 | 3.1 |  | 86 |
| okazaki_1989 | 3 / 9 | 10 / 4 / 1 | 2.3 | 3.4 | 2.5 |  | 13 |
| yoshino_1983 | 3 / 9 | 7 / 7 / 2 |  | 3.9 | 3.2 |  |  |
| barbara_1992 | 3 / 9 | 8 / 20 / 11 | 5.6 | 6.7 | 4.3 |  | 28 |
| matsuhashi_1996_alcohol | 3 / 9 | 14 / 7 / 0 | 1.9 | 2.6 | 1.5441 | 100 |  |
| matsuhashi_1996_hcv | 3 / 9 | 2 / 12 / 0 |  | 4.7 | 2 | 100 |  |
| trere_1995 | 3 / 9 | 2 / 7 / 11 | 8 | 11.1 |  |  |  |
| saitoh_1995 | 3 / 9 | 1 / 4 / 16 | 9.8 | 10.2 | 5 | 93 |  |
| sadek_1995 | 3 / 9 | 4 / 2 / 0 | 2 | 2.2 | 1.2 | 20 | 40 |
| saito_1998 | 3 / 9 | 1 / 14 / 6 | 4.7 | 6.8 | 5.3 | 91 |  |
| kubota_2003 | 3 / 9 | 12 / 9 / 1 | 2.7 | 3.8 | 3.4 | 69 |  |
| nakajima_2002 | 3 / 9 | 21 / 12 / 1 | 2.5 | 3 | 2.2 | 94 |  |
| taouli_2005 | 3 / 9 | 4 / 8 / 4 | 4.4 | 6.2 | 5.3 | 27 | 27 |
| cucchetti_2005 | 3 / 9 | 34 / 25 / 3 |  |  |  | 65 |  |
| woo_2010 | 3 / 9 | 1 / 4 / 0 | 3.6 | 3.3 | 1 |  | 100 |
| villa_2016 | 1.7577 / 2.7105 / 3.6304 | 19 / 20 / 20 / 19 | 2.7269 | 3.5 | 3 | 56 |  |
| rowe_2014 |  | 39 / 27 |  | 5 |  | 50 |  |
| kim_2017 | 2 | 110 / 159 | 2.4 |  |  |  | 73 |

- Cut-offs: 3 and 9 months for 16 rows. Study-specific cut-offs apply to four studies:
  - Villa: four bands at 1.7577, 2.7105 and 3.6304 months (53.5, 82.5 and 110.5 days), counts 19/20/20/19, median 83 days (2.7269 months). Table 2 uses the first cut only.
  - Kim: two bands at 2 months (110 and 159 lesions).
  - Rowe: two bands (39 and 27) at a specific growth rate of 1%; the unit is not stated in Table 1 and the primary paper was not found, so the cut-off in months is unknown (uncertain). The row is kept but not fitted. Table 1 prints the HCV share as ">50%".
  - Rich 2020: the verification cohorts use cut-offs at 90 and 365 days (see `rich_2020.md`).
- Table 1 prints Ebara's mean and SD garbled ("6.5±5.730.9123"); 6.5 and 5.7 are used (uncertain, see the primary-paper check below).
- Rows are split where Table 1 reports two groups: Matsuhashi (alcohol; HCV).

### Table errors and labels
- Saito 1998: Table 2 prints the indolent count 6 as 2.9%; 6 of 21 is 28.6%. The count is used.
- Cucchetti 2005: the Table 2 percentages use two denominators. The counts 34/25/3 (n = 62) are used.
- Villa is labelled 2014 in Table 2; the paper was published in 2016.
- Trere: the paper is 1996 (J Hepatol 1996;24:60-5); Table 1 labels it 1995. The spread printed with the mean (2.2) is a standard error, not an SD. The SD is not used.
- Ebara and Matsuhashi: the SDs are garbled in Table 1 (see the checks below).
- Rowe 2014: 66 lesions in Table 2 against 57 patients in Table 1.

### Checks against the primary papers
- Villa 2016 (abstract; Gut 2016;65:861-9): n = 78. Quartile bands <=53 days 19, 54-82 days 20, 83-110 days 20, >=111 days 19. Range 30-621 days, mean 107 +/- 91 days, median 83 days.
- Matsuhashi 1996 (full text; Intern Med 1996;35:443-8): alcohol group n = 21, 78 +/- 47 days (range 22-171); non-alcohol group n = 14, 142 +/- 60 days (range 53-262). The row assignment in the data file is confirmed. Table 2 of the paper lists the 21 alcohol-group values; 14 are below 3 months, matching the 14/7/0 split.
- Saito 1998 (abstract): n = 21, 207.5 +/- 162.6 days (6.8 +/- 5.3 months). The 6 of 21 indolent count stands.
- Ebara 1986 (abstract): n = 22, 6.5 +/- 5.7 months. The SD 5.7 is confirmed.
- Trere 1996 (abstract): n = 20. Group means 6.31 +/- 2.68 and 15.92 +/- 3.03 months, printed with standard errors. inferred: the SD behind Nathani's 11.1 +/- 2.2 is about 2.2 x sqrt(20) = 9.8 months.
- Cucchetti 2005 (abstract): n = 62; only a 100-day cut is mentioned, without counts. Nathani's counts sum to 62.

### Pooled shares
- Nathani applies no length-bias or selection correction: the pooled 418/328/450 (35.0/27.4/37.6%) are crude sums of the study counts.
- The pooled 418/328/450 mix three-band studies with two-band studies (Kim and Rowe have a single cut-off and no intermediate count), so the intermediate share is understated. They are counts of 1,196 lesions in 22 rows.

## Parameters it informs
- `p_0`, `p_A` (plausibility check, inferred): assume exponential growth with the pooled TVDT, stage 0 entered at about 1 cm diameter, and A entered at 2 cm and left at about 5 cm (single nodule).
  - Times: 1 to 2 cm is a volume x8, 3 doublings, about 13.8 months. 2 to 5 cm is a volume x15.6, 4.0 doublings, about 18.2 months.
  - The model's mean stage times 1/p are 12.5 months (`p_0` 0.0799) and 18.0 months (`p_A` 0.0554), so the two agree closely.
  - With the USA and Europe TVDT of 5.4 months, the times are 16.2 and 21.4 months. With the HCV-dominant Rich primary cohort (7.5 months), 22.6 and 29.9.
  - Caveats: BCLC stages are not only size (A also covers up to 3 nodules of 3 cm or less; B is multinodular), growth slows with size, and the 1 cm detection threshold is an assumption.
- Tumour heterogeneity (the M4 slow/fast mixture, π and θ):
  - Pooled shares are 35% rapid, 27% intermediate and 38% indolent. A two-type mixture would put the slow share at about 0.38-0.65, depending on where intermediate goes (inferred).
  - The rapid and indolent cut-offs (under 3 vs over 9 months) imply a speed ratio θ of at least 3 between the types (inferred).
  - The studies treat TVDT as a constant per tumour; the paper notes it may change over time. They give no direct test of whether the tumour type persists across stages (the ρ question).
- Selection bias, not quantified (Study quality, p.403):
  - Limitation 1: the studies include untreated patients who had repeat imaging, and aggressive tumours are less likely to stay stable long enough to be imaged twice. This is selection by treatment, not length bias in the screening sense (sampling in proportion to sojourn).
  - Limitation 2: some older studies excluded tumours with prolonged stability, which biases the other way. Neither the number of studies nor the size of the effect is reported.
  - The paper makes no adjustment or sensitivity analysis for either; the Newcastle-Ottawa quality scores are not used in pooling. "Length-time bias" appears only in the Discussion, about surveillance-benefit studies that assumed a TVDT of 70-90 days.
  - Net direction (inferred): the indolent share is probably overstated for incident HCC and the pooled TVDT probably too long, but limitation 2 means the bias is not fully one-way. A full correction that weights shares by theta (sojourn-proportional sampling) is not supported by the paper; it is a sensitivity variant only, expressed as the exponent kappa in `growth_types_fit.csv`.
- Surveillance interval context: the authors note that 6-monthly surveillance rested on older TVDT figures of 70-120 days; the pooled 4.6 months is longer.

## Applicability to post-SVR HCV cirrhosis in Australia
Moderate as a prior on growth, low as a direct target.
- Mostly Asian, HBV-dominant, older US-based studies.
- Western studies grow more slowly (5.4 months), and the largest HCV cohort (Rich primary, 68% HCV) has a median of 7.5 months.
- No post-SVR data; the authors say applicability to HCV after SVR is unknown.
- The pooled figure is a mean of study means, not of tumours, and different studies report means or medians.

## Biases
- Selection towards untreated, stable patients (indolent over-represented), partly offset by older studies excluding stable tumours; not quantified by the authors.
- One-dimensional measurement assuming spherical tumours; single readers; US in older studies.
- Constant TVDT assumed.
- I2 94%, possible publication bias and small studies.
- Pooling mixes means and medians.
- Internal inconsistencies: the USA and Europe subgroup is 5.4 in the Results vs 5.8 in the abstract; the pooled CI upper limit is 5.3, 5.4 or 5.31 in different places; the Table 2 errors above.

## Extracted rows
NAT21-nStudies, -tvdt, -i2, -range, -asia, -west, -us, -ctmri, -pre2000, -post2000, -small, -large, -rapid, -inter, -indolent, -rapidAsia, -rapidWest, -sojourn0, -sojournA, -sojourn0West, -sojournAWest.

Gaps addressed:
- G-4 (sojourn-time data, partial and indirect): growth-based times for stages 0 and A agree with the calibrated p_0 and p_A (inferred).
- Heterogeneity evidence for the mixture extension (π, θ).
- `SAN21-tvdt` is traced to its primary source.
