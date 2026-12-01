# Nathani 2021 (HCC tumour volume doubling time: systematic review and meta-analysis; new paper, added 2026-12-01)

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
  - Table errors: Saito 1998 indolent prints 6 (2.9), which should be 28.6%; Rowe 2014 has 66 lesions in Table 2 against 57 patients in Table 1.
- Table 1 (p.404, page image checked): study characteristics and study-level mean or median TVDT. HCV-predominant studies range from a 1.9-month median (Matsuhashi, HCV with alcohol) to 9.8 months (Saitoh, 93% HCV).
- Correlates (pp.403, 405, text):
  - Faster growth: HBV (3 studies, with 2 null), smaller diameter (consistent; log-type growth, fast early and slower as tumours enlarge), AFP doubling time (r 0.70-0.97), poor differentiation, proliferation indices and microvascular invasion.
  - Not associated: age, sex, Child-Pugh score.
- Funnel plot: possible publication bias; small studies report longer TVDT.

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
  - Net direction (inferred): the indolent share is probably overstated for incident HCC and the pooled TVDT probably too long, but limitation 2 means the bias is not fully one-way. A full correction that weights shares by theta (sojourn-proportional sampling) is not supported by the paper; it is a sensitivity variant only (plan NH-v1, Amendment 1).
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
- `SAN21-tvdt` is now traced to its primary source.
