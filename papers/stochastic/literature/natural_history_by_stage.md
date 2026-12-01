# Stage-dependent natural history of HCC: extracted data

Subset of `calibration_targets.csv` (160 rows) in `natural_history_by_stage.csv`, with a leading `category` column. Every row keeps its `target_id`, so it traces back to the evidence cards. Stage is BCLC unless the row says otherwise.

Excluded: test sensitivity and specificity, adherence, stage shares in surveillance-detected cases, HCC incidence (not stage-specific), cirrhosis natural history (D'Amico), and pooled all-stage figures (for example Farhang Zangneh's symptomatic probability of 0.6 per year, Llovet 1999 overall, and the Sangiovanni and Rich pooled doubling times).

## 1. Untreated or best-supportive-care survival (26 rows)
| Source | 0 | A | B | C | D | Note |
|---|---|---|---|---|---|---|
| Giannini 2015, median OS (months) | 38 | 25 | 10 | 7 | 6 | n = 12/101/139/138/210; model uses m_D = 4 (H1) |
| Giannini 2015, BSC-only median | - | 25 | 10 | 7 | 6 | tamoxifen subgroup: A 23, B 13, C 7, D 5 |
| Lee 2019 suppl., BSC 5-y OS | (n = 10, unusable) | 0.226 | 0.101 | 0.049 | 0.009 | selected as unfit for treatment |
| Llovet 1999, median (months) | prognostic 0: 40 | | | prognostic I: 5.4 | | not BCLC |
| Uyei 2019, annual excess mortality | early 0.41 | | | late 0.67 | | model input |
| Hui 2023, BCLC D prognosis | | | | | 3-6 mo | |

## 2. Progression and tumour growth (11 rows)
- Bruix 2014: doubling time of very early HCC (<2 cm) may exceed 10-20 months.
- Rich 2020: median TDT for T1 (<2 cm) is 182 days (IQR 73-495). By diameter, 1-2 / 2-5 / >5 cm gives 6.1 / 7.2 / 13.6 months. Small tumours do not grow more slowly.
- Nathani 2021 (meta-analysis, 20 studies): pooled TVDT 4.59 months (3.87-5.31), USA and Europe 5.4 (4.0-6.9); 35% rapid, 27% intermediate, 38% indolent. Implied times, inferred from exponential growth: 1 to 2 cm about 13.8 months (USA/Europe 16.2) and 2 to 5 cm about 18.2 months (21.4). The model's 1/p_0 = 12.5 and 1/p_A = 18.0 months.
- Worthington 2025 (Policy1-Liver) progression hazards, per year (unit inferred): 0/A 0.2049, B 1.0259.

## 3. Symptomatic presentation: stage without surveillance and detection hazards (46 rows)
| Source | 0 | A | B | C | D |
|---|---|---|---|---|---|
| Huang 2018, Perth, non-surveillance (n = 142) | 0.06 | 0.41 | 0.24 | 0.18 | 0.11 |
| Haq 2021, Scotland, never enrolled (n = 591) | 0.132 (0/A) | | 0.217 | 0.396 | 0.255 |
| Haq 2021, enrolled but lapsed | 0.163 (0/A) | | 0.337 | 0.304 | 0.196 |
| Hong 2018, Melbourne, non-surveillance (n = 156 staged of 158) | A/B 52 | | | C/D 104 | |
| Hong 2016, Melbourne, all incident cases | - | 0.26 | 0.22 | 0.36 | 0.15 |
| Lim 2025, no surveillance | 0.382 (0/A) | | | | |
| Singal 2019, incidental or symptom-detected | 0.308 (0/A) | | | | |
| Worthington 2025 target (from Huang) | 0.47 (0/A) | | 0.24 | 0.29 (C/D) | |
| Nguyen 2023, status quo (model output) | 0.096 (0/A) | | 0.237 | 0.50 | 0.167 |

Worthington 2025 clinical-detection hazards, per year (unit inferred): 0/A 0.2091, B 1.1727, C/D 1.4887. These are the only published stage-specific detection rates in the set. Converted to monthly rates for comparison: 0.017, 0.093 and 0.117, against the model's Sym_A 0.0102, Sym_B 0.0813, Sym_C 0.319 and Sym_D 1. Row WOR25-progCD is the same 1.4887 value. The main table labels it as progression, but the appendix shows it is a detection hazard.

The no-surveillance stage mix disagrees a lot between sources (0/A share from 0.13 in Haq to 0.47 in Huang). Hui 2025 (price) uses the Haq figures.

## 4. Treated survival by stage: context only (77 rows)
These are not natural history. They come into play for the treatment benefit and L_X:
- Lee 2019 all-treatment KM at 1, 3 and 5 years, plus the model's L_X values (12.5 / 3.6 / 1.7 / 0.25 / 0 years) and restricted means.
- Lee 2019 supplement: surgery and ablation 5-y OS, treated-minus-BSC differences, lifetime means.
- Adhoute 2017 medians: A 43, B 19, C 8, D 2 months.
- Haq 2021: 5-y OS and curative-therapy share.
- Worthington 2025: 5-y OS of 0.477 (0/A/B) and 0.206 (C/D), and the survival HRs.
- Huang 2018: early vs advanced medians of 54.5 and 18.8 months.
- Hui 2023 BCLC prognosis bounds, and EASL 2025 treatment outcomes.

## Gaps
- No stage-specific sojourn or dwell times are measured directly. Progression is identified only by calibration (Worthington 2025, this model) or indirectly by doubling time (Nathani 2021 growth-based times for 0 and A agree with p_0 and p_A, inferred).
- Untreated survival for BCLC 0 rests on 12 patients (Giannini). The Lee BSC group for stage 0 has 10.
- Stage D median: the paper reports 6 months but the model uses 4 (H1, open).
