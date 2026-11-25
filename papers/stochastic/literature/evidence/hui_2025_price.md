# Hui 2025 (biomarker price threshold analysis; new paper)

## Citation
Hui S, Irving A, Le S, Dev A, Bell S. Price threshold analysis of biomarker surveillance for hepatocellular carcinoma in Australia. Hepatoma Res 2025;11:23.

## Design and population
Treeage Markov model (6-month cycle, start age 40, 30 years, 5% discounting, WTP A$50,000/QALY) of no surveillance vs US + AFP vs GAAD biomarker surveillance in people with cirrhosis. Base case: annual HCC incidence 2%, adherence 70% for both strategies. Includes non-HCC lesion work-up costs and competing risks (decompensation, background mortality). The parameter tables are in Supplementary Tables 1-5, obtained separately and summarised in the Appendix section below.

## Data presented
Main text only: Table 1 (US-AFP vs none: cost A$48,979 vs 50,894, QALY 5.55 vs 5.59, ICER A$43,397), Table 2 (biomarker vs US-AFP, threshold A$455; dominant under A$310), Fig 4 tornado ranges (incidence 0.1-5%, adherence 0.5-0.95, GAAD sensitivity early 0.63-0.795, all stages 0.808-0.891, specificity 0.875-0.92). Discussion: adherence 52% pooled, 39% retrospective, over 80% in Australian tertiary services, tenfold rise in US surveillance demand 2013-2023 (cited).

## Parameters it informs
`p_HCC` (assumed 2%/y, no source in the main text; model value 2.2%), `adherence` (70% assumed), biomarker accuracy (other). US-AFP sensitivity and specificity (Tzartzeva) and the recall work-up shares are in the supplement; see the Appendix section.

## Applicability to post-SVR HCV cirrhosis in Australia
Context only. Parameter provenance is not visible. It cites Nguyen 2023 for model comparability and takes its adherence anchors from Zhao 2018 and Low 2021 (not in folder). The supplement confirms US-AFP performance is Tzartzeva 2018, the same primary as ours.

## Biases
Assumed incidence and adherence; GAAD from a phase 3 study; the supplement shows the US-AFP values are Tzartzeva's and the stage mix without screening is the Haq 2021 UK never-enrolled group.

## Appendix / supplement (Supplementary Tables 1-5 and Figures 1-3; PDF text read directly)
Supplementary Figures 1-3 are image-only decision-tree diagrams (no numbers; they show that false-positive lesions get their own work-up branch with cost and utility, and that missed HCC and non-attenders have separate stage-assignment branches). Tables 1-3 hold clinical inputs; 4-5 hold costs and utilities.

| Input (table) | Value | Range | Source named | Gap |
|---|---|---|---|---|
| Annual HCC incidence, compensated cirrhosis (T1) | 0.02 | 0.001-0.05 | Hui 2024; Nguyen 2023 | G-8 (constant) |
| Compensated cirrhosis to death; to decompensation; decompensated to death (T1) | 0.02; 0.059; 0.194 | none | D'Amico 2006; Fleming 2010; D'Amico 2006 (unit not printed; 6-month cycles) | G-7 |
| Stage if HCC missed at a screen: B / C / D (T1) | 0.6 / 0.3 / 0.1 | none | assumption (6-month doubling time) | G-4 context |
| Missed by non-attendance, found at next cycle: B / C (T1) | 0.5 / 0.5 | none | assumption; Singal | - |
| Missed by non-attendance, found at following cycle (symptomatic): B / C / D (T1) | 0.2 / 0.4 / 0.4 | none | assumption | G-2 context |
| Treatment mixes by stage (T2): 0/A ablation 0.347, surgery complement, TACE 0.193, transplant 0.029; B TACE 0.789; C systemic 0.625 | as listed | none | Nguyen 2023; Sim 2023 | G-3 context |
| Post-treatment death per cycle (T2): ablation 0.02, surgery 0.005, TACE A 0.0415, TACE B 0.09, transplant 0.035 | as listed | none | Abdelmalak 2023; Roberts 2018; Mishra 2021; ANZLITR | G-3 |
| Best supportive care to death (T2) | 0.566 and 0.434 (listed twice) | none | Giannini 2015 | G-3, G-4 (unclear) |
| US-AFP adherence; GAAD adherence (T3) | 0.70; 0.70 | 0.50-0.95 | Hui 2023 telehealth; Low 2021; Allard 2017 / assumption | G-11 |
| Stage at detection with no screening: 0/A, B, C, D (T3) | 13.2, 21.7, 39.6, 25.5% | none | Hong 2018; Haq 2021 (equal to the Haq never-enrolled group) | G-6 |
| GAAD sensitivity early, all, specificity (T3) | 0.718, 0.853, 0.90 | 0.63-0.795; 0.808-0.891; 0.875-0.92 | Piratvisuth 2023 | other |
| US-AFP sensitivity early, all, specificity (T3) | 0.63, 0.97, 0.84 | none | Tzartzeva 2018 | G-1, G-9 |
| Annual HCC detection with no screening (T3) | 80% of annual incidence | none | Farhang Zangneh 2019 | G-2 |
| False-positive lesion work-up (T4) | all CT, 50% MRI; cost A$811 | none | Hui 2024 dataset | G-10 |
| HCC diagnosis work-up (T4) | all CT, 50% MRI, 5% biopsy; cost A$838.92 | none | Hui 2024 dataset | G-10 |
| Utility during false-positive lesion, cirrhosis (T5) | 0.78 (same as cirrhosis, no disutility) | none | Parikh 2020 | - |

Key readings:
- **Stage without screening (G-6):** the Hui model uses the Haq 2021 never-enrolled UK stage mix (13/22/40/26%), not Huang's Australian 47/24/29. Two Australian economic models therefore use opposing stage mixes for the same state, which shows the spread of evidence (0/A 13% to 47%) behind our Sym calibration.
- **Work-up pathway (G-10):** every positive US gets CT, half need MRI, and 5% of confirmed HCC need biopsy (from the Hui 2024 Melbourne dataset). This describes a sequential work-up that ends in a diagnosis for nearly all true HCC, so Sens_Conf_X = 1 is reasonable as an end-to-end value if the delay is modelled (Conf_delay). No time values are given.
- **Specificity (G-9):** no value printed for US; the model handles false positives as a recall branch whose rate follows from US-AFP specificity 0.84, Tzartzeva again. No new evidence.
- **Competing mortality (G-7):** 0.02 (D'Amico), unit not printed; Nguyen uses the same figure per 6 months, so about 4% per year (inferred); Fleming 0.059 for decompensation.
- **Symptomatic detection (G-2):** 80% of incident HCC detected per year without screening is a flat clinical-detection rate across stages (about 0.126 per month, inferred); our FAR19-sym card lists 60% per year (range 10-75%) for the same citation, so one of the two is mis-attributed or mis-read (uncertain).
- **Adherence (G-11):** 0.70 is an assumption anchored on Hui 2023 telehealth, Low 2021 and a general-practice recall study; it is a static proportion, not a time-pattern.
- **Double counting:** Tzartzeva (US-AFP), D'Amico (mortality), Giannini (BSC death), Haq and Hong (stage), Farhang Zangneh (detection) are all sources we already use or have cards for.

## Extracted rows
HUI25P-inc, -adh, -gaadEarly, -gaadAll, -gaadSpec, -icer, -usdemand.
Appendix rows: HUI25PS-nos-0A, -nos-B, -nos-C, -nos-D, -missB, -missC, -missD, -nonattB, -nonattSymB, -detNoScr, -deathComp, -compDecomp, -deathDecomp, -bscDeath, -bscDeath2, -ablDeath, -tace, -ltx, -mriFP, -mriDx, -bx, -fpUtil.

Gaps addressed: G-11 (adherence 0.70 assumed, anchors Hui 2023, Low 2021), G-12 (context: p_HCC range 0.1-5%), G-6 (no-screening stage mix equals Haq 2021 never-enrolled group), G-7 (competing-death inputs, unit unclear), G-10 (work-up shares: CT for all, MRI 50%, biopsy 5%), G-2 (detection 80% per year, attribution uncertain), G-3 (BSC and post-treatment death per cycle, partial).
