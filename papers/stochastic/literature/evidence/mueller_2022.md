# Mueller 2022 (cited ref 13; Tier 3 by plan, full card for incidence and model structure)

## Citation
Mueller PP, Chen Q, Ayer T, Nemutlu GS, Hajjar A, Bethea ED, Peters MLB, Lee BP, Janjua NZ, Kanwal F, Chhatwal J. Duration and cost-effectiveness of hepatocellular carcinoma surveillance in hepatitis C patients after viral eradication. J Hepatol 2022;77:55-62.

## Design and population
Individual-level microsimulation (monthly steps, 200 million virtual patients), US payer perspective, patients with F3 or F4 fibrosis after DAA-induced SVR, biannual US + AFP with varying start and stop ages (start 40-70, base 50). Positive screens go to a single contrast MRI for confirmation. Imperfect real-world adherence is modelled (Supplement S2, not in the PDF). Parameters in Supplement Table S1, which is not in the folder PDF.

## Data presented
- Post-SVR HCC incidence: compensated cirrhosis 1.95 per 100 person-years (weighted average of 6 studies, Supplement S1); F3 0.58 per 100 person-years (graphical abstract and p. 4).
- Results: surveillance is cost-effective at $150,000 per QALY up to about age 70 in cirrhosis (base case; 1.95/100PY; adds 77 QALYs and detects 130 more very-early/early HCC per 1,000), and up to age 60 in F3 (0.58/100PY; adds 23 QALYs, 24 more early HCC per 1,000).
- The text states that sensitivity, specificity and adherence inputs sit in Supplementary Tables S1 and S2; they are not reproduced in the main PDF, so no Spec_US or adherence number is extracted from this paper.

## Parameters it informs
`p_HCC` (1.95 per 100PY in compensated cirrhosis after SVR; compare the model's 2.2%/yr), context for `adherence` and `Spec_Conf` (single MRI confirmation assumed).

## Applicability to post-SVR HCV cirrhosis in Australia
Moderate to high for p_HCC (a pooled average of 6 post-SVR cirrhosis cohorts, directly relevant, though mostly US/European DAA cohorts). The single-MRI confirmation step is the same structure as the proposed Conf step with one test.

## Biases
Model-based; the only extractable calibration numbers are the incidences; test accuracy and adherence inputs are in a supplement not available here (uncertain whether they match Chhatwal 2024); US setting with $150,000 per QALY threshold.

## Extracted rows
MUE22-pcirr, MUE22-pf3
