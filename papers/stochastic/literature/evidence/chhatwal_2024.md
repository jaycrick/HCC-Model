# Chhatwal 2024 (cited ref 14; Tier 3 by plan, full card for adherence groups and incidence threshold)

## Citation
Chhatwal J, Hajjar A, Mueller PP, Nemutlu G, Kulkarni N, Peters MLB, Kanwal F. Hepatocellular carcinoma incidence threshold for surveillance in virologically cured hepatitis C individuals. Clin Gastroenterol Hepatol 2024;22:91-101.e6.

## Design and population
Markov microsimulation of HCC after DAA-induced SVR in people with advanced fibrosis or cirrhosis; compares no surveillance with biannual US + AFP until age 75 at HCC incidence 0.3-2.5 per 100 PY. Positive screen leads to MRI or CT, with outcomes negative, positive or indeterminate; indeterminate leads to the other modality and then biopsy if still indeterminate; one biopsy only. Sensitivities and specificities of screening and diagnostic tests are in Supplementary Table 2, not in the PDF.

## Data presented
- Adherence groups used in the model (p. 93-94, from a retrospective study cited as Choi et al and the approach of Mueller 2022): consistent screening (at least one US per calendar year) 22.8%; inconsistent (at least one US over the 3-year window but not annual) 52.0%; no screening in the 3-year window 25.2%.
- Threshold: surveillance is cost-effective if HCC incidence exceeds 0.7 per 100 PY at $100,000 per QALY, and 0.4 per 100 PY at $150,000 per QALY; sensitivity analysis kept the threshold mostly below 1.5 per 100 PY (abstract, p. 91-92). At 0.7 per 100 PY, surveillance yields 2,650 (cirrhosis) and 5,700 (advanced fibrosis) extra life years per 100,000.
- Model structure includes false-positive imaging results and indeterminate results and a recall loop (text p. 93).

## Parameters it informs
`adherence` (three groups map naturally onto the three latent classes: no screening 25.2% is close to Pi_Low 0.27, consistent 22.8% is lower than Pi_High 0.46), `p_HCC` threshold context, `Spec_US`/`Spec_Conf`/`Conf_delay` structure (values not available from the PDF).

## Applicability to post-SVR HCV cirrhosis in Australia
Moderate. The 3-group adherence split from a US claims/health-system study is the closest published analogue to the paper-2 latent classes, but the groups are defined by calendar-year US counts over 3 years, whereas Att_c is a monthly probability while due. Inferred comparison: the fitted classes give a high-adherence share (0.46) well above the 22.8% consistent group, partly because the definitions differ (consistent here means at least one US per year, annual not 6-monthly).

## Biases
Model-based; adherence figures come from a secondary source (Choi) that is not in the folder; test accuracy and indeterminate-result probabilities are in a supplement not available; US payer setting.

## Extracted rows
CHH24-adhc, CHH24-adhi, CHH24-adhn, CHH24-thr100, CHH24-thr150
