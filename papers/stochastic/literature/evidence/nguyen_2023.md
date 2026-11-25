# Nguyen 2023 (Australian consensus-guideline cost-effectiveness microsimulation; new paper)

## Citation
Nguyen ALT, Si L, Lubel JS, Shackel N, Yee KC, Wilson M, Bradshaw J, Hardy K, Palmer AJ, Blizzard CL, de Graaff B. Hepatocellular carcinoma surveillance based on the Australian Consensus Guidelines: a health economic modelling study. BMC Health Serv Res 2023;23:378.

## Design and population
Individual-level microsimulation in 6-month cycles, lifetime; baseline cohort of 10,000 with 15% non-cirrhotic HBV, 75% compensated and 10% decompensated cirrhosis; no formal surveillance vs biannual US vs US + AFP at real-world or full adherence; 12 age ranges; obesity scenario. Appendix A (transition probabilities, adherence) was obtained separately and is summarised in the Appendix section below.

## Data presented
Table 1: % of HCC diagnosed early 8.1-8.7% (status quo), 21.5-22.9% (US real-world adherence), 25.1-26.8% (US+AFP real-world), 48.6-49.4% (US full), 61.8-62.1% (US+AFP full); ICERs below A$40,000 for US+AFP, US extendedly dominated. Methods: US early detection input 0.491 (ref 15), US+AFP 0.618, obesity 0.210; CT 90%, MRI 10% for confirmation; 10% indeterminate leading to biopsy; malignant masses under 10 mm are re-detected at the next 6-month cycle; 15% of HCC non-cirrhotic before diagnosis.

## Parameters it informs
`Sens_X` (early-stage share at full adherence, same Melbourne study as ref 15; early detection rates), `adherence` (implied real-world adherence about 0.33 from output ratios, inferred), `Spec_Conf` and `Conf_delay` (pathway assumptions by expert opinion, not data).

## Applicability to post-SVR HCV cirrhosis in Australia
Low to moderate. Australian but includes non-cirrhotic HBV and decompensated patients; status-quo early share (8%) is far below Hong 2018 and Worthington (47%), so stage inputs are not comparable; parameters not visible.

## Biases
Real-world adherence taken from a US study of Asian Americans with HBV; assumptions by expert opinion; the 0.491 US early-stage detection rate is attributed to ref 15 but could not be reconciled with Hong 2018 counts (inferred source); the appendix now clarifies the stage inputs: they are Hong 2018 proportions, not an independent estimate.

## Appendix / supplement (Appendix A-G, read from a text conversion of the docx)
Tables A1-A10 (inputs), Appendix B-D (age distribution, results, sensitivity), Appendix E (validation), Appendix F (CHEERS), Appendix G (references). Ranges are used for sensitivity analysis; probabilistic distributions are Beta (probabilities) or Gamma (costs).

| Input (table) | Base value | Range | Distribution | Source named | Gap |
|---|---|---|---|---|---|
| Stage 0/A, B, C, D share, no surveillance (A1) | 0.096, 0.237, 0.500, 0.167 | 0.010-0.300; complement; 0.300-0.650; 0.010-0.300 | Beta | Hong 2018 | G-6, G-13 |
| Stage shares, 6-monthly US (A1) | 0.491, 0.191, 0.182, 0.136 | 0.344-0.638; -; 0.09-0.36; 0.03-0.30 | Beta | Hong 2018 | G-1 |
| Stage shares, US + AFP (A1) | 0.618, 0.191, 0.129, 0.062 | 0.402-0.803; -; 0.05-0.29; 0.012-0.25 | Beta | van Meer 2015 | - |
| Asymptomatic mass becomes symptomatic, per 6 months (A1) | 0.368 | 0.276-0.459 | Beta | Farhang Zangneh 2019 | G-2 |
| US specificity; US + AFP specificity (A1) | 0.910; 0.840 | 0.865-0.955; 0.756-0.924 | Beta | Tzartzeva 2018 | G-9 |
| Mass larger than 10 mm (A1) | 0.93 | 0.80-0.98 | Beta | assumption/cited | G-10 |
| Masses in cirrhosis: benign / HCC / other malignancy (A1) | 0.167 / 0.700 / 0.133 | 0.117-0.217 / 0.650-0.750 | Beta | Iavarone 2019 | G-9, G-10 |
| CT / MRI for diagnosis; indeterminate to biopsy (A1) | 0.90 / 0.10; 0.10 | 0.80-0.95; 0.05-0.15 | not varied (assumption) | expert assumption | G-10 |
| Death: compensated cirrhosis; decompensated; HCC on best supportive care, per 6 months (A1) | 0.020; 0.095; 0.338 | 0.005-0.050; 0.045-0.150; 0.270-0.406 | Beta | Goossens 2017; D'Amico 2006; Cabibbo 2010 | G-7, G-3 |
| Compensated cirrhosis to decompensated; to liver mass, per 6 months (A1) | 0.0304; 0.0156 | 0.015-0.046; 0.008-0.023 | Beta | D'Amico 2006; Fattovich 2008 | G-8 |
| Adherence retained at 1, 2, 5, 10 y (A1) | 0.672, 0.470, 0.400, 0.239 | none | none | Sarkar 2012 (HBV, US) | G-11 |
| Treatment mix by BCLC stage, recurrence, transplant survival tables (A5-A9) | e.g. resection 0.422 in 0/A | triangular | Triangular | Yen 2021, Tsilimigras 2020, ANZLITR, Hung 2011 | G-3 context |
| External validation (E2): 5-y HCC survival 0.209 vs predicted 0.203; compensated cirrhosis 1-y survival 0.873 observed vs 0.950 predicted | - | - | - | AIHW; Fleming 2012 | G-3, G-7 |

Key readings:
- **The status-quo and US stage shares are Hong 2018, the same primary as our Sym_A calibration.** A+B without surveillance is 0.096 + 0.237 = 0.333 = 52/156 and C + D = 0.667 = 104/156; under US, A+B = 0.682 = 75/110 (inferred arithmetic). So another published model read Hong's text counts as 52/156 and 75/110, supporting the text-basis pair in audit H2 over our 52/158 (a different reading of the same paper, not independent evidence). The 0.096 for stage 0/A alone is their own split of the A/B block.
- **Symptomatic rate (G-2):** the only stage-free 0.368 per 6 months (0.60 per year) is Farhang Zangneh, our FAR19-sym; monthly 0.0736 is 7 times our Sym_A, but it applies to any asymptomatic mass of any stage (and the Worthington appendix gives lower early-stage rates). Not independent.
- **US specificity** 0.91 (0.865-0.955) is Tzartzeva again (our TZA18-specProsp family); the benign share of masses in cirrhosis (16.7%, 0.117-0.217) is a per-mass figure from lesions outside regular surveillance (BIAS NOTE) and is only indirect evidence for the share of recalls that clear.
- **Competing mortality:** 0.020 per 6 months (about 4.0% per year, inferred), consistent with Worthington's 1-year target of 3.97% and about 4 times Hui 2024's inferred non-HCC rate; the external validation shows the model underpredicts observed mortality in incident cirrhosis (1-y survival 0.95 predicted vs 0.873 observed).
- **HCC incidence** in compensated cirrhosis is a constant hazard: 0.0156 mass per 6 months times HCC share 0.70 gives about 2.2% per year, matching the observed 2.2/100 PY used for validation (Fattovich 2008, predicted 2.509). No time dependence (G-8 unchanged).
- **Adherence:** a retention curve (67% at 1 y, 47% at 2 y, 40% at 5 y, 24% at 10 y) from a US HBV cohort, used as an assumption; it is an empirical decay of ever-adherent patients and a different construct from our monthly attendance hazard. inferred: the implied real-world adherence in the main text (0.33) is of the same order as these retention values averaged over the first decade (uncertain; not checked arithmetically).
- **L_X:** only the untreated HCC death probability (0.338 per 6 months; exponential mean about 14.5 months, inferred, all stages pooled) and treatment mixes by stage; no stage-specific survival gain.
- **Double counting:** Hong 2018 (stage), Tzartzeva 2018 (spec), Farhang Zangneh 2019 (symptomatic), D'Amico 2006 (mortality) are all inputs we already use or cite.

## Extracted rows
NGU23-earlySQ, -earlyUSreal, -earlyUSfull, -earlyAFPreal, -adhImp, -obUS, -ct, -indet, -small, -nocirr, -early26.
Appendix rows: NGU23A-sq0A, -sqB, -sqC, -sqD, -us0A, -usB, -usC, -usD, -afp0A, -sym, -mass10, -benign, -spUS, -spAFP, -deathComp, -deathDecomp, -deathBSC, -compDecomp, -compMass, -adh1y, -adh2y, -adh5y, -adh10y, -valSurv1y, -valHCC5y.

Gaps addressed: G-10 (pathway assumptions only; benign mass share 16.7% per mass), G-11 (implied adherence 0.33, plus a retention curve 0.67/0.47/0.40/0.24 at 1/2/5/10 y, US HBV source), G-1 (no), G-2 (single stage-free rate 0.368 per 6 months, Farhang Zangneh), G-6 (stage shares traced to Hong 2018, not usable: cohort mix), G-7 (competing death 0.020 per 6 months), G-9 (spec 0.91 with CI, Tzartzeva), G-13 (partial: stage shares equal 52/156 and 75/110, supporting the text-basis pair).
