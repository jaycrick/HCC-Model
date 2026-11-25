# Farhang Zangneh 2019 (cited ref 12; Tier 3 by plan, full card because it carries US/CT/MRI specificity and false-positive counts)

## Citation
Farhang Zangneh H, Wong WWL, Sander B, Bell CM, Mumtaz K, Kowgier M, van der Meer AJ, Cleary SP, Janssen HL, Chan KK, Feld JJ. Cost effectiveness of hepatocellular carcinoma surveillance after a sustained virologic response to therapy in patients with hepatitis C virus infection and advanced fibrosis. Clin Gastroenterol Hepatol 2019;17:1840-1849.e16.

## Design and population
Markov cohort model (monthly cycles, TreeAge), Canadian health-care payer perspective, lifetime horizon, 50-year-old patients with F3 or compensated cirrhosis (F4) after SVR. Compares biannual US, annual US and no surveillance. Positive US goes to confirmatory CT or MRI per the AASLD algorithm; people who test false-positive even after CT/MRI are treated (RFA) before the error is recognised. Non-adherent people are only diagnosed symptomatically or incidentally. Parameters from MEDLINE/Cochrane search 1985-2016 and expert opinion.

## Data presented
- Table 1 (p. 1842, read from the PDF image): US sensitivity biannual 0.70 (0.56-0.85), annual 0.50 (0.40-0.59); **US specificity 0.94 (0.89-0.97)** (ref 30 there); CT sensitivity 0.63 (0.57-0.69), specificity 0.82 (0.71-0.89); MRI sensitivity 0.76 (0.72-0.81), specificity 0.78 (0.63-0.88) (ref 31 there).
- Table 1: annual HCC incidence after SVR, base case F3 0.0050 (0.0010-0.0089); age bands <40 y 0.0032, 40-60 y 0.0121, >60 y 0.0152. Annual probability of asymptomatic HCC becoming symptomatic 0.60 (0.10-0.75).
- Text p. 1841-1843: post-SVR cirrhosis incidence 1.09-1.39%/yr after interferon-based SVR; 1.82%/yr after DAA SVR (Kanwal 2020; F3 0.34%/yr); FIB-4 > 3.25 2.16%/yr.
- Table 2 (p. 1844), per 10,000 screened over a lifetime horizon, HCC found via surveillance / false-positive diagnoses (false positives as % of the HCC count): F3, 0.5%/yr, 6-monthly 1809/394 (21.8%), annual 1698/266 (15.7%); cirrhosis after interferon SVR, 1.39%/yr, 6-monthly 3691/272 (7.4%), annual 3643/189 (5.2%); cirrhosis after DAA SVR, 1.82%/yr, 6-monthly 4469/336 (7.5%), annual 4206/41 (printed as 0.1%, but 41/4206 is about 1%, so the printed percentage is probably a typo). Curable fraction at diagnosis with 6-monthly surveillance 71.2% vs 26.8% without (cirrhosis, DAA SVR).

## Parameters it informs
`Spec_US` (0.94), `Sens_Conf_X` (CT 0.63, MRI 0.76 as an overall figure, not by stage), `Spec_Conf` (CT 0.82, MRI 0.78), `Sens_X` (US 0.70 at 6-monthly vs the model's calibrated Sens), `p_HCC` (0.5% F3; 1.1-1.8% cirrhosis), `Sym_X` (annual 0.60). The false-positive counts are the closest published analogue to the proposed `false_dx` output (false diagnoses surviving CT/MRI, lifetime, per 10,000 screened).

## Applicability to post-SVR HCV cirrhosis in Australia
Moderate. Same disease state (post-SVR advanced fibrosis or cirrhosis) and a similar recall-and-work-up structure to the proposed compartment. Canadian costs and incidence assumptions, and CT/MRI specificities of 0.78-0.82 look low versus contemporary multiphase CT/MRI in cirrhosis (Goossens 94%, Llovet 2021 96%), so treat the work-up specificity as a pessimistic bound. Inferred: the 0.60/yr asymptomatic-to-symptomatic probability corresponds to about 0.0735 per month, which is close to the model's Sym_B (0.081) and about 7 times Sym_A (0.0102); the paper uses a single rate for all stages, so this is only a rough comparison.

## Biases
Model-based; test accuracies are taken from other studies (refs 30, 31 there) and applied as constants; the false-positive output depends on the lifetime horizon and the assumption that the work-up always proceeds; the Table 2 typo above; non-US costs; DAA-era incidence from Kanwal 2020 (not independent of the post-SVR incidence evidence the Cumming paper already uses).

## Extracted rows
FAR19-usspec, FAR19-usb, FAR19-usa, FAR19-ctsens, FAR19-ctspec, FAR19-mrisens, FAR19-mrispec, FAR19-sym, FAR19-phcc-f3, FAR19-fp6, FAR19-fp12, FAR19-fp6c, FAR19-fp12c, FAR19-fp6d
