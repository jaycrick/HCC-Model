# Llovet 2021 (cited ref 1; Tier 3 short card)

## Citation
Llovet JM, Kelley RK, Villanueva A, Singal AG, Pikarsky E, Roayaie S, Lencioni R, Koike K, Zucman-Rossi J, Finn RS. Hepatocellular carcinoma. Nat Rev Dis Primers 2021;7:6.

## What it is
Nature Reviews primer on HCC epidemiology, surveillance, diagnosis, staging and treatment. The Cumming paper adapts its BCLC/ECOG staging figure.

## Numbers relevant to calibration
- Surveillance: pooled US sensitivity for early HCC 45% alone rising to 63% with AFP, with a small drop in specificity from AFP false positives (quotes Tzartzeva 2018).
- Diagnosis: multiphase CT/MRI hallmark (arterial enhancement then washout) has sensitivity 89% and specificity 96% for HCC in cirrhosis; hepatobiliary-agent MRI specificity seems lower; biopsy sensitivity about 70%, lower in tumours under 2 cm.
- Notes that a ctDNA + AFP test had 100% sensitivity and 95% specificity but a positive predictive value of only 17%, which could undermine the surveillance recall policy.

## Relevance
Secondary source for `Sens_Conf_X` (0.89 for the imaging hallmark, not by stage), `Spec_Conf` (0.96) and biopsy sensitivity (about 0.70). Prefer primary sources (Tier 1 and Goossens) for the model; use as a cross-check.

## Extracted rows
LLO21-ctmrisens, LLO21-ctmrispec, LLO21-bxsens, LLO21-us45
