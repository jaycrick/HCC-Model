# Marrero 2018 (uncited, short card; recall policy and US false-positive rate)

## Citation
Marrero JA, Kulik LM, Sirlin CB, Zhu AX, Finn RS, Abecassis MM, Roberts LR, Heimbach JK. Diagnosis, staging, and management of hepatocellular carcinoma: 2018 practice guidance by the American Association for the Study of Liver Diseases. Hepatology 2018;68(2) (page range not checked).

## What it is
AASLD practice guidance. Defines the US-triggered recall and the LI-RADS category probabilities of HCC.

## Numbers relevant to calibration
- Recall rule: a lesion of more than 1 cm on US triggers recall procedures; with AFP, an AFP above 20 ng/mL triggers recall.
- Harms of surveillance (false positives and indeterminate tests) were more often associated with US than with AFP; about 20% of US exams are classified inadequate for surveillance.
- Kim 2017 cohort (n = 407, 43 HCC): false-positive rate MRI 3% vs US 5.6% (P = 0.004), i.e. US specificity of about 94%.
- LI-RADS probability of HCC: LR-3 33%, LR-4 80% (64-87%), LR-5 96% (95-99%); within 24 months 6-15% of LR-3 and 46-68% of LR-4 lesions are diagnosed as HCC or other malignancy.

## Relevance
Best single source for a model `Spec_US` of about 0.94 (5.6% false-positive per exam) in a cirrhosis surveillance cohort, plus the structure for an optional LI-RADS 3/4 loop. Second-hand (from the Kim cohort).

## Extracted rows
MAR18-fp, MAR18-lr3, MAR18-lr4, MAR18-lr5, MAR18-inad
