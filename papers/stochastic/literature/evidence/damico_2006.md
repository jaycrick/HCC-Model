# D'Amico 2006

## Citation
D'Amico G, Garcia-Tsao G, Pagliaro L. Natural history and prognostic indicators of survival in cirrhosis: a systematic review of 118 studies. J Hepatol 2006;44:217-231. Not cited by Cumming 2024. It is the primary source behind the competing-death targets in Worthington 2025, Nguyen 2023 and Hui 2025 (price), which were previously traced only second-hand (R7).

## Design and population
- Section 2 (natural history) pools individual patient data from two prospective Italian natural-history cohorts (n = 1,649; 806 compensated, 843 decompensated) into the four Baveno IV clinical stages.
- Sections 2.1-2.4 are a systematic review of 118 prognosis studies (23,797 patients).
  - Median aetiology across studies: alcohol 46%, HCV 35%, HBV 11%.
  - Median follow-up 31 months.
- Pre-DAA era. No post-SVR patients.

## Data presented
- Fig 4 / Sec 2: 1-year outcome probabilities by clinical stage.
  - Stage 1 (no varices, no ascites): death 1%; exit 11.4% (varices 7%, ascites 4.4%).
  - Stage 2 (varices): death 3.4%; ascites 6.6%; bleeding 4%.
  - Stage 3 (ascites): death 20%; bleeding 7.6%.
  - Stage 4 (bleeding): 1-year death 57%.
- Decompensation about 5-7% per year (Fig 2).
- Median survival: more than 12 y compensated, about 2 y decompensated (Fig 3A).
- HCC about 3% per year, roughly constant.
- Table 2, medians across studies:
  - 1-year survival: compensated 95% (IQR 91-98), decompensated 61%.
  - 2-year survival: 90% compensated, 54% decompensated.
  - Causes of death: HCC 5%, variceal haemorrhage 10%, liver failure 17%. These appear to be percent of patients (inferred).

## Parameters it informs
- Competing non-HCC mortality (R7, G-7): stage-specific background death, about 1-3.4% per year while compensated.
- p_HCC context: 3% per year in all-cause, pre-DAA cirrhosis, which bounds the post-SVR 2.2% from above.
- A possible decompensation state, if the model ever adds one.

## Applicability to post-SVR HCV cirrhosis in Australia
Moderate for structure, weak for levels.
- A post-SVR compensated cohort is mostly stages 1-2, and SVR lowers decompensation and death (inferred direction).
- Stage-1/2 mortality of 1-3.4% per year is therefore an upper bracket for background mortality.
- This agrees with the R7 suggested range of 1-4% per year, central about 2%.
- The aggregate "about 4-5% per year" used by the derived models mixes compensated and decompensated patients, so it overstates mortality for our cohort (inferred).

## Biases
- Pooled heterogeneous cohorts; alcohol-dominant; old cohorts (pre-1990s natural history).
- Mortality in "stage 1" is censored at transition, so it excludes deaths after decompensation.
- Systematic-review medians are across studies, not patient-weighted.

## Extracted rows
`DAM06-mort1`, `DAM06-mort2`, `DAM06-mort3`, `DAM06-mort4`, `DAM06-exit1`, `DAM06-decomp`, `DAM06-medComp`, `DAM06-hcc`, `DAM06-s1comp`, `DAM06-s2comp`, `DAM06-hccDeath`.
