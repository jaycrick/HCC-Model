# Giannini 2015

## Citation
Giannini EG et al. Prognosis of untreated hepatocellular carcinoma. Hepatology 2015;61:184-190 (ITA.LI.CA group).

## Design and population
Italian multicentre registry (21 centres); 600 HCC patients who received no anticancer treatment (best supportive care, plus 161 given tamoxifen, which has no effect), enrolled 1988-2008. Viral aetiology 72.3% (HCV 75% of viral). Cirrhosis assessed clinically. Not a surveillance or post-SVR population. Reasons for no treatment (comorbidity, age, poor liver function, refusal) were not recorded.

## Data presented
Table 1 (n by BCLC stage: 12, 101, 139, 138, 210). Results p.186: median survival from HCC diagnosis 38 / 25 / 10 / 7 / 6 months for BCLC 0/A/B/C/D, overall 9.0 months. Fig 1 Kaplan-Meier by stage (no CIs for stage medians in the text). Subgroups: tamoxifen D=5, best supportive care D=6. Causes of death: HCC 46.5%, liver failure 16.2%, unknown 11.3%. 72 (12%) lost to follow-up.

## Parameters it informs
p_0..p_D (via the median time to death by stage); the calibration uses n_X and m_X.

## Applicability to post-SVR HCV cirrhosis in Australia
Weak-moderate. Untreated patients are selected for poor prognosis, so medians are probably shorter than pure tumour progression from stage entry. Time is measured from diagnosis in the stage (length/left-truncation), not from entry into the stage (H4). BCLC D is defined by liver function/ECOG, not tumour progression. 16% liver-failure deaths are competing risks.

## Biases
Selection into the untreated group; unknown reason for no treatment in early stages; long accrual (1988-2008); tiny BCLC 0 group (n=12, 0 vs A not significant, P=0.142); competing causes of death not modelled.

## Extracted rows
GIA15-n0..nD, GIA15-m0..mD, GIA15-nall, GIA15-mall, GIA15-sTAM-D, GIA15-sBSC-D, GIA15-dHCC, GIA15-lost.

## Calibration notes
H1 resolved against the model: the paper reports a BCLC D median of 6 months in the abstract and Results (verified on the PDF), and the model uses 4. The BCLC D tamoxifen median is 5, so 4 matches no reported number. Verified, n_X matches the model exactly.
