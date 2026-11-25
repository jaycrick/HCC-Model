# Huang 2018 (non-surveillance and advanced HCC, Perth; addendum paper)

## Citation
Huang Y, Wallace MC, Adams LA, MacQuillan G, Garas G, Ferguson J, Samuelson S, Tibballs J, Jeffrey GP. Rate of nonsurveillance and advanced hepatocellular carcinoma at diagnosis in chronic liver disease. J Clin Gastroenterol 2018;52(6):551-556. This is the primary source of the Worthington 2025 stage-at-diagnosis targets (47/24/29), cited there as ref 6.

## Design and population
Single tertiary hospital database in Perth, Western Australia (not named here). 270 HCC patients diagnosed 2006-2014 with known surveillance history (23 excluded for missing history). Surveillance = consistent 6-monthly US for at least 1 y before diagnosis (128 patients); everything else is "non-surveillance" (142), so it mixes never-screened and inconsistently screened patients. 88.5% cirrhotic. Aetiology (surveillance / non-surveillance): HCV 41% / 17%, HBV 15% / 15%, alcohol about 19-22%, NAFLD 6% / 21%. Mean follow-up 27.4 months.

## Data presented
Table 1: baseline and HCC characteristics by surveillance group, including BCLC 0/A/B/C/D share (all 14/49/16/13/8%; surveillance 22/59/8/6/5%; non-surveillance 6/41/24/18/11%), advanced HCC (multifocal or at least 6 cm) 12.5% vs 53.5%, and the diagnostic time interval (mean 5.8 vs 2.4 months; median 1.6 months for all, range 0-67). Fig 1: non-surveillance rate by aetiology (NAFLD 79%, HCV 32%). Tables 2-3: risk factors for non-surveillance and for advanced HCC (no surveillance OR 8.06, 4.34-15.0). Fig 2: Kaplan-Meier (median survival 52.0 vs 27.4 months; early vs advanced HCC 54.5 vs 18.8 months). Text: 52.8% of the non-surveillance group (75/142) had a known liver disease diagnosis; 47.2% did not.

## Parameters it informs
`Sym_X` (stage mix without surveillance; the source of Worthington's early share 0.47), `Sens_X` validation (stage mix with surveillance, with a BCLC 0 split: 22% vs 59%), `Conf_delay` (first time-to-confirmation figures), context for `L_X` (survival by early vs advanced, mixed treatment).

## Applicability to post-SVR HCV cirrhosis in Australia
Moderate. Australian and contemporary, with a BCLC 0 category and a comparison group, but all-aetiology (HCV 28%, no SVR status) and not restricted to known cirrhosis: 16% of the non-surveillance group has no cirrhosis and 47% had no prior liver diagnosis. The Table 3 odds ratio for advanced HCC with no prior diagnosis, within the non-surveillance group, was 1.28 (0.66-2.47), so the undiagnosed share does not obviously inflate the late-stage share (inferred; wide CI). The known-liver-disease subgroup (n = 75) has no stage split in the paper.

## Biases
Single centre; non-surveillance mixes never and inconsistently screened; surveillance defined by 6-monthly US only (no AFP, CT or MRI). Advanced HCC is defined by size and number, not BCLC. Survival is not lead-time adjusted (the authors cite a 7.2-month lead time). Percentages are rounded, so stage counts are inferred. The diagnostic interval is heavily skewed (mean far above the median) and was missing in 31 patients. Surveillance group has far more HCV (41%) than the non-surveillance group (17%), so aetiology is confounded with surveillance.

## Extracted rows
HUA18-n, -nonsurvRate, -noDxNS, -cirrNS, -cirrS, -NS-0, -NS-A, -NS-B, -NS-C, -NS-D, -S-0, -S-A, -S-B, -S-C, -S-D, -advNS, -advS, -advOR, -noDxOR, -cirrOR-NS, -diagInt, -diagIntS, -diagIntNS, -medSurvS, -medSurvNS, -HRns, -medEarly, -medAdv, -curative, -leadTime.

Gaps addressed: G-6 (partial: gives a stage mix outside surveillance with a BCLC 0 split and a test of the undiagnosed-disease bias, but no known-cirrhosis-only split), G-10 (partial: first time-to-confirmation data, median 1.6 months, so Conf_delay = 1 is the better central choice than 0), G-14 (partial: stage 0 share 22% under surveillance vs 6% without), G-3 and G-4 (context only: mixed-treatment survival by early vs advanced).
