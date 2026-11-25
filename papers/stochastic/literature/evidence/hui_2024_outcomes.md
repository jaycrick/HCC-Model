# Hui 2024 (surveillance outcomes, Melbourne; new paper)

## Citation
Hui S, Nguyen A, Le S, Dev A, Bell S. Clinical outcomes of hepatocellular carcinoma surveillance in Melbourne, Australia. Intern Med J 2024;54(8):1360-1368.

## Design and population
Retrospective cohort at a Melbourne tertiary hospital network. All 553 adults with a surveillance US between 1 Jan and 30 Jun 2017 (prior HCC excluded), followed to end 2021 (median 4.7 y). 278 cirrhotic (HCV 125, HBV 54, MAFLD 37, alcohol 41; Child-Pugh A 87.8%) and 275 non-cirrhotic (mostly HBV). 53.9% HBV overall, 50.3% born in Asia. Surveillance US defined by the radiology request. Uptake = percentage of time up to date (PTUDS: share of follow-up within 6 months of a scan, US/CT/MRI counted). Diagnosis by multidisciplinary meeting.

## Data presented
Table 1 baseline and PTUDS (median 78.3% overall, 81.4% cirrhotic, IQR in the table); Table 2 outcomes (HCC 24, early-stage 18; time to diagnosis; non-HCC lesions 93; AFP; harm 12.5%; deaths); Table 3 multivariable OR for HCC; Table 4 subgroups (HCV cirrhosis early HCC 9/125, harm 20/125); Fig 2 work-up of non-HCC lesions (n=93: CT 52.2%, MRI 41.1%, biopsy 1.1%, resection 1.1%). Text: 29.4% of US lesions not seen on cross-sectional imaging; 73.1% of lesions needed contrast imaging or a procedure; 63.9% of elevated AFP were false positive. Number of scans per patient and per-scan recall rate are not reported.

## Parameters it informs
`Spec_US` (indirect: cumulative per-patient lesions 18.3% and 15.1% needing work-up in cirrhosis over 4.7 y; inferred per-scan specificity about 0.976-0.980, uncertain), `Spec_Conf` (29.4% of recalled lesions not identifiable, 26.9% not worked up), `Sens_X` validation (75% of all HCC and 15/21 in cirrhosis at BCLC 0/A under PTUDS about 78-81%), `adherence` (PTUDS), `p_HCC` (1.6%/y in cirrhosis, mixed aetiology), non-HCC mortality context (G-7).

## Applicability to post-SVR HCV cirrhosis in Australia
Moderate to good for the recall process: Australian, HCV cirrhosis subgroup reported, contemporary pathway. Not post-SVR specific (SVR status not reported), 45% HCV in cirrhosis, 88% Child-Pugh A. HCV cirrhosis early detection 9 of 10 HCC (n small). Stage 0 and A are lumped as early.

## Biases
Retrospective single network; tertiary hepatology care with high uptake, so uptake and stage shares overstate community practice. Surveillance US identified from the request text. Non-HCC lesions counted once per patient, so a per-scan rate needs an assumed scan count (inferred 7.7 scans in cirrhosis). Subgroup of platelets <=100 prints a size of 73 although 6/53 = 11.3% and 11/53 = 20.8% match the text (paper inconsistency). Early-stage HCC definition (0/A) cannot be split. Elevated-AFP and lesion pathways are mixed in the harm outcome.

## Extracted rows
HUI24-n, -ncirr, -fu, -ptuds, -ptudsC, -hccC, -hccCann, -earlyC, -earlyShare, -earlyHCVC, -ttd, -curative, -bcOrC, -newlesC, -recallC, -specinf, -workup, -lesionsub1cm, -noID, -afp, -harmC, -deathC.

Gaps addressed: G-5 (interval: PTUDS distribution), G-7 (non-HCC deaths in cirrhosis), G-9 (partial: per-patient lesion rates, Australian), G-10 (partial: work-up share), G-11 (PTUDS 78-81%), G-13 not addressed.
