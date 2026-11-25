# Khalili 2015

## Citation
Khalili K et al. The effectiveness of ultrasound surveillance for hepatocellular carcinoma in a Canadian centre and determinants of its success. Can J Gastroenterol Hepatol 2015;29(5):267-273.

## Design and population
Retrospective, single specialist hepatobiliary centre, Toronto. 201 patients with first HCC (2000-2010) whose tumour was found first by US surveillance; excluded 35 found by CT/MRI or symptoms. 48% HCV, 21% HBV, 71% Child-Pugh A, 62% Caucasian. Groups: regular (interval <=12 months), irregular (>12), first scan.

## Data presented
Table 1 demographics and interval counts; Table 2 (Milan) and Table 3 (BCLC) by interval; Fig 1 flow; Figs 2-3; Tables 4-7 (AFP and determinants). Regular surveillance (n=109): BCLC 0 = 36 (33%), A = 51 (47%), B-D = 13 (12%), missed = 9 (8%). Within Milan 84/109 (77%).

## Parameters it informs
Sens_0 and Sens_A (via k = 109, D0 = 36, DA = 51). Loosely Sens_B-D. Note the paper's B-D proportion and missed tumours are not used by the likelihood.

## Applicability to post-SVR HCV cirrhosis in Australia
Moderate. Tertiary Canadian centre, mixed aetiology, includes a few non-cirrhotic patients (Child-Pugh 0 = 2). Detection stage is the stage at the US that found the nodule, not at treatment.

## Biases
Retrospective; 'regular' includes intervals up to 12 months; the 9 'missed' tumours (found within 3 months of a negative US) are in the denominator but are not B-D. Lead time, length-time bias; stage at US detection.

## Extracted rows
KHA15-k, -D0, -DA, -DBD, -Dmiss, -irr, -first, -i6, -i12, -i6frac, -bcla, -6m, -milan, -OR, -afp.

## Calibration notes (H3)
Interval: the paper defines regular as <=12 months. Table 1: 59 patients <7 months and 50 at 7-12 months, i.e. 50 of 109 (46%) regular patients are 7-12 monthly. Fig 1 reports regular surveillance as 47 (<7 months) + 50 (7-12 months) = 97, so Table 1 and Fig 1 disagree (59 vs 47 for <7 months); Fig 1 also lists 52 first-scan patients vs 54 in Tables 1-3 and 38 irregular vs 35 non-missed. The assumption of exact 6-monthly US therefore overstates the scan frequency of this cohort, which would bias Sens downward. Direction supported by Singal 2009 (US early sensitivity 70% at <=6 months vs 50% at 6-12 months). Whether the bias is large depends on the likelihood; not tested here.
Specificity/work-up: no specificity reported; text notes that a false-positive US can lead to incidental HCC at work-up imaging, and that some tumours are missed at work-up.
