# Ioannou 2019

## Citation
Ioannou GN et al. Increased risk for hepatocellular carcinoma persists up to 10 years after HCV eradication in patients with baseline cirrhosis or high FIB-4 scores. Gastroenterology 2019;157:1264-1278.

## Design and population
US Veterans Health Administration; 48,135 patients with SVR after antivirals started 2000-2015 (29,033 DAA, 19,102 IFN-based); mean follow-up 5.4 years; 1,509 incident HCC. Cirrhosis by diagnostic codes; FIB-4 >=3.25 stratifier.

## Data presented
Table 1 baseline; Table 2 HCC per 100 PY by cirrhosis, FIB-4 and regimen; Fig 1 cumulative incidence; Fig 2 annual incidence by year since SVR; Table 3-4 FIB-4 change.

## Parameters it informs
p_HCC and its time course (H8).

## Applicability to post-SVR HCV cirrhosis in Australia
Good for the DAA era; US Veterans, 97% male, 40-47% substance use disorder, 25-30% black. Cirrhosis coding by ICD, likely misclassification.

## Biases
Retrospective; coded cirrhosis; HCC capture by registry; DAA follow-up only 4 years; left-censoring of early HCC (cases <180 days excluded).

## Extracted rows
IOA19-DAA-hi, -DAA-lo, -IFN-hi, -IFN-lo, -DAAcirr, -IFNcirr, -trend1, -trend2, -nocirr.

## Calibration notes (H8)
Cirrhosis incidence per 100 PY: DAA 3.66 (FIB-4 >=3.25) and 1.16 (<3.25); IFN 2.67 and 0.68. Pooled over FIB-4 (inferred): DAA 2.79, IFN 1.48 per 100 PY. So 2.2%/yr is within the range but the true post-SVR cirrhosis rate depends strongly on FIB-4. Time trend: DAA cirrhosis FIB-4 >=3.25 falls from 3.8% (yr 1) to 2.4% (yr 4; P=.01) and FIB-4 <3.25 from 1.4% to 0.5%; IFN cirrhosis stays above 2%/yr to 10 years with no significant trend (P=.7). The model's constant p_HCC is a defensible simplification for 10 years but not strictly supported for DAA early years; Kanwal 2020 finds no trend.
