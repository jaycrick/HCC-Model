# Tzartzeva 2018

## Citation
Tzartzeva K et al. Surveillance imaging and alpha fetoprotein for early detection of hepatocellular carcinoma in patients with cirrhosis: a meta-analysis. Gastroenterology 2018;154:1706-1718.

## Design and population
Meta-analysis, MEDLINE/SCOPUS Jan 1990 - Aug 2016; 32 studies, 13,367 patients with cirrhosis; Milan criteria for early HCC (not BCLC); DerSimonian-Laird random effects.

## Data presented
Fig 1 sensitivity forest plots; Fig 2 SROC (sensitivity and specificity); Table 3 US with/without AFP; text for CT/MRI.

Specificity basis: per patient over each study's whole follow-up, not per scan. Methods p.1708: "For each individual study, per-patient sensitivity, per-patient specificity, and diagnostic ORs with 95% confidence intervals (CIs) were calculated as possible." Table 1 gives each study's specificity with its follow-up (18-148 months), for example: Trinchet 2011 89.7% over a mean 47 months; Bolondi 2001 94.8% over a mean 56 months; Caturelli 2002 98.6% over 84 months; Singal 2012 91.5% over a median 42 months; Chang 2015 74.1% over a median 57 months; Kim 2016 90.1% over 18 months (about 3 scans); Pinero 2015 99.6% over a median 3 months. The paper does not report how a positive was defined.

## Parameters it informs
Sens_B/C/D 'informed by' (Cumming Table 2; but the paper gives only any-stage and early-stage pooled values, nothing by BCLC B-D); Spec_US; Sens_Conf_X and Spec_Conf only weakly (CT/MRI as surveillance).

## Applicability to post-SVR HCV cirrhosis in Australia
Moderate. Mixed aetiology and eras, many pre-2000 studies; sensitivity has risen only non-significantly over time.

## Biases
Verification bias (26 studies no reference test in negatives); Milan not BCLC; heterogeneity (I2 87-94%).

## Extracted rows
TZA18-sensAny, -sensEarly, -srocAnySens, -srocAnySpec, -srocEarlySens, -srocEarlySpec, -specUSalone, -specProsp, -sensUSAFP, -sensUSstudies, -sensPost2000, -ctAny, -ctEarly, -mriAny, -mriEarly, -specScanInf (derived, per scan; see Calibration notes).

## Calibration notes
US specificity about 91-94% (SROC; 92% in comparative studies), a per-patient value over each study's whole follow-up (Methods p.1708; Table 1), not a per-scan rate. Earlier wording that 6-9% is a false-positive rate per attended scan was wrong (corrected 2026-12-03). Per-scan conversion, assuming independent scans: per scan = S^(1/k), k = number of scans. 0.92 over 8 scans (about 4 y) gives 0.990; 0.94 over 8 gives 0.992; 0.92 over 10 gives 0.992. So Spec_US is about 0.99 per attended scan (inferred; row TZA18-specScanInf, range 0.97-0.995). Caveats: (1) independence: if false positives cluster in some people (for example very nodular livers), the conversion overstates per-scan specificity and the true value may be lower (uncertain); Kim 2016 (90.1% over about 3 scans, about 0.966 per scan) sets a floor. (2) Verification bias: most studies did not apply a reference test or follow-up to patients with normal surveillance (limitation, p.1715). (3) The paper does not report how a positive was defined. US early sensitivity pooled 47% (33-61); SROC 53% (35-70); the model's Sens_0 = 21% and Sens_A = 53% are below/consistent with these. Sens_B 84%, C 90%, D 95%: the paper's any-stage pooled value is 84% (76-92), so the model's B, C, D values are consistent with the any-stage pool, not stage-specific evidence (any-stage includes early tumours, so B-D sensitivity is probably higher). For work-up: CT 62.5% early / 87.5% any stage; MRI 83.7% early (one study); these are surveillance-test values, not work-up of a positive US.
