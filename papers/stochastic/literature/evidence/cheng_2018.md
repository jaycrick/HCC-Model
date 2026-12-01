# Cheng 2018 (PhD thesis, chapter 3: Sydney prospective surveillance cohort; new paper, added 2026-12-01)

## Citation
Cheng RCM. Novel biomarkers of hepatocellular carcinoma. PhD thesis, Faculty of Medicine, University of Sydney, September 2018 (emendations April 2019). Only chapter 3 is read here: "Hepatocellular carcinoma: efficacy of surveillance, and predictors of HCC development and outcomes", PDF pages 96-169 (printed pages 68-141). Page references below are the printed numbers. The thesis is not peer reviewed, and the chapter says its results have not been validated in an independent cohort.

## Design and population
Prospective cohort (NSW Cancer Council STREP cohort) at two tertiary hepatology clinics in Sydney (not named here). Enrolment February 2002 to July 2015, censored 30 March 2017 (shortest follow-up 21 months). 867 screened, 9 excluded and 20 withdrawn, so 838 under active surveillance, followed 4,917 person-years (mean about 5.9 years, inferred: 4917 / 838).
- Surveillance: 6-monthly liver US plus AFP for everyone, with clinical data every 6 months; CT or MRI as clinically needed.
- Mixed aetiology: HBV 48% (404), HCV 39% (324), NASH 4%, alcohol 6%. Only 56% had clinical cirrhosis at entry (HBV 22%, HCV 86%). Child-Pugh A 88%, mean MELD 8.5, mean age 53, 75% male; 42% Caucasian, 32% East Asian.
- HCV subcohort (n = 324) at entry: 65% treatment-experienced, 29% with SVR (94), 25% interferon-free DAA. Entry is not tied to SVR, so most HCV patients are viraemic at entry.
- Adherence to the 6-monthly schedule is not reported.

## Data presented
- Table 3.1 (p.78): 95 HCC (11%), incidence 1.9 per 100 person-years (95/4917); 49 of 95 HCC patients died; 26 transplants (12 for HCC). Non-HCC, non-transplant patients: 640 of 729 alive (88%), so 89 died.
- Table 3.7 (p.90, checked on the page image): accuracy of each surveillance test against later CT, MRI or histology. US (positive = any solid lesion): sensitivity 65% (55-75), specificity 92% (89-94), PPV 50%, NPV 95%. AFP above 10 ng/mL: 58% (47-68), 90% (88-92). US plus AFP: 89% (81-95), 83% (80-86), PPV 41%.
  - These are per patient over the whole follow-up, not per scan (inferred). The PPVs reproduce only with 95 HCC and 743 non-HCC patients (US: 62 true positives, 59 false positives, PPV 0.51).
  - The method text does not say whether "positive" means at any scan or at the scan nearest diagnosis.
- Fig 3.8 (p.91, image): cumulative HCC detection by test, with numbers at risk of 24 (US plus AFP), 78 (AFP) and 100 (US). These do not match the cohort and are not explained, so the figure is not used.
- Table 3.11 (p.95, checked on the page image): BCLC stage at diagnosis, n = 95: 0 14 (15%), A 44 (46%), B 12 (13%), C 8 (8%), D 17 (18%). Within stage the table gives aetiology, so for HCV only (n = 65): 0 5, A 33, B 10, C 4, D 13. It also gives treatment by stage, which often departs from BCLC (for example 7 of 17 BCLC D patients had locoregional therapy).
- Table 3.10 (p.94): primary treatment transplant 12, resection 12, ablation 24, TACE 32, sorafenib 4, palliative 8 (n = 95).
- Table 3.9 (p.94): one nodule 56%; size under 3 cm 41%, 3-5 cm 9%, over 5 cm 9%, undefinable 40%.
- Table 3.12 (p.98): causes of death among the 49 HCC deaths: HCC progression 33 (67%), liver failure 6 (12%), intracerebral bleed after falls or trauma 5 (10%), sepsis including SBP 3 (6%), other cancer 1, drug overdose 1.
- Table 3.14 (p.102): adjusted HRs for incident HCC: cirrhosis 4.01 (1.71-9.42), portal hypertension 4.59 (2.71-7.76), AFP above 10 at entry 2.50 (1.57-3.99), viral vs non-viral 2.30 (1.17-4.53), age 65-74 vs under 45 7.23, dialysis 12.3.
- Table 3.16 (p.109), HCV subcohort: SVR at entry 0.30 (0.13-0.70), any DAA 0.35 (0.19-0.65), portal hypertension 3.43, cirrhosis 4.14 (0.56-30.7), AFP above 10 1.76.
- Table 3.17 (p.111): overall mortality aHR for developing HCC 1.80 (1.21-2.67); MELD 10-19 2.39.
- Table 3.23 (p.128): survival after HCC by treatment, adjusted for size, number and HBV: transplant 0.05 (0.006-0.41), resection 0.22 (0.05-0.92), ablation 0.30 (0.11-0.78), TACE 0.61 (0.25-1.50); size above 5 cm 3.43 (1.17-10.05).
- Figs 3.18, 3.23 and 3.24 (pp.112, 130, page images): Kaplan-Meier curves with numbers at risk. Fig 3.18 is overall survival from enrolment by HCC status (HCC 95 at risk at 0, 66 at 5 years), so it is not survival from diagnosis. Fig 3.23 shows survival from diagnosis by treatment. No medians are printed.

## Parameters it informs
- `Sens_X` validation: an Australian stage mix at diagnosis inside a 6-monthly US plus AFP programme, with a BCLC 0 split. 0/A 61%, with 0:A about 0.32; HCV only 0/A 58%.
  - This is under US plus AFP, at unknown adherence, and the AFP arm adds detections (sensitivity 0.89 combined vs 0.65 US). So it is an upper reference for a US-only model, not a direct target (inferred).
- `Spec_US`: 92% per patient over about 5.9 years. Inferred per-scan specificity, assuming about 11.7 scans per person and independent scans: 0.92^(1/11.7) = 0.993. This is far above the base `Spec_US` 0.95.
  - It is uncertain: attendance and the number of scans actually done are not reported, and "any solid lesion" may have been counted once per person rather than per scan.
  - With 0.95 per scan, about 45% of people would have at least one false positive over 12 scans (inferred), against 8% here.
- `Sens_X` (overall): US detected 65% of HCC patients at some point, an end-to-end per-patient figure, not stage-specific.
- `p_HCC` context: 1.9 per 100 person-years in a mixed cohort, 44% of it non-cirrhotic. No HCV-only person-years are given; HCV HCC 65 of 324 over the follow-up.
  - SVR at entry: HCC 7 of 94 vs 58 of 230 without SVR (crude, inferred from Table 3.6). The adjusted SVR HR is 0.30.
- Death routes (the multiple-routes-to-death extension): a third of deaths after an HCC diagnosis were not from tumour progression (liver failure 12%, trauma-related bleed 10%, sepsis 6%, other 4%). This supports a direct, cirrhosis-linked death rate alongside stage progression.
- Competing mortality (G-7), inferred and uncertain: 89 non-HCC deaths among 729 non-transplanted patients without HCC. Their person-years are not given; scaling the cohort mean gives about 89 / (729 x 5.9) = 2.1 per 100 person-years. The cohort is mixed and only half cirrhotic, and the denominator is approximate.
- `L_X` context: adjusted HRs of surgery, ablation and TACE against palliation, in a cohort where 61% were 0/A.

## Applicability to post-SVR HCV cirrhosis in Australia
Moderate for stage at diagnosis and specificity, low for incidence.
- Australian and prospective, with 6-monthly surveillance, an explicit US-positive definition and a BCLC 0 category.
- But most HCV patients were viraemic at entry (29% SVR), only 56% of the cohort was cirrhotic, and HBV dominates the cohort, though not the HCC cases (68% HCV).
- AFP was part of surveillance, unlike the paper 2 model (US only).
- Two specialist clinics, so adherence is likely higher than in the paper 2 cohort.

## Biases
- Thesis, not peer reviewed. Several internal inconsistencies:
  - Table 3.1: the follow-up columns are swapped relative to the HCC counts. The 1.7 and 2.6 rates use 59/3522 and 36/1395, but the centres had 36 and 59 HCC. The overall 1.9 is unaffected.
  - Table 3.13: clinical cirrhosis in HCC patients prints "8 (93)", presumably 88.
  - Table 3.22c prints a CI of 0.75-0.48 for an HR of 0.19.
  - Fig 3.8's numbers at risk do not match the cohort.
- Test accuracy is per patient, against a reference standard set by the same surveillance (verification bias). Sensitivity and specificity are counted over the whole follow-up, not per round.
- Stage counts are small (C 8, D 17). BCLC D (18%) is large for a surveilled cohort and was often treated, which suggests liberal staging or a decompensated case mix.
- HR models are small (95 events, about 7 covariates) and selected stepwise. The DAA and SVR HRs are confounded by indication and immortal-time bias (treatment status changes during follow-up).
- Causes of death are reported only for HCC patients. Loss to follow-up after enrolment is not reported separately: the text folds it into the 29 excluded or withdrawn.

## Extracted rows
CHE18-n, -py, -nHCC, -inc, -hcvN, -hcvCirr, -hcvHCC, -svrHCC, -nosvrHCC, -HRsvr, -HRdaa, -HRcirr, -HRpht, -usSens, -usSpec, -usSpecScan, -usPPV, -afpSens, -afpSpec, -bothSens, -bothSpec, -S-0, -S-A, -S-B, -S-C, -S-D, -SHCV-0, -SHCV-A, -SHCV-B, -SHCV-C, -SHCV-D, -curative, -dHCC, -dProg, -dLF, -dOther, -nonHCCdeath, -nonHCCrate, -HRtx, -HRres, -HRabl, -HRtace, -HRsize, -HRdeathHCC.

Gaps addressed:
- G-9 (Spec_US; partial support for a per-scan value above 0.95, inferred).
- G-14 (BCLC 0 share under surveillance 15%, 0:A 0.32; a second Australian figure beside Huang's 22%).
- G-7 (competing mortality, crude and inferred).
- The death-route question: about a third of deaths after HCC were not from tumour progression.
- Nothing on G-1 (US sensitivity by stage) or G-5 (interval).
