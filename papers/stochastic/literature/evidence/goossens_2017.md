# Goossens 2017 (uncited, full card for test accuracy and the recall/work-up flow)

## Citation
Goossens N, Singal AG, King LY, Andersson KL, Fuchs BC, Besa C, Taouli B, Chung RT, Hoshida Y. Cost-effectiveness of risk score-stratified hepatocellular carcinoma screening in patients with cirrhosis. Clin Transl Gastroenterol 2017;8:e101. Two copies are in the folder (one is marked duplicate); this card uses the non-duplicate file.

## Design and population
Markov model of US patients with compensated cirrhosis (any aetiology, not SVR-specific) comparing US every 6 months with molecular-risk-stratified strategies including full and abbreviated MRI. Diagnostic flow (Methods): positive screen leads to diagnostic contrast MRI; characteristic findings go straight to treatment; positive screen with negative diagnostic MRI goes to biopsy; false-positive screen with negative biopsy gets a follow-up MRI and returns to the previous screening strategy if negative.

## Data presented
- Table 1 (p. 4): US sensitivity for early-stage HCC 63% (range 35-78%); **US specificity 91% (70-95%)**; screening full MRI 96% / 94%; abbreviated MRI 83% (70-95) / 93% (86-96); **diagnostic MRI sensitivity 88% (78-92), specificity 94% (85-98)**; biopsy sensitivity 62% (50-100), specificity 100% (80-100).
- Probability of being screened 100% (15-100%) in the base case; reported real-world screening probability 15% (5-60%); incidental early HCC detection in non-screened patients 30% (0-50%).
- Two-way sensitivity (text p. 6-7): US-based strategies lose value when US specificity falls below about 88% and AMRI strategies when AMRI specificity is below about 89-91%.

## Parameters it informs
`Spec_US` (0.91), `Sens_Conf_X` (diagnostic MRI 0.88), `Spec_Conf` (diagnostic MRI 0.94; biopsy 1.00 after a negative MRI), `adherence` (15% real-world screening).

## Applicability to post-SVR HCV cirrhosis in Australia
Moderate. Cirrhosis of any aetiology in the US, not post-SVR, and the early-stage-specific sensitivity (63%) is higher than the 45-47% US-alone figures in Tzartzeva. The diagnostic flow (MRI, then biopsy, then repeat MRI) is a ready template for the optional LI-RADS 3/4 extension flagged as out of scope in the confirmatory-test spec.

## Biases
Parameters are literature estimates from several sources (see Supplementary Methods, not in the folder) with wide ranges; model assumes 100% adherence in the base case; MRI-based estimates come from a small number of single-centre studies.

## Extracted rows
GOO17-ussens, GOO17-usspec, GOO17-mrispec, GOO17-dmrisens, GOO17-dmrispec, GOO17-bxsens, GOO17-bxspec, GOO17-adh100, GOO17-adhrep, GOO17-incid
