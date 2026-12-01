# Literature evidence for the stochastic model (paper 2)

## Purpose
Source-level audit of the literature behind the Cumming 2024 calibration, plus extraction of every number that could inform paper 2: adherence, ultrasound (US) specificity, recall and work-up, confirmatory imaging, post-SVR HCC incidence and untreated survival. PDFs are not stored here; cards paraphrase and give page or table references only.

## Method
- Tier 1 (calibration-critical, full card), Tier 2 (adherence and uptake, full card), Tier 3 (context, short card). Some Tier 3 and uncited papers were promoted to full cards because they carry model parameter tables.
- One card per paper in `evidence/<firstauthor>_<year>.md`, with sections Citation, Design and population, Data presented, Parameters it informs, Applicability to post-SVR HCV cirrhosis in Australia, Biases, Extracted rows (short cards: Citation, What it is, Numbers, Relevance, Rows).
- CSV schema (16 columns): target_id, source, location, quantity, stage, value, lower, upper, n, denominator, unit, population, model_param, used_in_current_calibration, confidence, notes. `n` is the numerator or event count, `denominator` the number at risk or person-years.
- Confidence: verified (read in the PDF), likely (second-hand figure or text layer only), uncertain. Inferred items are prefixed "inferred:".
- Numbers come from the PDFs, not the text cache; tables were checked on page images for Wolf, Robinson, Del Poggio, Farhang Zangneh, Marrero.

## File index
- `confirmatory_test_spec.md`: design of the recall and confirmatory-test compartment.
- `author_notes_2026-11-25.md`: author decisions (section 5: 2026-11-26 update on the Lee supplement and D'Amico); Lee 2019 summary and L_X re-derivation; Hong 52/158; Khalili Sens_0 interval arithmetic.
- `calibration_audit.md`: parameter-by-parameter audit, hypotheses H1-H8 and the gap list G-1 to G-14 with a status column (closed, partial, open; updated with the addendum).
- `new_papers_summary.md`: the new (uncited) papers mapped to parameters and gaps, with strongest targets (updated with the addendum).
- `recommendations.md`: ranked recommendations R1-R11, proposed values for the confirmatory-test parameters and open questions for the author (updated with the addendum).
- `natural_history_by_stage.csv` / `.md`: the 160 stage-specific natural-history rows of the targets CSV (untreated survival, progression and growth, symptomatic presentation, treated survival as context), with a summary.
- `calibration_targets.csv`: all extracted numbers (714 rows, of which 386 have notes starting "new:"; 41 rows `LEE19S-*`, `DAM06-*` added 2026-11-26; 44 rows `CHE18-*` and 21 rows `NAT21-*` added 2026-12-01; schema in the plan, one row per number, `confidence` = verified|likely|uncertain).
- `evidence/`: Tier 1 (giannini_2015, khalili_2015, hong_2018, lee_2019, sangiovanni_2021, ioannou_2019, nahon_2017, el-serag_2016, van-der-meer_2017, tzartzeva_2018, singal_2009, bruix_2014, rich_2020, kanwal_2020); Tier 2 (wolf_2021, singal_2012, robinson_2019, kennedy_2013, singal_2019_outreach, del_poggio_2021, majeed_2019); full cards (farhang_zangneh_2019, mueller_2022, chhatwal_2024, goossens_2017, uyei_2019, lockart_2022, llovet_1999, sangiovanni_2004); addendum cards (huang_2018, haq_2021, low_2021, lim_2025, damico_2006; Lim is a screened extra); cheng_2018 (PhD thesis chapter 3 only, added 2026-12-01); nathani_2021 (TVDT meta-analysis, added 2026-12-01); lee_2019 has a supplement section (S1-S7, added 2026-11-26); appendix and supplement sections were added to worthington_2025, nguyen_2023 and hui_2025_price (the appendices were read from a docx text conversion for Worthington and Nguyen, and from the PDF for the Hui price Supplementary Tables 1-5; the Supplementary Figures 1-3 are image-only decision trees without numbers); short cards (llovet_2021, hong_2016, easl_2018, kanda_2019, easl_2020_hcv, aasld_idsa_2020, mendiratta_lala_2024, marrero_2018, lubel_2021, adhoute_2017, calvaruso_2018, ioannou_2018, singal_2021_barriers, fattovich_2004, nahon_2018).

## Adherence mapping (inferred)
Paper 2 attendance is a monthly probability while due, so published "percent up to date" cannot be used directly. Inferred from the fitted values: mean interval between scans is 6 + (1-q)/q months, giving about 24.4 months for Att_Med and 8.3 for Att_High; about 0.80 scans per person-year (about 40% of a 6-monthly schedule); probability of at least one scan in the first 12 months after becoming due about 0.58.

## Reference inventory: main paper (39 references)
| Ref | Paper | PDF in folder | Tier |
|---|---|---|---|
| 1 | Llovet 2021 | Llovet et al. - 2021 - Hepatocellular carcinoma.pdf | 3 |
| 2 | Hong 2016 | Hong et al. - 2016 ... updated approach is needed.pdf (plus early-view duplicate) | 3 |
| 3 | EASL 2018 | EASL 2018 guidelines | 3 |
| 4 | Howell 2022 | missing | - |
| 5 | Kanda 2019 | Kanda et al. - 2019 | 3 |
| 6 | Burnet/Kirby 2023 report | missing | - |
| 7 | EASL HCV 2020 | EASL 2020 | 3 |
| 8 | Hong 2018 | Hong et al. - 2018 | 1 |
| 9 | AASLD-IDSA 2020 | AASLD-IDSA HCV Guidance Panel - 2020 | 3 |
| 10 | Omata 2017 | missing | - |
| 11 | Cancer Council 2023 | missing | - |
| 12 | Farhang Zangneh 2019 | Farhang Zangneh et al. - 2019 | 3 (full card) |
| 13 | Mueller 2022 | Mueller et al. - 2022 | 3 (full card) |
| 14 | Chhatwal 2024 | Chhatwal et al. - 2024 | 3 (full card) |
| 15 | Singal and Ioannou 2019 | missing | - |
| 16 | Mendiratta-Lala 2024 | Mendiratta-Lala et al. - 2024 | 3 |
| 17 | Lee 2019 | Lee et al. - 2019 | 1 |
| 18 | Sangiovanni and Colombo 2021 | Sangiovanni & Colombo - 2021 | 1 |
| 19 | Ioannou 2019 | Ioannou et al. - 2019 | 1 |
| 20 | Nahon 2017 | Nahon et al. - 2017 | 1 |
| 21 | El-Serag 2016 | El-Serag et al. - 2016 | 1 |
| 22 | van der Meer 2017 | van der Meer et al. - 2017 | 1 |
| 23 | Khalili 2015 | Khalili et al. - 2015 | 1 |
| 24 | Tzartzeva 2018 | Tzartzeva et al. - 2018 | 1 |
| 25 | Giannini 2015 | Giannini et al. - 2015 | 1 |
| 26 | Bruix 2014 | Bruix et al. - 2014 | 1 |
| 27 | Singal 2009 | Singal et al. - 2009 | 1 |
| 28 | Singal 2019 mailed outreach | Singal et al. - 2019 - Mailed Outreach | 2 |
| 29 | AIHW BreastScreen 2023 | missing | - |
| 30 | AIHW cervical 2022 | missing | - |
| 31 | Wolf 2021 | Wolf et al. - 2021 | 2 |
| 32 | Singal 2012 | Singal et al. - 2012 | 2 |
| 33 | Robinson 2019 | Robinson et al. - 2019 | 2 |
| 34 | Kennedy 2013 | Kennedy et al. - 2013 | 2 |
| 35 | Flores HOMER-2 2022 | missing | - |
| 36 | Majeed 2019 | Majeed et al. - 2019 | 2 |
| 37 | Del Poggio 2021 | Del Poggio et al. - 2021 | 2 |
| 38 | Rich 2020 | Rich et al. - 2020 | 1 |
| 39 | Singal GALAD 2022 | missing | - |

Missing, confirmed against the folder listing: 4, 6, 10, 11, 15, 29, 30, 35, 39 (nine).

## Supplement references
The supplement lists 10 references (not 9). [1] Giannini 2015 (Tier 1 PDF), [2] Khalili 2015 (Tier 1 PDF), [3] Hong 2018 (Tier 1 PDF). [4] Chukova et al. 2022 hypogeometric distribution, [5] DescTools, [6] Nelder and Mead 1965, [7] R, [8] ppcor, [9] hypogeom, [10] GenBinomApps: methods or software, not in the folder (missing, not needed).

## Addendum papers (screened against the gap list)
Huang 2018 (Perth; primary source of the Worthington/Nguyen no-surveillance stage targets), Haq 2021 (UK; surveillance, adherence and survival; earlier drafts gave a wrong year), Low 2021 (Australian surveillance up-to-date time), Lim 2025 (Asia-Pacific surveillance and survival; extra, low yield), D'Amico 2006 (cirrhosis natural history; primary source of the competing-death targets; added 2026-11-26). The Lee 2019 supplement (S1-S7) was added on 2026-11-26. Cheng 2018 (University of Sydney PhD thesis, chapter 3 only: a Sydney prospective surveillance cohort, two clinics not named here) was added on 2026-12-01; it is not peer reviewed. Nathani 2021 (TVDT meta-analysis; primary source of Sangiovanni's pooled 4.6 months) was added the same day.Appendices and supplements: Worthington 2025 Appendix A, Nguyen 2023 Appendix A-G, Hui 2025 price Supplementary Tables 1-5 and Figures 1-3. They overlap with sources already in use (Hong 2018, Tzartzeva 2018, D'Amico 2006, Farhang Zangneh 2019, Giannini 2015), so they are not counted as independent evidence; the cards say where.

## Uncited by the paper, screened
Full card: Lockart 2022 (post-cure HCC incidence meta-analysis), Uyei 2019 (US spec 0.96, work-up 0.80), Goossens 2017 (US spec 0.91, diagnostic MRI), Llovet 1999 (untreated survival), Sangiovanni 2004 (surveillance cohort). Short card: Marrero 2018, Lubel 2021, Adhoute 2017, Calvaruso 2018, Ioannou 2018, Singal 2021 barriers, Fattovich 2004, Nahon 2018. Kanwal 2020: card by the Tier 1 worker.
No card:
- Alonso Lopez 2020: noninvasive-marker model for very low post-response HCC risk; risk-stratification context.
- AIHW Cancer in Australia 2021: 5-year liver cancer survival 18% (2012-2016); background.
- Bang and Song 2017: meta-analysis of antiviral therapy and HCC; pre-DAA context.
- Cho 2017: conditional survival, BCLC B/C on arterial infusion chemotherapy; treated cohort, low relevance.
- EASL-EORTC 2012: superseded guideline.
- Goossens 2017 duplicate copy: duplicate file.
- Heimbach 2018: AASLD treatment guideline; treatment context.
- Hepatitis C consensus statement 2020 (Australia): HCV management policy.
- Hoofnagle and Seeff 2006: peginterferon and ribavirin review; historical.
- Ide 2019: Japanese DAA cohort, 36-month HCC incidence 4.9% overall and 10.0% with cirrhosis; short-term post-DAA context.
- Isfordink 2021: review on continuing surveillance after cure; context.
- Jeffrey 2020: Australian surveillance, 47% of cirrhosis undiagnosed, quotes US sens and spec 94% each; policy context.
- Kokudo 2019: Japanese guideline.
- Kwon 2019 and Scott 2022: Australian HCV elimination and DAA cost-effectiveness models; no HCC parameters used.
- Li 2018: ERCHIVES, no short-term HCC increase after DAA.
- Lin 2004: RFA vs ethanol injection; treatment.
- Lok 2009: HALT-C HCC incidence in advanced disease; pre-DAA.
- Sarin 2020: Asia-Pacific liver disease commission; background.
- Singal 2019 AGA update and Singal 2019 DAA recurrence: DAA and HCC recurrence; not a calibration source.
- cancers-14-02634-s001.zip: supplement of an ablation cost-effectiveness paper (not a PDF paper); low relevance.
Duplicates: Goossens 2017 (two files), Hong 2016 (early-view copy).
