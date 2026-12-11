# Measurement Validity, Retrospective Baseline Revision Bias, and Aging Outcomes of Inflammatory Digestive Disease: A 12-Year CHARLS Cohort Study with an NHANES Comparison

Lei Peng¹, Xinxin Liu¹, Wanrong Li¹, Fang Zhao¹, Xingtao Zhang¹, Jun Chen¹\*, Zhiguo Guo²\*

¹ School of Life Sciences and Food Health, Suzhou University, Suzhou, Anhui, China.  
² Suzhou Municipal Hospital of Anhui Province, Suzhou, Anhui, China.  
\* Corresponding authors.

This repository contains the statistical analysis code and aggregate results for a longitudinal study of digestive disease, blood markers, frailty, and mortality. The external comparison examines the wording of bowel disease questions in the 2009–2010 US National Health and Nutrition Examination Survey (NHANES). The Chinese survey checklist does not establish an endoscopically verified diagnosis.

## Check the publication estimates without individual records

Use Python with `openpyxl` and run the following command from the repository root.

```sh
python scripts/run_analysis.py verify
```

The command verifies the SHA-256 manifest and compares all headline contrasts in the numbers lock with the pooled estimates in the sensitivity workbook. Each workbook contains aggregate summaries, model estimates, diagnostics, or source metadata. The NHANES Inputs sheet records archive-relative file names and the original file digests. The variable maps describe survey items and the frailty index. Source paths in those maps describe the expected private study layout.

## Obtain the source data

1. Register with the China Health and Retirement Longitudinal Study (CHARLS), accept its data-use agreement, confirm your email, and request the survey releases. Obtain the 2011, 2013, 2015, 2018, 2020 and 2021–2023 waves, the 2011 and 2015 blood releases, the 2014 Life History survey, exit records and the Harmonized CHARLS D, End-of-Life and Life History releases with their documentation. Participants' records must remain in an authorized private workspace. [Official CHARLS application instructions](https://charls.pku.edu.cn/en/Faq/Frequently_Asked_Questions.htm) · [CHARLS terms](https://charls.charlsdata.com/users/sign_up/agreement/en.html).
2. Download the NHANES 2009–2010 public-use components listed below, the prescription drug dictionary, and the **2019 public-use** linked mortality file for that cycle. Review the CDC documentation, data-use terms, survey weights and linkage definitions. [NHANES cycle and documentation](https://wwwn.cdc.gov/Nchs/Nhanes/continuousnhanes/overview.aspx?BeginYear=2009) · [CDC mortality files](https://www.cdc.gov/nchs/linked-data/mortality-files/).
3. Arrange the licensed CHARLS files in a `CHARLS/` tree beside the new private analysis directory. The constants `RAW`, `W6`, `HARM`, `PACKS`, and the calls to `raw()` in `scripts/01b_stage_archives_and_feasibility.py` give the precise archive and extracted file names. Preserve the original 2011–2015 directories and provide the English and Chinese Wave 6 questionnaires, the Wave 2 release note and the harmonization do-file archive. The staging code reads source archives and writes extracted copies beneath the private project.
4. Place NHANES components under `raw_xpt/{Demographics,Questionnaire,Laboratory,Examination}/2009/` inside the configured NHANES archive. Required components are DEMO_F, ARQ_F, CRP_F, CBC_F, BMX_F, SMQ_F, BHQ_F and RXQ_RX_F. Put the dictionary at `raw_xpt/Questionnaire/1988/RXQ_DRUG.xpt` and the linkage at `linked_mortality/public_2019/NHANES_2009_2010_MORT_2019_PUBLIC.dat`. Verify file checksums against the Inputs sheet of the NHANES workbook.

## Reproduce the analysis with licensed inputs

Use macOS or Linux with fork-capable R. The recorded R and Python versions are listed under `environment/`. Use the model Python environment for the launcher and supply the separate Stata-reader Python interpreter in the configuration. Install the listed analysis packages in the appropriate environments. The figure/table proofs require Arial or Helvetica, and LibreOffice's `soffice` command. Microsoft Word is not required for statistical analysis.

```sh
cp config.example.yaml config.yaml
# Edit config.yaml to identify your private project and NHANES archive.
python scripts/run_analysis.py all --config config.yaml
```

Stages can also be run individually, in order.

| Stage | Input and output |
|---|---|
| inventory | Audit the source files and stage the specified archives once. |
| cohort | Check Wave 6 questions and revisions, align survey identifiers, and create private cohort and survival files. |
| primary | Estimate baseline and landmark associations, producing the primary workbook and CSV tables. |
| sensitivity | Run the initial imputation and sensitivity models. Save checksums of the aggregate inputs used by the next stage. |
| upgrade | Run the 60-iteration, 20-chain imputation analysis, pool models, and compute standardized incidence and sensitivity estimates. |
| tables | Generate aggregate plot inputs, tables, the numbers lock, and the original figure proofs. |
| nhanes | Fit interview and examination domain models, run the external survey comparison, and write the NHANES workbook. |
| figures | Render the final figures, including the graphical abstract, from analysis results. |

The private output directory contains participant-level intermediates and must remain private. The versions under `extended_data/` are release snapshots. Compare model estimates at the precision reported in the article. Source-code provenance hashes, temporary names, workbook timestamps and renderer-dependent graphics can differ between installations. The public code uses portable input paths and a locally generated pre-upgrade checksum file. It retains the source estimators, seeds, grouping rules and reference categories.

## Data and Code Availability

https://github.com/leipeng3255-commits/CHARLS-GI-Inflamm-Audit [Zenodo DOI pending repository sync/publication]

## Funding

This work was supported by the Natural Science Key Project of the Education Department of Anhui Province (Grant No. 2024AH051807); Doctoral Scientific Research Foundation of Suzhou University (Grant No. 2021BSK021); National College Students' Innovation and Entrepreneurship Training Program (Grant No. 202610379020); Provincial College Students' Innovation and Entrepreneurship Training Program (Grant No. S202610379082); and Anhui Provincial Health Science and Technology Project (Grant No. AHWJ2024Aa20059).

## Attribution and licensing

We thank the National School of Development and the China Center for Economic Research at Peking University for the CHARLS data and the US National Center for Health Statistics for NHANES. Cite the appropriate release documentation when using data obtained from either provider. Software is distributed under the [MIT License](LICENSE). Author-produced aggregate data are licensed under [CC BY 4.0](extended_data/DATA_LICENSE.txt). The original survey data and third-party questionnaire material remain subject to their providers' terms. Author and software citation metadata are in [CITATION.cff](CITATION.cff).
