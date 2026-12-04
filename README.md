# AI pain and nociception assessment by clinical task: data and code, version 2.0.1

Reproduction code and outputs for "Systematic review and meta-analysis of artificial intelligence pain and nociception assessment accuracy by clinical task". Version 2.0.1 covers 430 included studies, with searches updated to 19 October 2026. Earlier repository commits and Zenodo versions accompany the first version of the review (188 studies).

## Data access

The two Supplementary Data workbooks are archived in the [Zenodo version 2.0.1 record](https://doi.org/10.5281/zenodo.24823605). Zenodo lists the files as embargoed until 1 June 2027. Readers with access can extract the workbooks from the Zenodo archive. To reproduce the Python outputs, place Supplementary Data 1 at `data/Supplementary_Data_1_analysis_dataset.xlsx` in a local checkout. The R script uses the included CSV inputs.

## Source workbooks on Zenodo

- `data/Supplementary_Data_1_analysis_dataset.xlsx`: the analysis dataset (Supplementary Data 1). The README sheet describes each sheet and the Data_dictionary sheet defines the columns of every sheet. Sheets: Studies (430 included studies); Result_groups (819 extracted results, 813 distinct); Primary_results (216 results from 179 studies and 113 independent cohorts, the primary analysis input); Analysis_groups (147); Test_contexts_clusters (1,847 test contexts in 561 overlap clusters); Overlap_register (11,088 linked pairs of test contexts, with the basis of each link); GRADE_profiles (81 identifiers, 78 bodies of evidence in use); GRADE_coverage; Correction_log (373 corrections made after the data lock, with old and new values and the basis); Study_characteristics (the study-level variables of Table 1); Public_dataset_use; Table3_cohort_display (the 59 AUROC results behind Table 3 and Fig. 5); T3_synthesis_candidates (every AUROC that the five reports of the meta-analysis give for the index, and the one used); Same_patient_comparisons (the 25 comparisons of Table 4, with the location of each value); Two_by_two_tables (66); Source_locators; QUADAS2_domains and QUADAS2_signalling (175 studies); Vulnerability_indicators; CLAIM_items.
- `data/Supplementary_Data_2_extraction_basis.xlsx`: the extraction basis (Supplementary Data 2): definitions, thresholds, units and validation notes of the 216 primary results and the notes recorded with the QUADAS-2 judgements in English beside the original Chinese.

## Repository contents

- `code/reproduce_in_R.R` with `code/input_*.csv`: the meta-analysis of the one analysis group that met the threshold for meta-analysis (T3, AUROC against standardised noxious stimulation under anaesthesia; five independent cohorts; REML, Knapp–Hartung confidence interval, prediction interval with k − 2 degrees of freedom), its DerSimonian–Laird comparison and its sensitivity analyses; the AUROC medians of Table 3; the CLAIM 2024 completeness summary. The inputs are exported without change from Supplementary Data 1.
- `code/reproduce_from_dataset.py` with `code/table1_as_published.csv` and `code/tableS16_as_published.csv`: recomputes from Supplementary Data 1 the counts and summary values in the Results that derive from the dataset (each listed with where it is reported), every cell of Table 1, the comparisons of Table 4, every cell of Supplementary Table S16 and the meta-analysis with its sensitivity analyses, and redraws Figs 2–5 and Supplementary Figs S1–S3. It exits with an error if any value differs from the published one.
- `code/expected_output/`: output of the R script (R 4.6.1, metafor 5.2-1) and, in `python/`, of the Python script (Python 3.13; versions in `code/requirements-python.txt`), including the figures as published.

## How to run
- R: from the `code` folder, `Rscript reproduce_in_R.R` (installs metafor from CRAN if missing).
- Python: from the `code` folder, `python3 reproduce_from_dataset.py` (reads `../data/Supplementary_Data_1_analysis_dataset.xlsx`; writes to `python_output/`). Requires pandas, openpyxl, NumPy, SciPy and Matplotlib. `python_counts_check.csv` lists every value checked (194 values).

## Sensitivity analyses of the meta-analysis
Rule-28D member removed (d) or replaced by the comparable result not selected (d′, the registered substitution); cluster-naive intervals removed (f); cohorts with fewer than 30 independent test patients removed (i2); selection directly by cohort (the second test set of Bergeron 2022, a re-analysis of the Renaud-Roy 2019 cohort, in place of Renaud-Roy 2019); Norbeck 2025 added (not eligible because its value differs between the text and the table of the report); the post-stimulus value for every cohort; the other stimuli of the qNOX cohort; all 32 combinations of one reported result per cohort; and, in the Python script, the cohort that reported a per-patient AUROC added.

## Where each table and figure comes from
| Item | Reproduced by | Source |
|---|---|---|
| Fig. 1 (PRISMA flow) | not recomputed | search and screening records (not part of the dataset); the full-text exclusions with reasons are listed in Supplementary Table S3 and the status of the 188 studies of version 1 in Supplementary Table S5 |
| Fig. 2 | Python | Primary_results, Studies |
| Fig. 3 | Python | Result_groups (external_test, external_test_type); Study_characteristics (product_family_evaluation); Public_dataset_use |
| Fig. 4 | Python | Vulnerability_indicators |
| Fig. 5, Supplementary Fig. S3 | Python (figure); R and Python (medians) | Table3_cohort_display, Primary_results, Study_characteristics |
| Table 1 | Python, every cell | Study_characteristics, Studies; reporting items as classified in Supplementary Table S10 |
| Table 2 | values cited in the Results: Python | estimates from Primary_results and Analysis_groups; certainty and domain judgements from GRADE_profiles (Supplementary Table S4) |
| Table 3 | R and Python | Table3_cohort_display (= `code/input_table3_auroc_rows.csv`) |
| Table 4 | Python (counts, directions, comparator classes, paired tests and differences) | Same_patient_comparisons (each value with its location in the report); the 11 comparisons not counted are in Supplementary Table S8 |
| Results text | Python (`python_counts_check.csv`) | values not derived from the dataset: search and screening numbers (Fig. 1), status of the studies of version 1 (Supplementary Table S5), manufacturer involvement (Supplementary Table S6, from the full texts and disclosures) and the comparisons not counted in Table 4 (Supplementary Table S8). Result selection and cohort clustering were done before export; each selection and cluster is recorded with its reason in Supplementary Data 1 |
| Supplementary Fig. S1 | Python | Result_groups, Primary_results; the reasons for excluding results come from the extraction records and are entered as constants |
| Supplementary Fig. S2, Table S14 (meta-analysis) | Python and R | Primary_results (analysis group T3, AUROC, noxious stimulus; the five results with variance_admissible_main = TRUE); T3_synthesis_candidates (= `code/input_T3_synthesis_candidates.csv`); Result_groups for Bergeron 2022 and Norbeck 2025 (= `code/input_T3_additional_results.csv`) |
| Supplementary Table S4 | — | GRADE_profiles (T1 bodies linked to Two_by_two_tables) |
| Supplementary Table S11 | Python (counts) | Result_groups (external_test_type) |
| Supplementary Table S12 | — | Two_by_two_tables |
| Supplementary Table S13 | — | Primary_results (flags used by the sensitivity analyses) |
| Supplementary Table S15 | Python (counts, the rule for domain judgements, applicability) | QUADAS2_domains, QUADAS2_signalling |
| Supplementary Table S16 | Python, every cell | Primary_results, Result_groups, Analysis_groups |
| CLAIM 2024 summaries | R and Python | Studies (claim_completeness), CLAIM_items |

## Changes from version 1
See CHANGELOG.md.

## Licence

The code in `code/` is released under the MIT License (`LICENSE`). The Zenodo data record lists CC BY 4.0. The item wording of CLAIM 2024 and QUADAS-2 is reproduced in Supplementary Data 1 for reference and remains under the terms of its original publications.
