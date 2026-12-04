# Changelog

## 2.0.1
- One study (Sabater-Gárriz 2024, adults with cerebral palsy; S-R4) is recoded from stratum T1 to mixed populations: 24 of its 53 participants were judged able to self-report and asked to rate their pain, and its test set was not reported by self-report ability. Its only result, which was not in the analysis input, is coded U. The study counts by stratum (T1, 5; mixed populations, 9), Table 1 and Fig. 3a change; no analysed value, analysis group or GRADE rating changes (Correction_log, 373 rows).
- README sheet of Supplementary Data 1: the coding rule for U is stated for results and for studies separately. README.md: Table 4 has 25 comparisons.

## 2.0
- Search updated to 19 October 2026 in 11 databases; 430 included studies (publication families) in 456 reports. Of the 188 studies of version 1, 151 remain main reports, 5 are companion reports, 31 were excluded under the operational definitions and 1, published in 2012, was excluded by publication date.
- Studies and results are classified by clinical task (strata T1–T5; mixed populations; self-report ability not reported) and by reference standard; no estimate is pooled across strata.
- Overlapping cohorts are recorded in a cohort-relation register and grouped into conservative clusters; each analysis uses one result per study and one per independent cohort.
- Validation level, estimation unit and reported variance are recorded for each result; a study-level inventory of methodological vulnerabilities, QUADAS-2 for the 175 studies outside stratum T5, and CLAIM 2024 completeness were added.
- Certainty of evidence (GRADE) for 78 bodies of evidence: 76 rated for the clinical question of their stratum (60 very low, 16 low), 2 not rated; applied to the diagnostic-accuracy outcomes (93 of the 216 primary results).
- One analysis group (T3, AUROC against standardised noxious stimulation under anaesthesia) reached the threshold for meta-analysis (five independent cohorts with an admissible variance, set in PROSPERO Amendment 1). It reached the threshold after the data lock, when a reported 95% CI whose coverage was labelled inconsistently in its report was admitted (Correction_log). It was meta-analysed with the registered model (REML, Knapp–Hartung; prediction interval with k − 2 degrees of freedom), with the sensitivity analyses listed in README.md.
- Supplementary Data 1 gives, for each result, the source location, the selection state and reason, and the variance decision, together with the cohort-relation register, the same-patient comparisons of Table 4, the appraisal judgements, the extracted 2 × 2 tables, the study-level variables of Table 1, the public datasets used and a log of the corrections made after the data lock; Supplementary Data 2 gives the extraction basis in English and Chinese.
- An R script reproduces the statistical analyses, and a Python script recomputes the dataset-derived values in the Results, every cell of Table 1, the comparisons of Table 4, the analysis-group summaries and the meta-analysis and redraws the figures.

## 1.0
- 188 included studies; dataset and code of the first version of the review.
