# Somatic symptom burden in irritable bowel syndrome

[![DOI 10.5281/zenodo.25695948](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25695948-007EC6.svg)](https://doi.org/10.5281/zenodo.25695948)

[Analysis.R](Analysis.R) contains the statistical analysis for a cross-sectional study of 304 adults with Rome IV irritable bowel syndrome (IBS) in Isfahan, Iran. The study examines how illness anxiety, perceived stress and emotional processing difficulties relate to the frequency of somatic symptoms.

**Software author:** [Reyhaneh Akbari](https://orcid.org/0009-0002-4636-8102)  
**Version:** 1.0.0  
**License:** [MIT](LICENSE)  
**Source code:** [rihaakabri/ibs-somatic-symptoms-r on GitHub](https://github.com/rihaakabri/ibs-somatic-symptoms-r)  
**Related preprint:** [Somatic Symptom Burden in Irritable Bowel Syndrome: The Roles of Emotional Processing, Illness Anxiety, and Perceived Stress](https://doi.org/10.64898/2026.12.18.26370887)

## What the script does

- Scores the six somatic items of the BSI-18, the Whiteley Index, the Perceived Stress Scale and four emotional processing dimensions. It calculates internal consistency and examines the structure of the stress scale.
- Fits an additive regression model and uses model-specific multiple imputation. Each of six analyses retains 1,000 draws across four chains. The script pools estimates using Rubin’s rules with HC3 robust covariance estimates.
- Examines four exploratory interactions between illness anxiety and emotional processing dimensions, first separately and then together. It applies Holm correction within each set of four tests.
- Checks sensitivity to bowel symptom severity, exclusion of the gastrointestinal item and other modeling choices. The IBS Severity Scoring System (IBS-SSS) total is recalculated from individual responses.

The models estimate cross-sectional associations. They cannot establish causal effects or the temporal order of symptoms.

## Data access and privacy

**This repository contains code only.** Participant records, imputed datasets and analysis outputs are excluded. Running the full analysis requires authorized access to the original study extract. Do not upload the input or generated files to a public repository.

The script checks the original 310 records before excluding five participants younger than 18 and one with missing age. A file already restricted to the 304 adults will fail the first check. The script also checks sample counts and scoring discrepancies specific to this study.

## Running the analysis

The study run used R 4.6.0 via WebR 0.6.1. The script uses standard packages distributed with R. No additional R packages or network connection are required for a local run.

1. Create a new private directory outside the Git repository. The script overwrites matching output files.
2. Place a copy of `Analysis.R` and the authorized `data.csv` in that directory.
3. Open a terminal in that directory and run the following command.

```sh
Rscript --vanilla Analysis.R
```

The six imputation runs take most of the computation time. The script sets random seeds. Numerical results may vary slightly across R builds and numerical libraries.

### Input columns

Column names are case-sensitive. Blank fields and `NA` represent missing values.

| Columns | Coding |
| --- | --- |
| `casenumber`, `age`, `sex` | Unique study identifier, age in years, sex coded 1 for female and 2 for male |
| `IBSsubtype`, `disease_duration` | 1 constipation, 2 diarrhea, 3 mixed, 4 unclassified. Duration in months |
| `education`, `maritalstatus` | Education from 1 (below diploma) to 6 (doctorate). Marital status coded 1 single, 2 divorced, 3 widowed, 4 married |
| `BSI1`–`BSI18` | Frequency ratings from 0 to 3. Somatic items are 1, 4, 7, 10, 13 and 16 |
| `EMO1`–`EMO26` | Ratings from 1 to 5. The four dimensions use the 23 items specified in `keys` |
| `WHT1`–`WHT7`, `PSS1`–`PSS10` | Ratings from 0 to 4. The script reverses PSS items 4, 5, 7 and 8 |
| `i1b`, `i2`, `i3b`, `i4`, `i5`, `IBSsss` | The calculated total is `i1b + 10*i2 + i3b + i4 + i5`. The stored total `IBSsss` is used for comparison only |

### Outputs

The script writes CSV summaries underlying Tables 1–3 and S1–S15, four PDF figures and a record of the R environment in `session.txt`. The manuscript tables were formatted separately.

| File | Contents |
| --- | --- |
| `Figure_1.pdf` | Participant flow, including recruitment counts from study documentation |
| `Figure_2.pdf` | Interaction estimates |
| `Figure_S1.pdf` | Conditional illness anxiety slopes |
| `Figure_S2.pdf` | Model diagnostics |

## Citation

Akbari, R. (2026). *Somatic symptom burden in irritable bowel syndrome: R analysis code* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25695948

[CITATION.cff](CITATION.cff) provides the software citation in machine-readable form. Cite the linked preprint separately when discussing the study or its findings.
