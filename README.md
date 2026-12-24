# PharmWAS

[Paper in JMIR Medical Informatics](https://doi.org/10.2196/35190) · [Correction](https://doi.org/10.2196/38505) · [Analysis notebook](pharmwas.ipynb)

Which medicines prescribed early in a hospital stay merit closer study? We screened **87 treatments** given in the first 48 hours after admission for associations with 28-day mortality in patients hospitalized with COVID-19.

Four associations remained after adjustment for confounding and multiple comparisons. Two passed the study’s automated diagnostics. These observational signals motivate follow-up studies and do not establish treatment effects.

## Follow the analysis

1. Read [the study configuration](config/atc5was_v1.yaml) to see how exposure timing, drug sources and analysis options are set.
2. Open [the R notebook](pharmwas.ipynb) to follow cohort construction, descriptive analyses, screening and hypothesis generation.
3. Inspect [the analysis functions](R/was_functions.R) alongside the notebook.

## Reproduction limits

This repository documents the original analysis. Running it end to end requires authorized clinical data, local configuration and two scripts referenced by the notebook that are absent from this release (`R/load_packages.R` and `R/report_was.R`). The saved outputs offer a way to inspect the workflow without access to the data warehouse.

## Citation

Lerner I, Serret-Larmande A, Rance B, et al. *Mining Electronic Health Records for Drugs Associated With 28-day Mortality in COVID-19: Pharmacopoeia-wide Association Study (PharmWAS).* JMIR Medical Informatics, 2022, 10(3), e35190.
