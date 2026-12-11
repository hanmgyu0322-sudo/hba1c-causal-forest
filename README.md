# HbA1c measurement and 30-day readmission: causal forest heterogeneity analysis

Code and documentation for the manuscript *"Heterogeneity in the association between HbA1c measurement and 30-day readmission in hospitalized patients with diabetes using causal forests: Data-driven exploration versus pre-specified subgroup analysis"* (Mingyu Han, Kangjin Kim). Manuscript submitted to *PLOS ONE*.

## Folder structure

```
Input_data/               put diabetic_data.csv and IDS_mapping.csv here (not included; see Data)
Codebook_for_inputdata/   codebook_variables.csv         variable definitions and recoding rules
                          codebook_sample_selection.csv  sample selection steps and counts
                          codebook_id_codes.csv          admission/discharge ID codes -> analysis categories
Code/                     00_run_all.R, analysis scripts 01-09, plos_style.R (table/figure formatting)
```

Results are not stored in this repository. Running `00_run_all.R` creates an `Output/` folder and writes all intermediate files (.rds), tables, figures and `sessionInfo.txt` there.

## Data

Diabetes 130-US Hospitals for Years 1999-2008, UCI Machine Learning Repository (Clore et al., 2014; https://doi.org/10.24432/C5230J), licensed under CC BY 4.0. The raw files are not redistributed here. Download the dataset from the UCI page and place `diabetic_data.csv` and `IDS_mapping.csv` in `Input_data/`. The data are de-identified and publicly available.

## How to reproduce

1. Install R (4.6.2 was used) and the packages: `install.packages(c("grf", "ggplot2", "flextable", "rpart"))` (`splines` comes with R).
2. Clone or download this repository, put the two raw files in `Input_data/`, and set the working directory to the repository folder (RStudio: *Session > Set Working Directory > Choose Directory*).
3. Run `source("Code/00_run_all.R")`.

All scripts run in order. `Output/` is created automatically and all results are written there. Steps 05, 07, 08 and 09 fit many Causal Forests and take the longest. At the end, `Output/sessionInfo.txt` records the run time of each script, the R version and the package versions.

To re-run a single step, set the working directory to `Output/` and `source("../Code/0X_....R")`. Each script reads its inputs from files made by earlier steps (see below).

## Scripts, inputs and outputs

| Script | Input | Output | In the manuscript |
|---|---|---|---|
| 01_data_inspection.R | Input_data/diabetic_data.csv | (console only) | - |
| 02_analysis_sample.R | Input_data/diabetic_data.csv | analysis_sample.rds, exclusion_flow.csv | Methods: Study population |
| 03_variable_coding.R | analysis_sample.rds | analysis_coded.rds | Methods: Variables (rules in Codebook_for_inputdata/) |
| 04_table1.R | analysis_coded.rds | Table1.docx/.csv | Table 1 |
| 05_main_analysis.R | analysis_coded.rds | main_results.rds, S1_Fig.tif/.png | S1 Fig (results used by 06-08) |
| 06_strack_and_final_outputs.R | analysis_coded.rds, main_results.rds | Table2-4 (.docx), Table2.csv, Table4.csv, Fig1.tif/.png, Fig2.tif/.png | Tables 2-4, Figs 1-2 |
| 07_sensitivity.R | analysis_coded.rds, main_results.rds | Table5.docx/.csv, S2_Fig.tif/.png, FigureS2_seeds.csv | Table 5, S2 Fig |
| 08_cutoff_and_heterogeneity.R | analysis_coded.rds, main_results.rds | Fig3.tif/.png, S1_Table.docx, TableS1_cutoffs.csv, S2_Table.docx, TableS2_heterogeneity_checks.csv, S3_Fig.tif/.png | Fig 3, S1-S2 Tables, S3 Fig |
| 09_evalue_and_semisynthetic.R | analysis_coded.rds | S3_Table.docx, TableS3_evalue.csv, S4_Table.docx, TableS4_semisynthetic.csv, S4_Fig.tif/.png, semisynthetic_runs.csv | S3-S4 Tables, S4 Fig |

`plos_style.R` is sourced by scripts 04-09. It formats the Word tables and saves each figure as a TIFF file for PLOS ONE (300 dpi, no title or caption inside the file) and a PNG file for viewing. CSV files keep the raw text.

Order of intermediate files: `analysis_sample.rds` (02) -> `analysis_coded.rds` (03) -> `main_results.rds` (05).

## Random seeds

- Discovery-validation split and the main Causal Forests: `set.seed(2026)` and `seed = 2026` (05, 08).
- Repeated splits in the sensitivity analysis: seeds 1-10 (07, S2).
- Random noise variables: `set.seed(2026)` (08, B3).
- Semi-synthetic analysis: `set.seed(1000 * scenario + replicate)` for each outcome draw and split (09).

grf results can differ slightly across package versions; the versions used are in `Output/sessionInfo.txt` (grf 2.6.1, ggplot2 4.0.4, flextable 0.10.4, rpart 4.1.27).

## License

Code: MIT License (see `LICENSE`). Data: CC BY 4.0, owned by the original providers (Clore et al., 2014).
