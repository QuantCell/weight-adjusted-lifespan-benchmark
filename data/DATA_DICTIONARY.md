# Analysis workbook

`benchmark.xlsx` is the input for the analysis scripts. The Baseline and Excluded Studies sheets record calibration eligibility and extracted values. The calibration uses publication-level median ratios separately for males and females. The workbook records the contribution of individual experiments, the source of each cohort-size reading, and the final eligibility and appraisal decisions.

## DrugAge

- [DrugAge Build 6](https://genomics.senescence.info/drugs/data/data_drugage.php), live JSON data, 3,441 records. SHA-256 `8268eabede4bec746cef6cb38c5c382b944a7d6c5b875e214e6f093bb17bdcfc`.
- The 274 mouse records with numeric lifespan and body-weight changes were evaluated. The duplicate female thioproline record (DrugAge ID 4119, PMID 17115892) was dropped. Fifteen experiments with concurrent control lifespan below 500 days were excluded. The Sample sheet contains the resulting 258 experiments. The Application exclusions sheet preserves the short-control records, including the male thioproline record (ID 4118), for the sensitivity analysis.
- `weight_change_percent` is the percentage difference in treatment versus control group mean weight, negative when the treatment group is lighter. The DrugAge weight entry reflects the largest post-treatment separation where the data support it. `lifespan_change_percent` is the reported percentage difference in mean or median lifespan from the concurrent control. `lifespan_significance` is the DrugAge significance flag.
- The expected change in lifespan associated with the observed weight difference is `coefficient × max(0, −weight_change_percent)`. The residual subtracts this value from the reported lifespan change. Operational coefficients are 0.66 for males, 1.01 for females and 0.84 for mixed or pooled groups.

The Dietary comparators sheet contains contextual experiments. Their weights follow the largest post-treatment treatment–control separation when available. The every-other-day feeding example uses the reported survival-quartile weights. These records are outside the DrugAge application and CR calibration samples.
