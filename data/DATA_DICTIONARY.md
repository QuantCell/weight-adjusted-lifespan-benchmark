# Analysis workbook

`benchmark.xlsx` is the input for the analysis scripts. The Baseline and Excluded Studies sheets record calibration eligibility and extracted values. The calibration uses publication-level median ratios separately for males and females. The workbook records the contribution of individual experiments, the source of each cohort-size reading, and the final eligibility and appraisal decisions.

## Calibration endpoints

The Baseline sheet is the analysis record for the 45 experiments from 23 publications. Use the PubMed ID to find each publication and the `lifespan_endpoint_type` and `weight_endpoint_basis` fields to trace each comparison. The table clarifies selected endpoints where the distinction matters or the appraisal wording differs from the analysis record.

| Publication (PMID) | Endpoint used in the analysis |
|---|---|
| Merry 1979 (513013) | Lifespan is the probit-fitted median survival age (LD50). Restriction from weaning held weight at 50% of the control weight. |
| Turturro 2002 (12403793) | Table 1 longevity-group medians and second-year mean weights. For females, 23.1 g versus 30.2 g gives a 23.51% reduction from the stated grams. |
| Ikeno 2005 (16424282) | Table 2 medians are used within each housing condition. The median for restricted group-housed mice is derived from the reported 53-day difference. Table 1 gives lifetime-average weights. |
| Flurkey 2010 (20819793) | Table 1 gives the mean lifespans and group weights. The weight comparisons use day 240 or 480, depending on the cohort. |
| Chiba 2014 (24682105) | The report states the lifespan change at the 50th percentile. Weights come from Fig. 1C and 1D. |
| Shimokawa 2015 (25808402) | Median lifespans were read from Fig. 1A. Weights were read separately from Supplementary Fig. S5 at week 84. |
| Richardson 2016 (26695614) | Table 1 gives mean lifespans. Weights come from Fig. 1 at about 20 months. |
| Yu 2019 (31577953) | Fig. 7E gives sex-specific median lifespans. Weights use the lifetime curves in Supplementary Fig. S5A and S5B, up to the control group's weight peak. |
| Pak 2021 (34663973) | Median survival was 850 days ad libitum and 1,022 days with restriction. Averaging the group mean weights at days 450 and 510 in Fig. 5B source data gives 44.00 g ad libitum and 32.45 g restricted, confirming the recorded 26.26% reduction. [Pak et al.](https://www.nature.com/articles/s42255-021-00466-9) |
| Duregon 2023 (37437544) | Supplementary Table 2 gives median lifespans of 123 weeks ad libitum and 128 and 129 weeks in the two late-start restriction groups. Weights come from Fig. 1B. |
| Di Francesco 2024 (39385029) | Both weight contrasts use Fig. 2a source data. The 20% restriction group was compared at 15 months, and the 40% group reached the same recorded contrast at 15 and 16 months. |

## DrugAge

- [DrugAge Build 6](https://genomics.senescence.info/drugs/data/data_drugage.php), live JSON data, 3,441 records. SHA-256 `8268eabede4bec746cef6cb38c5c382b944a7d6c5b875e214e6f093bb17bdcfc`.
- The 274 mouse records with numeric lifespan and body-weight changes were evaluated. The duplicate female thioproline record (DrugAge ID 4119, PMID 17115892) was dropped. Fifteen experiments with concurrent control lifespan below 500 days were excluded. The Sample sheet contains the resulting 258 experiments. The Application exclusions sheet preserves the short-control records, including the male thioproline record (ID 4118), for the sensitivity analysis.
- `weight_change_percent` is the percentage difference in treatment versus control group mean weight, negative when the treatment group is lighter. The DrugAge weight entry reflects the largest post-treatment separation where the data support it. `lifespan_change_percent` is the reported percentage difference in mean or median lifespan from the concurrent control. `lifespan_significance` is the DrugAge significance flag.
- The expected change in lifespan associated with the observed weight difference is `coefficient × max(0, −weight_change_percent)`. The residual subtracts this value from the reported lifespan change. Operational coefficients are 0.66 for males, 1.01 for females and 0.84 for mixed or pooled groups.

The Dietary comparators sheet contains contextual experiments. Their weights follow the largest post-treatment treatment–control separation when available. The every-other-day feeding example uses the reported survival-quartile weights. These records are outside the DrugAge application and CR calibration samples.
