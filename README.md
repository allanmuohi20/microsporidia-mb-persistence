# Persistence and spread of Microsporidia MB in Anopheles arabiensis

Data and code for the manuscript. One script regenerates every statistic, Figures 1-4, Figures S1-S2 and Tables S1, S3-S7.

## Contents
- `03_Analysis_and_Figure_Code.R` : the analysis and figure script
- `data/colony-clean-table-data.xlsx` : multigenerational colony screening (Fig. 1, 2, 4A, Table S1)
- `data/Fitness-experiment_30-10-2026-cleaned.xlsx` : life-history assays (Fig. 3, Tables S3-S6)
- `data/crossing_collins_intensity_recalculated.xlsx` : reciprocal crosses and grandparent/parent effects (Fig. 4B-C, Fig. S1-S2, Table S7)
- `data/PB_data_mated_unmated.xlsx` : virgin versus mated adults (Fig. 4D)

## Run
R 4.5 or later. Install once:

```r
install.packages(c("readxl","dplyr","tidyr","ggplot2","purrr","survival","patchwork","lme4","lmerTest","car","emmeans"))
```

Then, from this folder in a terminal:

```
Rscript 03_Analysis_and_Figure_Code.R data output
```

Takes about 4 minutes. Outputs in `output/`: `Figure1-4` and `FigureS1-S2` (PDF, 600-dpi PNG, TIFF), `statistics_report.txt` (every value quoted in the manuscript and Supplementary Information), `statistics_values.csv`, and the Table S1, S3-S7 CSV files.

## Notes
- Line labels: raw fitness-workbook "B" is line D, Melanized is line B, Non-melanized is line C.
- Adult mortality exists for replicate 2 only (females, no line D).
- Table S2 (Mbita insectary) comes from a separate workbook not included here.
