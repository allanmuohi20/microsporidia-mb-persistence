# Persistence and spread of Microsporidia MB in *Anopheles arabiensis*: data and code

This repository holds the data and the single R script behind every statistic, figure and supplementary table in the manuscript and its Supplementary Information (SI). One command reproduces Figures 1-4, Figures S1-S2, Tables S1 and S3-S7, and a report listing every number quoted in the text.

## Repository contents

| Path | What it is |
|---|---|
| `code/03_Analysis_and_Figure_Code.R` | The analysis and figure script (the only code needed) |
| `data/Colony-table.xlsx` | Multigenerational colony screening, generations 1-36 (Fig. 1, 2, 4A; Table S1) |
| `data/Fitness-experiment.xlsx` | Life-history assays: Summary sheet, larval development, adult mortality, wing length, day-17 screening (Fig. 3; Tables S3-S6) |
| `data/Crossing-data.xlsx` | Reciprocal crosses and the G23/G24 pedigree (Fig. 4A-C, Fig. S1-S2, Table S7) |
| `data/Mating-data.xlsx` | Virgin versus mated adults (Fig. 4D) |
| `results/statistics_report.txt` | Full output of the reference run: every model, test and value |
| `results/statistics_values.csv` | Every reported value with its key (for example `A_gen_slope`) |
| `results/tables/` | Tables S1, S3-S7 and the data behind Fig. 1, S1 and S2 (CSV) |
| `results/figures/` | Figures 1-4 and S1-S2 (PDF and 600-dpi PNG) |

## How to run

1. Install R 4.5 or later, then the packages once:

   ```r
   install.packages(c("readxl", "dplyr", "tidyr", "ggplot2", "purrr", "survival",
                      "patchwork", "lme4", "lmerTest", "car", "emmeans"))
   ```

2. From the repository folder, in a terminal:

   ```
   Rscript code/03_Analysis_and_Figure_Code.R data output
   ```

3. The run takes about 4 minutes. Everything is written flat into `output/` (figures as PDF, PNG and TIFF, all CSV tables, `statistics_report.txt` and `statistics_values.csv`). Compare `output/statistics_report.txt` with `results/statistics_report.txt`; they should be identical apart from file paths. In `results/`, the tables and figures are sorted into `tables/` and `figures/` subfolders and the TIFF copies are not kept. Without the second argument the script writes to `figures_reproduced/` inside the data folder.

The script finds each workbook by name pattern (`Colony*`, `Fitness*`, `Crossing*`, `Mating*`), so keep the file names as they are. Run in RStudio without arguments and it asks you to pick each workbook. Contrasts are set to sum-to-zero (`contr.sum`) for the Type III tests.

## Coding of colonies and samples

- **Seven colony names**, used the same way in all four workbooks, the code, the output and the manuscript:
  1. Founder colony
  2. Line A
  3. Line B
  4. Line C
  5. Line D
  6. MFS (MFS+ and MFS−)
  7. RI (RI+ and RI−)
- **Lines A-D** are MB-positive lines never selected on MB status. In output tables and keys they appear as A, B, C and D.
- **MFS and RI** are the two MB-selected lines. `+` is the MB-positive line and `−` the MB-negative sister line kept in parallel from the same split.
- **Infection status.** The fitness screening uses `Real MB status` (Positive/Negative); the other workbooks use Positive = 1, negative = 0. Missing status, sex or Cq values are left missing, never set to 0.
- **Intensity.** Relative MB quantity = (1 + E_S7)^Cq_S7 / (1 + E_18S)^Cq_18S, analysed as log10(intensity + 1). Only samples with both Cq values at or below 28 are quantified.
- **Trays and cages.** Replicate 1 used two 400-larva trays per line and replicate 2 one 800-larva tray. Cage suffixes A/B in replicate 2 mark the fed and unfed halves of a cage.

## The fitness Summary sheet

The `Summary` sheet of `Fitness-experiment.xlsx` holds the cage and tray totals in two blocks.

- **Replicate 1 (rows 2-18).** Header in row 2: Replicate, Generation, Colony, Cage, No. of larvae, Dead larvae/missing, No. of pupae, Dark larvae, Total no. of eggs, then the sex ratio (Males, Females), the screening of live mosquitoes (Colony, Sex, Total no. screened, weak, strong, total positives, Prevalence %) and the screening of dead mosquitoes. MFS± are generation 8; RI±, Line A and Line D generation 31; Line B and Line C generation 32.
- **Replicate 2 (rows 22-36).** Header in row 22: Replicate, Generation, Colony, Trays, No. of larvae, Dead larvae/missing, No. of pupae, Dark larvae, Cage, Total no. of eggs, then blood feeding (Colony, Cage, No. of BF females, Total no. of females, Blood feeding success %).

The script reads the larvae set per tray and the egg counts from this sheet; everything else comes from the record-level sheets.

## Data corrections

Three slips in `Fitness-experiment.xlsx` were corrected in the workbook itself:

1. `Larval dvpt`: 1,529 larvae of the MFS+ trays (replicate 1 generation 8, replicate 2 F15) were labelled RI+; they are now MFS+.
2. `Winglength(F1)`: the sample "Col A F32 F1" was labelled Line D; it is now Line A.
3. `Screening results`: one colony entry read "L"; it is now MFS+.

## The statistics, step by step

Each step names the question, the data used, the model, and the result from the reference run. The key in square brackets is the label to search for in `results/statistics_report.txt`.

### Step 1. Does MB prevalence rise across generations? (Fig. 2A, Table S1)

- **Data.** 12,555 mosquitoes from the seven MB-positive screening populations, generations 1-32 [`A_n`].
- **Model.** Binomial GLM: `positive ~ population + generation`, with generation centred. Likelihood-ratio (Type II) tests for each term; adjusted prevalences from `emmeans`; all 21 population pairs with Tukey adjustment.
- **Result.** Odds of infection rose 8% per generation, OR 1.08 (1.075-1.087), chi2(1) = 850.5, p < 0.001 [`A_gen_slope`, `A_gen_LR`]. Founder-colony prevalence went from 24/149 (16.1%) at generation 1 to 240/280 (85.7%) at generation 32 [`A_founder_g1`, `A_founder_g32`]. Adjusted prevalence: founder colony 67.0%, Line A 31.8%, Line B 28.8%, Line C 31.8%, Line D 59.1%, MFS+ 54.3%, RI+ 52.4% [`A_adj_prev`]; pairwise contrasts are in Table S1 [`S1_01` to `S1_21`].
- **Sex.** In the founder colony males were less often infected than females, OR 0.70 (0.64-0.76), adjusting for generation [`A_sex_OR_factor`]; females were higher in 23 of 27 generations, exact binomial p < 0.001 [`A_sex_sign`].

### Step 2. Does infection intensity rise and then level off? (Fig. 2B)

- **Data.** Quantified MB-positive females of the five unselected populations (founder colony, Lines A-D), generations 1-30, generation 31 excluded, generations 26-30 pooled, batches of at least 10 females: 36 batch means from 2,597 females [`B_batches`].
- **Model.** Weighted segmented regression (rise, then plateau) with a population term. The breakpoint is found by grid search with a profile 95% interval, and the fit is compared with a straight line by an F test.
- **Result.** Intensity rose by 0.058 log10 units per generation up to a breakpoint at generation 15.5 (12.5-28.25), then levelled off [`B_breakpoint`, `B_slope`]. The segmented fit beat a straight line, F(1,31) = 4.85, p = 0.035 [`B_fit`].

### Step 3. Do high-intensity infections become more common? (Fig. 2C-D)

- **Data.** 5,362 quantified positives classed as incipient, low or high intensity [`C_n`, `C_class_counts`].
- **Model.** Binomial GLM of high versus lower class on generation, by sex; Mann-Whitney U and Fisher's exact test comparing generations 1-12 with 13-30.
- **Result.** The odds of a high-intensity infection rose 14% per generation in females and 13% in males [`C_high_Female`, `C_high_Male`]. The high-intensity share grew from 72.3% to 95.3%, and median relative quantity from 4.8 to 21.9 [`C_period_high`, `C_period_median`].

### Step 4. Does MB affect larval development and pupation? (Fig. 3A-B, Table S3)

- **Development.** 6,031 larvae that pupated in 12 trays [`D_dev_n`]. Linear mixed model `day ~ design * MB + replicate + (1 | tray)`, Satterthwaite F tests, Holm-adjusted MB+ versus MB- contrasts. No effect of MB, F(1,7) = 0.01, p = 0.91 [`D_dev_mb`]; mean development 10.6-10.9 days in all four lines [`D_dev_means`].
- **Pupation.** 6,400 larvae in 12 trays [`D_pup_n`]. Binomial GLMM `cbind(pupated, failed) ~ design * MB + replicate + (1 | tray)`, Type III Wald chi-square. Design x MB interaction chi2(1) = 6.73, p = 0.0095 [`D_pup_int`]. RI− pupated less well (86.6%) than RI+ (97.6%), OR 9.75, Holm p = 0.003; MFS lines did not differ (95.6% vs 97.2%) [`D_pup_rates`, `D_pup_RI`, `D_pup_MFS`]. Tray-level counts for all eight lines are in Table S3 [`S3_01` to `S3_31`].

### Step 5. Does MB affect blood feeding and egg laying? (Fig. 3C-D, Table S4)

- **Feeding.** 1,313 females in 8 replicate-2 cages [`D_feed_n`]. Cage proportion fed modelled as `rate ~ design * MB`. No effect of MB, p = 0.74 [`D_feed_fit`]. Cage values in Table S4 [`S4f_01` to `S4f_08`].
- **Eggs.** Eggs per female in the replicate-2 cages, `rate ~ MB + design` (n = 8). MB+ minus MB-: -3.2 eggs per female (-10.9 to 4.6), p = 0.34 [`D_egg_mb`]. Replicate 1 laid 11,520 eggs from 720 females and replicate 2 11,484 eggs from 1,311 females [`D_egg_totals`]; cage values in Table S4 [`S4e_01` to `S4e_12`].

### Step 6. Does MB shorten adult life? (Fig. 3E-F, Table S5)

- **Data.** 2,394 females in 28 cages, all followed to death [`E_n`].
- **Tests.** Log-rank test stratified by replicate; Cox models with cage-clustered errors and Schoenfeld checks as sensitivity analyses; paired t test of fed versus unfed cage means.
- **Result.** Median lifespan was 12 days for both MB- and MB+ females, log-rank p = 0.41 [`E_median`]; Cox HR 0.96 (0.68-1.35) [`E_cox_unstrat`]. Blood-fed females lived 3.1 days longer than unfed ones (13.9 vs 10.8 days), t(7) = 6.55, p < 0.001 [`F_paired`].
- **Line-level check (Table S5).** Welch and Mann-Whitney tests comparing the MB-negative lines with the range of the MB-positive lines; 7 of 8 MB-negative values fall inside the MB-positive range [`S5_dev` to `S5_inside`].

### Step 7. Does MB affect body size? (Fig. 3H, Table S6)

- **Data.** 201 wings, about 50 per line [`D_wing_fit`].
- **Model.** Linear model `wing ~ design * MB`, Type III F tests, Holm-adjusted contrasts.
- **Result.** MFS+ wings were 0.097 mm longer than MFS− (Holm p < 0.001); RI lines did not differ [`D_wing_MFS`, `D_wing_RI`]. Line means for all traits are in Table S6 [`S6_*`].

### Step 8. Do females carry heavier infections than males? (Fig. 3G)

- **Data.** 497 infected adults from six MB-positive lines at the day-17 census [`G_n`].
- **Model.** Linear mixed model `log10 intensity ~ sex + (1 | line)`, plus a paired Wilcoxon test on line means.
- **Result.** Females carried 0.62 log10 units more MB than males, F(1,493.5) = 118.1, p < 0.001 [`G_sex`]; higher in 6 of 6 lines [`G_wilcoxon`].

### Step 9. Which parent transmits MB? (Fig. 4A, Fig. S1, Table S7)

- **Data.** Four reciprocal crosses (both parents, mother only, father only, neither infected), 20 daughters and 20 sons each.
- **Tests.** Binomial GLM of offspring infection on cross x sex; Holm-adjusted pairwise cross comparisons; maternal and paternal effects by Fisher's exact test and a GLM with both parents.
- **Result.** Cross x sex interaction chi2(3) = 23.4, p < 0.001 [`H_int`]. An infected mother raised offspring infection from 37.5% to 71.2%, OR 4.22 adjusted for the father, p < 0.001; the father had no clear effect, OR 1.68, p = 0.13 [`H_maternal_glm`, `H_paternal_glm`]. Infected mothers passed MB to 97.5% of daughters but 45.0% of sons [`H_mothers`]. Pairwise results in Table S7 [`S7_1` to `S7_6`].
- **Male benchmark (Fig. S2).** Founder-colony male prevalence exceeded the maternal-transmission benchmark in 24 of 25 generations [`I_above_lower`].

### Step 10. Do grandparents and parental groups matter? (Fig. 4B-C)

- **Data.** 305 G24 offspring (148 daughters, 157 sons), each linked to the G23 groups of its mother and father.
- **Grandparents (Fig. 4B).** Difference in offspring infection when each grandparent was infected, with Fisher's exact test and a sex-interaction z test. The mother's mother raised granddaughter infection by 31.9 points (p < 0.001) and lowered grandson infection by 25.9 points (p = 0.001); the other three grandparents had no clear effect [`J_MGM_*`, `J_MGF_*`, `J_PGM_*`, `J_PGF_*`].
- **Parental groups (Fig. 4C).** Pearson correlation between a parent's group prevalence and offspring infection. Mother's group: r = 0.28 with daughters and -0.28 with sons (both p < 0.001); father's group: no correlation [`K_mother_*`, `K_father_*`].

### Step 11. Does mating change infection? (Fig. 4D)

- **Data.** 264 adults, 72 virgin and 72 mated females, 60 virgin and 60 mated males [`M_n`].
- **Tests.** Binomial GLM `positive ~ mating * sex` with likelihood-ratio tests; Fisher's exact test within each sex; linear model of log10 intensity on mating x sex.
- **Result.** Mating did not change prevalence: females 58.3% mated vs 54.2% virgin, males 60.0% vs 51.7% (mating chi2(1) = 0.99, p = 0.32) [`M_main`, `M_prev_female`, `M_prev_male`]. Mated females carried slightly less MB than virgins, -0.25 log10, Holm p = 0.009 [`M_int_female`].

## Conclusions supported by the code

1. MB prevalence and infection intensity rose steadily across generations in the colony, with intensity levelling off from about generation 15.
2. MB carried no detectable cost to development time, egg output, blood feeding, survival or body size.
3. Transmission is mainly maternal and stronger to daughters, with a grandmaternal effect through the mother's mother; mating does not change prevalence.

## Known limits

- Table S2 (third insectary, Mbita) comes from a workbook not included here; its values are carried over from the source documents.
- Adult mortality was recorded for replicate 2 only, females only, and has no Line D records.

## Licence and contact

Code and data are released under the MIT licence (see `LICENSE`). Questions: Allan Muohi Ng'ang'a, icipe, Nairobi.
