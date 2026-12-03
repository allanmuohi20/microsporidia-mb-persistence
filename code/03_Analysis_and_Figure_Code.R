# MB statistics and figures
# Runs every analysis in the manuscript and Supplementary Information and draws
# Figures 1-4 and S1-S2 (PDF, PNG, TIFF), statistics_report.txt, statistics_values.csv
# and Tables S1, S3-S7 (CSV).
#
# Usage:  Rscript 03_Analysis_and_Figure_Code.R data output
#   data    folder with the four Excel workbooks
#   output  folder where results are written
#
# Intensity = (1 + E_S7)^CT_S7 / (1 + E_18S)^CT_18S, analysed as log10(intensity + 1).
# Colony names as in the workbooks and manuscript: Founder colony, Line A-D, MFS (MFS+/MFS-), RI (RI+/RI-).

packages <- c("readxl", "dplyr", "tidyr", "ggplot2", "purrr", "survival",
              "patchwork", "lme4", "lmerTest", "car", "emmeans")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
invisible(lapply(packages, library, character.only = TRUE))
options(contrasts = c("contr.sum", "contr.poly"))

# ---- 01. Settings and Workbook Selection ----
args <- commandArgs(trailingOnly = TRUE)
selection_mode <- interactive() && length(args) == 0L &&
  !nzchar(Sys.getenv("MB_DATA_DIR", unset = ""))

choose_workbook <- function(label, filename_pattern) {
  message("Select the Excel workbook for ", label, ".")
  path <- tryCatch(file.choose(), error = function(e) "")
  if (!length(path) || !nzchar(path)) stop("No workbook selected for ", label, ".")
  if (!grepl(filename_pattern, basename(path), ignore.case = TRUE)) {
    stop("Selected file does not look like the ", label, " workbook: ",
         basename(path), "\nPlease run the script again and select the correct workbook.")
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

if (selection_mode) {
  F_COLONY <- choose_workbook("clean colony screening", "colony.*\\.xlsx$")
  F_MAIN   <- choose_workbook("cleaned fitness", "fitness.*\\.xlsx$")
  F_CROSS  <- choose_workbook("recalculated crossing intensity", "crossing.*\\.xlsx$")
  F_MATE   <- choose_workbook("mated/unmated assay", "mating.*\\.xlsx$")
  DATA_DIR <- dirname(F_COLONY)
} else {
  DATA_DIR <- if (length(args) >= 1L && nzchar(args[1])) args[1] else
    Sys.getenv("MB_DATA_DIR", unset = "")
  if (!nzchar(DATA_DIR) && interactive()) {
    folder <- tryCatch(tcltk::tk_choose.dir(caption = "Select the folder containing the Excel workbooks"),
                       error = function(e) "")
    if (!is.null(folder) && length(folder) == 1L && nzchar(folder)) DATA_DIR <- folder
  }
  if (!nzchar(DATA_DIR)) DATA_DIR <- trimws(readline("Enter the full path to the folder containing the Excel workbooks: "))
  if (!dir.exists(DATA_DIR)) stop("Workbook folder does not exist: ", DATA_DIR)
  DATA_DIR <- normalizePath(DATA_DIR, winslash = "/", mustWork = TRUE)
}

find_book <- function(pattern, what) {
  hits <- list.files(DATA_DIR, pattern = pattern, ignore.case = TRUE,
                     full.names = TRUE)
  hits <- hits[!grepl("^~\\$", basename(hits))]
  if (!length(hits))
    stop("Could not find the ", what, " workbook in\n  ",
         normalizePath(DATA_DIR, mustWork = FALSE),
         "\nLooked for a .xlsx matching: ", pattern,
         "\nSet DATA_DIR to the folder that holds it, or run\n",
         "    DATA_DIR <- dirname(file.choose())", call. = FALSE)
  if (length(hits) > 1) {
    hits <- hits[order(file.mtime(hits), decreasing = TRUE)]
    message("  several matches for ", what, "; using ", basename(hits[1]))
  }
  hits[1]
}

if (!selection_mode) {
  F_COLONY <- find_book("colony.*\\.xlsx$",      "colony screening")
  F_MAIN   <- find_book("fitness.*\\.xlsx$", "fitness")
  F_CROSS  <- find_book("crossing.*\\.xlsx$", "crossing intensity")
  F_MATE   <- find_book("mating.*\\.xlsx$",     "mating")
}

FIGURE_DIR <- if (length(args) >= 2L && nzchar(args[2])) args[2] else
  file.path(DATA_DIR, "figures_reproduced")
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
FIGURE_DIR <- normalizePath(FIGURE_DIR, winslash = "/", mustWork = TRUE)
invisible(try(Sys.setlocale("LC_ALL", "C.UTF-8"), silent = TRUE))
sink(file.path(FIGURE_DIR, "statistics_report.txt"), split = TRUE)

save_publication_plot <- function(plot, stem, width, height) {
  ggplot2::ggsave(file.path(FIGURE_DIR, paste0(stem, ".png")), plot,
                  width = width, height = height, units = "in",
                  dpi = 600, bg = "white", limitsize = FALSE)
  ggplot2::ggsave(file.path(FIGURE_DIR, paste0(stem, ".tiff")), plot,
                  width = width, height = height, units = "in",
                  dpi = 600, bg = "white", compression = "lzw",
                  limitsize = FALSE)
  ggplot2::ggsave(file.path(FIGURE_DIR, paste0(stem, ".pdf")), plot,
                  width = width, height = height, units = "in",
                  device = grDevices::cairo_pdf, bg = "white", limitsize = FALSE)
}

pick_sheet <- function(path, patterns, what) {
  sh <- readxl::excel_sheets(path)
  for (p in patterns) {
    hit <- grep(p, sh, ignore.case = TRUE, value = TRUE)
    if (length(hit)) return(hit[1])
  }
  stop("no sheet for ", what, " in ", basename(path),
       " (sheets: ", paste(sh, collapse = ", "), ")", call. = FALSE)
}
CROSS_SHEET <- c("^intensity recalculated$", "^crossing density$", "intensity")

colony_file <- F_COLONY
fitness_file <- F_MAIN
mating_file <- F_MATE
COLONY_SHEET <- pick_sheet(F_COLONY,
  c("^colony analysis table$", "^sheet1$", "^all$"), "colony screening")
MATING_SHEET <- pick_sheet(F_MATE,
  c("mated.*unmated", "^sheet1$"), "mating data")
if (length(unique(normalizePath(c(colony_file, fitness_file, mating_file)))) != 3L)
  stop("Select separate colony, fitness and mating workbooks.")

message("Using:\n  ", paste(basename(c(F_COLONY, F_MAIN, F_CROSS, F_MATE)),
                            collapse = "\n  "))
message("Mating worksheet: ", MATING_SHEET)
SHEET <- COLONY_SHEET

# ---- 02. Data Preparation and Model Design ----
cat("\nMODEL DESIGN, MODEL SUMMARIES AND FURTHER TESTS\n")
add_density <- function(x) {
  x %>% mutate(
    valid_qpcr = is.finite(cq18) & is.finite(eff18) & is.finite(cqS7) & is.finite(effS7) &
      cq18 > 0 & eff18 > 0 & cqS7 > 0 & effS7 > 0,
    log_ratio = ifelse(valid_qpcr, cqS7*log1p(effS7) - cq18*log1p(eff18), NA_real_),
    intensity = exp(log_ratio),
    log_density = (pmax(log_ratio, 0) + log1p(exp(-abs(log_ratio))))/log(10)
  )
}

read_sheet <- function(file, sheet, skip = 0) {
  x <- as.data.frame(read_excel(file, sheet = sheet, skip = skip, col_types = "text",
                                na = c("", "NA", "N/A", "#N/A")))
  names(x) <- trimws(gsub("[[:space:]]+", " ", names(x)))
  names(x) <- make.unique(names(x))
  if (identical(file, fitness_file)) {
    zero_columns <- intersect(c("Pupation", "No.of dead larvae", "Dead pupae",
                                "Missing", "Escapees"), names(x))
    for (nm in zero_columns) x[[nm]][is.na(x[[nm]])] <- "0"
  }
  x
}

raw_colony <- read_sheet(colony_file, COLONY_SHEET)
raw_colony <- raw_colony %>%
  filter(is.finite(as.numeric(Genaration)),
         as.numeric(Genaration) >= 1, as.numeric(Genaration) <= 32)
colony <- raw_colony %>%
  transmute(
    id = as.character(dplyr::row_number()), strain = as.character(Strain), group = as.character(Group),
    cage_number = as.character(`Cage No.`),
    generation_original = as.numeric(Genaration),
    positive = as.numeric(`MB Status(NEG 0,POS 1)`),
    cq18 = as.numeric(`18S CT`), eff18 = as.numeric(`18S Eff`),
    cqS7 = as.numeric(`S7 CT`), effS7 = as.numeric(`S7 Eff`),
    sex = factor(ifelse(as.numeric(`Sex(F 0,M 1)`) == 0, "Female", "Male")),
    line = case_when(
      Strain == "Founder colony" ~ "Founder",
      Strain == "Line A" ~ "A",
      Strain == "Line B" ~ "B",
      Strain == "Line C" ~ "C",
      Strain == "Line D" ~ "D",
      Strain == "MFS" ~ "MFS",
      Strain == "RI" ~ "RI",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(group == "MB+", positive %in% c(0, 1), !is.na(line)) %>%
  mutate(
    line = factor(line, levels = c("Founder", "A", "B", "C", "D", "MFS", "RI")),
    generation = generation_original,
    generation_label = as.character(generation_original)
  ) %>% add_density()
print(summary(colony))
print(count(colony, line))

density <- colony %>% filter(positive == 1, is.finite(log_density), intensity > 0,
                             cq18 > 0, cqS7 > 0, cq18 <= 28, cqS7 <= 28, eff18 > 0, effS7 > 0,
                             generation <= 30, generation != 31) %>%
  mutate(
         density_class = factor(case_when(log_ratio <= log(0.1) ~ "Incipient",
                                          log_ratio <= log(0.805) ~ "Low", TRUE ~ "High"),
                                levels = c("Incipient", "Low", "High")))

print(summary(density$log_density))

summary_cells <- as.data.frame(read_excel(fitness_file, "Summary", col_names = FALSE,
                                         col_types = "text"))
num <- function(x) suppressWarnings(as.numeric(x))
tray_larvae <- data.frame(Colony = trimws(summary_cells[[3]]), Replicate = trimws(summary_cells[[1]]),
  Trays = trimws(summary_cells[[4]]), larvae_set = num(summary_cells[[5]])) %>%
  filter(Replicate %in% c("1", "2"), is.finite(larvae_set)) %>% distinct()
stopifnot(!anyDuplicated(tray_larvae[c("Colony", "Replicate", "Trays")]))

fitness_groups <- c("RI-", "MFS-", "RI+", "MFS+")
larvae <- read_sheet(fitness_file, "Larval dvpt") %>%
  filter(Colony %in% fitness_groups) %>%
  left_join(tray_larvae, by = c("Colony", "Replicate", "Trays")) %>%
  mutate(Colony = factor(Colony, levels = fitness_groups),
         design = factor(ifelse(grepl("^RI", Colony), "RI", "MFS")),
         mb = factor(ifelse(as.character(Colony) %in% c("RI-", "MFS-"), "MB-", "MB+"), levels = c("MB-", "MB+")),
         replicate = factor(Replicate),
         day = suppressWarnings(as.numeric(`Pupation day`)),
         pupae_count = as.numeric(Pupation),
         initial_larvae = larvae_set,
         pupated = as.integer(pupae_count > 0),
         unit = interaction(Colony, replicate, Trays, drop = TRUE))
development <- larvae %>% filter(pupated == 1, day > 0) %>%
  filter(complete.cases(day, design, mb, replicate, unit))
stopifnot(all(is.finite(larvae$pupae_count)), all(larvae$pupae_count >= 0),
          all(larvae$pupae_count == floor(larvae$pupae_count)))
if (any(larvae$pupae_count > 1))
  stop("Development requires individual records. Expand count rows before fitting individual times.")
if (anyNA(larvae[, c("Colony", "design", "mb", "replicate", "unit")]))
  stop("Missing larval identifiers must be resolved before tray-level analysis.")
if (!all(c("1", "2") %in% unique(as.character(larvae$replicate))))
  stop("This pre-specified two-replicate analysis requires larval replicates 1 and 2.")
pupation <- larvae %>% group_by(Colony, design, mb, replicate, unit) %>%
  summarise(n_initial_values = n_distinct(initial_larvae),
            n = first(initial_larvae),
            pupated = sum(pupae_count), observed_rows = n(), .groups = "drop")
stopifnot(all(pupation$n_initial_values == 1), all(is.finite(pupation$n)), all(pupation$n > 0),
          all(pupation$pupated <= pupation$n))
pupation <- pupation %>% mutate(failed = n - pupated, percent = 100*pupated/n,
  tray_id = factor(unit))

print(development %>% count(Colony, replicate, unit))
print(pupation)

adult_all <- read_sheet(fitness_file, "Adult mortality") %>%
  filter(Colony %in% c(fitness_groups, "Line A", "Line B", "Line C", "Line D")) %>%
  mutate(Colony = factor(Colony),
         design = factor(ifelse(grepl("^RI", Colony), "RI", "MFS")),
         mb = factor(ifelse(as.character(Colony) %in% c("RI-", "MFS-"), "MB-", "MB+"), levels = c("MB-", "MB+")),
         replicate = factor(Replicate), cage = interaction(Colony, Replicate, `Cage ID`, drop = TRUE),
         time = as.numeric(`Adult day of death`),
         event = 1 - as.numeric(`Censored(alive=1, dead=0)`),
         escape = suppressWarnings(as.numeric(Escapees)),
         sex = factor(case_when(
           tolower(as.character(`Sex(female=0,male=1`)) %in% c("0", "female") ~ "Female",
           tolower(as.character(`Sex(female=0,male=1`)) %in% c("1", "male") ~ "Male"))) %>%
  filter(time > 0, event %in% c(0, 1), is.na(escape) | escape == 0) %>%
  filter(complete.cases(time, event, mb, sex, replicate, cage))
adult <- adult_all %>% filter(Colony %in% fitness_groups, replicate == "2") %>% droplevels()
sex_audit <- adult_all %>% count(Colony, replicate, sex, event, name = "mosquitoes")
feed_cage_map <- adult %>% filter(sex == "Female", Colony %in% fitness_groups,
                                  tolower(trimws(as.character(`BF status`))) %in% c("fed", "unfed")) %>%
  group_by(Colony, cage) %>%
  summarise(feeding_status = names(sort(table(tolower(trimws(as.character(`BF status`)))), decreasing = TRUE))[1],
            n_labelled = sum(tolower(trimws(as.character(`BF status`))) %in% c("fed", "unfed")),
            discordant = sum(tolower(trimws(as.character(`BF status`))) != feeding_status, na.rm = TRUE),
            .groups = "drop")
bloodfeeding <- adult %>% filter(sex == "Female", Colony %in% fitness_groups) %>%
  left_join(feed_cage_map, by = c("Colony", "cage")) %>%
  filter(!is.na(feeding_status)) %>%
  mutate(feeding_status = factor(feeding_status, levels = c("unfed", "fed")),
         fed = as.integer(feeding_status == "fed")) %>% droplevels()
cat("\nCAGE-LEVEL FEED STATUS AUDIT\n")
print(feed_cage_map %>% filter(discordant > 0))
cat("Panel F subset:", nrow(bloodfeeding), "females in", n_distinct(bloodfeeding$cage),
    "cages; events =", sum(bloodfeeding$event), "; censored =", sum(bloodfeeding$event == 0), "\n")

print(table(adult$sex, adult$event))
print(count(adult, Colony, replicate))

wing_all <- read_sheet(fitness_file, "Winglength(F1)") %>%
  mutate(Colony = sub("^Line ", "", trimws(Colony)), wing = as.numeric(`Average wing length`)) %>%
  filter(is.finite(wing), wing > 0)
wing <- wing_all %>% filter(Colony %in% fitness_groups) %>%
  mutate(Colony = factor(Colony, levels = fitness_groups),
         design = factor(ifelse(grepl("^RI", Colony), "RI", "MFS")),
         mb = factor(ifelse(grepl("\\+$", Colony), "MB+", "MB-"), levels = c("MB-", "MB+")))

eggs_rep1 <- data.frame(Colony = trimws(summary_cells[[3]]),
  replicate = num(summary_cells[[1]]), eggs = num(summary_cells[[9]]),
  females = num(summary_cells[[11]])) %>%
  filter(replicate == 1, Colony %in% fitness_groups, is.finite(eggs), eggs >= 0,
         is.finite(females), females > 0) %>% distinct() %>%
  mutate(replicate = "1", cage = NA_character_, source = "colony aggregate")
h <- which(trimws(summary_cells[[1]]) == "Replicate" &
             trimws(summary_cells[[9]]) == "Cage")
stopifnot(length(h) == 1)
ends <- which(seq_len(nrow(summary_cells)) > h & trimws(summary_cells[[1]]) == "Replicate")
e <- if (length(ends)) min(ends) else nrow(summary_cells) + 1L
z <- summary_cells[seq.int(h + 1L, e - 1L), ]
eggs_rep2 <- data.frame(Colony = trimws(z[[3]]), replicate = z[[1]],
  cage = trimws(z[[9]]), eggs = num(z[[10]]), females = num(z[[14]])) %>%
  tidyr::fill(Colony, replicate, .direction = "down") %>%
  filter(num(replicate) == 2, Colony %in% fitness_groups, !is.na(cage), cage != "",
         is.finite(eggs), eggs >= 0, is.finite(females), females > 0) %>%
  mutate(replicate = "2", source = "recorded cage")
eggs <- bind_rows(eggs_rep1, eggs_rep2) %>%
  mutate(Colony = factor(Colony, levels = fitness_groups), replicate = factor(replicate),
    design = factor(ifelse(grepl("^RI", Colony), "RI", "MFS")),
    mb = factor(ifelse(as.character(Colony) %in% c("RI-", "MFS-"), "MB-", "MB+"), levels = c("MB-", "MB+")),
    rate = eggs/females)
stopifnot(nrow(eggs_rep1) == 4, nrow(eggs_rep2) == 8)
egg_replicate_rates <- eggs %>% group_by(Colony, design, mb, replicate) %>%
  summarise(eggs = sum(eggs), females = sum(females), .groups = "drop") %>%
  mutate(rate = eggs/females)
egg_cage_file <- file.path(dirname(fitness_file), "Egg_cage_counts.csv")
egg_cages <- NULL
if (file.exists(egg_cage_file)) {
  q <- read.csv(egg_cage_file, colClasses = "character", check.names = FALSE)
  stopifnot(all(c("Colony", "replicate", "cage", "eggs", "females") %in% names(q)))
  q <- q %>% filter(Colony %in% fitness_groups, replicate %in% c("1", "2")) %>%
    mutate(eggs = num(eggs), females = num(females),
      Colony = factor(Colony, levels = fitness_groups), replicate = factor(replicate),
      design = factor(ifelse(grepl("^RI", Colony), "RI", "MFS")),
      mb = factor(ifelse(as.character(Colony) %in% c("RI-", "MFS-"), "MB-", "MB+"), levels = c("MB-", "MB+")),
      cage_id = interaction(Colony, replicate, cage, drop = TRUE))
  stopifnot(nrow(q) > 0, !anyNA(q), all(q$cage != ""),
    all(q$eggs >= 0 & q$eggs == floor(q$eggs)), all(q$females > 0),
    !anyDuplicated(q[c("Colony", "replicate", "cage")]))
  totals <- q %>% group_by(Colony, replicate) %>%
    summarise(eggs = sum(eggs), females = sum(females), .groups = "drop")
  check <- full_join(egg_replicate_rates %>% select(Colony, replicate, eggs, females),
    totals, by = c("Colony", "replicate"), suffix = c("_source", "_cage"))
  stopifnot(nrow(check) == 8, !anyNA(check),
    all(check$eggs_source == check$eggs_cage), all(check$females_source == check$females_cage))
  egg_cages <- q
}

print(egg_replicate_rates)

screen <- read_sheet(fitness_file, "Screening results") %>%
  transmute(id = as.character(dplyr::row_number()),
            Colony = sub("^Line ", "", trimws(Colony)),
            sex = factor(tolower(trimws(Sex))), state = tolower(trimws(`Dead/Alive`)),
            positive = as.numeric(trimws(`Real MB status`) == "Positive"),
            day = as.numeric(`Day of death`),
            cq18 = as.numeric(`18S Cq`), eff18 = as.numeric(`18S Efficiency`),
            cqS7 = as.numeric(`S7 Cq`), effS7 = as.numeric(`S7 Efficiency`)) %>%
  add_density()
recorded_age <- screen %>% filter(positive == 1, is.finite(log_density), day > 0) %>%
  mutate(Colony = factor(Colony)) %>% filter(complete.cases(day, log_density, Colony, sex))
wing_density <- screen %>% filter(positive == 1, is.finite(log_density)) %>%
  group_by(Colony) %>% summarise(mean_density = mean(log_density), .groups = "drop") %>%
  inner_join(wing_all %>% group_by(Colony) %>%
               summarise(mean_wing = mean(wing), n_wing = n(), .groups = "drop"), by = "Colony")

mating <- read_sheet(mating_file, MATING_SHEET) %>%
  transmute(sex = factor(tolower(sexe)),
            mating = factor(tolower(`mating status`), levels = c("unmated", "mated")),
            status = tolower(`MB STATUS`),
            positive = case_when(status %in% c("positive", "strong") ~ 1,
                                 status == "negative" ~ 0, TRUE ~ NA_real_),
            cq18 = as.numeric(`18CT`), eff18 = as.numeric(`18EFF`),
            cqS7 = as.numeric(`S7CT`), effS7 = as.numeric(`S7EFF`)) %>%
  add_density() %>%
  filter(complete.cases(positive, sex, mating))
mating_density <- mating %>% filter(positive == 1, is.finite(log_density))

colony <- colony %>% mutate(generation_c = generation - mean(generation))
density <- density %>% mutate(generation_c = generation - mean(generation))
development <- development %>% filter(replicate %in% c("1", "2")) %>% droplevels()
pupation <- pupation %>% filter(replicate %in% c("1", "2")) %>% droplevels()
if (!nrow(adult) || anyNA(adult$cage)) stop("Check replicate 2 adult cage identifiers.")

cross_all <- read_excel(F_CROSS, sheet = pick_sheet(F_CROSS, CROSS_SHEET, "the crossing records"),
                        .name_repair = "minimal")
names(cross_all) <- trimws(names(cross_all))
cross_all <- cross_all %>% mutate(
  gen = as.numeric(generation_corrected), xid = trimws(as.character(`Cross identity`)),
  pos = as.numeric(`pos 1,neg 0`),
  sex = c("daughters", "sons")[as.numeric(`Sex(F 0,M 1)`) + 1],
  group = trimws(as.character(Group)))
cross23 <- cross_all %>% filter(gen == 23, pos %in% c(0, 1)) %>%
  mutate(maternal = factor(ifelse(grepl("^\u2640\\+", xid), "infected", "uninfected"),
                           levels = c("uninfected", "infected")),
         paternal = factor(ifelse(grepl("\u2642\\+", xid), "infected", "uninfected"),
                           levels = c("uninfected", "infected")),
         cross = factor(group, levels = c("C", "A", "B", "D"),
                        labels = c("both infected", "mother only", "father only", "neither")),
         sex = factor(sex, levels = c("daughters", "sons")))
stopifnot(nrow(cross23) == 160, all(table(cross23$cross, cross23$sex) == 20))

# ---- 03. Analysis Subsets and Model Settings ----
cat("\nANALYSIS SUBSET COUNTS\n")
subset_counts <- data.frame(
  Analysis = c("Colony prevalence", "Colony density and classes",
    "Larval development", "Pupation trays", "Adult survival (all lines, both reps)",
    "Adult feeding (replicate 2)", "Wing length", "Mating prevalence",
    "Mating density", "Reciprocal-cross offspring"),
  N = c(nrow(colony), nrow(density), nrow(development), nrow(pupation),
    nrow(adult_all), nrow(bloodfeeding), nrow(wing), nrow(mating),
    nrow(mating_density), nrow(cross23))
)
print(subset_counts, row.names = FALSE)
cat("\nDEVELOPMENT SUBSETS\n")
print(development %>% count(Colony, replicate))
cat("\nADULT SURVIVAL SUBSETS (PANEL E: BOTH REPLICATES; PANEL F: REPLICATE 2)\n")
print(adult_all %>% count(Colony, replicate, sex))
cat("\nEGG TOTALS BY REPLICATE\n")
print(egg_replicate_rates %>% group_by(replicate) %>%
  summarise(eggs = sum(eggs), females = sum(females), .groups = "drop"))

tray_control <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000),
  check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore")
models <- list()
fit_failures <- list()
optional_fit <- function(name, expr) tryCatch(force(expr), error = function(e) {
  fit_failures[[name]] <<- conditionMessage(e)
  warning(name, " not fitted: ", conditionMessage(e))
  NULL
})

# ---- 04. Colony Prevalence ----
models$Prevalence <- glm(positive ~ line + generation_c, family = binomial, data = colony)

print(summary(models$Prevalence))
print(AIC(models$Prevalence)); print(BIC(models$Prevalence))
print(car::Anova(models$Prevalence, type = 2, test.statistic = "LR"))

emm_Prevalence <- emmeans(models$Prevalence, ~ line, at = list(generation_c = 0), lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Prevalence, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Prevalence, adjust = "none"), by = NULL,
  adjust = "tukey", type = "response", infer = c(TRUE, TRUE)))
print(summary(emtrends(models$Prevalence, ~ 1, var = "generation_c"), infer = c(TRUE, TRUE)))

# ---- 05. Colony Density: Segmented Rise-Then-Plateau Primary Fit ----
UNSELECTED_DENSITY_LABELS <- c("Founder colony", "Line A", "Line B", "Line C", "Line D")
plateau_input <- density %>%
  filter(sex == "Female", line %in% c("Founder", "A", "B", "C", "D"),
         generation >= 1, generation <= 30, generation != 31,
         cq18 <= 28, cqS7 <= 28, is.finite(log_density)) %>%
  mutate(label = case_when(line == "Founder" ~ "Founder colony",
                           line == "A" ~ "Line A", line == "B" ~ "Line B",
                           line == "C" ~ "Line C", line == "D" ~ "Line D"),
         g = ifelse(generation >= 26, 30, generation)) %>%
  group_by(label, g) %>%
  summarise(m = mean(log_density), n = n(), .groups = "drop") %>%
  filter(n >= 10, label %in% UNSELECTED_DENSITY_LABELS)

fit_plateau <- function(bt) {
  b <- bt %>% filter(is.finite(m), is.finite(g), is.finite(n), n > 0) %>%
    mutate(label = factor(label))
  grid <- seq(min(b$g) + 2, max(b$g) - 1, by = 0.25)
  rss_at <- function(cc) {
    b$seg <- pmin(b$g, cc)
    f <- lm(m ~ seg + label, data = b, weights = n)
    sum(b$n * residuals(f)^2)
  }
  rss <- vapply(grid, rss_at, numeric(1))
  chat <- grid[which.min(rss)]
  b$seg <- pmin(b$g, chat)
  fit <- lm(m ~ seg + label, data = b, weights = n)
  base <- lm(m ~ label, data = b, weights = n)
  model_test <- anova(base, fit)
  dof <- df.residual(fit)
  crit <- min(rss) * (1 + qf(.95, 1, dof) / dof)
  keep <- grid[rss <= crit]
  gg <- seq(min(b$g), max(b$g))
  nd <- expand.grid(seg = 0, label = levels(b$label))
  X <- model.matrix(delete.response(terms(fit)), nd)
  b0 <- colMeans(X)
  Xp <- t(sapply(gg, function(gi) { v <- b0; v["seg"] <- min(gi, chat); v }))
  mu <- as.vector(Xp %*% coef(fit))
  se <- sqrt(rowSums((Xp %*% vcov(fit)) * Xp))
  list(fit = fit, breakpoint = chat, breakpoint_ci = range(keep),
       slope = unname(coef(fit)["seg"]), slope_se = unname(sqrt(diag(vcov(fit))["seg"])),
       F = model_test$F[2], df1 = model_test$Df[2], df2 = df.residual(fit),
       p = model_test$`Pr(>F)`[2], data = b,
       curve = tibble::tibble(g = gg, m = mu, lo = pmax(mu - 1.96*se,0), hi = mu + 1.96*se))
}
PLATEAU_RESULTS <- fit_plateau(plateau_input)
cat("\nSEGMENTED INTENSITY FIT (FIGURE 2B; FEMALE UNSELECTED LINES)\n")
cat("Breakpoint =", PLATEAU_RESULTS$breakpoint, "generations; profile 95% interval =",
    paste(round(PLATEAU_RESULTS$breakpoint_ci, 2), collapse = " to "), "\n")
cat("Pre-break slope =", PLATEAU_RESULTS$slope, "(SE", PLATEAU_RESULTS$slope_se,
    "); generation term F(", PLATEAU_RESULTS$df1, ",", PLATEAU_RESULTS$df2,") =",
    PLATEAU_RESULTS$F, "; p =", PLATEAU_RESULTS$p, "\n")

models$Colony_density <- lm(log_density ~ line + generation_c + I(generation_c^2), data = density)

print(summary(models$Colony_density))
print(AIC(models$Colony_density)); print(BIC(models$Colony_density))
print(car::Anova(models$Colony_density, type = 2))

emm_Colony_density <- emmeans(models$Colony_density, ~ line, at = list(generation_c = 0), lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Colony_density, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Colony_density, adjust = "none"), by = NULL,
  adjust = "tukey", type = "response", infer = c(TRUE, TRUE)))

density_without_generation <- lm(log_density ~ line, data = density)
print(anova(density_without_generation, models$Colony_density))
print(summary(emtrends(models$Colony_density, ~ generation_c, var = "generation_c",
  at = list(generation_c = c(1, 8, 16, 24, 32) - mean(density$generation))), infer = c(TRUE, TRUE)))

# ---- 06. Density Classes: Original Models ----
for (cl in c("Incipient", "Low", "High")) {
  cat("\nDENSITY CLASS:", cl, "\n")
  class_data <- mutate(density, class_present = as.integer(density_class == cl))
  class_model <- glm(class_present ~ line + generation_c, family = binomial, data = class_data)
  models[[paste0("Class_", cl)]] <- class_model
  print(summary(class_model))
  print(car::Anova(class_model, type = 2, test.statistic = "LR"))
  class_emm <- emmeans(class_model, ~ line, at = list(generation_c = 0))
  print(summary(class_emm, type = "response", infer = c(TRUE, FALSE)))
  print(summary(pairs(class_emm, adjust = "tukey"), type = "response", infer = c(TRUE, TRUE)))
  print(summary(emtrends(class_model, ~ 1, var = "generation_c"), infer = c(TRUE, TRUE)))
}

# ---- 07. Developmental Time ----
models$Development <- lmerTest::lmer(day ~ design * mb + replicate + (1 | unit),
                                    data = development, REML = TRUE, na.action = na.fail)

print(summary(models$Development))
print(AIC(models$Development)); print(BIC(models$Development))
print(anova(models$Development, type = 3, ddf = "Satterthwaite"))

emm_Development <- emmeans(models$Development, ~ mb | design, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Development, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Development, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))

emm_Development <- emmeans(models$Development, ~ design | mb, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Development, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Development, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))

# ---- 08. Development: MB-Positive Lines ----
models$Development_MBplus <- lmerTest::lmer(day ~ design + replicate + (1 | unit),
  data = droplevels(filter(development, mb == "MB+")), REML = TRUE)

print(summary(models$Development_MBplus))
print(AIC(models$Development_MBplus)); print(BIC(models$Development_MBplus))
print(anova(models$Development_MBplus, type = 3, ddf = "Satterthwaite"))

emm_Development_MBplus <- emmeans(models$Development_MBplus, ~ design, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Development_MBplus, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Development_MBplus, adjust = "none"), by = NULL,
  adjust = "none", type = "response", infer = c(TRUE, TRUE)))

# ---- 09. Pupation: Binomial Tray GLMM ----
models$Pupation <- glmer(cbind(pupated, failed) ~ design * mb + replicate + (1 | tray_id),
  family = binomial, data = pupation, nAGQ = 10, control = tray_control)

print(summary(models$Pupation))
print(AIC(models$Pupation)); print(BIC(models$Pupation))
print(car::Anova(models$Pupation, type = 3, test.statistic = "Chisq"))
print(isSingular(models$Pupation))

emm_Pupation <- emmeans(models$Pupation, ~ mb | design, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Pupation, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Pupation, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))

emm_Pupation <- emmeans(models$Pupation, ~ design | mb, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Pupation, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Pupation, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))

# ---- 10. Pupation: MB-Positive Lines ----
models$Pupation_MBplus <- glmer(cbind(pupated, failed) ~ design + replicate + (1 | tray_id),
  family = binomial, data = droplevels(filter(pupation, mb == "MB+")), nAGQ = 10, control = tray_control)

print(summary(models$Pupation_MBplus))
print(AIC(models$Pupation_MBplus)); print(BIC(models$Pupation_MBplus))
print(car::Anova(models$Pupation_MBplus, type = 3, test.statistic = "Chisq"))
print(isSingular(models$Pupation_MBplus))

emm_Pupation_MBplus <- emmeans(models$Pupation_MBplus, ~ design, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Pupation_MBplus, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Pupation_MBplus, adjust = "none"), by = NULL,
  adjust = "none", type = "response", infer = c(TRUE, TRUE)))

# ---- 11. Feeding: Replicate 2 Cage GLMM ----
feeding_cage_audit <- bloodfeeding %>% group_by(Colony, cage) %>%
  summarise(n = n(), n_fed = sum(fed), n_statuses = n_distinct(fed), .groups = "drop")
if (all(feeding_cage_audit$n_statuses == 1))
  warning("Feeding status is constant within every cage. Review whether it is assigned treatment; cage-GLMM inference may be unstable.")
print(feeding_cage_audit)
models$Blood_feeding <- optional_fit("Blood_feeding", glmer(fed ~ design * mb + (1 | cage),
  family = binomial, data = bloodfeeding, nAGQ = 10,
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))))
if (!is.null(models$Blood_feeding)) {
print(summary(models$Blood_feeding))
print(AIC(models$Blood_feeding)); print(BIC(models$Blood_feeding))
print(car::Anova(models$Blood_feeding, type = 3, test.statistic = "Chisq"))
print(isSingular(models$Blood_feeding))

emm_Blood_feeding <- emmeans(models$Blood_feeding, ~ mb | design, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Blood_feeding, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Blood_feeding, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))

emm_Blood_feeding <- emmeans(models$Blood_feeding, ~ design | mb, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Blood_feeding, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Blood_feeding, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))
}

# ---- 12. Egg Model 1: Method by MB ----
if (!is.null(egg_cages)) {
models$Eggs <- optional_fit("Eggs", glmer(eggs ~ design * mb + replicate + offset(log(females)) + (1 | cage_id),
    family = poisson, data = egg_cages, nAGQ = 10, control = tray_control))
if (!is.null(models$Eggs)) {
print(summary(models$Eggs))
print(AIC(models$Eggs)); print(BIC(models$Eggs))
print(car::Anova(models$Eggs, type = 3, test.statistic = "Chisq"))
print(isSingular(models$Eggs))

emm_Eggs <- emmeans(models$Eggs, ~ mb | design, offset = 0, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Eggs, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Eggs, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))

emm_Eggs <- emmeans(models$Eggs, ~ design | mb, offset = 0, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Eggs, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Eggs, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))
}
} else message("Egg cage GLMM pending: replicate 1 cage records are missing.")

# ---- 13. Egg Model 2: Sister Lines ----
if (!is.null(egg_cages)) {
models$Eggs_line <- optional_fit("Eggs_line", glmer(eggs ~ Colony + replicate +
    offset(log(females)) + (1 | cage_id), family = poisson, data = egg_cages,
    nAGQ = 10, control = tray_control))
if (!is.null(models$Eggs_line)) {
print(summary(models$Eggs_line))
print(AIC(models$Eggs_line)); print(BIC(models$Eggs_line))
print(car::Anova(models$Eggs_line, type = 3, test.statistic = "Chisq"))
print(isSingular(models$Eggs_line))

emm_Eggs_line <- emmeans(models$Eggs_line, ~ Colony, offset = 0, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Eggs_line, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Eggs_line, adjust = "none"), by = NULL,
  adjust = "tukey", type = "response", infer = c(TRUE, TRUE)))
}
} else message("Egg cage GLMM pending: replicate 1 cage records are missing.")

# ---- 14. Compare the Two Egg Models ----
egg_comparison <- data.frame(model = c("Method by MB", "Sister line"),
  AIC = NA_real_, BIC = NA_real_, parameters = NA_integer_, status = "Pending cage records")
for (i in seq_along(c("Eggs", "Eggs_line"))) {
  nm <- c("Eggs", "Eggs_line")[i]
  if (is.null(models[[nm]])) next
  egg_comparison$AIC[i] <- AIC(models[[nm]]); egg_comparison$BIC[i] <- BIC(models[[nm]])
  egg_comparison$parameters[i] <- attr(logLik(models[[nm]]), "df")
  egg_comparison$status[i] <- "Fitted"
}
egg_model_note <- "Both models await verified replicate 1 cage records."
if (all(egg_comparison$status == "Fitted")) {
  egg_model_note <- if (abs(diff(egg_comparison$AIC)) < .01)
    "Equivalent parameterisations. Use method by MB for primary inference; line model for line contrasts. No LRT winner."
    else "Equivalent specifications gave different numerical fits: inspect convergence, not an AIC winner."
}
print(egg_comparison)
cat(egg_model_note, "\n")

# ---- 15. Primary Survival Contrasts: Line Level (E) and Cage Level (F) ----
med_one <- function(d) {
  f <- survival::survfit(survival::Surv(time, event) ~ 1, data = d)
  unname(summary(f)$table["median"])
}
E_LINE_MEANS <- adult_all %>% filter(sex == "Female") %>%
  group_by(Colony, mb) %>%
  summarise(Median = med_one(pick(everything())), n_replicates = n_distinct(replicate),
            females = n(), .groups = "drop")
print(E_LINE_MEANS)
E_FEM <- adult_all %>% filter(sex == "Female")
E_LOGRANK <- survival::survdiff(survival::Surv(time, event) ~ mb + strata(replicate), data = E_FEM)
E_LOGRANK_P <- 1 - pchisq(E_LOGRANK$chisq, length(E_LOGRANK$n) - 1 - 0)
print(E_LOGRANK)

F_CAGE <- bloodfeeding %>% mutate(cage_block = sub("[AB]$", "", as.character(`Cage ID`))) %>%
  group_by(Colony, mb, cage_block, feeding_status) %>%
  summarise(mean_lifespan = mean(time), n = n(), deaths_first_week = sum(time <= 7),
            .groups = "drop")
F_WIDE <- tidyr::pivot_wider(F_CAGE %>% select(Colony, mb, cage_block, feeding_status, mean_lifespan),
                             names_from = feeding_status, values_from = mean_lifespan) %>% filter(!is.na(fed), !is.na(unfed))
cat("\nPANEL F CAGE MEANS\n"); print(F_CAGE)
cat("\nPANEL F PAIRED CAGE TEST\n")
print(t.test(F_WIDE$fed, F_WIDE$unfed, paired = TRUE))
cat("Panel F cage means (fed, unfed), paired n =", nrow(F_WIDE), "pairs; cages =", nrow(F_CAGE), "\n")
print(F_CAGE %>% group_by(feeding_status) %>%
  summarise(mean_cage_lifespan = mean(mean_lifespan), cages = n(),
            females = sum(n), deaths_first_week = sum(deaths_first_week), .groups = "drop"))

multi <- function(v) nlevels(droplevels(factor(v))) > 1
cox_unstrat_terms <- c("mb", if (multi(adult_all$sex)) "sex", if (multi(adult_all$replicate)) "replicate")
cox_strat_terms   <- c("mb", if (multi(adult_all$replicate)) "replicate", "strata(sex)")
if (!multi(adult_all$replicate) || !multi(adult_all$sex))
  {
  message("NOTE: the adult-mortality sheet contains replicate(s) ", paste(levels(droplevels(adult_all$replicate)), collapse = ", "),
          " and sex(es) ", paste(levels(droplevels(adult_all$sex)), collapse = ", "),
          ". Single-level terms were dropped from the Cox models; do not report two adult replicates or sex-specific survival from this workbook.")
  warning("Single replicate and/or single sex in adult mortality; manuscript values use Fitness_MB_final_cleaned_two_replicates.xlsx.", call. = FALSE)
}
models$Survival_Cox_unstratified <- coxph(reformulate(cox_unstrat_terms, response = "Surv(time, event)"),
                                           data = adult_all, cluster = cage, x = TRUE)
cat("\nPANEL E COX SENSITIVITY: UNSTRATIFIED MODEL AND PH DIAGNOSTIC\n")
print(summary(models$Survival_Cox_unstratified))
print(cox.zph(models$Survival_Cox_unstratified))
models$Survival_Cox_stratified <- coxph(reformulate(cox_strat_terms, response = "Surv(time, event)"),
                                        data = adult_all, cluster = cage, x = TRUE)
cat("\nPANEL E COX SENSITIVITY: SEX-STRATIFIED MODEL AND PH DIAGNOSTIC\n")
print(summary(models$Survival_Cox_stratified))
print(cox.zph(models$Survival_Cox_stratified))
models$Feeding_Cox_sensitivity <- coxph(Surv(time, event) ~ feeding_status * mb,
                                        data = bloodfeeding, cluster = cage, x = TRUE)
cat("\nPANEL F COX SENSITIVITY AND PH DIAGNOSTIC\n")
print(summary(models$Feeding_Cox_sensitivity))
print(cox.zph(models$Feeding_Cox_sensitivity))

# ---- 16. Optional Individual Density and Feeding/Survival ----
matched <- NULL
matched_file <- file.path(dirname(fitness_file), "Matched_adult_density.csv")
if (file.exists(matched_file)) {
  q <- read.csv(matched_file, colClasses = "character")
  required <- c("Colony", "replicate", "cage", "sample_id", "positive", "log_density",
                "time", "event", "fed", "baseline_density", "feeding_at_baseline")
  stopifnot(all(required %in% names(q)))
  q <- q %>% filter(Colony %in% fitness_groups, replicate == "2") %>%
    mutate(across(all_of(c("positive", "log_density", "time", "event", "fed",
                          "baseline_density", "feeding_at_baseline")), num),
      design = factor(ifelse(grepl("^RI", Colony), "RI", "MFS")),
      cage_id = interaction(Colony, replicate, cage, drop = TRUE))
  stopifnot(nrow(q) > 0, !anyNA(q[required]), !any(q$cage == ""),
    !any(q$sample_id == ""), !anyDuplicated(q[c("Colony", "replicate", "cage", "sample_id")]),
    all(q$positive %in% c(0, 1)), all(q$event %in% c(0, 1)),
    all(q$fed %in% c(0, 1)), all(q$time > 0), all(is.finite(q$log_density)),
    all(q$baseline_density %in% c(0, 1)), all(q$feeding_at_baseline %in% c(0, 1)))
  matched <- droplevels(filter(q, positive == 1))
  if (nrow(matched)) {
    models$Feeding_density <- optional_fit("Feeding_density", glmer(fed ~ design * log_density + (1 | cage_id),
      family = binomial, data = matched, nAGQ = 10, control = tray_control))
if (!is.null(models$Feeding_density)) {

print(summary(models$Feeding_density))
print(AIC(models$Feeding_density)); print(BIC(models$Feeding_density))
print(car::Anova(models$Feeding_density, type = 3, test.statistic = "Chisq"))
print(isSingular(models$Feeding_density))

print(summary(emtrends(models$Feeding_density, ~ design, var = "log_density"), infer = c(TRUE, TRUE)))
}
  }
  matched_sex_estimable <- FALSE
  if ("sex" %in% names(matched)) {
    matched$sex <- factor(case_when(
      tolower(trimws(matched$sex)) %in% c("female", "f", "0") ~ "Female",
      tolower(trimws(matched$sex)) %in% c("male", "m", "1") ~ "Male",
      TRUE ~ NA_character_))
    matched_sex_estimable <- !anyNA(matched$sex) && nlevels(matched$sex) >= 2 &&
      all(tapply(matched$event, matched$sex, sum) > 0)
  }
  if (nrow(matched) && all(matched$baseline_density == 1)) {
    density_survival_formula <- if (matched_sex_estimable)
      Surv(time, event) ~ design * log_density + sex else Surv(time, event) ~ design * log_density
    models$Survival_density <- optional_fit("Survival_density", coxph(density_survival_formula,
      data = matched, cluster = cage_id, x = TRUE))
if (!is.null(models$Survival_density)) {

print(summary(models$Survival_density))
print(AIC(models$Survival_density)); print(BIC(models$Survival_density))
print(car::Anova(models$Survival_density, type = 3, test.statistic = "Wald"))
print(cox.zph(models$Survival_density))
if (matched_sex_estimable) {
  sex_emm <- emmeans(models$Survival_density, ~ sex)
  print(summary(sex_emm, type = "response", infer = c(TRUE, FALSE)))
  print(summary(pairs(sex_emm), type = "response", infer = c(TRUE, TRUE)))
}

print(summary(emtrends(models$Survival_density, ~ design, var = "log_density"), infer = c(TRUE, TRUE)))
}

  }
}

# ---- 17. Survival Analysis Audit Summary ----
cat("\nSURVIVAL ANALYSIS AUDIT\n")
cat("E: both replicates, all eight lines; Kaplan-Meier curves, median lifespan, log-rank stratified by replicate.\n")
cat("F: replicate 2, female cage-level feed assignment; paired within line and C1/C2 block.\n")
cat("See the line-level and cage-level results printed in Section 14; do not use Cox HRs as headline estimates.\n")

# ---- 18. Wing Length ----
models$Wing <- lm(wing ~ design * mb, data = wing)

print(summary(models$Wing))
print(AIC(models$Wing)); print(BIC(models$Wing))
print(car::Anova(models$Wing, type = 3))

emm_Wing <- emmeans(models$Wing, ~ mb | design, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Wing, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Wing, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))

emm_Wing <- emmeans(models$Wing, ~ design | mb, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Wing, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Wing, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))

# ---- 19. Recorded Age versus Density ----
models$Recorded_age_density <- lm(day ~ log_density + Colony + sex, data = recorded_age)

print(summary(models$Recorded_age_density))
print(AIC(models$Recorded_age_density)); print(BIC(models$Recorded_age_density))
print(car::Anova(models$Recorded_age_density, type = 2))

emm_Recorded_age_density <- emmeans(models$Recorded_age_density, ~ Colony, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Recorded_age_density, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Recorded_age_density, adjust = "none"), by = NULL,
  adjust = "tukey", type = "response", infer = c(TRUE, TRUE)))

emm_Recorded_age_density <- emmeans(models$Recorded_age_density, ~ sex, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Recorded_age_density, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Recorded_age_density, adjust = "none"), by = NULL,
  adjust = "none", type = "response", infer = c(TRUE, TRUE)))
print(summary(emtrends(models$Recorded_age_density, ~ 1, var = "log_density"), infer = c(TRUE, TRUE)))

# ---- 20. Colony Mean Wing versus Density ----
models$Wing_density <- lm(mean_wing ~ mean_density, data = wing_density)

print(summary(models$Wing_density))
print(AIC(models$Wing_density)); print(BIC(models$Wing_density))
print(car::Anova(models$Wing_density, type = 2))
print(summary(emtrends(models$Wing_density, ~ 1, var = "mean_density"), infer = c(TRUE, TRUE)))

# ---- 21. Mating: Prevalence ----
models$Mating_prevalence <- glm(positive ~ mating * sex, family = binomial, data = mating)

print(summary(models$Mating_prevalence))
print(AIC(models$Mating_prevalence)); print(BIC(models$Mating_prevalence))
print(car::Anova(models$Mating_prevalence, type = 3, test.statistic = "LR"))

emm_Mating_prevalence <- emmeans(models$Mating_prevalence, ~ mating | sex, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Mating_prevalence, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Mating_prevalence, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))

emm_Mating_prevalence <- emmeans(models$Mating_prevalence, ~ sex | mating, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Mating_prevalence, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Mating_prevalence, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))

# ---- 22. Mating: Density ----
models$Mating_density <- lm(log_density ~ mating * sex, data = mating_density)

print(summary(models$Mating_density))
print(AIC(models$Mating_density)); print(BIC(models$Mating_density))
print(car::Anova(models$Mating_density, type = 3))

emm_Mating_density <- emmeans(models$Mating_density, ~ mating | sex, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Mating_density, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Mating_density, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))

emm_Mating_density <- emmeans(models$Mating_density, ~ sex | mating, lmer.df = "satterthwaite", lmerTest.limit = 20000)
print(summary(emm_Mating_density, type = "response", infer = c(TRUE, FALSE)))
print(summary(pairs(emm_Mating_density, adjust = "none"), by = NULL,
  adjust = "holm", type = "response", infer = c(TRUE, TRUE)))

# ---- 23. Fitted Model Summary ----
model_overview <- dplyr::bind_rows(lapply(names(models), function(model_name) {
  fit <- models[[model_name]]
  if (is.null(fit)) return(NULL)
  safe_num <- function(expr) tryCatch(as.numeric(expr), error = function(e) NA_real_)
  model_formula <- tryCatch(paste(deparse(stats::formula(fit)), collapse = " "),
                            error = function(e) "not available")
  data.frame(
    Model = model_name,
    Model_class = paste(class(fit), collapse = "/"),
    N = safe_num(stats::nobs(fit)),
    AIC = safe_num(stats::AIC(fit)),
    BIC = safe_num(stats::BIC(fit)),
    Formula = model_formula,
    stringsAsFactors = FALSE
  )
}))
cat("\nFITTED MODEL SUMMARY (printed in the console)\n")
print(model_overview, row.names = FALSE)
if (length(fit_failures)) {
  cat("\nMODELS NOT FITTED\n")
  print(fit_failures)
}

# ---- 24. Manuscript and Supplement Statistics ----
cat("\n", strrep("=", 70), "\nMANUSCRIPT AND SUPPLEMENT STATISTICS\n", strrep("=", 70), "\n", sep = "")
emmeans::emm_options(lmerTest.limit = 1e5, pbkrtest.limit = 1e5)
lcl <- function(d) d[[grep("LCL|lower.CL", names(d))[1]]]
ucl <- function(d) d[[grep("UCL|upper.CL", names(d))[1]]]
RES <- list()
emit <- function(key, ...) {
  txt <- sprintf(...)
  RES[[key]] <<- txt
  cat(sprintf("[%s] %s\n", key, txt))
}
fx <- function(x, d = 2) formatC(x, format = "f", digits = d)
fpv <- function(p) ifelse(p < 1e-4, "<0.0001", formatC(p, format = "f", digits = 4))
fpe <- function(p) ifelse(p < 1e-3, formatC(p, format = "e", digits = 2), formatC(p, format = "f", digits = 4))
wil <- function(k, n, z = qnorm(.975)) {
  p <- k / n; c0 <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(lo = c0 - h, hi = c0 + h)
}
newc <- function(k1, n1, k2, n2) {
  a <- wil(k1, n1); b <- wil(k2, n2); p1 <- k1 / n1; p2 <- k2 / n2
  c(d = p1 - p2, lo = unname(p1 - p2 - sqrt((p1 - a["lo"])^2 + (b["hi"] - p2)^2)),
    hi = unname(p1 - p2 + sqrt((a["hi"] - p1)^2 + (p2 - b["lo"])^2)))
}
pct <- function(k, n) sprintf("%d/%d = %.1f%%", k, n, 100 * k / n)
LINE_LAB2 <- c(A = "A", B = "B", C = "C", D = "D", `RI+` = "RI+", `RI-` = "RI\u2212", `MFS+` = "MFS+", `MFS-` = "MFS\u2212")
LINE_LAB <- c(`Line A` = "A", `Line B` = "B", `Line C` = "C", `Line D` = "D",
              `RI+` = "RI+", `RI-` = "RI\u2212", `MFS+` = "MFS+", `MFS-` = "MFS\u2212")
OUT_DIR <- FIGURE_DIR

# ---- A. Prevalence (Fig. 2A, Table S1) ----
cat("\n--- A. Prevalence across generations (Fig. 2A, Table S1) ---\n")
emit("A_n", "n = %d mosquitoes, %d screening populations, generations %d-%d",
     nrow(colony), nlevels(droplevels(colony$line)), min(colony$generation), max(colony$generation))
lrP <- car::Anova(models$Prevalence, type = 2, test.statistic = "LR")
emit("A_gen_LR", "generation: chi2(1) = %.2f, p = %s", lrP["generation_c", "LR Chisq"], fpe(lrP["generation_c", "Pr(>Chisq)"]))
emit("A_pop_LR", "population: chi2(%d) = %.2f, p = %s", lrP["line", "Df"], lrP["line", "LR Chisq"], fpe(lrP["line", "Pr(>Chisq)"]))
bg <- coef(models$Prevalence)["generation_c"]; cg <- confint.default(models$Prevalence)["generation_c", ]
emit("A_gen_slope", "log-odds %+.5f per generation (SE %.5f; 95%% CI %.4f to %.4f); OR %.4f (%.4f-%.4f)",
     bg, sqrt(vcov(models$Prevalence)["generation_c", "generation_c"]), cg[1], cg[2], exp(bg), exp(cg[1]), exp(cg[2]))
LN <- c(Founder = "Founder", A = "A", B = "B", C = "C", D = "D", MFS = "MFS+", RI = "RI+")
emm_prev <- emmeans(models$Prevalence, ~ line, at = list(generation_c = 0))
adj <- as.data.frame(summary(emm_prev, type = "response"))
emit("A_adj_prev", "%s", paste(sprintf("%s %.1f%% (%.1f-%.1f)", LN[as.character(adj$line)],
     100 * adj$prob, 100 * adj$asymp.LCL, 100 * adj$asymp.UCL), collapse = "; "))
S1 <- as.data.frame(summary(pairs(emm_prev, adjust = "tukey"), type = "response", infer = c(TRUE, TRUE)))
S1$a <- LN[trimws(sub(" /.*", "", S1$contrast))]; S1$b <- LN[trimws(sub(".*/ ", "", S1$contrast))]
S1 <- data.frame(Contrast = paste(S1$a, "vs", S1$b), Odds_ratio = S1$odds.ratio, CI_low = S1$asymp.LCL,
                 CI_high = S1$asymp.UCL, Tukey_p = S1$p.value)
write.csv(S1, file.path(OUT_DIR, "Table S1.csv"), row.names = FALSE)
for (i in seq_len(nrow(S1)))
  emit(sprintf("S1_%02d", i), "%s: OR %.2f (%.2f-%.2f), Tukey p = %s", S1$Contrast[i], S1$Odds_ratio[i],
       S1$CI_low[i], S1$CI_high[i], fpv(S1$Tukey_p[i]))
fo <- colony %>% filter(line == "Founder")
g1 <- fo %>% filter(generation == 1); g32 <- fo %>% filter(generation == 32)
emit("A_founder_g1", "generation 1: %s", pct(sum(g1$positive), nrow(g1)))
emit("A_founder_g32", "generation 32: %s", pct(sum(g32$positive), nrow(g32)))
fo2 <- fo %>% filter(!is.na(sex))
both_gens <- fo2 %>% group_by(generation) %>% filter(n_distinct(sex) == 2) %>% pull(generation) %>% unique()
fo2 <- fo2 %>% filter(generation %in% both_gens)
bygen <- fo2 %>% group_by(generation, sex) %>% summarise(n = n(), k = sum(positive), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = sex, values_from = c(n, k)) %>% filter(n_Female > 0, n_Male > 0)
fo2$male <- as.numeric(fo2$sex == "Male")
sex_glm <- glm(positive ~ male + factor(generation), family = binomial, data = fo2)
sex_glm_lin <- glm(positive ~ male + generation, family = binomial, data = fo2)
for (nm in c("factor", "linear")) {
  m <- if (nm == "factor") sex_glm else sex_glm_lin
  b <- coef(m)[2]; ci <- confint.default(m)[2, ]
  emit(paste0("A_sex_OR_", nm), "males vs females, adjusted for generation (%s): OR %.3f (%.2f-%.2f), p = %s",
       nm, exp(b), exp(ci[1]), exp(ci[2]), fpe(summary(m)$coefficients[2, 4]))
}
emit("A_sex_n", "%d founder mosquitoes (%d females, %d males); %d generations screened in both sexes",
     nrow(fo2), sum(fo2$sex == "Female"), sum(fo2$sex == "Male"), nrow(bygen))
kf <- sum(bygen$k_Female / bygen$n_Female > bygen$k_Male / bygen$n_Male)
bt <- binom.test(kf, nrow(bygen), 0.5)
emit("A_sex_sign", "female prevalence exceeded male prevalence in %d of %d generations, exact binomial p = %s",
     kf, nrow(bygen), fpe(bt$p.value))
emit("A_sex_overall", "founder colony: females %s; males %s", pct(sum(fo2$positive[fo2$sex == "Female"]), sum(fo2$sex == "Female")),
     pct(sum(fo2$positive[fo2$sex == "Male"]), sum(fo2$sex == "Male")))

# ---- B. Intensity trend (Fig. 2B) ----
cat("\n--- B. Intensity trend (Fig. 2B) ---\n")
PR <- PLATEAU_RESULTS
b <- PR$data
emit("B_batches", "%d batch means from %d quantified MB-positive females of the five unselected lines; %d residual df",
     nrow(b), sum(b$n), PR$df2)
emit("B_breakpoint", "generation %.2f (profile 95%% interval %.2f to %.2f)", PR$breakpoint, PR$breakpoint_ci[1], PR$breakpoint_ci[2])
tB <- PR$slope / PR$slope_se
emit("B_slope", "%+.4f log10 units per generation (SE %.4f), t = %.2f, p = %s", PR$slope, PR$slope_se, tB,
     fpe(2 * pt(-abs(tB), PR$df2)))
cv <- PR$curve
emit("B_plateau", "%.3f log10(intensity + 1) (95%% CI %.2f-%.2f), line-averaged at generation %d; at generation %d %.3f",
     cv$m[nrow(cv)], cv$lo[nrow(cv)], cv$hi[nrow(cv)], max(cv$g), cv$g[2], cv$m[2])
lin <- lm(m ~ g + label, data = b, weights = n)
rss_seg <- sum(b$n * residuals(PR$fit)^2); rss_lin <- sum(b$n * residuals(lin)^2)
Fst <- (rss_lin - rss_seg) / (rss_seg / PR$df2)
emit("B_fit", "weighted R2 = %.3f; straight line slope %+.4f, R2 = %.3f; segmented vs straight line F(1,%d) = %.2f, p = %s",
     summary(PR$fit)$r.squared, coef(lin)["g"], summary(lin)$r.squared, PR$df2, Fst, fpe(pf(Fst, 1, PR$df2, lower.tail = FALSE)))
emit("B_unit_check", "in-panel cut on log10(intensity + 1) = %.3f ; on log10(intensity) = %.3f",
     log10(0.805 + 1), log10(0.805))

# ---- C. Classes (Fig. 2C, 2D) ----
cat("\n--- C. Infection classes (Fig. 2C, 2D) ---\n")
emit("C_n", "%d quantified positives (%d females, %d males, %d sex not recorded)", nrow(density),
     sum(density$sex == "Female", na.rm = TRUE), sum(density$sex == "Male", na.rm = TRUE), sum(is.na(density$sex)))
for (sx in c("Female", "Male")) {
  d <- density %>% filter(sex == sx) %>% mutate(high = as.integer(density_class == "High"))
  m <- glm(high ~ generation_c, family = binomial, data = d)
  s <- summary(m)$coefficients["generation_c", ]
  emit(paste0("C_high_", sx), "%ss: log-odds %+.4f per generation (SE %.4f), OR %.3f (%.3f-%.3f), p = %s, n = %d",
       sx, s[1], s[2], exp(s[1]), exp(s[1] - 1.96 * s[2]), exp(s[1] + 1.96 * s[2]), fpe(s[4]), nrow(d))
}
density$period <- ifelse(density$generation <= 12, "G1-12", "G13-30")
e1 <- density$intensity[density$period == "G1-12"]; e2 <- density$intensity[density$period == "G13-30"]
mw <- wilcox.test(e1, e2, exact = FALSE)
q <- function(x) quantile(x, c(.25, .75))
emit("C_period_median", "median relative quantity %.2f (IQR %.2f-%.2f, n = %d) vs %.2f (IQR %.2f-%.2f, n = %d); U = %.0f, p = %s",
     median(e1), q(e1)[1], q(e1)[2], length(e1), median(e2), q(e2)[1], q(e2)[2], length(e2), mw$statistic, fpe(mw$p.value))
h1 <- sum(density$density_class[density$period == "G1-12"] == "High"); h2 <- sum(density$density_class[density$period == "G13-30"] == "High")
ft <- fisher.test(matrix(c(h1, length(e1) - h1, h2, length(e2) - h2), 2, byrow = TRUE))
emit("C_period_high", "high share %s vs %s; OR %.3f (%.3f-%.3f), Fisher p = %s",
     pct(h1, length(e1)), pct(h2, length(e2)), ft$estimate, ft$conf.int[1], ft$conf.int[2], fpe(ft$p.value))
cls <- density %>% count(density_class)
emit("C_class_counts", "%s", paste(sprintf("%s %d", cls$density_class, cls$n), collapse = "; "))

# ---- D. Life history (Fig. 3A-D, 3H; Tables S3-S6) ----
cat("\n--- D. Larval development, pupation, feeding, eggs, wing (Fig. 3A-D, 3H) ---\n")
av <- anova(models$Development, type = 3, ddf = "Satterthwaite")
emit("D_dev_mb", "development, MB status: F(%.0f,%.1f) = %.2f, p = %s", av["mb", "NumDF"], av["mb", "DenDF"], av["mb", "F value"], fpe(av["mb", "Pr(>F)"]))
emit("D_dev_int", "development, design x MB: F(%.0f,%.1f) = %.2f, p = %s", av["design:mb", "NumDF"], av["design:mb", "DenDF"], av["design:mb", "F value"], fpe(av["design:mb", "Pr(>F)"]))
emD <- as.data.frame(emmeans(models$Development, ~ design * mb))
emit("D_dev_means", "%s", paste(sprintf("%s%s %.2f d", emD$design, ifelse(emD$mb == "MB+", "+", "-"), emD$emmean), collapse = "; "))
dv <- as.data.frame(summary(pairs(emmeans(models$Development, ~ mb | design), adjust = "none"), by = NULL, adjust = "holm", infer = c(TRUE, TRUE)))
for (i in seq_len(nrow(dv))) emit(paste0("D_dev_", dv$design[i]), "%s, MB+ minus MB-: %+.3f d (%.3f to %.3f), Holm p = %s", dv$design[i], -dv$estimate[i], -ucl(dv)[i], -lcl(dv)[i], fpe(dv$p.value[i]))
emit("D_dev_n", "%d larvae that pupated in %d trays; var(tray) = %.3f, residual = %.3f", nrow(development), nlevels(droplevels(development$unit)),
     as.data.frame(VarCorr(models$Development))$vcov[1], sigma(models$Development)^2)
ap <- car::Anova(models$Pupation, type = 3, test.statistic = "Chisq")
emit("D_pup_int", "pupation, design x MB: chi2(1) = %.2f, p = %s; MB: chi2(1) = %.2f, p = %s", ap["design:mb", "Chisq"], fpe(ap["design:mb", "Pr(>Chisq)"]), ap["mb", "Chisq"], fpe(ap["mb", "Pr(>Chisq)"]))
pu <- as.data.frame(summary(pairs(emmeans(models$Pupation, ~ mb | design), adjust = "none"), by = NULL, adjust = "holm", type = "response", infer = c(TRUE, TRUE)))
for (i in seq_len(nrow(pu))) emit(paste0("D_pup_", pu$design[i]), "%s, MB+ vs MB- odds ratio %.2f (%.2f-%.2f), Holm p = %s", pu$design[i], 1 / pu$odds.ratio[i], 1 / ucl(pu)[i], 1 / lcl(pu)[i], fpe(pu$p.value[i]))
pr <- pupation %>% group_by(Colony) %>% summarise(k = sum(pupated), n = sum(n), .groups = "drop")
emit("D_pup_rates", "%s", paste(sprintf("%s %s", pr$Colony, pct(pr$k, pr$n)), collapse = "; "))
emit("D_pup_sd", "sd(tray) = %.2f; singular = %s", attr(VarCorr(models$Pupation)$tray_id, "stddev"), isSingular(models$Pupation))
emit("D_pup_n", "%d larvae set up in %d trays", sum(pupation$n), nrow(pupation))
lv <- read_excel(fitness_file, sheet = "Larval dvpt", guess_max = 100000, na = c("", "NA", "N/A", "#N/A")) %>%
  mutate(Colony = trimws(Colony), line = LINE_LAB[Colony], rep = as.character(Replicate), tray = as.character(Trays),
         pup = as.numeric(Pupation)) %>%
  left_join(tray_larvae %>% rename(rep = Replicate, tray = Trays, set = larvae_set), by = c("Colony", "rep", "tray")) %>%
  filter(!is.na(line)) %>% mutate(pup = ifelse(is.na(pup), 0, pup))
S3 <- lv %>% group_by(line, rep, tray) %>% summarise(k = sum(pup), n = first(set), .groups = "drop")
S3t <- S3 %>% group_by(line) %>% summarise(rep = "both", tray = "all", k = sum(k), n = sum(n), .groups = "drop")
S3 <- bind_rows(S3, S3t) %>% arrange(factor(line, levels = c("MFS+", "MFS\u2212", "RI+", "RI\u2212", "A", "B", "C", "D")), rep == "both", rep, tray)
ci3 <- t(mapply(wil, S3$k, S3$n)); S3$pct <- 100 * S3$k / S3$n; S3$lo <- 100 * ci3[, 1]; S3$hi <- 100 * ci3[, 2]
write.csv(S3, file.path(OUT_DIR, "Table S3.csv"), row.names = FALSE)
emit("S3_total", "%d larvae set up across all eight lines; %d pupae", sum(S3$n[S3$rep != "both"]), sum(S3$k[S3$rep != "both"]))
for (i in seq_len(nrow(S3))) emit(sprintf("S3_%02d", i), "%s rep %s tray %s: %d/%d = %.1f%% (%.1f-%.1f)", S3$line[i], S3$rep[i], S3$tray[i], S3$k[i], S3$n[i], S3$pct[i], S3$lo[i], S3$hi[i])
pd <- lv %>% filter(!is.na(`Pupation day`) | pup > 0)
emit("S3_agree", "rows with a pupation day: %d; with pupae entry = 1: %d; both: %d", sum(!is.na(pd$`Pupation day`) & pd$`Pupation day` != "NA"),
     sum(lv$pup == 1), sum(!is.na(lv$`Pupation day`) & lv$pup == 1))
fc <- bloodfeeding %>% group_by(line = LINE_LAB[as.character(Colony)], design, mb, cage_block = sub("[AB]$", "", as.character(`Cage ID`))) %>%
  summarise(fed = sum(fed), n = n(), .groups = "drop") %>% mutate(rate = fed / n)
fcm <- lm(rate ~ design * mb, data = fc)
fa <- car::Anova(fcm, type = 3)
emit("D_feed_n", "%d females in %d cages (replicate 2)", sum(fc$n), nrow(fc))
emit("D_feed_fit", "R2 = %.3f; F(%d,%d) = %.2f, p = %s; MB p = %s; design x MB p = %s", summary(fcm)$r.squared, summary(fcm)$fstatistic[2], fcm$df.residual,
     summary(fcm)$fstatistic[1], fpe(pf(summary(fcm)$fstatistic[1], summary(fcm)$fstatistic[2], fcm$df.residual, lower.tail = FALSE)),
     fpe(fa["mb", "Pr(>F)"]), fpe(fa["design:mb", "Pr(>F)"]))
fe <- as.data.frame(summary(pairs(emmeans(fcm, ~ mb | design), adjust = "none"), by = NULL, adjust = "none", infer = c(TRUE, TRUE)))
for (i in seq_len(nrow(fe))) emit(paste0("D_feed_", fe$design[i]), "%s, MB+ minus MB-: %+.1f points (%.1f to %.1f), p = %s", fe$design[i], -100 * fe$estimate[i], -100 * ucl(fe)[i], -100 * lcl(fe)[i], fpe(fe$p.value[i]))
S4a <- fc %>% arrange(factor(line, levels = c("RI+", "RI\u2212", "MFS+", "MFS\u2212")), cage_block) %>%
  transmute(Line = line, Cage = cage_block, Fed = fed, Offered = n, Pct_fed = 100 * rate)
write.csv(S4a, file.path(OUT_DIR, "Table S4 feeding.csv"), row.names = FALSE)
for (i in seq_len(nrow(S4a))) emit(sprintf("S4f_%02d", i), "%s cage %s: %d/%d = %.1f%%", S4a$Line[i], S4a$Cage[i], S4a$Fed[i], S4a$Offered[i], S4a$Pct_fed[i])
glm_feed <- glm(fed ~ design * mb, family = binomial, data = bloodfeeding)
e2 <- eggs %>% filter(replicate == "2")
em <- lm(rate ~ mb + design, data = e2)
sm <- summary(em); ci <- confint(em)
emit("D_egg_fit", "eggs per female, replicate-2 cages (n = %d, %d residual df): R2 = %.3f, F(%d,%d) = %.2f, p = %s", nrow(e2), em$df.residual, sm$r.squared,
     sm$fstatistic[2], em$df.residual, sm$fstatistic[1], fpe(pf(sm$fstatistic[1], sm$fstatistic[2], em$df.residual, lower.tail = FALSE)))
em2 <- lm(rate ~ mb * design, data = e2); a2 <- car::Anova(em2, type = 3)
emit("D_egg_int", "with interaction (%d residual df): MB p = %s, design p = %s, MB x design p = %s", em2$df.residual, fpe(a2["mb", "Pr(>F)"]), fpe(a2["design", "Pr(>F)"]), fpe(a2["mb:design", "Pr(>F)"]))
ed <- e2 %>% mutate(mbplus = as.numeric(mb == "MB+"), ri = as.numeric(design == "RI"))
emt <- lm(rate ~ mbplus + ri, data = ed); emc <- confint(emt); ems <- summary(emt)$coefficients
emit("D_egg_mb", "MB+ vs MB-: %+.2f eggs per female (SE %.2f; 95%% CI %.2f to %.2f), p = %s", ems[2, 1], ems[2, 2], emc[2, 1], emc[2, 2], fpe(ems[2, 4]))
emd <- ems
emit("D_egg_design", "RI vs MFS: %+.2f eggs per female (SE %.2f), p = %s", emd[3, 1], emd[3, 2], fpe(emd[3, 4]))
er <- egg_replicate_rates %>% group_by(replicate) %>% summarise(eggs = sum(eggs), females = sum(females), .groups = "drop")
emit("D_egg_totals", "%s", paste(sprintf("replicate %s: %s eggs from %d females", er$replicate, format(er$eggs, big.mark = ","), er$females), collapse = "; "))
S4b <- eggs %>% mutate(Line = LINE_LAB[as.character(Colony)], Cage = ifelse(is.na(cage), "1", cage)) %>%
  arrange(factor(Line, levels = c("MFS+", "MFS\u2212", "RI+", "RI\u2212")), replicate, Cage) %>%
  transmute(Line, Replicate = replicate, Cage, Eggs = eggs, Females = females, Eggs_per_female = rate)
write.csv(S4b, file.path(OUT_DIR, "Table S4 eggs.csv"), row.names = FALSE)
for (i in seq_len(nrow(S4b))) emit(sprintf("S4e_%02d", i), "%s rep %s cage %s: %d / %d = %.2f", S4b$Line[i], S4b$Replicate[i], S4b$Cage[i], S4b$Eggs[i], S4b$Females[i], S4b$Eggs_per_female[i])
wa <- car::Anova(models$Wing, type = 3); sw <- summary(models$Wing)
emit("D_wing_fit", "%d wings (%s); R2 = %.3f, F(%d,%d) = %.2f, p = %s", nrow(wing), paste(sprintf("%d %s", table(wing$Colony), levels(wing$Colony)), collapse = ", "),
     sw$r.squared, sw$fstatistic[2], models$Wing$df.residual, sw$fstatistic[1], fpe(pf(sw$fstatistic[1], sw$fstatistic[2], models$Wing$df.residual, lower.tail = FALSE)))
emit("D_wing_int", "design x MB: F(1,%d) = %.2f, p = %s", models$Wing$df.residual, wa["design:mb", "F value"], fpe(wa["design:mb", "Pr(>F)"]))
wc <- as.data.frame(summary(pairs(emmeans(models$Wing, ~ mb | design), adjust = "none"), by = NULL, adjust = "holm", infer = c(TRUE, TRUE)))
for (i in seq_len(nrow(wc))) emit(paste0("D_wing_", wc$design[i]), "%s, MB+ minus MB-: %+.3f mm (95%% CI %+.3f to %+.3f), Holm p = %s", wc$design[i], -wc$estimate[i], -ucl(wc)[i], -lcl(wc)[i], fpe(wc$p.value[i]))
emit("D_wing_int_est", "interaction contrast (MB effect in RI minus in MFS): %+.3f mm", -(wc$estimate[wc$design == "RI"] - wc$estimate[wc$design == "MFS"]))

# ---- E. Survival (Fig. 3E, 3F) ----
cat("\n--- E. Survival (Fig. 3E, 3F) ---\n")
fem <- adult_all %>% filter(sex == "Female")
emit("E_n", "%d females, %d deaths, %d censored, %d cages", nrow(fem), sum(fem$event), sum(fem$event == 0), nlevels(droplevels(fem$cage)))
emit("E_sexes", "records by replicate and sex (females analysed): rep1 %d F / %d M; rep2 %d F / %d M", sum(adult_all$replicate == "1" & adult_all$sex == "Female"), sum(adult_all$replicate == "1" & adult_all$sex == "Male"), sum(adult_all$replicate == "2" & adult_all$sex == "Female"), sum(adult_all$replicate == "2" & adult_all$sex == "Male"))
E_LINE_MEANS$line <- LINE_LAB[as.character(E_LINE_MEANS$Colony)]
med_mb <- adult_all %>% filter(sex == "Female") %>% group_by(mb) %>% summarise(med = med_one(pick(everything())), .groups = "drop")
emit("E_median", "median female lifespan: MB- %.0f d, MB+ %.0f d; log-rank test stratified by replicate chi2(1) = %.2f, P = %s (cage clustering ignored; see Cox sensitivity below)",
     med_mb$med[med_mb$mb == "MB-"], med_mb$med[med_mb$mb == "MB+"], E_LOGRANK$chisq, fpe(E_LOGRANK_P))
emit("E_median_lines", "%s", paste(sprintf("%s %.0f", E_LINE_MEANS$line, E_LINE_MEANS$Median), collapse = "; "))
mbp <- E_LINE_MEANS$Median[E_LINE_MEANS$mb == "MB+"]
emit("E_median_range", "MB+ line median range %.0f-%.0f d", min(mbp), max(mbp))
Fw <- F_WIDE; tt <- t.test(Fw$fed, Fw$unfed, paired = TRUE)
emit("F_paired", "fed %.2f d vs unfed %.2f d; paired difference %+.2f d (95%% CI %.2f-%.2f); t(%d) = %.2f, P = %s", mean(Fw$fed), mean(Fw$unfed), tt$estimate,
     tt$conf.int[1], tt$conf.int[2], tt$parameter, tt$statistic, fpe(tt$p.value))
emit("F_n", "%d females in %d cages (%d matched line x cage pairs); fed cages %d females, unfed cages %d females", nrow(bloodfeeding), nrow(F_CAGE), nrow(Fw),
     sum(F_CAGE$n[F_CAGE$feeding_status == "fed"]), sum(F_CAGE$n[F_CAGE$feeding_status == "unfed"]))
cx <- summary(models$Survival_Cox_unstratified)$coefficients; cs <- summary(models$Survival_Cox_stratified)$coefficients
hr <- function(m, nm) { s <- summary(m)$coefficients[nm, ]; b <- -2 * s[1]; se <- 2 * s["robust se"]; c(exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), s[ncol(summary(m)$coefficients)]) }
h1 <- hr(models$Survival_Cox_unstratified, "mb1")
emit("E_cox_unstrat", "sensitivity Cox, cage-clustered, sex-unstratified: MB+ vs MB- HR %.2f (%.2f-%.2f), p = %.2f; Schoenfeld global p = %s", h1[1], h1[2], h1[3], h1[4], fpe(cox.zph(models$Survival_Cox_unstratified)$table["GLOBAL", 3]))
h2 <- hr(models$Survival_Cox_stratified, "mb1")
emit("E_cox_strat", "sensitivity Cox, cage-clustered, sex-stratified: MB+ vs MB- HR %.2f (%.2f-%.2f), p = %.2f; Schoenfeld global p = %s", h2[1], h2[2], h2[3], h2[4], fpe(cox.zph(models$Survival_Cox_stratified)$table["GLOBAL", 3]))
cf <- summary(models$Feeding_Cox_sensitivity)$coefficients
h3 <- hr(models$Feeding_Cox_sensitivity, "feeding_status1")
emit("F_cox", "sensitivity Cox, cage-clustered: fed vs unfed HR %.2f (%.2f-%.2f), p = %s; MB p = %.2f; feeding x MB p = %.2f; Schoenfeld global p = %s", h3[1], h3[2], h3[3], fpe(h3[4]), cf["mb1", ncol(cf)], cf["feeding_status1:mb1", ncol(cf)], fpe(cox.zph(models$Feeding_Cox_sensitivity)$table["GLOBAL", 3]))
line_tab <- data.frame(line = c("MFS+", "MFS\u2212", "RI+", "RI\u2212", "A", "B", "C", "D"))
line_tab$mb <- ifelse(line_tab$line %in% c("MFS\u2212", "RI\u2212"), "MB-", "MB+")
dev_all <- read_excel(fitness_file, sheet = "Larval dvpt", guess_max = 100000, na = c("", "NA", "N/A", "#N/A")) %>% mutate(line = LINE_LAB[trimws(Colony)], day = suppressWarnings(as.numeric(`Pupation day`))) %>% filter(!is.na(line), is.finite(day), day > 0)
line_tab$dev <- tapply(dev_all$day, dev_all$line, mean)[line_tab$line]
line_tab$pup <- (S3 %>% filter(rep == "both") %>% mutate(p = 100 * k / n))$p[match(line_tab$line, S3$line[S3$rep == "both"])]
line_tab$surv <- E_LINE_MEANS$Median[match(line_tab$line, E_LINE_MEANS$line)]
wg <- wing_all %>% mutate(line = LINE_LAB2[Colony]) %>% filter(!is.na(line)) %>% group_by(line) %>% summarise(w = mean(wing), n = n())
line_tab$wing <- wg$w[match(line_tab$line, wg$line)]
S5 <- do.call(rbind, lapply(c(dev = "Development time (d)", pup = "Pupation rate (%)", surv = "Female median lifespan (d)", wing = "Wing length (mm)"), function(x) NULL))
S5 <- data.frame()
for (v in c("dev", "pup", "surv", "wing")) {
  a <- line_tab[[v]][line_tab$mb == "MB+"]; bb <- line_tab[[v]][line_tab$mb == "MB-"]; a <- a[!is.na(a)]; bb <- bb[!is.na(bb)]
  w <- t.test(a, bb); mwp <- suppressWarnings(wilcox.test(a, bb, exact = TRUE))$p.value
  S5 <- rbind(S5, data.frame(Trait = v, MBplus_mean = mean(a), MBplus_min = min(a), MBplus_max = max(a), MBneg_1 = bb[1], MBneg_2 = bb[2],
                              Difference_MBplus_minus_MBneg = mean(a) - mean(bb), Welch_p = w$p.value, MannWhitney_p = mwp,
                              MBneg_inside_MBplus_range = sum(bb >= min(a) & bb <= max(a))))
}
write.csv(S5, file.path(OUT_DIR, "Table S5.csv"), row.names = FALSE)
for (i in seq_len(nrow(S5))) emit(paste0("S5_", S5$Trait[i]), "MB+ mean %.3f (range %.3f-%.3f); MB- %.3f and %.3f; difference %+.3f; Welch p = %.2f; Mann-Whitney p = %.2f",
     S5$MBplus_mean[i], S5$MBplus_min[i], S5$MBplus_max[i], S5$MBneg_1[i], S5$MBneg_2[i], S5$Difference_MBplus_minus_MBneg[i], S5$Welch_p[i], S5$MannWhitney_p[i])
emit("S5_inside", "MB- line values inside the MB+ range: %d of 8 (dev, pup, survival, wing)", sum(S5$MBneg_inside_MBplus_range))
write.csv(line_tab, file.path(OUT_DIR, "Table S6 line means.csv"), row.names = FALSE)
for (i in seq_len(nrow(line_tab))) emit(paste0("S6_", line_tab$line[i]), "dev %.2f d; pupation %.1f%%; median lifespan %.0f d; wing %.3f mm", line_tab$dev[i], line_tab$pup[i], line_tab$surv[i], line_tab$wing[i])
grp_ci <- function(x) { m <- mean(x); s <- sd(x) / sqrt(length(x)); c(m, m - qt(.975, length(x) - 1) * s, m + qt(.975, length(x) - 1) * s) }
grp <- list("MFS+" = "MFS+", "MFS\u2212" = "MFS\u2212", "RI+" = "RI+", "RI\u2212" = "RI\u2212", "Lines A-D" = c("A", "B", "C", "D"))
S6 <- data.frame()
for (g in names(grp)) {
  dd <- dev_all$day[dev_all$line %in% grp[[g]]]; ww <- wing_all$wing[LINE_LAB2[wing_all$Colony] %in% grp[[g]]]
  kk <- sum(S3$k[S3$rep == "both" & S3$line %in% grp[[g]]]); nn <- sum(S3$n[S3$rep == "both" & S3$line %in% grp[[g]]]); pc <- wil(kk, nn)
  bf <- fem %>% filter(replicate == "2", LINE_LAB[as.character(Colony)] %in% grp[[g]], tolower(trimws(as.character(`BF status`))) %in% c("fed", "unfed"))
  bfk <- sum(tolower(trimws(as.character(bf$`BF status`))) == "fed"); bfn <- nrow(bf)
  if (bfn == 0) { bfk <- NA; bfn <- NA }
  sv <- fem %>% filter(LINE_LAB[as.character(Colony)] %in% grp[[g]])
  rm <- summary(survival::survfit(survival::Surv(time, event) ~ 1, data = sv))$table; rmv <- c(rm["median"], rm["0.95LCL"], rm["0.95UCL"])
  S6 <- rbind(S6, data.frame(Group = g, Dev = grp_ci(dd)[1], Dev_lo = grp_ci(dd)[2], Dev_hi = grp_ci(dd)[3], Pup = 100 * kk / nn, Pup_lo = 100 * pc[1], Pup_hi = 100 * pc[2],
        Feed = 100 * bfk / bfn, Feed_lo = if (is.na(bfn)) NA else 100 * wil(bfk, bfn)[1], Feed_hi = if (is.na(bfn)) NA else 100 * wil(bfk, bfn)[2], Life = rmv[1], Life_lo = rmv[2], Life_hi = rmv[3],
        Wing = grp_ci(ww)[1], Wing_lo = grp_ci(ww)[2], Wing_hi = grp_ci(ww)[3]))
}
write.csv(S6, file.path(OUT_DIR, "Table S6.csv"), row.names = FALSE)
for (i in seq_len(nrow(S6))) emit(paste0("S6g_", i), "%s: dev %.1f (%.2f-%.2f); pupation %.1f (%.2f-%.2f); feeding %.1f (%.2f-%.2f); median lifespan %.0f (%.0f-%.0f); wing %.2f (%.3f-%.3f)",
     S6$Group[i], S6$Dev[i], S6$Dev_lo[i], S6$Dev_hi[i], S6$Pup[i], S6$Pup_lo[i], S6$Pup_hi[i], S6$Feed[i], S6$Feed_lo[i], S6$Feed_hi[i], S6$Life[i], S6$Life_lo[i], S6$Life_hi[i],
     S6$Wing[i], S6$Wing_lo[i], S6$Wing_hi[i])

# ---- F. Intensity by sex at the day-17 census (Fig. 3G) ----
cat("\n--- F. Intensity by sex at the day-17 census (Fig. 3G) ---\n")
MBPLUS6 <- c("A", "B", "C", "D", "RI+", "MFS+")
d17 <- screen %>% filter(state == "alive", positive == 1, is.finite(log_density), Colony %in% MBPLUS6)
d17$sex <- factor(d17$sex, levels = c("female", "male"))
emit("G_n", "%d infected mosquitoes from %d MB-positive colonies at the day-17 census (%d females, %d males)", nrow(d17), n_distinct(d17$Colony), sum(d17$sex == "female"), sum(d17$sex == "male"))
mG <- lmerTest::lmer(log_density ~ sex + (1 | Colony), data = d17)
aG <- anova(mG, type = 3, ddf = "Satterthwaite")
eG <- summary(pairs(emmeans(mG, ~ sex, lmer.df = "satterthwaite")), infer = c(TRUE, TRUE))
emit("G_sex", "females minus males %+.3f log10 (SE %.3f; 95%% CI %.3f to %.3f), F(1,%.1f) = %.1f, p = %s", eG$estimate, eG$SE, lcl(eG), ucl(eG), aG$DenDF, aG$`F value`, fpe(aG$`Pr(>F)`))
vc <- as.data.frame(VarCorr(mG)); emit("G_var", "colony variance %.3f, residual %.3f", vc$vcov[1], vc$vcov[2])
cm <- d17 %>% group_by(Colony, sex) %>% summarise(m = mean(log_density), .groups = "drop") %>% tidyr::pivot_wider(names_from = sex, values_from = m)
wx <- wilcox.test(cm$female, cm$male, paired = TRUE)
emit("G_wilcoxon", "paired Wilcoxon on the six colony means: V = %.0f, p = %.3f (females higher in %d of 6 colonies)", wx$statistic, wx$p.value, sum(cm$female > cm$male))
emit("G_medians", "median relative quantity: females %.1f, males %.1f", median(d17$intensity[d17$sex == "female"]), median(d17$intensity[d17$sex == "male"]))

# ---- G. Transmission crosses (Fig. 4A, 4B, 4C; Table S7) ----
cat("\n--- G. Reciprocal crosses and transmission (Fig. 4A-C, Table S7, Figs S1-S2) ---\n")
cx23 <- cross23
tab <- cx23 %>% group_by(cross, sex) %>% summarise(k = sum(pos), n = n(), .groups = "drop")
for (i in seq_len(nrow(tab))) emit(sprintf("H_cell_%d", i), "%s, %s: %s (Wilson %.1f-%.1f%%)", tab$cross[i], tab$sex[i], pct(tab$k[i], tab$n[i]), 100 * wil(tab$k[i], tab$n[i])[1], 100 * wil(tab$k[i], tab$n[i])[2])
m0 <- glm(pos ~ cross + sex, family = binomial, data = cx23); m1 <- glm(pos ~ cross * sex, family = binomial, data = cx23)
lr <- anova(m0, m1, test = "LRT")
emit("H_int", "cross x sex interaction: chi2(%d) = %.2f, p = %s", lr$Df[2], lr$Deviance[2], fpe(lr$`Pr(>Chi)`[2]))
dm <- cx23 %>% filter(maternal == "infected"); fd <- fisher.test(table(factor(dm$sex, levels = c("daughters", "sons")), factor(dm$pos, levels = c(1, 0))))
emit("H_mothers", "infected mothers: daughters %s vs sons %s; OR %.2f, Fisher p = %s", pct(sum(dm$pos[dm$sex == "daughters"]), sum(dm$sex == "daughters")),
     pct(sum(dm$pos[dm$sex == "sons"]), sum(dm$sex == "sons")), fd$estimate, fpe(fd$p.value))
xs <- cx23 %>% group_by(cross) %>% summarise(k = sum(pos), n = n(), .groups = "drop")
prs <- combn(4, 2); pw <- data.frame()
for (j in seq_len(ncol(prs))) { a <- xs[prs[1, j], ]; bb <- xs[prs[2, j], ]
  pw <- rbind(pw, data.frame(Contrast = paste(a$cross, "vs", bb$cross), P1 = 100 * a$k / a$n, P2 = 100 * bb$k / bb$n, p = fisher.test(matrix(c(a$k, a$n - a$k, bb$k, bb$n - bb$k), 2, byrow = TRUE))$p.value)) }
pw$Holm_p <- p.adjust(pw$p, "holm"); write.csv(pw, file.path(OUT_DIR, "Table S7.csv"), row.names = FALSE)
for (i in seq_len(nrow(pw))) emit(sprintf("S7_%d", i), "%s: %.1f%% vs %.1f%%, Holm p = %.4f", pw$Contrast[i], pw$P1[i], pw$P2[i], pw$Holm_p[i])
pm <- cx23 %>% group_by(maternal) %>% summarise(k = sum(pos), n = n(), .groups = "drop")
fm <- fisher.test(matrix(c(pm$k[2], pm$n[2] - pm$k[2], pm$k[1], pm$n[1] - pm$k[1]), 2, byrow = TRUE))
ch <- chisq.test(matrix(c(pm$k[2], pm$n[2] - pm$k[2], pm$k[1], pm$n[1] - pm$k[1]), 2, byrow = TRUE), correct = FALSE)
mpool <- glm(pos ~ maternal + paternal, family = binomial, data = cx23); lrm <- car::Anova(mpool, type = 2, test.statistic = "LR")
orm <- exp(coef(mpool)); 
emit("H_maternal", "infected mother %s vs uninfected mother %s; crude OR %.2f (%.2f-%.2f), Pearson chi2(1) = %.2f, p = %s",
     pct(pm$k[2], pm$n[2]), pct(pm$k[1], pm$n[1]), fm$estimate, fm$conf.int[1], fm$conf.int[2], ch$statistic, fpe(ch$p.value))
w2 <- function(k1, n1, k0, n0) { o <- (k1 * (n0 - k0)) / ((n1 - k1) * k0); se <- sqrt(1 / k1 + 1 / (n1 - k1) + 1 / k0 + 1 / (n0 - k0)); c(o, o * exp(-1.96 * se), o * exp(1.96 * se)) }
wm <- w2(pm$k[2], pm$n[2], pm$k[1], pm$n[1])
emit("H_maternal_woolf", "maternal OR (Woolf) %.2f (%.2f-%.2f)", wm[1], wm[2], wm[3])
orw <- function(nm) { b <- -2 * coef(mpool)[nm]; se <- 2 * sqrt(vcov(mpool)[nm, nm]); c(exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se)) }
om <- orw("maternal1"); op <- orw("paternal1")
emit("H_maternal_glm", "mother, adjusted for father: OR %.2f (%.2f-%.2f); LR chi2(1) = %.2f, p = %s", om[1], om[2], om[3], lrm["maternal", "LR Chisq"], fpe(lrm["maternal", "Pr(>Chisq)"]))
emit("H_paternal_glm", "father, adjusted for mother: OR %.2f (%.2f-%.2f); LR chi2(1) = %.2f, p = %.2f", op[1], op[2], op[3], lrm["paternal", "LR Chisq"], lrm["paternal", "Pr(>Chisq)"])
pf2 <- cx23 %>% group_by(paternal) %>% summarise(k = sum(pos), n = n(), .groups = "drop")
ff <- fisher.test(matrix(c(pf2$k[2], pf2$n[2] - pf2$k[2], pf2$k[1], pf2$n[1] - pf2$k[1]), 2, byrow = TRUE)); wf <- w2(pf2$k[2], pf2$n[2], pf2$k[1], pf2$n[1])
emit("H_paternal", "infected father %s vs uninfected father %s; OR %.2f (%.2f-%.2f), Fisher p = %.2f", pct(pf2$k[2], pf2$n[2]), pct(pf2$k[1], pf2$n[1]), wf[1], wf[2], wf[3], ff$p.value)
r_hi <- max(tab$k[tab$sex == "sons"] / tab$n[tab$sex == "sons"]); r_mo <- sum(cx23$pos[cx23$sex == "sons" & cx23$maternal == "infected"]) / sum(cx23$sex == "sons" & cx23$maternal == "infected")
fo_s <- fo2 %>% group_by(generation, sex) %>% summarise(n = n(), k = sum(positive), p = k / n, .groups = "drop") %>% tidyr::pivot_wider(names_from = sex, values_from = c(n, k, p))
fo_s <- fo_s %>% arrange(generation); fo_s$pf_prev <- dplyr::lag(fo_s$p_Female); fo_s$gprev <- dplyr::lag(fo_s$generation)
fs <- fo_s %>% filter(generation >= 2, generation <= 26, gprev == generation - 1, is.finite(pf_prev), is.finite(p_Male), n_Male > 0)
fs$lo_b <- r_mo * fs$pf_prev; fs$hi_b <- r_hi * fs$pf_prev
emit("I_rates", "maternal transmission to sons: lower benchmark %.2f (infected mothers, sons), upper benchmark %.2f (best cross, sons)", r_mo, r_hi)
emit("I_above_lower", "male prevalence exceeded the lower benchmark in %d of %d generations (G2-G26); mean excess %.1f points", sum(fs$p_Male > fs$lo_b), nrow(fs), 100 * mean(fs$p_Male - fs$lo_b))
emit("I_above_upper", "male prevalence exceeded the upper benchmark in %d of %d generations; mean excess %.1f points", sum(fs$p_Male > fs$hi_b), nrow(fs), 100 * mean(fs$p_Male - fs$hi_b))
write.csv(fs %>% transmute(generation, females_prev_previous = pf_prev, males_prev = p_Male, males_n = n_Male, bench_low = lo_b, bench_high = hi_b), file.path(OUT_DIR, "Fig. S2 data.csv"), row.names = FALSE)
figS1 <- tab %>% mutate(pct = 100 * k / n, lo = 100 * mapply(function(a, b) wil(a, b)[1], k, n), hi = 100 * mapply(function(a, b) wil(a, b)[2], k, n))
write.csv(figS1, file.path(OUT_DIR, "Fig. S1 data.csv"), row.names = FALSE)
figS1$cross <- factor(figS1$cross, levels = unique(figS1$cross))
pS1 <- ggplot(figS1, aes(cross, pct, fill = sex)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.8), width = 0.2, linewidth = 0.4) +
  geom_text(aes(y = hi + 3, label = paste0(k, "/", n)), position = position_dodge(0.8), size = 2.8) +
  scale_fill_manual(values = c(daughters = "#C0392B", sons = "#2874A6"), name = "Offspring sex") +
  scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 20)) +
  labs(x = "Parental infection status (G23 crosses)", y = "Offspring infected (%)") +
  theme_classic(base_size = 10) + theme(legend.position = "right")
save_publication_plot(pS1, "FigureS1_reciprocal_crosses", 6.5, 3.6)
fsp <- fs %>% transmute(generation, obs = 100 * p_Male, n = n_Male, k = round(p_Male * n_Male), lo_b = 100 * lo_b, hi_b = 100 * hi_b)
fsp$lo <- 100 * mapply(function(a, b) wil(a, b)[1], fsp$k, fsp$n); fsp$hi <- 100 * mapply(function(a, b) wil(a, b)[2], fsp$k, fsp$n)
pS2 <- ggplot(fsp, aes(generation)) +
  geom_ribbon(aes(ymin = lo_b, ymax = hi_b, fill = "Maternal-transmission maximum"), alpha = 0.45) +
  geom_errorbar(aes(ymin = lo, ymax = hi), colour = "#2874A6", width = 0.25, linewidth = 0.4) +
  geom_point(aes(y = obs, colour = "Observed (Wilson 95% CI)"), shape = 15, size = 2) +
  scale_fill_manual(values = "grey70", name = NULL) + scale_colour_manual(values = "#2874A6", name = NULL) +
  labs(x = "Generation of the founder colony", y = "Male prevalence (%)") +
  theme_classic(base_size = 10) + theme(legend.position = "right")
save_publication_plot(pS2, "FigureS2_male_benchmark", 7.0, 3.4)
emit("I_traj", "founder-colony female trajectory (Fig. 4A): see the Figure 4A output above")
G23 <- list(A = c("+", "-"), B = c("-", "+"), C = c("+", "+"), D = c("-", "-"))
G24 <- list("Mix A\u2640 + mix C\u2642" = c("A", "C"), "Mix A\u2640 + mix D\u2642" = c("A", "D"),
            "Mix A\u2642 + mix C\u2640" = c("C", "A"), "Mix A\u2642 + mix D\u2640" = c("D", "A"),
            "Mix B\u2640 + mix C\u2642" = c("B", "C"), "Mix B\u2640 + mix D\u2642" = c("B", "D"),
            "Mix B\u2642 + mix C\u2640" = c("C", "B"), "Mix B\u2642 + mix D\u2640" = c("D", "B"))
pr_raw <- read_excel(F_CROSS, sheet = "crossing prevalence", .name_repair = "minimal"); names(pr_raw) <- trimws(names(pr_raw))
pr_raw <- pr_raw %>% filter(trimws(as.character(Generation)) == "F 23", trimws(as.character(Group)) %in% names(G23)) %>%
  transmute(group = trimws(as.character(Group)), osex = ifelse(grepl("^F", trimws(as.character(sex))), "daughters", "sons"),
            prev = as.numeric(`Total positive`) / as.numeric(`Number.screened`))
PREV23 <- lapply(names(G23), function(g) setNames(pr_raw$prev[pr_raw$group == g], pr_raw$osex[pr_raw$group == g])); names(PREV23) <- names(G23)
f24 <- cross_all %>% filter(gen == 24, xid %in% names(G24))
mg <- vapply(f24$xid, function(x) G24[[x]][1], character(1)); fg <- vapply(f24$xid, function(x) G24[[x]][2], character(1))
f24$MGM <- vapply(mg, function(g) G23[[g]][1], character(1)); f24$MGF <- vapply(mg, function(g) G23[[g]][2], character(1))
f24$PGM <- vapply(fg, function(g) G23[[g]][1], character(1)); f24$PGF <- vapply(fg, function(g) G23[[g]][2], character(1))
f24$p_mum <- vapply(mg, function(g) PREV23[[g]][["daughters"]], numeric(1)); f24$p_dad <- vapply(fg, function(g) PREV23[[g]][["sons"]], numeric(1))
f24l <- f24
f24l$pos <- as.numeric(f24l$pos)
GPL <- c(MGM = "mother's mother", MGF = "mother's father", PGM = "father's mother", PGF = "father's father")
for (who in names(GPL)) {
  res <- list()
  for (sx in c("daughters", "sons")) {
    s <- f24l[f24l$sex == sx & f24l$pos %in% c(0, 1), ]; a <- s[s[[who]] == "+", ]; bb <- s[s[[who]] == "-", ]
    k1 <- sum(a$pos); n1 <- nrow(a); k0 <- sum(bb$pos); n0 <- nrow(bb); nc <- newc(k1, n1, k0, n0)
    ft <- fisher.test(matrix(c(k1, n1 - k1, k0, n0 - k0), 2, byrow = TRUE))
    lo <- log(((k1 + .5) * (n0 - k0 + .5)) / ((n1 - k1 + .5) * (k0 + .5))); se <- sqrt(1 / (k1 + .5) + 1 / (n1 - k1 + .5) + 1 / (k0 + .5) + 1 / (n0 - k0 + .5))
    res[[sx]] <- c(lo = lo, se = se)
    emit(paste0("J_", who, "_", sx), "%s, %s: %+.1f pts (95%% CI %+.1f to %+.1f; %d/%d vs %d/%d), Fisher p = %s", GPL[who], sx, 100 * nc["d"], 100 * nc["lo"], 100 * nc["hi"], k1, n1, k0, n0, fpe(ft$p.value))
  }
  z <- (res$daughters["lo"] - res$sons["lo"]) / sqrt(res$daughters["se"]^2 + res$sons["se"]^2)
  emit(paste0("J_", who, "_z"), "%s: sex interaction on the log-odds scale z = %+.2f, p = %s", GPL[who], z, fpe(2 * pnorm(-abs(z))))
}
for (par in c("mother", "father")) for (sx in c("daughters", "sons")) {
  s <- f24l[f24l$sex == sx & f24l$pos %in% c(0, 1), ]; col <- if (par == "mother") "p_mum" else "p_dad"
  ct <- cor.test(s[[col]], s$pos)
  emit(paste0("K_", par, "_", sx), "%s group prevalence vs %s infection: r = %+.3f (95%% CI %+.3f to %+.3f), p = %s, n = %d", par, sx, ct$estimate, ct$conf.int[1], ct$conf.int[2], fpe(ct$p.value), nrow(s))
}

# ---- H. Mating (Fig. 4D) ----
cat("\n--- H. Mating assay (Fig. 4D) ---\n")
emit("M_n", "%d screened (%s); %d infected, %d quantified", nrow(mating), paste(capture.output(print(table(mating$mating, mating$sex))), collapse = " | "), sum(mating$positive), nrow(mating_density))
mp0 <- glm(positive ~ mating + sex, family = binomial, data = mating); lrp <- anova(mp0, models$Mating_prevalence, test = "LRT")
emit("M_int", "mating x sex: chi2(1) = %.3f, p = %.3f", lrp$Deviance[2], lrp$`Pr(>Chi)`[2])
mp1 <- glm(positive ~ sex, family = binomial, data = mating); lrm2 <- anova(update(mp0, . ~ . - mating), mp0, test = "LRT")
emit("M_main", "mating status (no interaction): chi2(1) = %.3f, p = %.3f", lrm2$Deviance[2], lrm2$`Pr(>Chi)`[2])
for (sx in c("female", "male")) {
  a <- mating %>% filter(sex == sx, mating == "mated"); bb <- mating %>% filter(sex == sx, mating == "unmated")
  k1 <- sum(a$positive); n1 <- nrow(a); k0 <- sum(bb$positive); n0 <- nrow(bb); nc <- newc(k1, n1, k0, n0)
  emit(paste0("M_prev_", sx), "%ss, mated vs virgin: %s vs %s; difference %+.1f pts (95%% CI %+.1f to %+.1f), Fisher p = %.3f", sx, pct(k1, n1), pct(k0, n0), 100 * nc["d"], 100 * nc["lo"], 100 * nc["hi"],
       fisher.test(matrix(c(k1, n1 - k1, k0, n0 - k0), 2, byrow = TRUE))$p.value)
}
pw80 <- power.prop.test(n = 72, p1 = mean(mating$positive[mating$sex == "female" & mating$mating == "unmated"]), power = 0.8)
emit("M_power", "72 per group, 80%% power, baseline %.3f: detectable difference about %.1f percentage points", mean(mating$positive[mating$sex == "female" & mating$mating == "unmated"]), 100 * abs(pw80$p2 - pw80$p1))
md <- as.data.frame(summary(pairs(emmeans(models$Mating_density, ~ mating | sex), adjust = "none"), by = NULL, adjust = "holm", infer = c(TRUE, TRUE)))
for (i in seq_len(nrow(md))) emit(paste0("M_int_", md$sex[i]), "%ss, mated minus virgin: %+.3f log10 (95%% CI %+.3f to %+.3f), Holm p = %.4f", md$sex[i], -md$estimate[i], -ucl(md)[i], -lcl(md)[i], md$p.value[i])
smd <- summary(models$Mating_density)
emit("M_fit", "intensity model: n = %d, %d residual df, R2 = %.3f, F(%d,%d) = %.2f, p = %.4f", nrow(mating_density), models$Mating_density$df.residual, smd$r.squared, smd$fstatistic[2],
     models$Mating_density$df.residual, smd$fstatistic[1], pf(smd$fstatistic[1], smd$fstatistic[2], models$Mating_density$df.residual, lower.tail = FALSE))
mq <- mating_density %>% group_by(mating, sex) %>% summarise(med = median(intensity), .groups = "drop")
emit("M_medians", "median relative quantity: %s", paste(sprintf("%s %s %.1f", mq$mating, mq$sex, mq$med), collapse = "; "))
mq2 <- mating_density %>% group_by(mating) %>% summarise(med = median(intensity), .groups = "drop")
emit("M_medians_pooled", "median relative quantity pooled over sex: %s", paste(sprintf("%s %.1f", mq2$mating, mq2$med), collapse = "; "))

# ---- I. Mbita insectary (Table S2) ----
cat("\n--- I. Third insectary, Mbita (Table S2) ---\n")
mb_file <- list.files(DATA_DIR, pattern = "mbita", ignore.case = TRUE, full.names = TRUE)
if (length(mb_file)) {
  emit("T_note", "Mbita workbook found (%s); Table S2 is recomputed below.", basename(mb_file[1]))
  mbd <- read_excel(mb_file[1], sheet = 1); print(head(mbd))
} else {
  emit("T_note", "No Mbita workbook was supplied; Table S2 and the Mbita numbers in the text could not be recomputed and are carried over unchanged from the source documents.")
}

# ---- write the report ----
vals <- data.frame(key = names(RES), value = unlist(RES), row.names = NULL)
write.csv(vals, file.path(OUT_DIR, "statistics_values.csv"), row.names = FALSE)
cat("\nStatistics values written to", file.path(OUT_DIR, "statistics_values.csv"), "\n")

# ---- Figure 1: Colony pedigree ----
message("\n== Figure 1: colony pedigree ==")
local({

  GMIN <- 1
  GMAX <- 36

  LINES <- tibble::tribble(
    ~strain,            ~label,             ~colour,
    "Founder colony",   "Founder\ncolony",  "#B03A2E",
    "Line A",           "Line A",           "#1F77B4",
    "Line B",           "Line B",           "#2E9D8E",
    "Line C",           "Line C",           "#7F8C8D",
    "Line D",           "Line D",           "#C2558C",
    "MFS",              "MFS+",             "#8E6BBF",
    "RI",               "RI+",              "#E08A2E"
  ) |> mutate(x = row_number() - 1)
  
  SISTER   <- c("MFS+" = "MFS-", "RI+" = "RI-")
  SELECTED <- c("MFS+", "RI+")
  SELECTED_STRAINS <- c("MFS", "RI")
  
  COLW <- 1.0; ROWH <- 1.0; BW <- 0.78; BH <- 0.62

  raw <- read_excel(F_COLONY, sheet = SHEET, .name_repair = "minimal")
  names(raw) <- trimws(names(raw))
  
  tab <- raw |>
    rename(pos = `MB Status(NEG 0,POS 1)`, g = Genaration) |>
    mutate(pos = suppressWarnings(as.numeric(pos)),
           g   = suppressWarnings(as.numeric(g))) |>
    filter(!is.na(pos), !is.na(g)) |>
    filter(!(Strain %in% SELECTED_STRAINS & Group != "MB+")) |>
    filter(g >= GMIN, g <= GMAX) |>
    group_by(Strain, g) |>
    summarise(screened = n(), positive = sum(pos), .groups = "drop") |>
    mutate(prev = positive / screened) |>
    inner_join(LINES, by = c("Strain" = "strain"))
  
  cat(sprintf("[FIG1_plotted] %d mosquitoes on %d screening occasions, generations %d to %d (plotted subset of Figure 1)\n",
              sum(tab$screened), nrow(tab), min(tab$g), max(tab$g)))
  write.csv(tab, file.path(OUT_DIR, "Figure 1 data.csv"), row.names = FALSE)
  firsts <- tab |> group_by(label) |> slice_min(g, n = 1) |> ungroup()
  lasts  <- tab |> group_by(label) |> slice_max(g, n = 1) |> ungroup()
  
  derived <- tibble::tribble(
    ~Strain,          ~start,
    "Founder colony",  1,
    "Line A",         14,
    "Line B",         24,
    "Line C",         17,
    "Line D",         17,
    "MFS",            22,
    "RI",             26
  ) |>
    inner_join(LINES, by = c("Strain" = "strain")) |>
    transmute(label, x, colour, g = start)
  derived <- bind_rows(derived,
                       firsts |> filter(!label %in% derived$label) |>
                         select(label, x, colour, g))
  
  spine <- tab |>
    arrange(label, g) |>
    group_by(label) |>
    mutate(g_next = lead(g)) |>
    ungroup() |>
    filter(!is.na(g_next)) |>
    mutate(gap = g_next - g > 1,
           y    = -g * ROWH - BH / 2,
           yend = -g_next * ROWH + BH / 2)
  
  bands <- tibble::tibble(g = seq(GMIN, GMAX)) |>
    filter(g %% 2 == 0) |>
    mutate(ymin = -g * ROWH - BH / 2 - .06,
           ymax = -g * ROWH + BH / 2 + .06)

  pal_cols  <- setNames(LINES$colour, LINES$label)
  fill_ramp <- c("#FFFFFF", "#FFE08A", "#E8743B", "#8E2C1B")
  
  p <- ggplot() +
    geom_rect(data = bands,
              aes(xmin = -1.05, xmax = nrow(LINES) * COLW - .55,
                  ymin = ymin, ymax = ymax),
              fill = "#F4F4F4") +
    geom_text(data = tibble::tibble(g = seq(GMIN, GMAX)),
              aes(x = -1.15, y = -g * ROWH, label = paste0("G", g),
                  fontface = ifelse(g %in% c(GMIN, GMAX), "bold", "plain")),
              hjust = 1, size = 2.6, colour = "#333333") +
    geom_segment(data = spine,
                 aes(x = x, xend = x, y = y, yend = yend,
                     colour = label, linetype = gap),
                 linewidth = .35, alpha = .55, show.legend = FALSE) +
    geom_tile(data = tab,
              aes(x = x, y = -g * ROWH, fill = prev, colour = label),
              width = BW, height = BH, linewidth = .35) +
    geom_text(data = tab,
              aes(x = x, y = -g * ROWH,
                  label = paste0(positive, "/", screened),
                  colour = ifelse(prev > .62, "light", "dark")),
              size = 2.4, show.legend = FALSE) +
    geom_text(data = LINES,
              aes(x = x, y = -GMIN * ROWH + 1.05, label = label, colour = label),
              fontface = "bold", size = 3.2, vjust = 0, show.legend = FALSE) +
    geom_text(data = LINES |> filter(label %in% names(SISTER)),
              aes(x = x, y = -GMIN * ROWH + .62,
                  label = paste0("(with ", SISTER[label], ")"), colour = label),
              fontface = "italic", size = 2.3, vjust = 0, show.legend = FALSE) +
    geom_text(data = LINES |> filter(label %in% SELECTED),
              aes(x = x, y = -GMIN * ROWH + .30, label = "MB-selected"),
              colour = "#B03A2E", fontface = "italic", size = 2.2, vjust = 0) +
    geom_text(data = firsts |> filter(x > 0) |>
                left_join(derived |> select(label, gstart = g), by = "label") |>
                mutate(gstart = ifelse(is.na(gstart), g, gstart)),
              aes(x = x, y = -g * ROWH + BH / 2 + .14,
                  label = paste0("from G", gstart), colour = label),
              fontface = "italic", size = 2.2, vjust = 0, show.legend = FALSE) +
    geom_text(data = lasts,
              aes(x = x, y = -(GMAX + .95) * ROWH,
                  label = sprintf("%.1f%%", prev * 100), colour = label),
              fontface = "bold", size = 3.4, show.legend = FALSE) +
    geom_text(data = lasts,
              aes(x = x, y = -(GMAX + 1.45) * ROWH,
                  label = paste0(positive, "/", screened)),
              size = 2.4, colour = "#555555") +
    annotate("text", x = -1.15, y = -(GMAX + .95) * ROWH,
             label = "final\nprevalence", hjust = 1, fontface = "bold",
             size = 2.6, colour = "#333333") +
    annotate("segment", x = -1.05, xend = nrow(LINES) * COLW - .55,
             y = -(GMAX + .50) * ROWH, yend = -(GMAX + .50) * ROWH,
             colour = "#CCCCCC", linewidth = .3) +
    scale_fill_gradientn(colours = fill_ramp, limits = c(0, 1),
                         name = "MB prevalence") +
    scale_colour_manual(values = c(pal_cols, light = "white", dark = "#1a1a1a"),
                        guide = "none") +
    scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "dotted"),
                          guide = "none") +
    coord_cartesian(xlim = c(-2.0, nrow(LINES) * COLW + 0.6),
                    ylim = c(-(GMAX + 1.95) * ROWH, -GMIN * ROWH + 1.9)) +
    guides(fill = guide_colourbar(barheight = grid::unit(55, "mm"),
                                  barwidth  = grid::unit(3, "mm"))) +
    theme_void(base_size = 9) +
    theme(legend.position = "right",
          plot.margin = margin(8, 8, 8, 8))
  
  print(p)
  save_publication_plot(p, "Figure1_colony_pedigree", 10.5, 13.8)
  lasts |>
    transmute(line = gsub("\n", " ", label), generation = g,
              positive, screened, prevalence = round(prev * 100, 1)) |>
    arrange(match(line, gsub("\n", " ", LINES$label))) |>
    as.data.frame() |>
    print(row.names = FALSE)
  
})

# ---- Figure 2: Prevalence and density ----
message("\n== Figure 2: prevalence and intensity ==")
local({

  CT_MAX    <- 28
  DENS_MAX  <- 30
  PREV_MAX  <- 36
  DROP_GEN  <- 31
  POOL_FROM <- 26
  MIN_BATCH <- 10
  CUT_HIGH  <- 0.805
  
  LINES <- tibble::tribble(
    ~strain,            ~label,            ~colour,
    "Founder colony",   "Founder colony",  "#B03A2E",
    "Line A",           "Line A",          "#1F77B4",
    "Line B",           "Line B",          "#2E9D8E",
    "Line C",           "Line C",          "#7F8C8D",
    "Line D",           "Line D",          "#C2558C",
    "MFS",              "MFS+",            "#8E6BBF",
    "RI",               "RI+",             "#E08A2E"
  )
  SHOW             <- c("Founder colony", "MFS+", "RI+")
  UNSELECTED       <- c("Founder colony", "Line A", "Line B", "Line C", "Line D")
  SELECTED_STRAINS <- c("MFS", "RI")
  AVGCOL  <- "#1a1a1a"
  SEXCOL  <- c(Female = "#2B2B2B", Male = "#9A9A9A")
  POOLCOL <- "#17557A"
  POOL_LABEL <- paste0("G", POOL_FROM, "-", DENS_MAX, " pooled")

  dat <- read_excel(F_COLONY, sheet = SHEET, .name_repair = "minimal")
  names(dat) <- trimws(names(dat))
  
  num <- function(x) suppressWarnings(as.numeric(x))
  
  d <- dat |>
    rename(pos = `MB Status(NEG 0,POS 1)`, g = Genaration,
           sexcode = `Sex(F 0,M 1)`) |>
    mutate(pos = num(pos), g = num(g),
           ct18 = num(`18S CT`), ct7 = num(`S7 CT`),
           ef18 = num(`18S Eff`), ef7 = num(`S7 Eff`),
           sex  = c("Female", "Male")[num(sexcode) + 1]) |>
    filter(!is.na(pos), !is.na(g)) |>
    filter(!(Strain %in% SELECTED_STRAINS & Group != "MB+")) |>
    inner_join(LINES, by = c("Strain" = "strain")) |>
    mutate(dens = (1 + ef7)^ct7 / (1 + ef18)^ct18)
  
  P <- d |>
    filter(pos == 1, ct18 > 0, ct7 > 0, ef18 > 0, ef7 > 0,
           ct18 <= CT_MAX, ct7 <= CT_MAX,
           !is.na(dens), dens > 0, g != DROP_GEN, g <= DENS_MAX) |>
    mutate(logi = log10(dens + 1),
           gb = ifelse(g >= POOL_FROM & label %in% UNSELECTED,
                       as.numeric(DENS_MAX), as.numeric(g)))

  batches <- d |>
    filter(g >= 1, g <= PREV_MAX) |>
    group_by(label, g) |>
    summarise(n = n(), k = sum(pos), .groups = "drop")
  
  adjusted_prevalence <- function(bt, lines) {
    b <- bt |> filter(label %in% lines) |> mutate(label = factor(label))
    fit <- glm(cbind(k, n - k) ~ g + label, family = quasibinomial, data = b)
    
    grid <- seq(min(b$g), max(b$g))
    newd <- expand.grid(g = grid, label = levels(b$label))
    X    <- model.matrix(delete.response(terms(fit)), newd)
    Xbar <- t(sapply(grid, function(gi) colMeans(X[newd$g == gi, , drop = FALSE])))
    
    eta <- as.vector(Xbar %*% coef(fit))
    se  <- sqrt(rowSums((Xbar %*% vcov(fit)) * Xbar))
    inv <- function(z) 100 / (1 + exp(-z))
    tibble::tibble(g = grid, p = inv(eta),
                   lo = inv(eta - 1.96 * se), hi = inv(eta + 1.96 * se))
  }
  
  ADJ <- adjusted_prevalence(batches, UNSELECTED)
  
  prev <- batches |> mutate(p = k / n * 100)

  densF <- P |>
    filter(sex == "Female") |>
    group_by(label, g = gb) |>
    summarise(m = mean(logi), n = n(), .groups = "drop") |>
    filter(n >= MIN_BATCH)
  
  PLAT  <- PLATEAU_RESULTS
  ADJ_D <- PLAT$curve
  
  poolF <- P |>
    filter(sex == "Female", g >= POOL_FROM, label %in% UNSELECTED) |>
    summarise(g = DENS_MAX, m = mean(logi),
              ci = 1.96 * sd(logi) / sqrt(n()), n = n())
  
  maleB <- P |>
    filter(sex == "Male") |>
    group_by(g = gb) |>
    summarise(m = mean(logi), n = n(), .groups = "drop") |>
    filter(n >= MIN_BATCH)

  wilson <- function(k, n, z = 1.96) {
    q <- k / n
    c <- (q + z^2 / (2 * n)) / (1 + z^2 / n)
    h <- z * sqrt(q * (1 - q) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
    c(c - h, c + h)
  }
  
  HI <- P |>
    filter(!is.na(sex)) |>
    group_by(sex, g = gb) |>
    summarise(n = n(), k = sum(dens >= CUT_HIGH), .groups = "drop") |>
    filter(n >= MIN_BATCH) |>
    rowwise() |>
    mutate(p = k / n * 100,
           lo = wilson(k, n)[1] * 100,
           hi = wilson(k, n)[2] * 100) |>
    ungroup()
  
  PERIODS <- tibble::tribble(
    ~period,  ~lo, ~hi, ~colour,
    "G1-12",    1,  12, "#E8A33D",
    "G13-30",  13,  30, "#8E2C1B"
  )
  DIST <- PERIODS |>
    rowwise() |>
    do(with(., P |> filter(g >= lo, g <= hi) |>
              transmute(period = period, x = log10(dens)))) |>
    ungroup() |>
    filter(is.finite(x))
  DLAB <- DIST |>
    group_by(period) |>
    summarise(lab = sprintf("%s  (%.0f%% high, n = %d)", period[1],
                            mean(10^x >= CUT_HIGH) * 100, n()), .groups = "drop")

  pal  <- setNames(LINES$colour, LINES$label)
  ADJ_KEY  <- "Fitted mean, 5 unselected lines"
  MALE_KEY <- "Males, pooled"
  
  base_theme <- theme_classic(base_size = 10) +
    theme(axis.title = element_text(face = "bold", size = 10.5),
          plot.title = element_text(face = "bold", size = 12, hjust = 0),
          legend.position = "right",
          legend.title = element_text(size = 9, face = "bold"),
          legend.text = element_text(size = 8.5),
          legend.key.height = unit(4.5, "mm"),
          legend.key.width = unit(8, "mm"),
          legend.margin = margin(0, 0, 0, 4))
  
  gen_x <- function(upper, by = 5)
    scale_x_continuous(limits = c(0, upper + 1),
                       breaks = seq(0, upper, by = by))

  pA <- ggplot() +
    geom_ribbon(data = ADJ, aes(g, ymin = lo, ymax = hi),
                fill = AVGCOL, alpha = .10) +
    geom_line(data = ADJ, aes(g, p, linetype = ADJ_KEY), colour = AVGCOL,
              linewidth = .6) +
    geom_line(data = prev |> filter(label %in% SHOW),
              aes(g, p, colour = label), linewidth = .8) +
    scale_colour_manual(values = pal, limits = SHOW, name = "Colony") +
    scale_linetype_manual(values = setNames("dashed", ADJ_KEY), name = NULL) +
    scale_y_continuous(limits = c(0, 102), breaks = seq(0, 100, 20)) +
    gen_x(PREV_MAX, by = 4) +
    labs(title = "(A) Prevalence", x = "Generation", y = "MB prevalence (%)") +
    base_theme

  pB <- ggplot() +
    geom_ribbon(data = ADJ_D, aes(g, ymin = lo, ymax = hi),
                fill = AVGCOL, alpha = .12) +
    geom_line(data = ADJ_D, aes(g, m), colour = AVGCOL,
              linetype = "dashed", linewidth = .65, show.legend = FALSE) +
    geom_line(data = densF |> filter(label %in% SHOW),
              aes(g, m, colour = label), linewidth = .8) +
    geom_point(data = maleB, aes(g, m, shape = MALE_KEY), colour = "#3A3A3A",
               size = 1.5, stroke = .5, alpha = .8) +
    geom_vline(xintercept = DENS_MAX, colour = "#BBBBBB", linewidth = .25,
               linetype = "dotted") +
    geom_errorbar(data = poolF, aes(x = g, ymin = m - ci, ymax = m + ci),
                  width = .6, colour = POOLCOL, linewidth = .45) +
    geom_point(data = poolF, aes(g, m, shape = POOL_LABEL), colour = POOLCOL,
               size = 2.2) +
    annotate("text", x = DENS_MAX - 0.5, y = 2.55, label = POOL_LABEL,
             size = 2.2, colour = "#777777", hjust = 1, vjust = 0.5,
             angle = 90) +
    scale_shape_manual(values = setNames(c(2, 16), c(MALE_KEY, POOL_LABEL)),
                       name = "Points (B)") +
    scale_colour_manual(values = pal, limits = SHOW, name = "Colony") +
    scale_y_continuous(limits = c(0, 2.6)) +
    gen_x(DENS_MAX) +
    labs(title = "(B) Infection intensity", x = "Generation",
         y = expression(bold(Mean~log[10](intensity + 1)))) +
    base_theme

  pC <- ggplot(HI, aes(g, p, colour = sex, fill = sex, linetype = sex)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .14, colour = NA) +
    geom_line(linewidth = .65) +
    geom_point(aes(shape = sex), size = 1.4) +
    geom_vline(xintercept = DENS_MAX, colour = "#BBBBBB", linewidth = .25,
               linetype = "dotted") +
    annotate("text", x = DENS_MAX - 0.5, y = 3, label = POOL_LABEL,
             size = 2.2, colour = "#777777", hjust = 0, vjust = 0.5,
             angle = 90) +
    scale_colour_manual(values = SEXCOL, name = "Sex") +
    scale_fill_manual(values = SEXCOL, name = "Sex") +
    scale_linetype_manual(values = c(Female = "solid", Male = "dashed"),
                          name = "Sex") +
    scale_shape_manual(values = c(Female = 16, Male = 2), name = "Sex") +
    scale_y_continuous(limits = c(0, 102), breaks = seq(0, 100, 20)) +
    gen_x(DENS_MAX) +
    labs(title = "(C) High-intensity share over generations", x = "Generation",
         y = "High-intensity infections (%)") +
    base_theme

  pD <- ggplot(DIST, aes(x, colour = period)) +
    geom_step(aes(y = after_stat(density)), stat = "bin",
              bins = 45, linewidth = .65) +
    geom_vline(xintercept = log10(CUT_HIGH), colour = "#1a1a1a",
               linewidth = .4, linetype = "dashed") +
    annotate("text", x = log10(CUT_HIGH) + .25, y = 0, vjust = -0.5, hjust = 0,
             label = "high-intensity threshold\n(intensity ratio 0.805)", size = 2.3,
             lineheight = .95) +
    scale_colour_manual(values = setNames(PERIODS$colour, PERIODS$period),
                        labels = setNames(DLAB$lab, DLAB$period),
                        name = "Period") +
    scale_x_continuous(limits = c(-5, 4)) +
    labs(title = "(D) Distribution of infection intensity",
         x = expression(bold(log[10](MB~intensity))),
         y = "Intensity of mosquitoes") +
    base_theme

  fig <- (pA | pB) / (pC | pD) +
    plot_layout(guides = "collect") &
    theme(legend.position = "right",
          legend.box = "vertical",
          legend.box.just = "left",
          legend.justification = "center",
          legend.spacing.y = unit(2, "mm"))
  print(fig)
  save_publication_plot(fig, "Figure2_prevalence_density", 13.0, 7.6)

  cat(sprintf(
    "\nplateau model (females, unselected lines, G1-%d)\n", DENS_MAX))
  cat(sprintf("  breakpoint   G%.1f  (95%% CI %.1f-%.1f)\n",
              PLAT$breakpoint, PLAT$breakpoint_ci[1], PLAT$breakpoint_ci[2]))
  tval <- PLAT$slope / PLAT$slope_se
  cat(sprintf("  rise before  %+.4f log10 per generation (SE %.4f, t = %.2f, p = %.3g)\n",
              PLAT$slope, PLAT$slope_se, tval, 2 * pt(-abs(tval), PLAT$df2)))
  
  cat(sprintf("\npooled %s, unselected females: n = %d, mean %.2f\n",
              POOL_LABEL, poolF$n, poolF$m))
  
  cat("\nhigh-intensity share by sex and period\n")
  P |>
    filter(!is.na(sex)) |>
    mutate(period = ifelse(g <= 12, "G1-12",
                           ifelse(g <= 25, "G13-25", "G26-30"))) |>
    group_by(sex, period) |>
    summarise(n = n(), high = mean(dens >= CUT_HIGH) * 100, .groups = "drop") |>
    mutate(high = round(high, 1)) |>
    as.data.frame() |>
    print(row.names = FALSE)
  
})

# ---- Figure 3: Fitness ----
message("\n== Figure 3: fitness ==")
local({

  RI_COL   <- "#E08A2E"
  MFS_COL  <- "#8E6BBF"
  RI_PALE  <- "#F3D0A1"
  MFS_PALE <- "#CDBCE4"
  
  PAL <- c("RI\u2212"  = RI_PALE,
           "MFS\u2212" = MFS_PALE,
           "RI+"       = RI_COL,
           "MFS+"      = MFS_COL,
           "MB+\nA\u2013D" = "#7F8C8D")
  PAL_MB   <- c("MB+" = "#17557A", "MB−" = "#9DBDD0")
  PAL_SEX  <- c("Female" = "#B5B5B5", "Male" = "#DCDCDC")
  RN_COL   <- c("Line A" = "A", "Line B" = "B", "Line C" = "C", "Line D" = "D",
                "RI+" = "RI+", "MFS+" = "MFS+")
  MBPLUS   <- c("A", "B", "C", "D", "RI+", "MFS+")
  LTY_FEED <- c("Fed" = "solid",   "Unfed"    = "22")
  LTY_MB   <- c("MB+" = "solid",   "MB−" = "42")
  CURVES <- c("F:  fed, MB+"   = "#3E4A47",
              "F:  unfed, MB+" = "#3E4A47",
              "F:  fed, MB−"   = "#C0392B",
              "F:  unfed, MB−" = "#C0392B")
  CURVE_LTY <- c("F:  fed, MB+"   = "solid",
                 "F:  unfed, MB+" = "22",
                 "F:  fed, MB−"   = "solid",
                 "F:  unfed, MB−" = "22")
  ORDER    <- names(PAL)
  
  theme_fig <- function(base = 10) {
    theme_classic(base_size = base) +
      theme(
        panel.grid      = element_blank(),
        axis.line       = element_line(linewidth = .3, colour = "grey20"),
        axis.ticks      = element_line(linewidth = .3, colour = "grey20"),
        plot.title      = element_text(size = base + 1.5, face = "bold", hjust = 0),
        axis.title      = element_text(size = base),
        axis.text       = element_text(size = base - 1, colour = "grey20"),
        legend.position = "none",
        plot.margin     = margin(4, 6, 4, 6)
      )
  }
  x_groups <- scale_x_discrete(
    limits = ORDER,
    labels = function(x) ifelse(grepl("\n", x), x, gsub(" ", "\n", x)))
  
  box_layers <- function()
    list(geom_boxplot(width = .58, outlier.shape = NA, colour = "grey35",
                      linewidth = .3),
         stat_summary(fun = mean, geom = "point", shape = 18, size = 2.2,
                      colour = "black", show.legend = FALSE))

  wilson <- function(k, n, z = 1.96) {
    p <- k / n; d <- 1 + z^2 / n
    c0 <- (p + z^2 / (2 * n)) / d
    hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
    tibble(mean = p, lo = pmax(0, c0 - hw), hi = pmin(1, c0 + hw))
  }
  km_df <- function(time, event, lab) {
    f <- survfit(Surv(time, event) ~ 1, conf.type = "log-log")
    t <- c(0, f$time); sv <- c(1, f$surv)
    lo <- c(1, ifelse(is.na(f$lower), f$surv, f$lower)); hi <- c(1, ifelse(is.na(f$upper), f$surv, f$upper))
    n <- length(t)
    tibble(time = c(t[1], rep(t[-1], each = 2)),
           surv = 100 * c(sv[1], as.vector(rbind(sv[-n], sv[-1]))),
           lo   = 100 * c(lo[1], as.vector(rbind(lo[-n], lo[-1]))),
           hi   = 100 * c(hi[1], as.vector(rbind(hi[-n], hi[-1])))) %>% mutate(grp = lab)
  }
  
  UNSEL <- "MB+\nA\u2013D"
  SIS <- c("RI-" = "RI\u2212",  "MFS-" = "MFS\u2212",
           "RI+" = "RI+",       "MFS+" = "MFS+",
           "Line A" = UNSEL, "Line B" = UNSEL,
           "Line C" = UNSEL, "Line D" = UNSEL)
  as_grp <- function(x) factor(unname(SIS[trimws(x)]), levels = ORDER)

  larv <- read_excel(F_MAIN, sheet = "Larval dvpt", guess_max = 100000, na = c("", "NA", "N/A", "#N/A")) %>%
    filter(trimws(Colony) %in% names(SIS)) %>%
    mutate(grp = as_grp(Colony),
           unit = paste(Colony, Replicate, Trays, sep = "-"))
  
  mort <- read_excel(F_MAIN, sheet = "Adult mortality", guess_max = 100000, na = c("", "NA", "N/A", "#N/A")) %>%
    rename(day = `Adult day of death`, cens = `Censored(alive=1, dead=0)`,
           sex = `Sex(female=0,male=1`, cage_raw = `Cage ID`) %>%
    filter(trimws(Colony) %in% names(SIS), !is.na(day), !is.na(cens),
           day >= 0, day <= 60) %>%
    mutate(grp   = as_grp(Colony),
           mb    = ifelse(trimws(Colony) %in% c("RI-", "MFS-"), "MB−", "MB+"),
           event = as.integer(cens == 0),
           cage  = sub("[AB]$", "", as.character(cage_raw)))
  
  wing <- read_excel(F_MAIN, sheet = "Winglength(F1)", guess_max = 100000, na = c("", "NA", "N/A", "#N/A")) %>%
    filter(trimws(Colony) %in% names(SIS)) %>% mutate(grp = as_grp(Colony))
  
  scr <- read_excel(F_MAIN, sheet = "Screening results", guess_max = 100000, na = c("", "NA", "N/A", "#N/A")) %>%
    mutate(.lr = as.numeric(`S7 Cq`) * log1p(as.numeric(`S7 Efficiency`)) - as.numeric(`18S Cq`) * log1p(as.numeric(`18S Efficiency`)),
           logd = ifelse(is.finite(.lr) & as.numeric(`18S Cq`) > 0 & as.numeric(`S7 Cq`) > 0,
                         (pmax(.lr, 0) + log1p(exp(-abs(.lr)))) / log(10), NA_real_)) %>%
    rename(dday = `Day of death`, state = `Dead/Alive`,
           pos = `Real MB status`) %>%
    mutate(dday = as.numeric(dday), pos = as.numeric(trimws(pos) == "Positive"))
  sum_raw <- read_excel(F_MAIN, sheet = "Summary", col_names = FALSE,
                        .name_repair = "minimal")
  as_num <- function(x) suppressWarnings(as.numeric(x))
  
  eggs_r1 <- sum_raw[3:18, c(1, 3, 9, 11)]
  names(eggs_r1) <- c("rep", "colony", "eggs", "females")
  eggs_r1 <- eggs_r1 %>%
    mutate(
      rep = as_num(rep),
      colony = trimws(as.character(colony)),
      eggs = as_num(eggs),
      females = as_num(females)
    ) %>%
    filter(rep == 1, colony %in% names(SIS),
           !is.na(eggs), !is.na(females), females > 0) %>%
    distinct(colony, .keep_all = TRUE) %>%
    mutate(rep = 1, cagekey = "1", grp = as_grp(colony),
           per_female = eggs / females)
  
  h2 <- which(trimws(as.character(sum_raw[[1]])) == "Replicate" & trimws(as.character(sum_raw[[9]])) == "Cage")
  eggs_r2 <- sum_raw[seq.int(h2 + 1L, nrow(sum_raw)), c(1, 3, 9, 10, 14)]
  names(eggs_r2) <- c("rep", "colony", "cage", "eggs", "females")
  eggs_r2 <- eggs_r2 %>%
    mutate(
      rep = as_num(rep),
      colony = trimws(as.character(colony)),
      cage = as_num(cage),
      eggs = as_num(eggs),
      females = as_num(females)
    ) %>%
    tidyr::fill(rep, colony, .direction = "down") %>%
    filter(rep == 2, colony %in% names(SIS),
           !is.na(cage), !is.na(eggs), !is.na(females), females > 0) %>%
    mutate(cagekey = paste0("C", as.integer(cage)),
           grp = as_grp(colony), per_female = eggs / females)
  
  eggs <- bind_rows(
    eggs_r1 %>% dplyr::select(colony, rep, cagekey, grp, eggs, females, per_female),
    eggs_r2 %>% dplyr::select(colony, rep, cagekey, grp, eggs, females, per_female)
  ) %>%
    filter(is.finite(per_female), !is.na(per_female))

  devi     <- larv %>% filter(!is.na(`Pupation day`))
  devA <- devi %>% group_by(grp) %>%
    summarise(mean = mean(`Pupation day`),
              se   = sd(`Pupation day`) / sqrt(n()),
              df   = n() - 1, .groups = "drop") %>%
    mutate(lo = mean - qt(.975, df) * se, hi = mean + qt(.975, df) * se)
  
  pA <- ggplot(devA, aes(grp, mean, fill = grp)) +
    geom_col(width = .62, colour = "grey35", linewidth = .3) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = .16, linewidth = .4,
                  colour = "grey25") +
    scale_fill_manual(values = PAL, name = "Colony") +
    scale_y_continuous(breaks = seq(0, 12, 2), limits = c(0, 12),
                       expand = expansion(mult = c(0, .02))) +
    x_groups +
    labs(title = "(A) Larval development", x = NULL,
         y = "Development time (days)") +
    theme_fig()

  larv <- larv %>% mutate(pupated = ifelse(is.na(Pupation), 0L, pmin(as.integer(Pupation), 1L))) %>%
    mutate(Colony = trimws(Colony), Replicate = as.character(Replicate), Trays = trimws(as.character(Trays))) %>%
    left_join(tray_larvae, by = c("Colony", "Replicate", "Trays"))
  pupU <- larv %>% group_by(grp, unit) %>%
    summarise(pupae = sum(pupated), start = max(larvae_set),
              .groups = "drop") %>%
    mutate(rate = pupae / start)
  pupB <- pupU %>% group_by(grp) %>%
    group_modify(~wilson(sum(.x$pupae), sum(.x$start))) %>% ungroup()
  
  pB <- ggplot(pupB, aes(grp, mean, fill = grp)) +
    geom_col(width = .62, colour = "grey35", linewidth = .3) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = .16, linewidth = .4,
                  colour = "grey25") +
    scale_fill_manual(values = PAL, name = "Colony") +
    scale_y_continuous(limits = c(0, 1.05), expand = expansion(mult = c(0, .02))) +
    x_groups +
    labs(title = "(B) Pupation rate", x = NULL, y = "Pupation rate") +
    theme_fig()

  feed <- mort %>% filter(Replicate == 2, sex == 0, tolower(trimws(`BF status`)) %in% c("fed", "unfed")) %>%
    mutate(fed = as.integer(tolower(trimws(`BF status`)) == "fed"))
  feedC <- feed %>% group_by(grp) %>%
    group_modify(~wilson(sum(.x$fed), nrow(.x))) %>% ungroup()
  
  pC <- ggplot(feedC, aes(grp, mean, fill = grp)) +
    geom_col(width = .62, colour = "grey35", linewidth = .3) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = .16,
                  linewidth = .4, colour = "grey25") +
    scale_fill_manual(values = PAL, name = "Colony") +
    scale_y_continuous(limits = c(0, 1.05), expand = expansion(mult = c(0, .02))) +
    x_groups +
    labs(title = "(C) Blood-feeding success", x = NULL, y = "Blood feeding rate") +
    theme_fig()

  pD <- ggplot(eggs, aes(grp, per_female, fill = grp)) +
    box_layers() +
    scale_fill_manual(values = PAL, name = "Colony") +
    scale_y_continuous(limits = c(0, NA)) + x_groups +
    labs(title = "(D) Eggs per female", x = NULL, y = "Eggs per female") +
    guides(fill = "none") +
    theme_fig()

  mort <- mort %>% mutate(
    day = as.numeric(day), cens = as.numeric(cens), event = as.integer(cens == 0),
    Replicate = as.character(Replicate), sex = as.numeric(sex),
    line_label = case_when(
      trimws(as.character(Colony)) == "Line A" ~ "A",
      trimws(as.character(Colony)) == "Line B" ~ "B",
      trimws(as.character(Colony)) == "Line C" ~ "C",
      trimws(as.character(Colony)) == "Line D" ~ "D",
      trimws(as.character(Colony)) == "RI+" ~ "RI+",
      trimws(as.character(Colony)) == "RI-" ~ "RI−",
      trimws(as.character(Colony)) == "MFS+" ~ "MFS+",
      trimws(as.character(Colony)) == "MFS-" ~ "MFS−",
      TRUE ~ NA_character_),
    mb = ifelse(trimws(as.character(Colony)) %in% c("RI-", "MFS-"), "MB−", "MB+")) %>%
    filter(!is.na(line_label), day > 0, day <= 60, sex == 0, cens %in% c(0,1),
           is.na(suppressWarnings(as.numeric(Escapees))) | suppressWarnings(as.numeric(Escapees)) == 0)
  mort <- mort %>% filter(day > 0)
  survE <- mort %>% group_by(mb) %>%
    group_modify(~km_df(.x$day, .x$event, .y$mb)) %>% ungroup() %>%
    mutate(mbf = factor(mb, levels = c("MB+", "MB\u2212")))
  pE <- ggplot() +
    geom_ribbon(data = survE, aes(time, ymin = lo, ymax = hi, fill = mbf), alpha = .18, colour = NA, show.legend = FALSE) +
    geom_path(data = survE, aes(time, surv, colour = mbf, linetype = mbf), linewidth = .8) +
    scale_fill_manual(values = c("MB+" = "#222222", "MB\u2212" = "#C0392B")) +
    scale_colour_manual(values = c("MB+" = "#222222", "MB\u2212" = "#C0392B"), name = "Infection status (E)") +
    scale_linetype_manual(values = c("MB+" = "solid", "MB\u2212" = "dotted"), name = "Infection status (E)") +
    scale_x_continuous(limits = c(0, 35), expand = expansion(mult = c(0, .02))) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, .02))) +
    labs(title = "(E) Overall survival", x = "Age (days)", y = "Survival (%)") +
    theme_fig(base = 10)

  feed_src <- mort %>% filter(Replicate == "2", sex == 0,
                           trimws(as.character(Colony)) %in% c("RI+", "RI-", "MFS+", "MFS-")) %>%
    mutate(feed_recorded = tolower(trimws(as.character(`BF status`))),
           cage_key = paste(trimws(as.character(Colony)), as.character(cage_raw)))
  cage_feed_tab <- feed_src %>% filter(feed_recorded %in% c("fed", "unfed")) %>%
    count(cage_key, feed_recorded) %>% group_by(cage_key) %>% slice_max(n, n = 1, with_ties = FALSE) %>%
    ungroup() %>% transmute(cage_key, cage_feed = feed_recorded)
  feedF <- feed_src %>% inner_join(cage_feed_tab, by = "cage_key") %>%
    mutate(mb = ifelse(trimws(as.character(Colony)) %in% c("RI-", "MFS-"), "MB−", "MB+"))
  survF <- feedF %>% group_by(mb, cage_feed) %>%
    group_modify(~km_df(.x$day, .x$event, paste(.y$mb, .y$cage_feed))) %>% ungroup() %>%
    rename(feed = cage_feed) %>%
    mutate(feed = factor(feed, levels = c("fed", "unfed")),
           key = factor(paste0("F:  ", feed, ", ", mb), levels = names(CURVES)))
  pF <- ggplot(survF, aes(time, surv, colour = key, linetype = key)) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = key), alpha = .12, colour = NA, show.legend = FALSE) +
    geom_path(linewidth = .6) +
    scale_fill_manual(values = CURVES, limits = names(CURVES), drop = FALSE) +
    scale_colour_manual(values = CURVES, name = "Blood meal and MB (F)",
                        limits = names(CURVES), drop = FALSE) +
    scale_linetype_manual(values = CURVE_LTY, name = "Blood meal and MB (F)",
                          limits = names(CURVES), drop = FALSE) +
    scale_x_continuous(limits = c(0, 35), expand = expansion(mult = c(0, .02))) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, .02))) +
    labs(title = "(F) Survival by blood meal and MB", x = "Age (days)",
         y = "Survival (%)") + theme_fig(base = 10)

  dens <- scr %>%
    mutate(colony = dplyr::recode(trimws(as.character(Colony)), !!!RN_COL),
           sexlab = trimws(as.character(Sex))) %>%
    filter(pos == 1, state == "Alive", colony %in% MBPLUS, !is.na(logd))
  
  dens_colony <- dens %>% group_by(colony, sexlab) %>%
    summarise(m = mean(logd), .groups = "drop")
  
  pG <- ggplot(dens, aes(sexlab, logd, fill = sexlab)) +
    geom_boxplot(width = .5, outlier.shape = NA, colour = "grey35",
                 linewidth = .3, alpha = .75) +
    geom_line(data = dens_colony, aes(sexlab, m, group = colony),
              inherit.aes = FALSE, colour = "grey35", linewidth = .25) +
    geom_point(data = dens_colony, aes(sexlab, m), inherit.aes = FALSE,
               shape = 21, fill = "white", colour = "grey20", size = 1.5,
               stroke = .5) +
    stat_summary(fun = mean, geom = "point", shape = 18, size = 2.2,
                 colour = "black") +
    scale_fill_manual(values = PAL_SEX, name = "Sex  (G)") +
    labs(title = "(G) MB infection intensity by sex", x = NULL,
         y = expression(Infection~intensity~"["*log[10]*(intensity + 1)*"]")) +
    theme_fig()

  wing_ok <- wing %>% filter(!is.na(`Average wing length`))
  .n_min  <- min(table(wing_ok$grp))
  jitter_layers <- lapply(ORDER, function(g) {
    d <- wing_ok %>% filter(grp == g)
    r <- .n_min / nrow(d)
    geom_jitter(data = d, width = .2 * r ^ .25, height = 0,
                alpha = min(.72, max(.35 * sqrt(r), .18)), size = 1.0,
                colour = "#1F77B4", stroke = 0, show.legend = FALSE)
  })
  
  pH <- ggplot(wing, aes(grp, `Average wing length`, fill = grp)) +
    jitter_layers +
    box_layers() +
    scale_fill_manual(values = PAL, name = "Colony") + x_groups +
    labs(title = "(H) Wing length", x = NULL, y = "Wing length (mm)") +
    guides(fill = "none") +
    theme_fig()

  fig <- (pA | pB | pC | pD) / (pE | pF | pG | pH) +
    plot_layout(guides = "collect") &
    theme(legend.position   = "right",
          legend.justification = "center",
          legend.box      = "vertical",
          legend.key.size = unit(10, "pt"),
          legend.title    = element_text(size = 9, face = "bold"),
          legend.text     = element_text(size = 8.5),
          legend.margin   = margin(2, 2, 2, 2))
  print(fig)
  save_publication_plot(fig, "Figure3_fitness", 18, 9.2)

})

# ---- Figure 4: Transmission ----
message("\n== Figure 4: transmission ==")
local({
  pick_book <- function(pattern, what) {
    hits <- list.files(DATA_DIR, pattern = pattern, full.names = TRUE,
                       ignore.case = TRUE)
    hits <- hits[!grepl("^~\\$", basename(hits))]
    if (!length(hits))
      stop("no ", what, " workbook matching /", pattern, "/ in ",
           normalizePath(DATA_DIR), call. = FALSE)
    hits[which.max(file.mtime(hits))]
  }

  if (!selection_mode) F_CROSS <- pick_book("^crossing.*\\.xlsx$", "crossing intensity")

  pick_sheet <- function(path, patterns, what) {
    sh <- readxl::excel_sheets(path)
    for (p in patterns) {
      hit <- grep(p, sh, ignore.case = TRUE, value = TRUE)
      if (length(hit)) return(hit[1])
    }
    stop("no sheet for ", what, " in ", basename(path),
         " (sheets: ", paste(sh, collapse = ", "), ")", call. = FALSE)
  }
  CROSS_SHEET <- c("^intensity recalculated$", "^crossing density$", "intensity")

  if (!selection_mode) F_MATE  <- pick_book("mating.*\\.xlsx$", "mating assay")

  FCOL <- "#B03A2E"
  MCOL <- "#1F77B4"

  wilson_ci <- function(k, n, z = 1.96) {
    q <- k / n
    c0 <- (q + z^2 / (2 * n)) / (1 + z^2 / n)
    h  <- z * sqrt(q * (1 - q) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
    c(lo = c0 - h, hi = c0 + h)
  }

  diff_ci <- function(k1, n1, k2, n2) {
    if (n1 < 1 || n2 < 1) return(c(d = NA_real_, lo = NA_real_, hi = NA_real_))
    a <- wilson_ci(k1, n1); b <- wilson_ci(k2, n2)
    p1 <- k1 / n1; p2 <- k2 / n2
    c(d  = p1 - p2,
      lo = unname(p1 - p2 - sqrt((p1 - a["lo"])^2 + (b["hi"] - p2)^2)),
      hi = unname(p1 - p2 + sqrt((a["hi"] - p1)^2 + (p2 - b["lo"])^2)))
  }

  r_ci <- function(x, y) {
    ct <- cor.test(x, y)
    c(r = unname(ct$estimate), lo = ct$conf.int[1], hi = ct$conf.int[2],
      p = ct$p.value)
  }

  theme_fig4 <- function() {
    theme_classic(base_size = 10) +
      theme(axis.text      = element_text(size = 8.5),
            axis.title     = element_text(size = 9.5, face = "bold"),
            plot.title     = element_text(size = 10.5, face = "bold", hjust = 0),
            legend.position = "none",
            plot.margin    = margin(12, 18, 12, 18))
  }

  tx <- read_excel(F_CROSS, sheet = pick_sheet(F_CROSS, CROSS_SHEET, "the crossing records"), .name_repair = "minimal")
  names(tx) <- trimws(names(tx))
  nm <- function(col) suppressWarnings(as.numeric(tx[[col]]))

  c18 <- nm("18s_Ct"); e18 <- nm("18s_efficiencies")
  c7  <- nm("s7_Ct");  e7  <- nm("s7_efficiencies")
  tx$intensity <- (1 + e7)^c7 / (1 + e18)^c18
  tx$logi <- log10(tx$intensity + 1)
  tx$pos  <- nm("pos 1,neg 0")
  tx$sex  <- c("daughters", "sons")[nm("Sex(F 0,M 1)") + 1]
  tx$gen  <- as.numeric(sub(".*F\\s?(\\d+).*", "\\1", as.character(tx$Sample_ID)))
  tx$xid  <- trimws(as.character(tx$`Cross identity`))

  G23 <- list(A = c("+", "-"), B = c("-", "+"),
              C = c("+", "+"), D = c("-", "-"))
  X23 <- c("♀+  & ♂-" = "A", "♀-  & ♂+" = "B",
           "♀+  & ♂+" = "C", "♀-  & ♂-" = "D")

  G24 <- list("Mix A♀ + mix C♂" = c("A", "C"),
              "Mix A♀ + mix D♂" = c("A", "D"),
              "Mix A♂ + mix C♀" = c("C", "A"),
              "Mix A♂ + mix D♀" = c("D", "A"),
              "Mix B♀ + mix C♂" = c("B", "C"),
              "Mix B♀ + mix D♂" = c("B", "D"),
              "Mix B♂ + mix C♀" = c("C", "B"),
              "Mix B♂ + mix D♀" = c("D", "B"))

  prev_raw <- read_excel(F_CROSS, sheet = "crossing prevalence",
                         .name_repair = "minimal")
  names(prev_raw) <- trimws(names(prev_raw))
  prev_raw$generation <- trimws(as.character(prev_raw[["Generation"]]))
  prev_raw$group <- trimws(as.character(prev_raw[["Group"]]))
  prev_raw$offspring_sex <- ifelse(grepl("^F", trimws(as.character(prev_raw[["sex"]])),
                                        ignore.case = TRUE), "daughters", "sons")
  prev_raw$prev <- suppressWarnings(as.numeric(prev_raw[["Total positive"]])) /
                   suppressWarnings(as.numeric(prev_raw[[grep("^Number.screened$", names(prev_raw))[1]]]))
  prev_raw <- prev_raw[prev_raw$generation == "F 23" &
                       prev_raw$group %in% names(G23) &
                       prev_raw$offspring_sex %in% c("daughters", "sons") &
                       is.finite(prev_raw$prev), ]
  PREV23 <- lapply(names(G23), function(g) {
    z <- prev_raw[prev_raw$group == g, ]
    setNames(z$prev, z$offspring_sex)
  })
  names(PREV23) <- names(G23)

  f23 <- tx[tx$gen == 23 & tx$xid %in% names(X23), ]
  f23$cross <- unname(X23[f23$xid])

  f24 <- tx[tx$gen == 24 & tx$xid %in% names(G24), ]
  mg <- vapply(f24$xid, function(x) G24[[x]][1], character(1))
  fg <- vapply(f24$xid, function(x) G24[[x]][2], character(1))
  f24$MGM <- vapply(mg, function(g) G23[[g]][1], character(1))
  f24$MGF <- vapply(mg, function(g) G23[[g]][2], character(1))
  f24$PGM <- vapply(fg, function(g) G23[[g]][1], character(1))
  f24$PGF <- vapply(fg, function(g) G23[[g]][2], character(1))
  f24$p_mum <- vapply(mg, function(g) PREV23[[g]]["daughters"], numeric(1))
  f24$p_dad <- vapply(fg, function(g) PREV23[[g]]["sons"], numeric(1))

  GP <- c(MGM = "mother's\nmother", MGF = "mother's\nfather",
          PGM = "father's\nmother", PGF = "father's\nfather")
  pB <- do.call(rbind, lapply(names(GP), function(who) {
    do.call(rbind, lapply(c("daughters", "sons"), function(sx) {
      s <- f24[f24$sex == sx & !is.na(f24$pos) & f24$pos %in% c(0, 1), ]
      a <- s[s[[who]] == "+", ]; b <- s[s[[who]] == "-", ]
      ci <- diff_ci(sum(a$pos == 1), nrow(a), sum(b$pos == 1), nrow(b))
      data.frame(who = who, sex = sx,
                 n_positive = nrow(a), n_negative = nrow(b),
                 d = unname(ci["d"]) * 100,
                 lo = unname(ci["lo"]) * 100,
                 hi = unname(ci["hi"]) * 100)
    }))
  }))
  pB$y <- -(match(pB$who, names(GP)) - 1) +
          ifelse(pB$sex == "daughters", .19, -.19)

  ORDER <- c(C = "both\ninfected", A = "mother\nonly",
             B = "father\nonly",   D = "neither")
  colony_A_raw <- read_excel(F_COLONY, sheet = COLONY_SHEET,
                             .name_repair = "minimal")
  names(colony_A_raw) <- trimws(names(colony_A_raw))
  female_A <- colony_A_raw %>%
    transmute(
      strain = trimws(as.character(Strain)),
      group = trimws(as.character(Group)),
      generation = suppressWarnings(as.numeric(Genaration)),
      positive = suppressWarnings(as.numeric(`MB Status(NEG 0,POS 1)`)),
      sexcode = suppressWarnings(as.numeric(`Sex(F 0,M 1)`))
    ) %>%
    filter(strain == "Founder colony", group == "MB+", sexcode == 0,
           generation >= 1, generation <= 32,
           positive %in% c(0, 1), is.finite(generation))

  colony_prev_A <- female_A %>%
    group_by(generation) %>%
    summarise(n = n(), k = sum(positive), .groups = "drop") %>%
    rowwise() %>%
    mutate(
      pct = 100 * k / n,
      ci = list(wilson_ci(k, n)),
      lo = 100 * ci[[1]]["lo"],
      hi = 100 * ci[[1]]["hi"],
      odds = k / (n - k),
      odds_lo = ci[[1]]["lo"] / (1 - ci[[1]]["lo"]),
      odds_hi = ci[[1]]["hi"] / (1 - ci[[1]]["hi"])
    ) %>%
    ungroup() %>%
    filter(is.finite(odds), odds > 0)

  if (nrow(colony_prev_A) < 3)
    stop("Figure 4A needs at least three generations with female founder-colony screening data.")

  trajectory_A <- glm(cbind(k, n - k) ~ generation,
                      family = binomial(), data = colony_prev_A)
  traj_grid_A <- data.frame(generation = seq(1, 32, length.out = 200))
  pred_A <- predict(trajectory_A, newdata = traj_grid_A,
                    type = "link", se.fit = TRUE)
  traj_grid_A$odds <- exp(pred_A$fit)

  maternal_transmission_A <- 0.975
  g0_A <- min(colony_prev_A$generation)
  baseline_A <- colony_prev_A %>% filter(generation == g0_A)
  if (nrow(baseline_A) != 1L)
    stop("Figure 4A requires one aggregated female prevalence value at the starting generation.")
  odds0_A <- (baseline_A$k + 0.5) / (baseline_A$n - baseline_A$k + 0.5)
  maternal_A <- data.frame(
    generation = seq(1, 32, length.out = 200),
    odds = odds0_A * maternal_transmission_A ^ (seq(1, 32, length.out = 200) - g0_A)
  )
  arrow_gen_A <- 26
  arrow_top_A <- exp(predict(trajectory_A,
                            newdata = data.frame(generation = arrow_gen_A),
                            type = "link"))
  arrow_bottom_A <- odds0_A * maternal_transmission_A ^ (arrow_gen_A - g0_A)

  gA <- ggplot() +
    geom_errorbar(data = colony_prev_A,
                  aes(x = generation, ymin = odds_lo, ymax = odds_hi),
                  width = .35, linewidth = .35, colour = FCOL) +
    geom_point(data = colony_prev_A,
               aes(x = generation, y = odds),
               colour = FCOL, size = 1.7) +
    geom_line(data = traj_grid_A,
              aes(x = generation, y = odds),
              colour = FCOL, linewidth = .8) +
    geom_line(data = maternal_A,
              aes(x = generation, y = odds),
              colour = "#333333", linewidth = .7, linetype = "dashed") +
    annotate("segment", x = arrow_gen_A, xend = arrow_gen_A,
             y = arrow_bottom_A, yend = arrow_top_A,
             colour = "#333333", linewidth = .45,
             arrow = grid::arrow(ends = "both", length = grid::unit(2, "mm"))) +
    scale_y_log10() +
    scale_x_continuous(limits = c(1, 32), breaks = seq(0, 30, 5),
                       expand = expansion(mult = c(.01, .03))) +
    labs(x = "Generation", y = "Odds of infection",
         title = "(A) Colony trajectory") +
    theme_fig4()

  cat(sprintf("\nFigure 4A colony trajectory: female founder-colony data, %d mosquitoes across %d generations.\n",
              sum(colony_prev_A$n), nrow(colony_prev_A)))
  cat(sprintf("  Fitted generation odds ratio = %.3f (95%% CI %.3f–%.3f), p = %.4g.\n",
              exp(coef(trajectory_A)["generation"]),
              exp(confint.default(trajectory_A)["generation", 1]),
              exp(confint.default(trajectory_A)["generation", 2]),
              coef(summary(trajectory_A))["generation", "Pr(>|z|)"]))
  cat(sprintf("  Maternal-only expectation uses %.1f%% transmission per generation, starting from observed generation %s odds.\n",
              100 * maternal_transmission_A, g0_A))

  gB <- ggplot(pB) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -.45, ymax = .45,
             fill = "#F2F2F2") +
    geom_vline(xintercept = 0, colour = "#888888", linewidth = .35,
               linetype = "22") +
    geom_segment(data = pB,
                 aes(x = lo, xend = hi, y = y, yend = y, colour = sex),
                 linewidth = 1.0, lineend = "round",
                 na.rm = TRUE, inherit.aes = FALSE) +
    geom_point(aes(y = y, x = d, colour = sex), size = 2.5,
               shape = 21, fill = "white", stroke = .9) +
    geom_point(aes(y = y, x = d, colour = sex), size = 1.5) +
    scale_colour_manual(values = c(daughters = FCOL, sons = MCOL), name = NULL) +
    scale_y_continuous(breaks = -(seq_along(GP) - 1), labels = GP,
                       limits = c(-3.5, .5)) +
    coord_cartesian(xlim = c(-55, 62)) +
    labs(y = NULL, title = "(B) Grandparents  (G24)",
         x = "Effect on the grandchild being infected\n(percentage points, 95% CI)") +
    theme_fig4() + theme(axis.text.y = element_text(size = 8))

  pC <- do.call(rbind, lapply(c("mother", "father"), function(lab) {
    col <- if (lab == "mother") "p_mum" else "p_dad"
    do.call(rbind, lapply(c("daughters", "sons"), function(sx) {
      s <- f24[f24$sex == sx, ]
      v <- r_ci(s[[col]], s$pos)
      data.frame(parent = lab, sex = sx, r = v["r"], lo = v["lo"],
                 hi = v["hi"], p = v["p"])
    }))
  }))
  pC$y <- -(match(pC$parent, c("mother", "father")) - 1) +
          ifelse(pC$sex == "daughters", .19, -.19)

  gC <- ggplot(pC) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -.45, ymax = .45,
             fill = "#F2F2F2") +
    geom_vline(xintercept = 0, colour = "#888888", linewidth = .35,
               linetype = "22") +
    geom_segment(aes(x = lo, xend = hi, y = y, yend = y, colour = sex),
                 linewidth = 1.0, lineend = "round") +
    geom_point(aes(y = y, x = r, colour = sex), size = 2.5,
               shape = 21, fill = "white", stroke = .9) +
    geom_point(aes(y = y, x = r, colour = sex), size = 1.5) +
    scale_colour_manual(values = c(daughters = FCOL, sons = MCOL), name = NULL) +
    scale_y_continuous(breaks = c(0, -1),
                       labels = c("probability the\nmother was infected",
                                  "probability the\nfather was infected"),
                       limits = c(-1.5, .5)) +
    coord_cartesian(xlim = c(-.45, .45)) +
    labs(y = NULL, title = "(C) Parental effect  (G24)",
         x = "Correlation with the offspring being infected\n(Pearson r, 95% CI)") +
    theme_fig4() + theme(axis.text.y = element_text(size = 8))

  pD <- mating_density %>%
    transmute(sexe = as.character(sex), ms = as.character(mating), logi = log_density)
  pD$cell <- factor(paste(pD$sexe, pD$ms),
                    levels = c("female unmated", "female mated",
                               "male unmated", "male mated"))
  LAB_D <- c("virgin\nfemales", "mated\nfemales", "virgin\nmales", "mated\nmales")

  gD <- ggplot(pD, aes(cell, logi, fill = sexe, alpha = ms)) +
    geom_boxplot(width = .55, outlier.size = .7, outlier.colour = "#999999",
                 colour = "#444444", linewidth = .3) +
    scale_fill_manual(values = c(female = FCOL, male = MCOL)) +
    scale_alpha_manual(values = c(unmated = .35, mated = 1)) +
    scale_x_discrete(labels = LAB_D) +
    scale_y_continuous(limits = c(0, 1.75)) +
    coord_cartesian(ylim = c(0, 1.75), clip = "off") +
    labs(x = NULL, y = expression(Infection~intensity~"["*log[10]*(intensity + 1)*"]"),
         title = "(D) Mating", caption = "pale = virgin, solid = mated") +
    guides(fill = "none", alpha = "none") +
    theme_fig4() + theme(plot.margin = margin(12, 18, 12, 18), plot.caption = element_text(size = 8, colour = "grey30"))

  leg <- data.frame(x = 1, y = 2:1,
                    lab = c("virgin", "mated"),
                    fill = c(FCOL, FCOL),
                    alpha = c(.35, 1))
  gL <- ggplot(leg) +
    geom_tile(aes(x, y, fill = I(fill), alpha = I(alpha)),
              width = .35, height = .45, colour = "#444444", linewidth = .25) +
    geom_text(aes(x + .3, y, label = lab), hjust = 0, size = 3) +
    scale_x_continuous(limits = c(.7, 3.2)) +
    scale_y_continuous(limits = c(0, 3)) +
    theme_void()

  fig4 <- ((gA | gB) / (gC | gD)) + plot_layout(guides = "collect") &
    theme(legend.position = "right", legend.title = element_blank())
  print(fig4)
  save_publication_plot(fig4, "Figure4_transmission", 11.5, 7.6)
  for (i in seq_len(nrow(pC)))
    cat(sprintf("  %-10s vs %-7s  r = %+.3f  [%+.3f, %+.3f]  P = %.4f\n",
                pC$sex[i], pC$parent[i], pC$r[i], pC$lo[i], pC$hi[i], pC$p[i]))
})

message("\nAnalysis complete. Figures 1-4, statistics_report.txt, statistics_values.csv and Tables S1-S7 are in: ", FIGURE_DIR)
while (sink.number() > 0) sink()