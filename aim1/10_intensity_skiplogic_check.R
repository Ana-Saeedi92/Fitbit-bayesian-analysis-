###############################################################################
# Aim 1 — 10 Exercise-intensity skip-logic check (revision plan item #1)
# Question: was exercise_intensity skipped (or forced) for people who reported
# no exercise days? If so, intensity is not defined for them and its
# item-level results need a caveat or a different analysis.
# Uses the original aim1_long_clean file (raw codes) and behav_long from 01.
# Read-only: writes three small CSVs to aim1_output, changes nothing else.
###############################################################################

suppressPackageStartupMessages({
  library(haven); library(dplyr); library(tidyr); library(readr)
})

data_dir <- "path/to/data"   # set to the folder holding the trial .sas7bdat files
out_dir  <- "aim1_output"

aim1 <- read_sas(file.path(data_dir, "aim1_long_clean.sas7bdat")) %>%
  zap_labels() %>% zap_formats() %>% mutate(subject_id = as.character(subject_id))

# ---- 1. Raw codes present for each item (to see which code means "0 days") --
cat("\nRaw codes of exercise_days (all waves, NA included):\n")
print(table(aim1$exercise_days, useNA = "ifany"))
cat("\nRaw codes of exercise_intensity (all waves, NA included):\n")
print(table(aim1$exercise_intensity, useNA = "ifany"))

# ---- 2. Main crosstab: intensity (incl. missing) by exercise days, all waves --
xt <- aim1 %>%
  filter(!is.na(study_month)) %>%
  mutate(days = ifelse(is.na(exercise_days), "missing", as.character(exercise_days)),
         intensity = ifelse(is.na(exercise_intensity), "missing", as.character(exercise_intensity)))

cat("\nCrosstab, all waves: rows = exercise_days raw code, cols = exercise_intensity raw code\n")
tab_all <- table(days = xt$days, intensity = xt$intensity)
print(addmargins(tab_all))

cat("\nRow percentages (what intensity people give at each level of exercise days):\n")
print(round(100 * prop.table(table(xt$days, xt$intensity), 1), 1))

# ---- 3. Same crosstab by wave (skip logic could differ between survey versions)
tab_wave <- xt %>% count(study_month, days, intensity) %>%
  pivot_wider(names_from = intensity, values_from = n, values_fill = 0) %>%
  arrange(study_month, days)
cat("\nCrosstab by wave:\n")
print(tab_wave, n = Inf)

# ---- 4. Missing-intensity rate by exercise days (the skip-logic signature) ----
miss_by_days <- xt %>%
  filter(days != "missing") %>%
  group_by(days) %>%
  summarise(n = n(),
            intensity_missing = sum(intensity == "missing"),
            pct_missing = round(100 * intensity_missing / n, 1),
            .groups = "drop")
cat("\nIntensity missing, by exercise_days raw code (all waves):\n")
print(miss_by_days)

# ---- 5. Check against the analysis data (behav_long, follow-up only) --------
behav_long <- readRDS(file.path(out_dir, "behav_long.rds"))
bl_wide <- behav_long %>%
  filter(item %in% c("exercise_days", "exercise_intensity")) %>%
  select(subject_id, study_month, item, y_raw) %>%
  pivot_wider(names_from = item, values_from = y_raw)
cat("\nFollow-up rows in behav_long: exercise_days answered =",
    sum(!is.na(bl_wide$exercise_days)), "| exercise_intensity answered =",
    sum(!is.na(bl_wide$exercise_intensity)), "\n")
cat("Analysis data crosstab (follow-up only, NA = not in behav_long for that item):\n")
print(addmargins(table(days = bl_wide$exercise_days,
                       intensity = bl_wide$exercise_intensity, useNA = "ifany")))

write_csv(as.data.frame(tab_all), file.path(out_dir, "S1_intensity_by_days_all.csv"))
write_csv(tab_wave,               file.path(out_dir, "S1_intensity_by_days_wave.csv"))
write_csv(miss_by_days,           file.path(out_dir, "S1_intensity_missing_by_days.csv"))

cat("\nHow to read this:\n",
    "- Skip logic: intensity is (almost) always missing in the 0-days row and rarely elsewhere.\n",
    "- Forced answer: 0-days people all give the same intensity code (e.g., all 'light').\n",
    "- No skip: 0-days people give a spread of intensity answers, missingness similar across rows.\n")
