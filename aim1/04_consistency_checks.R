###############################################################################
# Aim 1 — 04 Consistency checks
# Run after 01 (and again after 02 / 03). Re-reads the ORIGINAL files and
# checks the derived analysis data against them, including against
# aim1_long_clean, which was built independently of these scripts.
# Prints a PASS / FAIL table; any FAIL means something must be fixed before
# the model results are trusted.
###############################################################################

suppressPackageStartupMessages({
  library(haven); library(dplyr); library(tidyr); library(purrr); library(readr)
})

data_dir <- "path/to/data"   # set to the folder holding the trial .sas7bdat files
out_dir  <- "aim1_output"

# ---- original sources --------------------------------------------------------
aim1 <- read_sas(file.path(data_dir, "aim1_long_clean.sas7bdat")) %>%
  zap_labels() %>% zap_formats() %>% mutate(subject_id = as.character(subject_id))
fhs  <- read_sas(file.path(data_dir, "fhs_risk.sas7bdat")) %>%
  zap_labels() %>% zap_formats() %>%
  mutate(subject_id = as.character(subject_id), waist_cm = waist_bl * 2.54)

# ---- derived objects from 01 -------------------------------------------------
behav_long   <- readRDS(file.path(out_dir, "behav_long.rds")) %>%
  mutate(subject_chr = as.character(subject_id))
model_covars <- readRDS(file.path(out_dir, "model_covars.rds"))
covsets      <- readRDS(file.path(out_dir, "aim1_covsets.rds"))
items        <- readRDS(file.path(out_dir, "aim1_items.rds"))
aim1_adj     <- readRDS(file.path(out_dir, "aim1_adj.rds"))
table1_qc    <- read_csv(file.path(out_dir, "table1_qc.csv"), show_col_types = FALSE)

results <- tibble(section = character(), check = character(), pass = logical(), detail = character())
chk <- function(section, check, ok, detail = "") {
  results <<- add_row(results, section = section, check = check,
                      pass = isTRUE(all(ok)), detail = as.character(detail))
}

# =============================================================================
# A. Sample and randomization
# =============================================================================
arm_src <- aim1 %>% filter(study_month == 0) %>% distinct(subject_id, study_arm_src = study_arm)
arm_bl  <- behav_long %>% distinct(subject_chr, study_arm, intervention)

chk("A. Sample", "every behav_long participant is in aim1_long_clean",
    all(arm_bl$subject_chr %in% arm_src$subject_id),
    paste(n_distinct(arm_bl$subject_chr), "participants in behav_long"))
chk("A. Sample", "one arm per participant in behav_long",
    !anyDuplicated(arm_bl$subject_chr))
a <- arm_bl %>% left_join(arm_src, by = c("subject_chr" = "subject_id"))
chk("A. Sample", "study_arm in behav_long = study_arm in aim1_long_clean",
    a$study_arm == a$study_arm_src, paste(sum(a$study_arm != a$study_arm_src, na.rm = TRUE), "mismatches"))
f <- arm_bl %>% left_join(fhs %>% select(subject_id, study_arm_fhs = study_arm), by = c("subject_chr" = "subject_id"))
chk("A. Sample", "study_arm in behav_long = study_arm in fhs_risk",
    f$study_arm == f$study_arm_fhs, paste(sum(f$study_arm != f$study_arm_fhs, na.rm = TRUE), "mismatches"))
chk("A. Sample", "intervention = 1 exactly when study_arm = 1",
    arm_bl$intervention == as.integer(arm_bl$study_arm == 1))
chk("A. Sample", "model_covars has all 603 randomized participants",
    nrow(model_covars) == 603 && all(arm_src$subject_id %in% model_covars$subject_id),
    paste(nrow(model_covars), "rows"))

# =============================================================================
# B. Time variable
# =============================================================================
chk("B. Time", "study_month only 3/6/9/12 in behav_long",
    all(behav_long$study_month %in% c(3, 6, 9, 12)))
chk("B. Time", "study_month_f label matches study_month",
    as.character(behav_long$study_month_f) == paste(behav_long$study_month, "months"))
chk("B. Time", "study_month_f levels in order 3, 6, 9, 12 months",
    identical(levels(behav_long$study_month_f), c("3 months", "6 months", "9 months", "12 months")))

# =============================================================================
# C. Outcomes: raw values vs aim1_long_clean (independent source)
# =============================================================================
pa_items <- c("physical_activity", "exercise_days", "exercise_intensity")
x <- behav_long %>% filter(item %in% pa_items) %>%
  transmute(subject_id = subject_chr, study_month, item = as.character(item), y_raw)
a1 <- aim1 %>% select(subject_id, study_month, all_of(pa_items)) %>%
  pivot_longer(all_of(pa_items), names_to = "item", values_to = "aim1_value")
m <- inner_join(x, a1, by = c("subject_id", "study_month", "item"))
chk("C. Outcomes", "PA items: every behav_long row found in aim1_long_clean",
    nrow(m) == nrow(x), paste(nrow(m), "of", nrow(x), "rows matched"))
chk("C. Outcomes", "PA items: raw values identical to aim1_long_clean",
    sum(m$y_raw != m$aim1_value, na.rm = TRUE) == 0,
    paste(sum(m$y_raw != m$aim1_value, na.rm = TRUE), "mismatches"))

# recoding: one-to-one per item, increasing if hib = TRUE, decreasing if FALSE
rec <- behav_long %>% distinct(item, hib, y_raw, y) %>% arrange(item, y_raw)
rec_ok <- rec %>% group_by(item, hib) %>%
  summarise(one_to_one = n() == n_distinct(y_raw) && n() == n_distinct(y),
            direction  = sign(cor(y_raw, y)),
            starts_at_1 = min(y) == 1, .groups = "drop") %>%
  mutate(ok = one_to_one & starts_at_1 & direction == if_else(hib, 1, -1))
chk("C. Outcomes", "recode y_raw -> y is one-to-one, starts at 1, correct direction",
    rec_ok$ok, paste(sum(!rec_ok$ok), "items failing"))
chk("C. Outcomes", "only the 14 intended items, all in the item table",
    setequal(as.character(unique(behav_long$item)), items$item))
cat("\nRecode map (raw code -> analysis code y; reversed items marked hib = FALSE):\n")
print(rec %>% group_by(item, hib) %>%
        summarise(map = paste0(y_raw, "->", y, collapse = "  "), .groups = "drop"), n = Inf)

# baseline value: base must equal the item's month-0 value (checked for PA items vs aim1)
lo_item <- behav_long %>% filter(hib) %>% distinct(item, y_raw, y) %>%
  group_by(item) %>% summarise(lo = first(y_raw - y + 1), .groups = "drop")
b <- behav_long %>% filter(item %in% pa_items) %>% distinct(subject_id = subject_chr, item, base) %>%
  mutate(item = as.character(item)) %>%
  left_join(aim1 %>% filter(study_month == 0) %>% select(subject_id, all_of(pa_items)) %>%
              pivot_longer(all_of(pa_items), names_to = "item", values_to = "bl_raw"),
            by = c("subject_id", "item")) %>%
  left_join(lo_item %>% mutate(item = as.character(item)), by = "item")
chk("C. Outcomes", "baseline covariate base = month-0 value in aim1_long_clean (PA items)",
    sum(b$base != b$bl_raw - b$lo + 1, na.rm = TRUE) == 0,
    paste(sum(b$base != b$bl_raw - b$lo + 1, na.rm = TRUE), "mismatches"))
chk("C. Outcomes", "base_c = base - item baseline mean",
    abs(behav_long$base_c - (behav_long$base - behav_long$base_mean)) < 1e-8)

# =============================================================================
# D. Covariates vs source variables
# =============================================================================
mc <- model_covars %>%
  left_join(fhs %>% select(subject_id, age_src = age, gender_src = gender, eth_src = ethnicity,
                           bmi_src = bmi_bl, waist_src = waist_cm), by = "subject_id")
chk("D. Covariates", "age_c * 10 + 45 = fhs$age",
    abs(mc$age_c * 10 + 45 - mc$age_src) < 1e-8)
chk("D. Covariates", "gender_f Female exactly when fhs$gender = 2",
    (mc$gender_f == "Female") == (mc$gender_src %in% 2))
chk("D. Covariates", "ethnicity_f matches fhs$ethnicity (0 / 1 / other)",
    (mc$ethnicity_f == "Non-Hispanic") == (mc$eth_src %in% 0) &
    (mc$ethnicity_f == "Hispanic") == (mc$eth_src %in% 1))
bm <- mean(mc$bmi_src[mc$subject_id %in% arm_src$subject_id], na.rm = TRUE)
wm <- mean(mc$waist_src[mc$subject_id %in% arm_src$subject_id], na.rm = TRUE)
chk("D. Covariates", "bmi_bl_c = (fhs$bmi_bl - mean) / 5 where observed, 0 where missing",
    ifelse(is.na(mc$bmi_src), mc$bmi_bl_c == 0, abs(mc$bmi_bl_c - (mc$bmi_src - bm) / 5) < 1e-8))
chk("D. Covariates", "waist_cm_c = (fhs$waist_cm - mean) / 10 where observed, 0 where missing",
    ifelse(is.na(mc$waist_src), mc$waist_cm_c == 0, abs(mc$waist_cm_c - (mc$waist_src - wm) / 10) < 1e-8))
chk("D. Covariates", "anthro_miss = 1 exactly when BMI or waist missing",
    mc$anthro_miss == as.integer(is.na(mc$bmi_src) | is.na(mc$waist_src)))
rt <- aim1_adj %>% distinct(subject_id, race_src = race_table) %>%
  right_join(model_covars %>% select(subject_id, race_table), by = "subject_id")
chk("D. Covariates", "race_table = race_table from baseline_race3 (missing -> 'Prefer not / self-described')",
    ifelse(is.na(rt$race_src), rt$race_table == "Prefer not to answer / self-described",
           as.character(rt$race_table) == as.character(rt$race_src)),
    paste(sum(is.na(rt$race_src)), "participants had no race recorded"))

# covariates carried into behav_long unchanged and constant within participant
all_covs <- unique(unlist(covsets))
cb <- behav_long %>% distinct(subject_id = subject_chr, across(all_of(all_covs)))
chk("D. Covariates", "covariates constant within participant in behav_long",
    !anyDuplicated(cb$subject_id))
cb2 <- cb %>% left_join(model_covars %>% select(subject_id, all_of(all_covs)),
                        by = "subject_id", suffix = c("", ".mc"))
chk("D. Covariates", "covariates in behav_long identical to model_covars",
    map_lgl(all_covs, ~ all(as.character(cb2[[.x]]) == as.character(cb2[[paste0(.x, ".mc")]]))))
chk("D. Covariates", "no missing values in any model variable",
    !anyNA(behav_long[, c("y", "base_c", "intervention", "study_month_f", "item", "domain", all_covs)]))

# =============================================================================
# E. Reproduce table1_qc from the model covariates
# =============================================================================
t1 <- model_covars %>% left_join(arm_src, by = "subject_id") %>%
  mutate(arm = if_else(study_arm_src == 1, "Intervention", "Control")) %>%
  group_by(arm) %>%
  summarise(female_n_m = sum(gender_f == "Female"), hispanic_n_m = sum(ethnicity_f == "Hispanic"),
            bmi_mean_m = mean(bmi_bl, na.rm = TRUE), waist_mean_m = mean(waist_cm, na.rm = TRUE),
            .groups = "drop") %>%
  left_join(table1_qc %>% mutate(arm = as.character(arm)), by = "arm")
chk("E. Table 1", "female n by arm matches table1_qc", t1$female_n_m == t1$female_n)
chk("E. Table 1", "Hispanic n by arm matches table1_qc", t1$hispanic_n_m == t1$hispanic_n)
chk("E. Table 1", "BMI mean by arm matches table1_qc", abs(t1$bmi_mean_m - t1$bmi_mean) < 1e-8)
chk("E. Table 1", "waist mean by arm matches table1_qc", abs(t1$waist_mean_m - t1$waist_mean) < 1e-8)

# =============================================================================
# F. Model formulas use only variables that exist (same construction as 02 / 03)
# =============================================================================
for (cs in names(covsets)) {
  cov_str <- paste(covsets[[cs]], collapse = " + ")
  fs <- c(
    F1 = paste("y ~ study_month_f + study_month_f:intervention + base_c +", cov_str, "+ (1 | subject_id)"),
    F2 = paste("z ~ 0 + item:study_month_f + item:base_z +", cov_str,
               "+ study_month_f:intervention + (1 | subject_id) + (1 | subject_id:item)",
               "+ (0 + intervention | domain) + (0 + intervention | item)"),
    M1 = paste("y ~ study_month_f + study_month_f:intervention + item:base_c +", cov_str,
               "+ (1 | subject_id) + (1 | subject_id:item)",
               "+ (0 + intervention | domain) + (0 + intervention | domain:item)"))
  for (nm in names(fs)) {
    v <- all.vars(as.formula(fs[[nm]]))
    chk("F. Formulas", paste0(nm, " (", cs, "): all variables exist in behav_long"),
        all(v %in% names(behav_long)), paste(setdiff(v, names(behav_long)), collapse = ", "))
  }
}

# =============================================================================
# G. Fitted models actually contain the intended covariates (if already run)
# =============================================================================
term_has <- function(term_names, cov) any(startsWith(term_names, cov))
for (cs in names(covsets)) {
  p2 <- file.path(out_dir, paste0("F2_lmm_", cs, ".rds"))
  if (file.exists(p2) && requireNamespace("lme4", quietly = TRUE)) {
    fx <- names(lme4::fixef(readRDS(p2)))
    chk("G. Fitted models", paste0("F2 (", cs, ") contains every covariate in its set"),
        map_lgl(covsets[[cs]], ~ term_has(fx, .x)))
    chk("G. Fitted models", paste0("F2 (", cs, ") contains no covariate from outside its set"),
        !map_lgl(setdiff(all_covs, covsets[[cs]]), ~ term_has(fx, .x)))
  }
  for (md in c("dev", "full")) {
    pm <- file.path(out_dir, "fits", paste0("m1_", md, "_", cs, ".rds"))
    if (file.exists(pm) && requireNamespace("brms", quietly = TRUE)) {
      fxb <- rownames(brms::fixef(readRDS(pm)))
      chk("G. Fitted models", paste0("M1 ", md, " (", cs, ") contains every covariate in its set"),
          map_lgl(covsets[[cs]], ~ term_has(fxb, .x)))
      chk("G. Fitted models", paste0("M1 ", md, " (", cs, ") contains no covariate from outside its set"),
          !map_lgl(setdiff(all_covs, covsets[[cs]]), ~ term_has(fxb, .x)))
    }
  }
}

# =============================================================================
# Report
# =============================================================================
cat("\n================ CONSISTENCY CHECKS ================\n")
print(results %>% mutate(result = if_else(pass, "PASS", "FAIL")) %>%
        select(section, result, check, detail), n = Inf, width = Inf)
cat("\n", sum(results$pass), "of", nrow(results), "checks passed.\n")
if (any(!results$pass)) cat("FIX the FAIL rows before trusting model results.\n")
write_csv(results, file.path(out_dir, "consistency_checks.csv"))
