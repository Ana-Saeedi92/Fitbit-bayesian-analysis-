###############################################################################
# Aim 1 — 01 Data management
#
# Sections 1-7 follow the dissertation's established data-preparation code
# (same object and variable names as the previous paper):
#   aim1, fitbit_raw, fhs (waist_cm), study_arm_f, study_month_f, arm_lookup,
#   psych_long, baseline_race3 (race_group, race_table), baseline_covars,
#   race_covars, aim1_adj, table1_qc
# Section 8 builds the analysis dataset for the behaviour models:
#   behav_long : one row per subject_id x item x follow-up study_month (3-12)
#   outcome y  : ordinal response recoded 1..K, higher = healthier
#   intervention (0/1), study_month_f, base_c (baseline value of the item)
#   model covariates derived from baseline_covars / race_covars
###############################################################################

suppressPackageStartupMessages({
  library(haven); library(dplyr); library(tidyr); library(purrr)
  library(readr); library(stringr)
})

# =============================================================================
# 1. Import data
# =============================================================================
data_dir <- "path/to/data"   # set to the folder holding the trial .sas7bdat files
out_dir  <- "aim1_output"          # created inside the current working directory
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

aim1 <- read_sas(
  file.path(data_dir, "aim1_long_clean.sas7bdat")
) %>%
  zap_labels() %>% zap_formats() %>%
  mutate(subject_id = as.character(subject_id))     # harmonise ID type across files

fitbit_raw <- read_sas(
  file.path(data_dir, "fitbit.sas7bdat")
) %>%
  zap_labels() %>% zap_formats() %>%
  # de-identify: drop direct identifiers and free-text notes/goals
  select(-any_of(c("consent_name", "first_name", "last_name", "email", "dob",
                   "notes", "goals_base", "goals_followup"))) %>%
  mutate(subject_id = as.character(subject_id))

fhs <- read_sas(
  file.path(data_dir, "fhs_risk.sas7bdat")
) %>%
  zap_labels() %>% zap_formats() %>%
  mutate(
    subject_id = as.character(subject_id),
    waist_cm = waist_bl * 2.54
  )

# =============================================================================
# 2. Basic trial QC
# =============================================================================
dim(aim1)
n_distinct(aim1$subject_id)
n_distinct(aim1$employee_id)

aim1 %>% count(study_month)

aim1 %>%
  filter(study_month == 0) %>%
  count(study_arm)
# Expected randomized sample: 603 participants, 300 intervention and 303 control.
stopifnot(n_distinct(aim1$subject_id) == 603)

# =============================================================================
# 3. Common analysis variables
# =============================================================================
aim1 <- aim1 %>%
  mutate(
    study_arm_f = factor(
      study_arm,
      levels = c(2, 1),
      labels = c("Control", "Intervention")
    ),
    study_month_f = factor(
      study_month,
      levels = c(3, 6, 9, 12),
      labels = c("3 months", "6 months", "9 months", "12 months")
    )
  )

# =============================================================================
# 4. Randomization lookup and psychosocial longitudinal data
# =============================================================================
arm_lookup <- aim1 %>%
  filter(study_month == 0) %>%
  select(subject_id, study_arm) %>%
  distinct() %>%
  mutate(
    study_arm_f = factor(
      study_arm,
      levels = c(2, 1),
      labels = c("Control", "Intervention")
    )
  )
stopifnot(!anyDuplicated(arm_lookup$subject_id))

psych_long <- fitbit_raw %>%
  select(
    subject_id,
    redcap_event_name,
    physical_activity_motivation,
    physical_activity_confidence,
    physical_activity,
    exercise_days
  ) %>%
  inner_join(arm_lookup, by = "subject_id") %>%
  mutate(
    study_month = case_when(
      redcap_event_name == "baseline_arm_1" ~ 0,
      redcap_event_name == "3_months_arm_1" ~ 3,
      redcap_event_name == "6_months_arm_1" ~ 6,
      redcap_event_name == "9_months_arm_1" ~ 9,
      redcap_event_name == "12_months_arm_1" ~ 12,
      TRUE ~ NA_real_
    ),
    study_month_f = factor(
      study_month,
      levels = c(3, 6, 9, 12),
      labels = c("3 months", "6 months", "9 months", "12 months")
    )
  ) %>%
  filter(!is.na(study_month))

# Duplicate participant-visit check (should return 0 rows)
psych_long %>%
  count(subject_id, study_month) %>%
  filter(n > 1)

# =============================================================================
# 5. Baseline race
# =============================================================================
race_vars <- c(
  "race___1", "race___2", "race___3", "race___4",
  "race___5", "race___88", "race___99"
)

baseline_race3 <- fitbit_raw %>%
  filter(redcap_event_name == "baseline_arm_1") %>%
  inner_join(arm_lookup, by = "subject_id") %>%
  select(
    subject_id,
    study_arm_f,
    all_of(race_vars),
    race_oth
  ) %>%
  mutate(
    n_race_selected = rowSums(
      across(all_of(race_vars), ~ replace_na(.x, 0))
    ),
    race_group = case_when(
      n_race_selected > 1 ~ "Multiracial",
      race___1 == 1 ~ "White",
      race___2 == 1 ~ "Black or African American",
      race___3 == 1 ~ "Asian",
      race___4 == 1 ~ "American Indian or Alaska Native",
      race___5 == 1 ~ "Native Hawaiian or Pacific Islander",
      race___88 == 1 ~ "Prefer not to answer",   # CHECK: see code-88/99 check below
      race___99 == 1 ~ "Self-described",         # CHECK
      TRUE ~ NA_character_
    ),
    race_table = case_when(
      race_group == "White" ~ "White",
      race_group == "Black or African American" ~ "Black or African American",
      race_group == "Asian" ~ "Asian",
      race_group %in% c(
        "American Indian or Alaska Native",
        "Native Hawaiian or Pacific Islander",
        "Multiracial"
      ) ~ "Other / multiracial",
      race_group %in% c(
        "Prefer not to answer",
        "Self-described"
      ) ~ "Prefer not to answer / self-described",
      TRUE ~ NA_character_
    ),
    race_table = factor(
      race_table,
      levels = c(
        "White",
        "Black or African American",
        "Asian",
        "Other / multiracial",
        "Prefer not to answer / self-described"
      )
    )
  )

baseline_race3 %>%
  count(study_arm_f, race_table)

# Code-88/99 check: the free-text box (race_oth) belongs to the "self-describe"
# option. If has_race_text = TRUE goes with race___88, then 88 = self-described
# and 99 = prefer not to answer (the race_group labels above would be swapped).
# race_table is unaffected because both codes fall in the same category.
baseline_race3 %>%
  mutate(has_race_text = !is.na(race_oth) & trimws(race_oth) != "") %>%
  count(race___88, race___99, has_race_text)

# =============================================================================
# 6. Baseline covariates and master adjusted dataset
# =============================================================================
baseline_covars <- fhs %>%
  select(
    subject_id,
    age,
    gender,
    ethnicity,
    waist_cm,
    sys_bl,
    a1c_bl,
    ldl_bl,
    bmi_bl
  )

race_covars <- baseline_race3 %>%
  select(
    subject_id,
    race_table
  )

aim1_adj <- aim1 %>%
  left_join(baseline_covars, by = "subject_id") %>%
  left_join(race_covars, by = "subject_id")

# =============================================================================
# 7. Baseline descriptive table QC
#    SBP, HbA1c and LDL are baseline descriptives only (not model covariates).
# =============================================================================
table1_qc <- fhs %>%
  mutate(
    arm = factor(study_arm, levels = c(1, 2), labels = c("Intervention", "Control"))
  ) %>%
  group_by(arm) %>%
  summarise(
    N = n(),
    age_n = sum(!is.na(age)), age_mean = mean(age, na.rm = TRUE), age_sd = sd(age, na.rm = TRUE),
    female_n = sum(gender == 2, na.rm = TRUE),
    male_n = sum(gender == 1, na.rm = TRUE),
    sex_missing_n = sum(is.na(gender) | !(gender %in% c(1, 2))),
    hispanic_n = sum(ethnicity == 1, na.rm = TRUE),
    nonhispanic_n = sum(ethnicity == 0, na.rm = TRUE),
    ethnicity_missing_n = sum(is.na(ethnicity) | !(ethnicity %in% c(0, 1))),
    bmi_n = sum(!is.na(bmi_bl)), bmi_mean = mean(bmi_bl, na.rm = TRUE), bmi_sd = sd(bmi_bl, na.rm = TRUE),
    waist_n = sum(!is.na(waist_cm)), waist_mean = mean(waist_cm, na.rm = TRUE), waist_sd = sd(waist_cm, na.rm = TRUE),
    sbp_n = sum(!is.na(sys_bl)), sbp_mean = mean(sys_bl, na.rm = TRUE), sbp_sd = sd(sys_bl, na.rm = TRUE),
    a1c_n = sum(!is.na(a1c_bl)), a1c_mean = mean(a1c_bl, na.rm = TRUE), a1c_sd = sd(a1c_bl, na.rm = TRUE),
    ldl_n = sum(!is.na(ldl_bl)), ldl_mean = mean(ldl_bl, na.rm = TRUE), ldl_sd = sd(ldl_bl, na.rm = TRUE),
    .groups = "drop"
  )

table1_qc

# =============================================================================
# 8. Model covariates (derived from baseline_covars and race_covars)
#
#   Model term   Source (dataset$variable)    Coding
#   age_c        fhs$age                      (age - 45) / 10  -> per decade, 0 = age 45
#   gender_f     fhs$gender                   Female (ref) / Male; gender 88 ("no answer", n = 1) -> Male
#   race_table   baseline_race3$race_table    White (ref) / Black or African American / Asian /
#                                             Other / multiracial / Prefer not to answer / self-described
#   ethnicity_f  fhs$ethnicity                Non-Hispanic (ref) / Hispanic / No answer (code 88)
#   bmi_bl_c     fhs$bmi_bl                   (bmi_bl - mean) / 5 -> per 5 kg/m2; missing -> 0
#   waist_cm_c   fhs$waist_cm                 (waist_cm - mean) / 10 -> per 10 cm; missing -> 0
#   anthro_miss  derived                      1 = bmi_bl or waist_cm missing (missing-indicator
#                                             method for baseline covariates in RCTs; White &
#                                             Thompson 2005)
# =============================================================================
bmi_mean   <- mean(baseline_covars$bmi_bl, na.rm = TRUE)
waist_mean <- mean(baseline_covars$waist_cm, na.rm = TRUE)

model_covars <- baseline_covars %>%
  left_join(race_covars, by = "subject_id") %>%
  semi_join(arm_lookup, by = "subject_id") %>%
  mutate(
    age_c       = (age - 45) / 10,
    gender_f    = factor(if_else(gender == 2, "Female", "Male"), levels = c("Female", "Male")),
    ethnicity_f = factor(
      case_when(ethnicity == 0 ~ "Non-Hispanic",
                ethnicity == 1 ~ "Hispanic",
                TRUE ~ "No answer"),
      levels = c("Non-Hispanic", "Hispanic", "No answer")
    ),
    anthro_miss = as.integer(is.na(bmi_bl) | is.na(waist_cm)),
    bmi_bl_c    = if_else(is.na(bmi_bl), 0, (bmi_bl - bmi_mean) / 5),
    waist_cm_c  = if_else(is.na(waist_cm), 0, (waist_cm - waist_mean) / 10)
  )

# participants with no race box ticked -> grouped with "prefer not to answer / self-described"
n_race_na <- sum(is.na(model_covars$race_table))
cat("Participants with no race recorded (assigned to 'Prefer not to answer / self-described'):",
    n_race_na, "\n")
model_covars <- model_covars %>%
  mutate(race_table = replace(race_table, is.na(race_table),
                              "Prefer not to answer / self-described"))

covsets <- list(
  full    = c("age_c", "gender_f", "race_table", "ethnicity_f",
              "bmi_bl_c", "waist_cm_c", "anthro_miss"),
  minimal = c("age_c", "gender_f")
)
stopifnot(nrow(model_covars) == 603,
          !anyNA(model_covars[, unique(unlist(covsets))]))

# Covariate dictionary: categories and distributions (randomized sample, n = 603)
cat_tab <- function(v) model_covars %>% count(category = as.character(.data[[v]])) %>%
  mutate(model_term = v, pct = round(100 * n / sum(n), 1))
covariate_dictionary <- bind_rows(
  tibble(model_term = "age_c", category = "continuous (years)",
         n = sum(!is.na(model_covars$age)),
         summary = sprintf("mean %.1f, SD %.1f, range %.0f-%.0f",
                           mean(model_covars$age), sd(model_covars$age),
                           min(model_covars$age), max(model_covars$age))),
  cat_tab("gender_f"), cat_tab("race_table"), cat_tab("ethnicity_f"),
  tibble(model_term = "bmi_bl_c", category = "continuous (kg/m2)",
         n = sum(!is.na(model_covars$bmi_bl)),
         summary = sprintf("mean %.1f, SD %.1f; %d missing", mean(model_covars$bmi_bl, na.rm = TRUE),
                           sd(model_covars$bmi_bl, na.rm = TRUE), sum(is.na(model_covars$bmi_bl)))),
  tibble(model_term = "waist_cm_c", category = "continuous (cm)",
         n = sum(!is.na(model_covars$waist_cm)),
         summary = sprintf("mean %.1f, SD %.1f; %d missing", mean(model_covars$waist_cm, na.rm = TRUE),
                           sd(model_covars$waist_cm, na.rm = TRUE), sum(is.na(model_covars$waist_cm)))),
  cat_tab("anthro_miss")
) %>% select(model_term, category, n, pct, summary)
print(covariate_dictionary, n = Inf)

# =============================================================================
# 9. Behaviour-item analysis dataset (behav_long)
#    14 lifestyle-behaviour items in the 4 targeted domains.
#    hib = higher raw code is healthier. CONFIRM with the REDCap codebook.
#    Not included: motivation/confidence (ceiling), overall health and stress
#    (status), alcohol and smoking (not intervention targets).
# =============================================================================
items <- tribble(
  ~item,                  ~domain,     ~hib,
  "physical_activity",    "Activity",  TRUE,
  "exercise_days",        "Activity",  TRUE,
  "exercise_intensity",   "Activity",  TRUE,
  "eating_habits",        "Diet",      TRUE,
  "eating_habits_fruits", "Diet",      TRUE,
  "eating_habits_grains", "Diet",      TRUE,
  "eating_habits_drinks", "Diet",      FALSE,  # sugary drinks: fewer = better
  "sleep_quality",        "Sleep",     TRUE,
  "sleep_habits",         "Sleep",     TRUE,
  "sleep_rested",         "Sleep",     TRUE,
  "sleep_enough",         "Sleep",     TRUE,
  "sleep_wake",           "Sleep",     FALSE,  # wakes frequently: disagree = better
  "mindful_skills",       "Mind",      TRUE,
  "mindful_resilience",   "Mind",      TRUE
)

item_long <- fitbit_raw %>%
  select(subject_id, redcap_event_name, all_of(items$item)) %>%
  inner_join(arm_lookup, by = "subject_id") %>%
  mutate(
    study_month = case_when(
      redcap_event_name == "baseline_arm_1" ~ 0,
      redcap_event_name == "3_months_arm_1" ~ 3,
      redcap_event_name == "6_months_arm_1" ~ 6,
      redcap_event_name == "9_months_arm_1" ~ 9,
      redcap_event_name == "12_months_arm_1" ~ 12,
      TRUE ~ NA_real_
    )
  ) %>%
  filter(!is.na(study_month)) %>%
  pivot_longer(all_of(items$item), names_to = "item", values_to = "y_raw") %>%
  left_join(items, by = "item")

# duplicate participant-visit-item check (should return 0 rows)
item_long %>% count(subject_id, study_month, item) %>% filter(n > 1)

# direction-align and recode each item to 1..K
item_range <- item_long %>%
  group_by(item) %>%
  summarise(lo = min(y_raw, na.rm = TRUE), hi = max(y_raw, na.rm = TRUE), .groups = "drop")
item_long <- item_long %>%
  left_join(item_range, by = "item") %>%
  mutate(
    y_dir = if_else(hib, y_raw, lo + hi - y_raw),
    y     = as.integer(y_dir - lo + 1),
    K     = as.integer(hi - lo + 1)
  )
stopifnot(all(item_long$y >= 1 & item_long$y <= item_long$K, na.rm = TRUE))

# baseline value of each item
item_base <- item_long %>%
  filter(study_month == 0) %>%
  select(subject_id, item, base = y)
item_base_mean <- item_base %>%
  group_by(item) %>%
  summarise(base_mean = mean(base, na.rm = TRUE), .groups = "drop")
item_sd_pool <- item_long %>%            # SD pooled over all waves (for the linear model)
  filter(!is.na(y)) %>%
  group_by(item) %>%
  summarise(sd_all = sd(y), .groups = "drop")

behav_long <- item_long %>%
  filter(study_month > 0, !is.na(y)) %>%
  inner_join(item_base, by = c("subject_id", "item")) %>%
  filter(!is.na(base)) %>%
  left_join(item_base_mean, by = "item") %>%
  left_join(item_sd_pool, by = "item") %>%
  left_join(model_covars %>% select(subject_id, age, all_of(unique(unlist(covsets)))),
            by = "subject_id") %>%
  mutate(
    intervention  = as.integer(study_arm == 1),             # 1 = Intervention, 0 = Control
    study_month_f = factor(
      study_month,
      levels = c(3, 6, 9, 12),
      labels = c("3 months", "6 months", "9 months", "12 months")
    ),
    base_c = base - base_mean,                              # baseline item value, centred
    z      = (y - base_mean) / sd_all,                      # standardised outcome (linear model)
    base_z = base_c / sd_all,
    item   = factor(item, levels = items$item),
    domain = factor(domain, levels = c("Activity", "Diet", "Sleep", "Mind")),
    subject_id = factor(subject_id)
  )
stopifnot(is.factor(behav_long$item), is.factor(behav_long$study_month_f),
          !anyNA(behav_long$study_month_f))

# All waves INCLUDING baseline, on the same standardised scale (z), for all 603
# randomized participants — used by 05 for composites, MMRM and multiple imputation
item_long_z <- item_long %>%
  left_join(item_base_mean, by = "item") %>%
  left_join(item_sd_pool, by = "item") %>%
  mutate(z = (y - base_mean) / sd_all)

# =============================================================================
# 10. Checks and save
# =============================================================================
cat("\nbehav_long rows:", nrow(behav_long), "| participants:", n_distinct(behav_long$subject_id),
    "| items:", n_distinct(behav_long$item), "\n")
no_fu <- setdiff(arm_lookup$subject_id, as.character(unique(behav_long$subject_id)))
cat("Randomized participants with NO usable follow-up (not in these models):", length(no_fu), "\n")
print(arm_lookup %>% filter(subject_id %in% no_fu) %>% count(study_arm_f))

cat("\nCategory counts at follow-up by item:\n")
print(behav_long %>% count(item, y) %>% pivot_wider(names_from = y, values_from = n, values_fill = 0))

cat("\nItems per participant-visit (14 = complete survey):\n")
print(table(table(paste(behav_long$subject_id, behav_long$study_month))))

cat("\nModel covariates by arm (analysed participants):\n")
print(model_covars %>%
        filter(subject_id %in% as.character(unique(behav_long$subject_id))) %>%
        left_join(arm_lookup, by = "subject_id") %>%
        group_by(study_arm_f) %>%
        summarise(n = n(), age = mean(age), female = mean(gender_f == "Female"),
                  hispanic = mean(ethnicity_f == "Hispanic"),
                  white = mean(race_table == "White"),
                  bmi = mean(bmi_bl, na.rm = TRUE), waist_cm = mean(waist_cm, na.rm = TRUE),
                  anthro_miss = mean(anthro_miss), .groups = "drop"))

saveRDS(behav_long,   file.path(out_dir, "behav_long.rds"))
saveRDS(item_long_z,  file.path(out_dir, "item_long_z.rds"))
saveRDS(covsets,      file.path(out_dir, "aim1_covsets.rds"))
saveRDS(model_covars, file.path(out_dir, "model_covars.rds"))
saveRDS(aim1_adj,     file.path(out_dir, "aim1_adj.rds"))
saveRDS(items,        file.path(out_dir, "aim1_items.rds"))
write_csv(table1_qc,            file.path(out_dir, "table1_qc.csv"))
write_csv(covariate_dictionary, file.path(out_dir, "covariate_dictionary.csv"))
cat("\nSaved analysis files to", normalizePath(out_dir), "\n")
