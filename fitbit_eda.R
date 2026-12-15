###############################################################################
# Fitbit Care Study — Exploratory Data Analysis for Aim 1 scoping
#
# Inputs : fitbit.sas7bdat   (full REDCap export: all survey waves, screening)
#          fhs_risk.sas7bdat (baseline & month-12 biomarkers, risk factors)
# Outputs: eda_output/tables/*.csv and eda_output/figs/*.png, plus console log
#
# Usage  : Rscript fitbit_eda.R <path/fitbit.sas7bdat> <path/fhs_risk.sas7bdat> [out_dir]
#          or edit the three paths below and source() the file.
#
# Notes
# - Identifiers (names, e-mail, DOB) and all free-text fields are dropped on
#   read; free text is only summarised as character counts.
# - The REDCap export has no value labels. Response-option labels are assumed
#   from question wording; CONFIRM against the REDCap codebook. Items whose
#   direction is uncertain are flagged (hib = NA).
# - study_arm: 1 = intervention (n=300), 2 = control (n=303).
# - Month-12 weight/height/waist are stored in lb/in despite kg/cm labels.
# - All models here are quick EDA screens (linear mixed models on standardised
#   items, ANCOVA for biomarkers); they are NOT the confirmatory analysis.
###############################################################################

suppressPackageStartupMessages({
  library(haven); library(dplyr); library(tidyr); library(ggplot2)
  library(purrr); library(readr); library(stringr); library(lme4)
  library(forcats); library(psych)
})

args <- commandArgs(trailingOnly = TRUE)
path_fitbit <- if (length(args) >= 1) args[1] else "fitbit.sas7bdat"
path_risk   <- if (length(args) >= 2) args[2] else "fhs_risk.sas7bdat"
out_dir     <- if (length(args) >= 3) args[3] else "eda_output"
dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figs"),   recursive = TRUE, showWarnings = FALSE)

save_tab <- function(x, name) write_csv(x, file.path(out_dir, "tables", paste0(name, ".csv")))
save_fig <- function(p, name, w = 9, h = 6) ggsave(file.path(out_dir, "figs", paste0(name, ".png")), p, width = w, height = h, dpi = 150)
section  <- function(txt) cat("\n", strrep("=", 78), "\n", txt, "\n", strrep("=", 78), "\n", sep = "")
arm_cols <- c(Intervention = "#1b6ca8", Control = "#d1495b")
theme_set(theme_minimal(base_size = 11))

###############################################################################
# 1. READ, DE-IDENTIFY, TIDY
###############################################################################
section("1. Read and de-identify")

raw <- read_sas(path_fitbit) |> zap_labels() |> zap_formats()

phi_cols  <- c("consent_name", "first_name", "last_name", "email", "dob")
text_cols <- c("goals_base", "goals_followup", "notes", "race_oth", "gender_oth",
               "conditions_oth", "withdrawn_why_oth", grep("_oth$", names(raw), value = TRUE))
text_cols <- intersect(unique(text_cols), names(raw))

# keep only character counts of free text
text_len <- raw |>
  transmute(subject_id, redcap_event_name,
            across(all_of(intersect(c("goals_base", "goals_followup", "notes"), text_cols)),
                   ~ nchar(trimws(coalesce(as.character(.x), "")))))

fb <- raw |> select(-any_of(c(phi_cols, text_cols)))
rm(raw); invisible(gc())

wave_map <- c(baseline_arm_1 = 0, `3_months_arm_1` = 3, `6_months_arm_1` = 6,
              `9_months_arm_1` = 9, `12_months_arm_1` = 12)

fb <- fb |>
  mutate(subject_id = as.character(subject_id),
         month = unname(wave_map[redcap_event_name]))

# arm lives on the baseline row only -> carry to all waves
arm_lookup <- fb |> filter(month == 0) |> select(subject_id, study_arm) |> distinct()
fb <- fb |> select(-study_arm) |> left_join(arm_lookup, by = "subject_id") |>
  mutate(arm = factor(case_when(study_arm == 1 ~ "Intervention",
                                study_arm == 2 ~ "Control"),
                      levels = c("Intervention", "Control")),
         trt = as.integer(study_arm == 1))

text_len <- text_len |> mutate(subject_id = as.character(subject_id),
                               month = unname(wave_map[redcap_event_name])) |>
  left_join(arm_lookup, by = "subject_id")

rand  <- fb |> filter(!is.na(arm))           # randomised participants, all waves
base  <- rand |> filter(month == 0)          # one row per randomised participant
cat("Rows in REDCap export:", nrow(fb), "| baseline records:", sum(fb$month == 0),
    "| randomised:", nrow(base), "\n")
print(table(base$arm, useNA = "ifany"))

# ---- biomarker file ----
risk <- read_sas(path_risk) |> zap_labels() |> zap_formats() |>
  mutate(subject_id = as.character(as.integer(subject_id)),
         female = as.integer(gender == 2),
         trt = as.integer(study_arm == 1),
         arm = factor(ifelse(trt == 1, "Intervention", "Control"),
                      levels = c("Intervention", "Control")),
         # harmonise units (month-12 anthropometrics are lb/in despite labels)
         weight_kg_bl = weight_bl * 0.453592, weight_kg_12 = weight_12 * 0.453592,
         waist_cm_bl  = waist_bl * 2.54,      waist_cm_12  = waist_12 * 2.54,
         height_cm_bl = height_bl * 2.54,     height_cm_12 = height_12 * 2.54)

cat("Biomarker file rows:", nrow(risk), "| IDs matched to REDCap randomised:",
    sum(risk$subject_id %in% base$subject_id), "\n")

###############################################################################
# 2. ITEM METADATA (EDIT AFTER CHECKING THE CODEBOOK)
###############################################################################
# hib = higher is better (TRUE/FALSE); NA = direction to confirm
items <- tribble(
  ~var,                           ~domain,              ~kind,      ~scale,     ~hib,
  "overall",                      "Overall health",     "status",   "rating4",  TRUE,
  "improve_health_motivation",    "Overall health",     "motivation","likert5", TRUE,
  "improve_health_confidence",    "Overall health",     "confidence","likert5", TRUE,
  "physical_activity",            "Physical activity",  "behavior", "rating4",  TRUE,
  "exercise_days",                "Physical activity",  "behavior", "cat0_3",   TRUE,
  "exercise_intensity",           "Physical activity",  "behavior", "cat1_3",   TRUE,
  "physical_activity_motivation", "Physical activity",  "motivation","likert5", TRUE,
  "physical_activity_confidence", "Physical activity",  "confidence","likert5", TRUE,
  "eating_habits",                "Nutrition",          "behavior", "rating4",  TRUE,
  "eating_habits_fruits",         "Nutrition",          "behavior", "cat0_5",   TRUE,
  "eating_habits_grains",         "Nutrition",          "behavior", "cat0_3",   TRUE,
  "eating_habits_drinks",         "Nutrition",          "behavior", "cat0_2",   FALSE,
  "eating_habits_motivation",     "Nutrition",          "motivation","likert5", TRUE,
  "eating_habits_confidence",     "Nutrition",          "confidence","likert5", TRUE,
  "sleep_quality",                "Sleep",              "behavior", "rating4",  TRUE,
  "sleep_habits",                 "Sleep",              "behavior", "rating4",  TRUE,
  "sleep_rested",                 "Sleep",              "behavior", "likert5",  TRUE,
  "sleep_enough",                 "Sleep",              "behavior", "likert5",  TRUE,
  "sleep_wake",                   "Sleep",              "behavior", "likert5",  FALSE,
  "sleep_habits_motivation",      "Sleep",              "motivation","likert5", TRUE,
  "sleep_habits_confidence",      "Sleep",              "confidence","likert5", TRUE,
  "mindful_skills",               "Mindfulness/stress", "behavior", "rating4",  TRUE,
  "mindful_resilience",           "Mindfulness/stress", "behavior", "rating4",  TRUE,
  "stress_level",                 "Mindfulness/stress", "status",   "cat1_5",   NA,
  "mindfulness_motivation",       "Mindfulness/stress", "motivation","likert5", TRUE,
  "mindfulness_confidence",       "Mindfulness/stress", "confidence","likert5", TRUE,
  "week_drinks",                  "Substance use",      "behavior", "cat0_3",   FALSE,
  "smoking",                      "Substance use",      "behavior", "cat0_3",   FALSE
) |> mutate(domain = factor(domain, levels = unique(domain)))

tool_vars <- c(device_activity_yn = "Wearable device", device_exercise_yn = "Exercise app",
               nutrition_app_yn = "Nutrition app", eating_plan_yn = "Eating plan",
               device_sleep_yn = "Sleep product", device_mindfulness_yn = "Mindfulness product")

long <- rand |>
  select(subject_id, month, arm, trt, all_of(items$var)) |>
  pivot_longer(all_of(items$var), names_to = "var", values_to = "y") |>
  left_join(items, by = "var")

###############################################################################
# 3. DATA-QUALITY CHECKS
###############################################################################
section("3. Data-quality checks")
dq <- list(
  duplicate_subject_baseline = sum(duplicated(base$subject_id)),
  duplicate_employee_id_risk = sum(duplicated(risk$employee_id)),
  age_zero_or_missing_randomised = sum(is.na(base$age) | base$age <= 0),
  age_zero_consented_not_randomised = sum(fb$month == 0 & is.na(fb$arm) & !is.na(fb$age) & fb$age <= 0),
  randomised_missing_baseline_survey = sum(is.na(base$physical_activity)),
  withdrawn_by_arm = paste(names(table(base$arm[base$withdrawn == 1])),
                           table(base$arm[base$withdrawn == 1]), collapse = "; "),
  weight_change_gt_20pct = with(risk, sum(abs(weight_12 - weight_bl) / weight_bl > 0.20, na.rm = TRUE)),
  height_change_gt_2in   = with(risk, sum(abs(height_12 - height_bl) > 2, na.rm = TRUE)),
  waist_change_gt_6in    = with(risk, sum(abs(waist_12 - waist_bl) > 6, na.rm = TRUE))
)
dq_tab <- tibble(check = names(dq), value = map_chr(dq, as.character))
print(dq_tab, n = Inf); save_tab(dq_tab, "03_data_quality")

# out-of-range survey codes
range_tab <- long |> group_by(var, scale) |>
  summarise(min = min(y, na.rm = TRUE), max = max(y, na.rm = TRUE),
            n_levels = n_distinct(y, na.rm = TRUE), .groups = "drop")
save_tab(range_tab, "03_item_ranges")

###############################################################################
# 4. RETENTION, MISSINGNESS, SURVEY TIMING
###############################################################################
section("4. Retention and missingness")

resp <- rand |> mutate(responded = !is.na(physical_activity)) |>
  select(subject_id, arm, month, responded)
ret <- base |> select(subject_id, arm) |>
  crossing(month = c(0, 3, 6, 9, 12)) |>
  left_join(resp, by = c("subject_id", "arm", "month")) |>
  mutate(responded = coalesce(responded, FALSE))
ret_tab <- ret |> group_by(arm, month) |>
  summarise(n = sum(responded), pct = 100 * mean(responded), .groups = "drop")
print(ret_tab |> pivot_wider(id_cols = month, names_from = arm, values_from = pct))
save_tab(ret_tab, "04_retention_by_wave")

pattern <- ret |> arrange(month) |> group_by(subject_id, arm) |>
  summarise(pattern = paste(as.integer(responded), collapse = ""), .groups = "drop")
pat_tab <- pattern |> count(pattern, arm) |> pivot_wider(names_from = arm, values_from = n, values_fill = 0) |>
  mutate(total = Intervention + Control) |> arrange(desc(total))
cat("\nResponse patterns (waves 0/3/6/9/12):\n"); print(head(pat_tab, 10))
save_tab(pat_tab, "04_missing_patterns")

# predictors of month-12 survey and biomarker missingness
miss_df <- base |>
  select(subject_id, trt, age, gender, overall, physical_activity, eating_habits,
         stress_level, device_activity_yn) |>
  left_join(ret |> filter(month == 12) |> select(subject_id, responded), by = "subject_id") |>
  left_join(risk |> select(subject_id, bmi_bl, sys_bl, a1c_12), by = "subject_id") |>
  mutate(miss_survey12 = as.integer(!responded), miss_bio12 = as.integer(is.na(a1c_12)),
         female = as.integer(gender == 2))
fit_miss <- function(outc) {
  f <- as.formula(paste(outc, "~ trt + scale(age) + female + overall + physical_activity +",
                        "eating_habits + stress_level + device_activity_yn + scale(bmi_bl)"))
  m <- glm(f, data = miss_df, family = binomial)
  broom::tidy(m, conf.int = TRUE, exponentiate = TRUE) |> mutate(outcome = outc)
}
miss_models <- bind_rows(fit_miss("miss_survey12"), fit_miss("miss_bio12"))
print(miss_models |> select(outcome, term, estimate, p.value) |> mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
save_tab(miss_models, "04_missingness_predictors")

# survey timing (calendar)
timing <- rand |>
  mutate(ts = suppressWarnings(as.POSIXct(survey_timestamp, format = "%Y-%m-%d %H:%M:%S", tz = "UTC"))) |>
  filter(!is.na(ts))
timing_tab <- timing |> group_by(month) |>
  summarise(first = min(ts), median = median(ts), last = max(ts), n = n(), .groups = "drop")
print(timing_tab); save_tab(timing_tab, "04_survey_timing")
p <- ggplot(timing, aes(as.Date(ts), fill = factor(month))) +
  geom_histogram(binwidth = 7) + labs(x = "Survey completion date", y = "Surveys / week", fill = "Wave",
                                      title = "Calendar timing of survey waves (COVID-era context)")
save_fig(p, "04_survey_calendar", 9, 4)

###############################################################################
# 5. BASELINE BALANCE (standardised mean differences)
###############################################################################
section("5. Baseline balance")
smd <- function(x, g) {
  a <- x[g == 1]; b <- x[g == 0]
  (mean(a, na.rm = TRUE) - mean(b, na.rm = TRUE)) / sqrt((var(a, na.rm = TRUE) + var(b, na.rm = TRUE)) / 2)
}
bal_vars <- c("age", "hours", items$var, names(tool_vars))
base_bal <- base |> mutate(female = as.integer(gender == 2), nonday_shift = as.integer(shift %in% c(2, 3)))
bal <- tibble(var = c(bal_vars, "female", "nonday_shift")) |>
  mutate(mean_I = map_dbl(var, ~ mean(base_bal[[.x]][base_bal$trt == 1], na.rm = TRUE)),
         mean_C = map_dbl(var, ~ mean(base_bal[[.x]][base_bal$trt == 0], na.rm = TRUE)),
         smd    = map_dbl(var, ~ smd(base_bal[[.x]], base_bal$trt)))
bio_bal <- tibble(var = c("bmi_bl", "weight_kg_bl", "waist_cm_bl", "sys_bl", "dia_bl",
                          "tc_bl", "ldl_bl", "hdl_bl", "a1c_bl")) |>
  mutate(mean_I = map_dbl(var, ~ mean(risk[[.x]][risk$trt == 1], na.rm = TRUE)),
         mean_C = map_dbl(var, ~ mean(risk[[.x]][risk$trt == 0], na.rm = TRUE)),
         smd    = map_dbl(var, ~ smd(risk[[.x]], risk$trt)))
bal <- bind_rows(bal, bio_bal) |> arrange(desc(abs(smd)))
print(bal |> mutate(across(where(is.numeric), ~ round(.x, 2))), n = 15)
save_tab(bal, "05_baseline_smd")
p <- ggplot(bal, aes(smd, fct_reorder(var, smd))) +
  geom_vline(xintercept = c(-0.1, 0, 0.1), linetype = c(2, 1, 2), colour = "grey50") +
  geom_point(colour = "#1b6ca8") +
  labs(x = "Standardised mean difference (Intervention - Control)", y = NULL,
       title = "Baseline balance; |SMD| > 0.1 dashed")
save_fig(p, "05_baseline_smd", 7, 9)

###############################################################################
# 6. DISTRIBUTIONS, CEILING / FLOOR
###############################################################################
section("6. Item distributions, ceiling and floor")
ceil <- long |> filter(!is.na(y)) |>
  group_by(var, domain, kind, month) |>
  summarise(n = n(), mean = mean(y), sd = sd(y),
            pct_top = 100 * mean(y == max(range_tab$max[range_tab$var == first(var)])),
            pct_bottom = 100 * mean(y == min(range_tab$min[range_tab$var == first(var)])),
            .groups = "drop")
cat("\nBaseline ceiling (% at top category), highest first:\n")
print(ceil |> filter(month == 0) |> arrange(desc(pct_top)) |>
        select(var, kind, sd, pct_top, pct_bottom) |> mutate(across(where(is.numeric), ~ round(.x, 1))), n = Inf)
save_tab(ceil, "06_item_distribution_by_wave")

dist_plot <- long |> filter(!is.na(y), month %in% c(0, 12)) |>
  count(domain, var, month, arm, y) |> group_by(var, month, arm) |> mutate(p = n / sum(n)) |>
  ggplot(aes(factor(y), p, fill = arm)) + geom_col(position = "dodge") +
  facet_wrap(~ var + month, scales = "free_x", ncol = 8) +
  scale_fill_manual(values = arm_cols) + labs(x = "Response code", y = "Proportion", fill = NULL) +
  theme(strip.text = element_text(size = 6), axis.text = element_text(size = 6))
save_fig(dist_plot, "06_item_distributions_m0_m12", 18, 14)

###############################################################################
# 7. TRAJECTORIES BY ARM
###############################################################################
section("7. Trajectories by arm")
# Centre on the baseline mean but scale by the SD pooled over ALL waves.
# Scaling by the baseline SD inflates effects for ceiling items (motivation /
# confidence have baseline SD ~0.5 vs ~0.9 at follow-up).
bl_stats <- long |> group_by(var) |>
  summarise(bl_mean = mean(y[month == 0], na.rm = TRUE),
            pooled_sd = sd(y, na.rm = TRUE), .groups = "drop")
long <- long |> left_join(bl_stats, by = "var") |>
  mutate(z = (y - bl_mean) / pooled_sd,
         z_fav = ifelse(!is.na(hib) & !hib, -z, z))       # positive = favourable

traj <- long |> filter(!is.na(z)) |>
  group_by(domain, var, kind, arm, month) |>
  summarise(n = n(), mean_z = mean(z_fav), se = sd(z_fav) / sqrt(n), .groups = "drop")
save_tab(traj, "07_trajectories_z")
p <- ggplot(traj, aes(month, mean_z, colour = arm)) +
  geom_line() + geom_pointrange(aes(ymin = mean_z - 1.96 * se, ymax = mean_z + 1.96 * se), size = 0.2) +
  facet_wrap(~ var, ncol = 6) + scale_colour_manual(values = arm_cols) +
  scale_x_continuous(breaks = c(0, 3, 6, 9, 12)) +
  labs(x = "Month", y = "Mean (pooled-SD units; up = favourable*)", colour = NULL,
       title = "Item trajectories by arm", caption = "*stress_level direction unconfirmed (raw)") +
  theme(strip.text = element_text(size = 7))
save_fig(p, "07_trajectories_all_items", 16, 12)

###############################################################################
# 8. EFFECT LANDSCAPE: month-specific, baseline-adjusted arm differences
###############################################################################
section("8. Effect landscape (EDA screen; LMM on standardised items)")
fit_item <- function(v) {
  d <- long |> filter(var == v)
  b <- d |> filter(month == 0) |> select(subject_id, z_base = z_fav)
  d <- d |> filter(month > 0, !is.na(z_fav)) |> inner_join(b, by = "subject_id") |>
    filter(!is.na(z_base)) |> mutate(m = factor(month))
  m <- tryCatch(lmer(z_fav ~ 0 + m + m:trt + z_base + (1 | subject_id), data = d,
                     control = lmerControl(calc.derivs = FALSE)), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  cf <- summary(m)$coefficients
  rows <- grep(":trt$", rownames(cf))
  tibble(var = v, month = as.integer(str_extract(rownames(cf)[rows], "\\d+")),
         est = cf[rows, 1], se = cf[rows, 2]) |>
    mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)),
           n_subj = n_distinct(d$subject_id))
}
eff <- map_dfr(items$var, fit_item) |> left_join(items, by = "var")
save_tab(eff, "08_effect_landscape")
cat("\nMonth-12 baseline-adjusted effects (SD units, + = favours intervention):\n")
print(eff |> filter(month == 12) |> arrange(desc(est)) |>
        select(domain, var, kind, est, lo, hi, p) |> mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)

p <- ggplot(eff, aes(factor(month), fct_rev(var), fill = est)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f%s", est, ifelse(p < .05, "*", ""))), size = 3) +
  scale_fill_gradient2(low = "#d1495b", mid = "white", high = "#1b6ca8", midpoint = 0) +
  facet_grid(domain ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Month", y = NULL, fill = "SD units",
       title = "Effect landscape: intervention - control, adjusted for baseline (* p<.05, unadjusted)") +
  theme(strip.text.y = element_text(angle = 0))
save_fig(p, "08_effect_landscape_heatmap", 9, 11)

# domain composites (mean of favourable z of behavior items, and of attitude items)
comp <- long |> filter(kind %in% c("behavior", "motivation", "confidence"), domain != "Substance use") |>
  mutate(block = ifelse(kind == "behavior", "behavior", "attitude")) |>
  group_by(subject_id, arm, trt, month, domain, block) |>
  summarise(score = mean(z_fav, na.rm = TRUE), .groups = "drop") |>
  filter(is.finite(score))
comp_traj <- comp |> group_by(domain, block, arm, month) |>
  summarise(mean = mean(score), se = sd(score) / sqrt(n()), .groups = "drop")
p <- ggplot(comp_traj, aes(month, mean, colour = arm)) +
  geom_line() + geom_pointrange(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), size = 0.2) +
  facet_grid(block ~ domain) + scale_colour_manual(values = arm_cols) +
  scale_x_continuous(breaks = c(0, 3, 6, 9, 12)) +
  labs(x = "Month", y = "Composite (pooled-SD units)", colour = NULL,
       title = "Domain composites: behaviours vs attitudes (motivation + confidence)")
save_fig(p, "08_domain_composites", 13, 6)

###############################################################################
# 9. STRUCTURE: correlations, factors, co-action
###############################################################################
section("9. Correlation / factor structure")
bl_wide <- base |> select(all_of(items$var))
cm <- cor(bl_wide, use = "pairwise.complete.obs", method = "spearman")
cm_long <- as.data.frame(as.table(cm)) |> rename(v1 = Var1, v2 = Var2, r = Freq)
p <- ggplot(cm_long, aes(v1, v2, fill = r)) + geom_tile() +
  scale_fill_gradient2(low = "#d1495b", mid = "white", high = "#1b6ca8", limits = c(-1, 1)) +
  labs(x = NULL, y = NULL, title = "Baseline Spearman correlations") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7), axis.text.y = element_text(size = 7))
save_fig(p, "09_baseline_correlations", 10, 9)
pa <- tryCatch(fa.parallel(bl_wide, fa = "fa", plot = FALSE, cor = "cor"), error = function(e) NULL)
if (!is.null(pa)) cat("Parallel analysis suggests", pa$nfact, "factors\n")
if (!is.null(pa)) {
  efa <- fa(bl_wide, nfactors = pa$nfact, rotate = "oblimin", fm = "minres")
  load_tab <- as_tibble(unclass(efa$loadings), rownames = "var") |>
    mutate(across(where(is.numeric), ~ round(.x, 2)))
  print(load_tab, n = Inf); save_tab(load_tab, "09_efa_loadings")
}

# co-action: correlation of 0->12 change in behavior composites across domains, by arm
coact <- comp |> filter(block == "behavior", month %in% c(0, 12)) |>
  select(subject_id, arm, month, domain, score) |>
  pivot_wider(names_from = month, values_from = score, names_prefix = "m") |>
  mutate(chg = m12 - m0) |> select(subject_id, arm, domain, chg) |>
  pivot_wider(names_from = domain, values_from = chg)
for (a in levels(rand$arm)) {
  cat("\nCo-action (corr of 0→12 change across domains),", a, "\n")
  print(round(cor(coact |> filter(arm == a) |> select(-subject_id, -arm), use = "pairwise.complete.obs"), 2))
}

###############################################################################
# 10. ATTITUDE <-> BEHAVIOR TEMPORAL ORDERING (naive lagged models)
###############################################################################
section("10. Lagged attitude-behavior associations (naive, EDA only)")
lag_pairs <- tribble(
  ~att, ~beh,
  "physical_activity_motivation", "physical_activity",
  "physical_activity_confidence", "physical_activity",
  "eating_habits_motivation", "eating_habits",
  "eating_habits_confidence", "eating_habits",
  "sleep_habits_motivation", "sleep_habits",
  "sleep_habits_confidence", "sleep_habits",
  "mindfulness_motivation", "mindful_skills",
  "mindfulness_confidence", "mindful_skills")
zw <- long |> select(subject_id, trt, month, var, z_fav) |>
  pivot_wider(names_from = var, values_from = z_fav) |> arrange(subject_id, month) |>
  group_by(subject_id)
lag_res <- pmap_dfr(lag_pairs, function(att, beh) {
  d <- zw |> mutate(beh_next = lead(.data[[beh]]), att_next = lead(.data[[att]]),
                    att_now = .data[[att]], beh_now = .data[[beh]]) |> ungroup() |>
    filter(!is.na(beh_next), !is.na(att_next), !is.na(att_now), !is.na(beh_now))
  m1 <- lmer(beh_next ~ att_now + beh_now + trt + factor(month) + (1 | subject_id), d)
  m2 <- lmer(att_next ~ att_now + beh_now + trt + factor(month) + (1 | subject_id), d)
  tibble(att, beh,
         att_to_beh = fixef(m1)["att_now"], se1 = sqrt(diag(vcov(m1)))["att_now"],
         beh_to_att = fixef(m2)["beh_now"], se2 = sqrt(diag(vcov(m2)))["beh_now"])
})
print(lag_res |> mutate(across(where(is.numeric), ~ round(.x, 3))))
save_tab(lag_res, "10_lagged_attitude_behavior")

###############################################################################
# 11. BIOMARKERS
###############################################################################
section("11. Biomarkers")
bm <- c(weight = "weight_kg", bmi = "bmi", waist = "waist_cm", sys = "sys", dia = "dia",
        tc = "tc", ldl = "ldl", hdl = "hdl", tc_hdl = "tc_hdl", a1c = "a1c")
bm_res <- imap_dfr(bm, function(stem, nm) {
  d <- risk |> transmute(trt, female, age, race, y0 = .data[[paste0(stem, "_bl")]],
                         y1 = .data[[paste0(stem, "_12")]]) |> filter(!is.na(y0), !is.na(y1))
  m_chg <- lm(I(y1 - y0) ~ trt, d); m_anc <- lm(y1 ~ trt + y0 + age + female + race, d)
  tibble(marker = nm, n = nrow(d), bl_mean = mean(d$y0), bl_sd = sd(d$y0),
         r_bl_12 = cor(d$y0, d$y1), mean_change = mean(d$y1 - d$y0),
         chg_diff = coef(m_chg)["trt"], chg_p = summary(m_chg)$coef["trt", 4],
         ancova_diff = coef(m_anc)["trt"], ancova_lo = confint(m_anc)["trt", 1],
         ancova_hi = confint(m_anc)["trt", 2], ancova_p = summary(m_anc)$coef["trt", 4],
         n_extreme_change = sum(abs(scale(d$y1 - d$y0)) > 4))
})
print(bm_res |> mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf)
save_tab(bm_res, "11_biomarker_effects")

chg_mat <- map_dfc(bm, ~ risk[[paste0(.x, "_12")]] - risk[[paste0(.x, "_bl")]]) |> setNames(names(bm))
cat("\nCorrelation of 12-month biomarker changes:\n"); print(round(cor(chg_mat, use = "pairwise.complete.obs"), 2))

# clinical risk profile at baseline
risk_prof <- risk |> transmute(
  arm,
  obesity        = bmi_bl >= 30,
  overweight_plus = bmi_bl >= 25,
  central_obesity = ifelse(female == 1, waist_bl > 35, waist_bl > 40),
  elevated_bp    = sys_bl >= 130 | dia_bl >= 80,
  prediabetes    = a1c_bl >= 5.7 & a1c_bl < 6.5,
  diabetes_a1c   = a1c_bl >= 6.5,
  high_ldl       = ldl_bl >= 130,
  low_hdl        = ifelse(female == 1, hdl_bl < 50, hdl_bl < 40),
  hypertension_dx = hyperten_bl == 1, diabetes_dx = diabetes_bl == 1, smoker = smoke_bl == 1) |>
  mutate(n_cm_risk = rowSums(across(c(central_obesity, elevated_bp, prediabetes, diabetes_a1c, low_hdl)), na.rm = TRUE))
rp_tab <- risk_prof |> group_by(arm) |>
  summarise(across(where(is.logical), ~ round(100 * mean(.x, na.rm = TRUE), 1)),
            mean_n_risk = mean(n_cm_risk), .groups = "drop")
print(rp_tab, width = Inf); save_tab(rp_tab, "11_baseline_risk_profile")

p <- risk |> select(arm, all_of(paste0(bm, "_bl")), all_of(paste0(bm, "_12"))) |>
  pivot_longer(-arm, names_to = c("marker", "time"), names_pattern = "(.*)_(bl|12)$") |>
  ggplot(aes(value, fill = time)) + geom_density(alpha = .4) + facet_wrap(~ marker, scales = "free") +
  labs(title = "Biomarker distributions, baseline vs month 12", fill = NULL)
save_fig(p, "11_biomarker_distributions", 12, 8)

###############################################################################
# 12. SELF-REPORTED BEHAVIOR CHANGE vs BIOMARKER CHANGE, BY ARM
###############################################################################
section("12. Self-report change vs biomarker change, by arm")
beh_items <- items |> filter(kind == "behavior") |> pull(var)
beh_chg <- long |> filter(var %in% beh_items, month %in% c(0, 12)) |>
  select(subject_id, var, month, z_fav) |>
  pivot_wider(names_from = month, values_from = z_fav, names_prefix = "m") |>
  mutate(dz = m12 - m0) |> select(subject_id, var, dz)
vb <- crossing(var = beh_items, marker = c("weight_kg", "waist_cm", "bmi", "sys", "a1c", "ldl", "hdl"))
vb_res <- pmap_dfr(vb, function(var, marker) {
  d <- beh_chg |> filter(.data$var == !!var) |>
    inner_join(risk |> transmute(subject_id, trt, age, female, y0 = .data[[paste0(marker, "_bl")]],
                                 dy = .data[[paste0(marker, "_12")]] - .data[[paste0(marker, "_bl")]]),
               by = "subject_id") |> filter(!is.na(dz), !is.na(dy))
  m <- lm(dy ~ dz * trt + y0 + age + female, d); cf <- coef(summary(m))
  tibble(var, marker, n = nrow(d),
         slope_control = cf["dz", 1], slope_interv = cf["dz", 1] + cf["dz:trt", 1],
         p_control = cf["dz", 4], p_interaction = cf["dz:trt", 4])
})
cat("\nAssociations with p_control < .05 or p_interaction < .10:\n")
print(vb_res |> filter(p_control < .05 | p_interaction < .10) |>
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
save_tab(vb_res, "12_selfreport_vs_biomarker")

###############################################################################
# 13. TOOL / DEVICE USE OVER TIME (contamination, adherence)
###############################################################################
section("13. Use of devices/apps by arm over time")
tool_tab <- rand |> select(arm, month, all_of(names(tool_vars))) |>
  pivot_longer(all_of(names(tool_vars)), names_to = "tool", values_to = "use") |>
  filter(!is.na(use)) |> group_by(tool, arm, month) |>
  summarise(pct = 100 * mean(use), n = n(), .groups = "drop") |>
  mutate(tool = tool_vars[tool])
print(tool_tab |> pivot_wider(id_cols = c(tool, month), names_from = arm, values_from = pct) |>
        mutate(across(where(is.numeric), ~ round(.x, 1))), n = Inf)
save_tab(tool_tab, "13_tool_use")
p <- ggplot(tool_tab, aes(month, pct, colour = arm)) + geom_line() + geom_point() +
  facet_wrap(~ tool) + scale_colour_manual(values = arm_cols) +
  scale_x_continuous(breaks = c(0, 3, 6, 9, 12)) +
  labs(y = "% using", x = "Month", colour = NULL, title = "Self-reported use of health tools")
save_fig(p, "13_tool_use", 10, 6)

# intervention-arm perceived helpfulness
help_vars <- c(fitbit_device_help_health = "Device", fitbit_premium_help_health = "Premium",
               firbit_coaching_help_health = "Coaching")
help_tab <- rand |> filter(arm == "Intervention") |> select(month, all_of(names(help_vars))) |>
  pivot_longer(-month, names_to = "component", values_to = "rating") |> filter(!is.na(rating)) |>
  group_by(component = help_vars[component], month) |>
  summarise(mean = mean(rating), pct_agree = 100 * mean(rating >= 4), n = n(), .groups = "drop")
print(help_tab |> mutate(across(where(is.numeric), ~ round(.x, 2))))
save_tab(help_tab, "13_helpfulness_intervention")

###############################################################################
# 14. CONTEXT: work, conditions, stress
###############################################################################
section("14. Work context and health conditions")
cond_cols <- grep("^conditions___", names(base), value = TRUE)
ctx <- base |> group_by(arm) |>
  summarise(n = n(), age_mean = mean(age, na.rm = TRUE), female = mean(gender == 2, na.rm = TRUE),
            shift_day = mean(shift == 1, na.rm = TRUE), shift_nonday = mean(shift %in% 2:3, na.rm = TRUE),
            hours_40plus = mean(hours >= 40, na.rm = TRUE),
            across(all_of(cond_cols), ~ mean(.x, na.rm = TRUE)), .groups = "drop") |>
  mutate(across(where(is.numeric) & !c(n, age_mean), ~ round(100 * .x, 1)))
print(ctx, width = Inf)
cat("NOTE: conditions___ codes need the codebook labels (0 likely = none).\n")
save_tab(ctx, "14_context_conditions")

stress_by <- base |> filter(shift != 99) |>
  mutate(shift_grp = ifelse(shift == 1, "Day", "Evening/night/rotating")) |>
  group_by(shift_grp) |>
  summarise(n = n(), stress_mean = mean(stress_level, na.rm = TRUE),
            sleep_quality = mean(sleep_quality, na.rm = TRUE), pa = mean(physical_activity, na.rm = TRUE))
print(stress_by)

###############################################################################
# 15. EXPLORATORY HETEROGENEITY ON A LIFESTYLE COMPOSITE
###############################################################################
section("15. Exploratory effect modification (composite of 4 behavior ratings)")
core4 <- c("physical_activity", "eating_habits", "sleep_habits", "mindful_skills")
lc <- long |> filter(var %in% core4) |> group_by(subject_id, trt, month) |>
  summarise(score = mean(z_fav, na.rm = TRUE), .groups = "drop") |> filter(is.finite(score))
lc_b <- lc |> filter(month == 0) |> select(subject_id, score0 = score)
mods <- base |> transmute(subject_id,
  age45 = as.integer(age >= 45), female = as.integer(gender == 2),
  wearable0 = device_activity_yn, high_stress = as.integer(stress_level >= 4),
  nonday_shift = ifelse(shift == 99, NA, as.integer(shift %in% 2:3))) |>
  left_join(risk |> transmute(subject_id, obese = as.integer(bmi_bl >= 30)), by = "subject_id") |>
  left_join(lc_b, by = "subject_id") |>
  mutate(low_baseline = as.integer(score0 < median(score0, na.rm = TRUE)))
lc_d <- lc |> filter(month > 0) |> inner_join(mods, by = "subject_id") |> mutate(m = factor(month))
hte <- map_dfr(c("age45", "female", "wearable0", "high_stress", "nonday_shift", "obese", "low_baseline"), function(mv) {
  d <- lc_d |> filter(!is.na(.data[[mv]]), !is.na(score0))
  f <- as.formula(paste("score ~ m + score0 + trt *", mv, "+ (1|subject_id)"))
  mm <- lmer(f, d); cf <- summary(mm)$coefficients; k <- paste0("trt:", mv)
  tibble(modifier = mv, effect_mod0 = cf["trt", 1], effect_mod1 = cf["trt", 1] + cf[k, 1],
         interaction = cf[k, 1], p_int = 2 * pnorm(-abs(cf[k, 3])), n = n_distinct(d$subject_id))
})
print(hte |> mutate(across(where(is.numeric), ~ round(.x, 3))))
save_tab(hte, "15_hte_composite")

###############################################################################
# 16. REPRESENTATIVENESS: consented-not-randomised vs randomised
###############################################################################
section("16. Consented but not randomised vs randomised")
nonr <- fb |> filter(month == 0, is.na(arm), !is.na(age), age > 0)
rep_tab <- bind_rows(base |> mutate(group = "Randomised"), nonr |> mutate(group = "Not randomised")) |>
  group_by(group) |>
  summarise(n = n(), age = mean(age, na.rm = TRUE), female = 100 * mean(gender == 2, na.rm = TRUE),
            pa_good = 100 * mean(physical_activity >= 3, na.rm = TRUE),
            overall_good = 100 * mean(overall >= 3, na.rm = TRUE),
            wearable = 100 * mean(device_activity_yn, na.rm = TRUE),
            stress = mean(stress_level, na.rm = TRUE), .groups = "drop")
print(rep_tab); save_tab(rep_tab, "16_representativeness")

###############################################################################
# 17. FREE TEXT VOLUME (no content exported)
###############################################################################
section("17. Free-text volume")
ft <- text_len |> filter(!is.na(study_arm)) |>
  pivot_longer(any_of(c("goals_base", "goals_followup", "notes")), names_to = "field", values_to = "nchar") |>
  filter(nchar > 0) |> group_by(field, month) |>
  summarise(n_responses = n(), median_chars = median(nchar), .groups = "drop")
print(ft, n = Inf); save_tab(ft, "17_free_text_volume")

section("Done")
cat("Tables:", file.path(out_dir, "tables"), "\nFigures:", file.path(out_dir, "figs"), "\n")
