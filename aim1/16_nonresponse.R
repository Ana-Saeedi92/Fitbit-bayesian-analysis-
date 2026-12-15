# =============================================================================
# 16_nonresponse.R  -  Who did not answer at 12 months? (reviewer comment on missingness)
#
# Produces, in aim1_output/revision/:
#   R6a_denominators.csv        participants answering each PA item, by month and arm
#   R6b_nonresponse_table.csv   baseline characteristics of 12-month responders vs
#                               non-responders, by arm (proposed Table S17)
#   R6c_nonresponse_models.csv  logistic models for 12-month nonresponse:
#                               (A) arm + baseline characteristics + baseline PA
#                               (B) model A + arm-by-characteristic interactions (LR test)
#                               (C) among 9-month responders: arm + 9-month PA items + covariates
#   R6d_missing_baseline.csv    participants missing the baseline value of each PA item
#
# Run: paste as a new chunk at the end of the Rmd (or source it with the working
# directory set to the folder that contains aim1_output/). Needs only files the
# Rmd already saved; nothing is refitted except small logistic regressions.
# =============================================================================
library(tidyverse)

out_dir <- "aim1_output"
rev_dir <- file.path(out_dir, "revision")
dir.create(rev_dir, showWarnings = FALSE, recursive = TRUE)

model_covars <- readRDS(file.path(out_dir, "model_covars.rds"))
item_long_z  <- readRDS(file.path(out_dir, "item_long_z.rds"))

il <- item_long_z %>% mutate(subject_id = as.character(subject_id))
arm <- il %>% distinct(subject_id, study_arm) %>%
  mutate(arm = factor(if_else(study_arm == 1, "Intervention", "Control"), c("Intervention", "Control")))
stopifnot(nrow(arm) == 603)

pa_items <- c(physical_activity = "Self-rated PA level", exercise_days = "Exercise frequency")

# ---- R6a: item-specific denominators ----------------------------------------
den <- il %>% filter(item %in% names(pa_items), !is.na(y)) %>%
  distinct(subject_id, item, study_month) %>%
  left_join(arm, by = "subject_id") %>%
  count(item, study_month, arm) %>%
  mutate(item = pa_items[as.character(item)]) %>%
  pivot_wider(names_from = arm, values_from = n) %>%
  mutate(Total = Intervention + Control) %>% arrange(item, study_month)
print(den, n = Inf)
write_csv(den, file.path(rev_dir, "R6a_denominators.csv"))

# ---- R6d: missing baseline outcome ------------------------------------------
miss_bl <- arm %>%
  crossing(item = names(pa_items)) %>%
  left_join(il %>% filter(study_month == 0) %>% select(subject_id, item, y) %>%
              mutate(item = as.character(item)), by = c("subject_id", "item")) %>%
  group_by(item = pa_items[item]) %>%
  summarise(missing_baseline = sum(is.na(y)),
            ids = paste(subject_id[is.na(y)], collapse = "; "), .groups = "drop")
print(miss_bl)
write_csv(miss_bl %>% select(-ids), file.path(rev_dir, "R6d_missing_baseline.csv"))
# (ids printed to the console only, so they are not saved to a shared file)

# ---- analysis data: one row per randomized participant -----------------------
answered <- function(m) il %>% filter(study_month == m, !is.na(y)) %>% distinct(subject_id) %>% pull()
bl_items <- il %>% filter(study_month == 0, item %in% names(pa_items)) %>%
  select(subject_id, item, y) %>% mutate(item = paste0("bl_", item)) %>%
  pivot_wider(names_from = item, values_from = y)
bl_comp <- il %>% filter(study_month == 0) %>% group_by(subject_id) %>%
  summarise(bl_overall = if (sum(!is.na(z)) >= 7) mean(z, na.rm = TRUE) else NA_real_, .groups = "drop")
m9_items <- il %>% filter(study_month == 9, item %in% names(pa_items)) %>%
  select(subject_id, item, y) %>% mutate(item = paste0("m9_", item)) %>%
  pivot_wider(names_from = item, values_from = y)
n_prev <- il %>% filter(study_month %in% c(3, 6, 9), !is.na(y)) %>%
  distinct(subject_id, study_month) %>% count(subject_id, name = "n_prev_fu")

d <- arm %>%
  left_join(model_covars %>% mutate(subject_id = as.character(subject_id)), by = "subject_id") %>%
  left_join(bl_items, by = "subject_id") %>% left_join(bl_comp, by = "subject_id") %>%
  left_join(m9_items, by = "subject_id") %>% left_join(n_prev, by = "subject_id") %>%
  mutate(nonresp12 = as.integer(!subject_id %in% answered(12)),
         n_prev_fu = replace_na(n_prev_fu, 0L),
         white     = as.integer(race_table == "White"),
         hispanic  = as.integer(ethnicity_f == "Hispanic"),
         female    = as.integer(gender_f == "Female"),
         intervention = as.integer(arm == "Intervention"))
cat("\n12-month nonresponse by arm:\n"); print(d %>% count(arm, nonresp12))

# ---- R6b: descriptive table, responders vs non-responders by arm --------------
mean_sd <- function(x) sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
mean_sd2 <- function(x) sprintf("%.2f (%.2f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
pct <- function(x) sprintf("%d (%.1f)", sum(x == 1, na.rm = TRUE), 100 * mean(x == 1, na.rm = TRUE))
tab <- d %>%
  mutate(group = paste0(arm, ", ", if_else(nonresp12 == 1, "did not respond", "responded"))) %>%
  group_by(group) %>%
  summarise(n = as.character(n()),
            `Age, years, mean (SD)` = mean_sd(age),
            `Female, n (%)` = pct(female),
            `White, n (%)` = pct(white),
            `Hispanic, n (%)` = pct(hispanic),
            `BMI, kg/m2, mean (SD)` = mean_sd(bmi_bl),
            `Waist circumference, cm, mean (SD)` = mean_sd(waist_cm),
            `Baseline self-rated PA level (1-4), mean (SD)` = mean_sd2(bl_physical_activity),
            `Baseline exercise frequency (0-3), mean (SD)` = mean_sd2(bl_exercise_days),
            `Baseline overall composite, mean (SD)` = mean_sd2(bl_overall),
            `Follow-up surveys answered at 3-9 months, mean (SD)` = mean_sd2(n_prev_fu),
            .groups = "drop") %>%
  pivot_longer(-group, names_to = "Characteristic") %>%
  pivot_wider(names_from = group, values_from = value)
tab <- tab %>% select(Characteristic, starts_with("Intervention, responded"), starts_with("Intervention, did not"),
                      starts_with("Control, responded"), starts_with("Control, did not"))
print(tab, width = Inf)
write_csv(tab, file.path(rev_dir, "R6b_nonresponse_table.csv"))

# ---- R6c: logistic models for 12-month nonresponse ---------------------------
or_tab <- function(fit, model) {
  cf <- summary(fit)$coefficients; ci <- suppressMessages(confint.default(fit))
  tibble(model = model, term = rownames(cf), OR = exp(cf[, 1]),
         lo = exp(ci[, 1]), hi = exp(ci[, 2]), p = cf[, 4]) %>% filter(term != "(Intercept)")
}
dA <- d %>% filter(!is.na(bl_physical_activity), !is.na(bl_exercise_days))
fA <- glm(nonresp12 ~ intervention + age_c + female + white + hispanic + bmi_bl_c + waist_cm_c +
            anthro_miss + bl_physical_activity + bl_exercise_days, family = binomial, data = dA)
# (B) do the predictors of nonresponse differ by arm?
fB <- update(fA, . ~ . + intervention:(age_c + female + white + hispanic + bmi_bl_c + waist_cm_c +
                                         bl_physical_activity + bl_exercise_days))
lrB <- anova(fA, fB, test = "LRT")
# (C) previous outcomes: 12-month nonresponse among participants who answered at 9 months
dC <- d %>% filter(!is.na(m9_physical_activity), !is.na(m9_exercise_days),
                   !is.na(bl_physical_activity), !is.na(bl_exercise_days))
fC <- glm(nonresp12 ~ intervention + age_c + female + white + hispanic + bmi_bl_c + waist_cm_c +
            anthro_miss + bl_physical_activity + bl_exercise_days + m9_physical_activity + m9_exercise_days,
          family = binomial, data = dC)

res <- bind_rows(
  or_tab(fA, paste0("A: all randomized with baseline PA items (n = ", nobs(fA), ", nonresponders = ", sum(dA$nonresp12), ")")),
  or_tab(fC, paste0("C: 9-month responders (n = ", nobs(fC), ", nonresponders = ", sum(dC$nonresp12), ")")),
  tibble(model = "B: arm-by-characteristic interactions (likelihood-ratio test)",
         term = paste0("chi2 = ", round(lrB$Deviance[2], 2), ", df = ", lrB$Df[2]),
         OR = NA, lo = NA, hi = NA, p = lrB$`Pr(>Chi)`[2]))
term_lab <- c(intervention = "Intervention arm", age_c = "Age (per 10 years)", female = "Female",
              white = "White", hispanic = "Hispanic", bmi_bl_c = "BMI (per 5 kg/m2)",
              waist_cm_c = "Waist circumference (per 10 cm)", anthro_miss = "BMI/waist missing",
              bl_physical_activity = "Baseline self-rated PA level (per category)",
              bl_exercise_days = "Baseline exercise frequency (per category)",
              m9_physical_activity = "9-month self-rated PA level (per category)",
              m9_exercise_days = "9-month exercise frequency (per category)")
res <- res %>% mutate(term = coalesce(term_lab[term], term),
                      across(c(OR, lo, hi), ~ round(.x, 2)), p = signif(p, 2))
print(res, n = Inf, width = Inf)
write_csv(res, file.path(rev_dir, "R6c_nonresponse_models.csv"))
cat("\nSaved R6a-R6d to", rev_dir, "\n")
