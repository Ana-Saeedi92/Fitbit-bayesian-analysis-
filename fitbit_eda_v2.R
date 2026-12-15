###############################################################################
# Fitbit Care Study — EDA v2: independent, assumption-light pass over ALL files
#
# Usage:
#   Rscript fitbit_eda_v2.R <fitbit.sas7bdat> <fhs_risk.sas7bdat> \
#                           <aim1_long_clean.sas7bdat> <data_dictionary_raw.xlsx> [out_dir]
#
# Privacy: names, e-mail, DOB are dropped on read. Free text is used only for
# keyword counts inside R; no free-text content is written to disk.
#
# Conventions (CONFIRM with the REDCap codebook — the export has no value labels):
#   study_arm 1 = intervention (n=300), 2 = control (n=303)
#   month-12 weight/height/waist are in lb/in (labels say kg/cm)
#   effect sizes are reported on scale-free metrics (odds ratios from
#   proportional-odds models; raw units for biomarkers) to avoid ceiling-driven
#   distortions from SD-standardisation.
###############################################################################

suppressPackageStartupMessages({
  library(haven); library(readxl); library(dplyr); library(tidyr); library(purrr)
  library(readr); library(stringr); library(ggplot2); library(forcats)
  library(ordinal); library(lme4); library(quantreg)
})

a <- commandArgs(trailingOnly = TRUE)
p_fitbit <- if (length(a) >= 1) a[1] else "fitbit.sas7bdat"
p_risk   <- if (length(a) >= 2) a[2] else "fhs_risk.sas7bdat"
p_long   <- if (length(a) >= 3) a[3] else "aim1_long_clean.sas7bdat"
p_dict   <- if (length(a) >= 4) a[4] else "data_dictionary_raw.xlsx"
out      <- if (length(a) >= 5) a[5] else "eda_v2_output"
dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "figs"), recursive = TRUE, showWarnings = FALSE)
tab <- function(x, nm) write_csv(x, file.path(out, "tables", paste0(nm, ".csv")))
fig <- function(p, nm, w = 9, h = 6) ggsave(file.path(out, "figs", paste0(nm, ".png")), p, width = w, height = h, dpi = 150)
hdr <- function(s) cat("\n", strrep("=", 78), "\n", s, "\n", strrep("=", 78), "\n", sep = "")
rnd <- function(df, k = 3) mutate(df, across(where(is.numeric), ~ round(.x, k)))
theme_set(theme_minimal(base_size = 11))
arm_cols <- c(Intervention = "#1b6ca8", Control = "#d1495b")
options(width = 200, dplyr.summarise.inform = FALSE)

###############################################################################
# 0. READ ALL FILES
###############################################################################
hdr("0. Inventory of all files")
raw <- read_sas(p_fitbit) |> zap_labels() |> zap_formats()
free_text <- raw |> transmute(subject_id = as.character(subject_id), redcap_event_name,
                              notes = coalesce(notes, ""), goals_followup = coalesce(goals_followup, ""),
                              goals_base = coalesce(goals_base, ""))
fb <- raw |> select(-any_of(c("consent_name", "first_name", "last_name", "email", "dob")),
                    -matches("_oth$"), -any_of(c("notes", "goals_followup", "goals_base")))
rm(raw); invisible(gc())
risk <- read_sas(p_risk) |> zap_labels() |> zap_formats()
lng  <- read_sas(p_long) |> zap_labels() |> zap_formats()
dict <- read_excel(p_dict)

inv <- tibble(file = c("fitbit (REDCap)", "fhs_risk", "aim1_long_clean", "data_dictionary"),
              rows = c(nrow(fb), nrow(risk), nrow(lng), nrow(dict)),
              cols = c(ncol(fb), ncol(risk), ncol(lng), ncol(dict)))
print(inv)
cat("Dictionary describes dataset:", unique(dict$MEMNAME), "with NOBS =", unique(dict$NOBS),
    "and", nrow(dict), "variables\n")
dict_only <- setdiff(tolower(dict$NAME), tolower(c(names(fb), names(risk), names(lng))))
cat("Variables in the dictionary but in none of the supplied files (", length(dict_only), "):\n",
    paste(dict_only, collapse = ", "), "\n")

wave <- c(baseline_arm_1 = 0, `3_months_arm_1` = 3, `6_months_arm_1` = 6, `9_months_arm_1` = 9, `12_months_arm_1` = 12)
fb <- fb |> mutate(subject_id = as.character(subject_id), month = unname(wave[redcap_event_name]))
armtab <- fb |> filter(month == 0, !is.na(study_arm)) |> transmute(subject_id, study_arm)
fb <- fb |> select(-study_arm) |> left_join(armtab, by = "subject_id") |>
  mutate(arm = factor(ifelse(study_arm == 1, "Intervention", "Control"), c("Intervention", "Control")),
         trt = as.integer(study_arm == 1))
R  <- fb |> filter(!is.na(study_arm))           # randomised, all waves
B  <- R |> filter(month == 0)                   # randomised, baseline
risk <- risk |> mutate(subject_id = as.character(as.integer(subject_id)), trt = as.integer(study_arm == 1),
                       arm = factor(ifelse(trt == 1, "Intervention", "Control"), c("Intervention", "Control")),
                       female = as.integer(gender == 2))
lng <- lng |> mutate(subject_id = as.character(as.integer(subject_id)))

# full variable-level missingness table (randomised participants, by wave)
miss_all <- R |> group_by(month) |>
  summarise(across(everything(), ~ mean(is.na(.x) | (is.character(.x) & .x == "")))) |>
  pivot_longer(-month, names_to = "variable", values_to = "prop_missing")
tab(miss_all, "00_missing_by_variable_wave")

###############################################################################
# 1. CROSS-FILE INTEGRITY
###############################################################################
hdr("1. Cross-file integrity")
chk <- lng |> select(subject_id, month = study_month, physical_activity, exercise_days, exercise_intensity) |>
  inner_join(R |> select(subject_id, month, pa2 = physical_activity, ed2 = exercise_days, ei2 = exercise_intensity),
             by = c("subject_id", "month"))
cat("aim1_long_clean rows matched to REDCap:", nrow(chk), "of", nrow(lng),
    "| PA item disagreements:", sum(chk$physical_activity != chk$pa2, na.rm = TRUE),
    "| exercise_days:", sum(chk$exercise_days != chk$ed2, na.rm = TRUE),
    "| intensity:", sum(chk$exercise_intensity != chk$ei2, na.rm = TRUE), "\n")
arm_ck <- risk |> select(subject_id, arm_r = study_arm, age_r = age, gender_r = gender) |>
  inner_join(B |> select(subject_id, study_arm, age, gender), by = "subject_id")
cat("Risk vs REDCap: arm mismatches", sum(arm_ck$arm_r != arm_ck$study_arm),
    "| age mismatches", sum(arm_ck$age_r != arm_ck$age, na.rm = TRUE),
    "| gender mismatches", sum(arm_ck$gender_r != arm_ck$gender, na.rm = TRUE), "\n")
cat("Duplicate employee_id in risk file:", sum(duplicated(risk$employee_id)), "\n")
sm <- risk |> select(subject_id, smoke_bl) |> inner_join(B |> select(subject_id, smoking), by = "subject_id")
cat("smoke_bl (risk) vs survey smoking>0 agreement:\n"); print(table(risk = sm$smoke_bl, survey_any = sm$smoking > 0, useNA = "ifany"))
cat("Unit check, month-12 anthropometrics (should be lb/in):\n")
print(risk |> summarise(across(c(weight_bl, weight_12, height_bl, height_12, waist_bl, waist_12),
                                ~ round(median(.x, na.rm = TRUE), 1))))
cat("Survey completion flags at follow-up (survey_complete: 2=complete, 0=incomplete):\n")
print(table(R$month, R$survey_complete, useNA = "ifany"))

###############################################################################
# 2. FLOW, RETENTION, TIMING
###############################################################################
hdr("2. Participant flow, retention and timing")
b_all <- fb |> filter(month == 0)
flow <- tibble(step = c("Baseline records", "Insurance eligible (=1)", "Consented (=1)",
                        "Eligibility=1", "Attended entry screening", "Randomised",
                        "Attended exit screening", "Withdrawn"),
               n = c(nrow(b_all), sum(b_all$insurance == 1, na.rm = TRUE), sum(b_all$consent == 1, na.rm = TRUE),
                     sum(b_all$eligibility == 1, na.rm = TRUE), sum(b_all$attended == 1, na.rm = TRUE),
                     nrow(B), sum(B$attended_12m == 1, na.rm = TRUE), sum(B$withdrawn == 1, na.rm = TRUE)))
print(flow); tab(flow, "02_flow")

ts <- R |> mutate(t = suppressWarnings(as.POSIXct(survey_timestamp, format = "%Y-%m-%d %H:%M:%S", tz = "UTC"))) |> select(subject_id, arm, month, t, physical_activity)
t0 <- ts |> filter(month == 0) |> select(subject_id, t0 = t)
timing <- ts |> filter(month > 0, !is.na(t)) |> left_join(t0, by = "subject_id") |>
  mutate(days = as.numeric(difftime(t, t0, units = "days")))
tt <- timing |> group_by(month, arm) |> summarise(n = n(), median_days = median(days, na.rm = TRUE),
                                                  p10 = quantile(days, .1, na.rm = TRUE), p90 = quantile(days, .9, na.rm = TRUE))
print(rnd(tt, 0)); tab(tt, "02_timing_days_from_baseline")

ret <- R |> group_by(arm, month) |> summarise(responded = sum(!is.na(physical_activity))) |>
  mutate(pct = round(100 * responded / ifelse(arm == "Intervention", 300, 303), 1))
print(ret |> pivot_wider(id_cols = month, names_from = arm, values_from = pct))

###############################################################################
# 3. ITEM CATALOGUE & DISTRIBUTIONS
###############################################################################
hdr("3. Survey item catalogue")
meta <- tribble(
  ~var, ~domain, ~kind, ~hib,
  "overall", "General", "status", TRUE,
  "improve_health_motivation", "General", "attitude", TRUE,
  "improve_health_confidence", "General", "attitude", TRUE,
  "physical_activity", "Activity", "behavior", TRUE,
  "exercise_days", "Activity", "behavior", TRUE,
  "exercise_intensity", "Activity", "behavior", TRUE,
  "physical_activity_motivation", "Activity", "attitude", TRUE,
  "physical_activity_confidence", "Activity", "attitude", TRUE,
  "eating_habits", "Diet", "behavior", TRUE,
  "eating_habits_fruits", "Diet", "behavior", TRUE,
  "eating_habits_grains", "Diet", "behavior", TRUE,
  "eating_habits_drinks", "Diet", "behavior", FALSE,
  "eating_habits_motivation", "Diet", "attitude", TRUE,
  "eating_habits_confidence", "Diet", "attitude", TRUE,
  "sleep_quality", "Sleep", "behavior", TRUE,
  "sleep_habits", "Sleep", "behavior", TRUE,
  "sleep_rested", "Sleep", "behavior", TRUE,
  "sleep_enough", "Sleep", "behavior", TRUE,
  "sleep_wake", "Sleep", "behavior", FALSE,
  "sleep_habits_motivation", "Sleep", "attitude", TRUE,
  "sleep_habits_confidence", "Sleep", "attitude", TRUE,
  "mindful_skills", "Mind", "behavior", TRUE,
  "mindful_resilience", "Mind", "behavior", TRUE,
  "stress_level", "Mind", "status", NA,
  "mindfulness_motivation", "Mind", "attitude", TRUE,
  "mindfulness_confidence", "Mind", "attitude", TRUE,
  "week_drinks", "Substance", "behavior", FALSE,
  "smoking", "Substance", "behavior", FALSE)
tools <- c("device_activity_yn", "device_exercise_yn", "nutrition_app_yn", "eating_plan_yn",
           "device_sleep_yn", "device_mindfulness_yn")

L <- R |> select(subject_id, arm, trt, month, all_of(meta$var)) |>
  pivot_longer(all_of(meta$var), names_to = "var", values_to = "y") |> left_join(meta, by = "var") |>
  filter(!is.na(y))
cat_tab <- L |> group_by(var, kind) |>
  summarise(levels = paste(sort(unique(y)), collapse = ","),
            bl_top = round(100 * mean(y[month == 0] == max(y)), 1),
            bl_bottom = round(100 * mean(y[month == 0] == min(y)), 1),
            m12_top = round(100 * mean(y[month == 12] == max(y)), 1),
            bl_sd = round(sd(y[month == 0]), 2), m12_sd = round(sd(y[month == 12]), 2)) |>
  arrange(desc(bl_top))
print(cat_tab, n = Inf); tab(cat_tab, "03_item_catalogue")

dist <- L |> count(var, arm, month, y) |> group_by(var, arm, month) |> mutate(p = n / sum(n))
tab(dist, "03_item_distributions_full")

###############################################################################
# 4. TREATMENT-EFFECT SCREEN ON A SCALE-FREE METRIC
#    Proportional-odds model per item x wave: y_t ~ trt + baseline (linear)
###############################################################################
hdr("4. Effect screen: ordinal OR by item and wave (baseline-adjusted)")
W <- L |> select(subject_id, trt, month, var, y) |>
  pivot_wider(names_from = month, values_from = y, names_prefix = "m")
po_fit <- function(v, mo) {
  d <- W |> filter(var == v) |> transmute(trt, y0 = m0, yt = .data[[paste0("m", mo)]]) |> filter(!is.na(y0), !is.na(yt))
  hib <- meta$hib[meta$var == v]; if (!is.na(hib) && !hib) d <- d |> mutate(y0 = -y0, yt = -yt)
  m <- tryCatch(clm(factor(yt, ordered = TRUE) ~ trt + y0, data = d), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  s <- coef(summary(m))["trt", ]
  tibble(var = v, month = mo, n = nrow(d), log_or = s[1], se = s[2], p = s[4])
}
eff <- crossing(var = meta$var, mo = c(3, 6, 9, 12)) |> pmap_dfr(~ po_fit(..1, ..2)) |>
  left_join(meta, by = "var") |>
  mutate(OR = exp(log_or), lo = exp(log_or - 1.96 * se), hi = exp(log_or + 1.96 * se),
         q_fdr = p.adjust(p, "BH"))
tab(eff, "04_effect_screen_ordinal")
cat("Month-12 effects (OR>1 favours intervention; stress_level direction unconfirmed):\n")
print(eff |> filter(month == 12) |> arrange(p) |> select(domain, var, kind, n, OR, lo, hi, p, q_fdr) |> rnd(), n = Inf)
cat("\nItems with FDR q<0.05 at any wave:\n")
print(eff |> filter(q_fdr < .05) |> select(var, month, OR, p, q_fdr) |> rnd() |> arrange(var, month), n = Inf)
p <- ggplot(eff, aes(factor(month), fct_rev(var), fill = log(OR))) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f%s", OR, ifelse(q_fdr < .05, "**", ifelse(p < .05, "*", "")))), size = 3) +
  scale_fill_gradient2(low = "#d1495b", mid = "white", high = "#1b6ca8") +
  facet_grid(domain ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Month", y = NULL, fill = "log OR", title = "Ordinal OR, intervention vs control, baseline-adjusted",
       subtitle = "* p<.05   ** FDR q<.05 (all 112 tests)") + theme(strip.text.y = element_text(angle = 0))
fig(p, "04_effect_screen_heatmap", 9, 11)

# binary tool use by wave
tool_eff <- crossing(v = tools, mo = c(3, 6, 9, 12)) |> pmap_dfr(function(v, mo) {
  d <- R |> filter(month %in% c(0, mo)) |> select(subject_id, trt, month, y = all_of(v)) |>
    pivot_wider(names_from = month, values_from = y, names_prefix = "m") |>
    rename(y0 = m0, yt = !!paste0("m", mo)) |> filter(!is.na(y0), !is.na(yt))
  tibble(tool = v, month = mo, pct_I = 100 * mean(d$yt[d$trt == 1]), pct_C = 100 * mean(d$yt[d$trt == 0]))
})
print(rnd(tool_eff, 1) |> filter(month %in% c(3, 12)))
tab(tool_eff, "04_tool_use")

###############################################################################
# 5. BIOMARKERS: means, clinically meaningful change, distributional effects
###############################################################################
hdr("5. Biomarkers")
risk <- risk |> mutate(
  wt_pct = 100 * (weight_12 - weight_bl) / weight_bl,
  waist_chg_cm = 2.54 * (waist_12 - waist_bl),
  loss3 = as.integer(wt_pct <= -3), loss5 = as.integer(wt_pct <= -5), gain3 = as.integer(wt_pct >= 3),
  waist_loss5cm = as.integer(waist_chg_cm <= -5))
bm <- c("weight", "bmi", "waist", "sys", "dia", "tc", "ldl", "hdl", "tc_hdl", "a1c")
anc <- map_dfr(bm, function(b) {
  d <- risk |> transmute(trt, age, female, race, y0 = .data[[paste0(b, "_bl")]], y1 = .data[[paste0(b, "_12")]]) |> na.omit()
  m <- lm(y1 ~ trt + y0 + age + female + race, d); ci <- confint(m)["trt", ]
  tibble(marker = b, n = nrow(d), diff = coef(m)["trt"], lo = ci[1], hi = ci[2], p = summary(m)$coef["trt", 4])
})
cat("ANCOVA (raw units; weight & waist in lb / in):\n"); print(rnd(anc))
tab(anc, "05_biomarker_ancova")

cm <- risk |> filter(!is.na(wt_pct)) |> group_by(arm) |>
  summarise(n = n(), loss3 = mean(loss3), loss5 = mean(loss5), gain3 = mean(gain3),
            waist_loss5cm = mean(waist_loss5cm, na.rm = TRUE), median_wt_pct = median(wt_pct))
print(rnd(cm)); tab(cm, "05_clinically_meaningful_change")
for (v in c("loss3", "loss5", "gain3", "waist_loss5cm")) {
  m <- glm(as.formula(paste(v, "~ trt + age + female + bmi_bl")), binomial, risk)
  cat(sprintf("  %-14s adjusted OR = %.2f (p=%.3f)\n", v, exp(coef(m)["trt"]), summary(m)$coef["trt", 4]))
}
cat("\nQuantile treatment effects on % weight change and waist change (cm):\n")
qte <- map_dfr(c("wt_pct", "waist_chg_cm"), function(v) map_dfr(c(.1, .25, .5, .75, .9), function(tau) {
  d <- risk |> filter(!is.na(.data[[v]]))
  f <- as.formula(paste(v, "~ trt"))
  s <- summary(rq(f, tau = tau, data = d), se = "boot", R = 300)$coefficients
  tibble(outcome = v, tau = tau, effect = s["trt", 1], se = s["trt", 2])
}))
print(rnd(qte)); tab(qte, "05_quantile_effects")

# clinical category transitions
cat_tr <- risk |> transmute(arm,
  bp_bl = ifelse(sys_bl >= 130 | dia_bl >= 80, "elevated", "normal"),
  bp_12 = ifelse(sys_12 >= 130 | dia_12 >= 80, "elevated", "normal"),
  a1c_bl = cut(a1c_bl, c(0, 5.65, 6.45, 99), c("normal", "prediab", "diab")),
  a1c_12 = cut(a1c_12, c(0, 5.65, 6.45, 99), c("normal", "prediab", "diab")))
cat("\nBP category transitions:\n"); print(with(na.omit(cat_tr), table(arm, paste(bp_bl, "->", bp_12))))
cat("A1c category transitions:\n"); print(with(na.omit(cat_tr), table(arm, paste(a1c_bl, "->", a1c_12))))
dx <- risk |> group_by(arm) |> summarise(across(c(hyperten_bl, hyperten_12, diabetes_bl, diabetes_12, smoke_bl, smoke_12, heart_bl, heart_12),
                                               ~ round(100 * mean(.x, na.rm = TRUE), 1)))
print(dx)

###############################################################################
# 6. HETEROGENEITY SCREEN (all plausible baseline modifiers, FDR-controlled)
###############################################################################
hdr("6. Heterogeneity screen")
beh <- meta |> filter(kind == "behavior", !is.na(hib)) |> pull(var)
psd <- L |> filter(var %in% beh) |> group_by(var) |> summarise(mu0 = mean(y[month == 0]), s = sd(y))
comp <- L |> filter(var %in% beh) |> left_join(psd, by = "var") |>
  left_join(meta |> select(var, hib2 = hib), by = "var") |>
  mutate(z = (y - mu0) / s * ifelse(hib2, 1, -1)) |>
  group_by(subject_id, trt, month) |> summarise(score = mean(z), k = n(), .groups = "drop") |> filter(k >= 8)
c0 <- comp |> filter(month == 0) |> select(subject_id, score0 = score)
mods <- B |> transmute(subject_id,
  age_ge45 = as.integer(age >= 45), female = as.integer(gender == 2),
  hispanic = ifelse(ethnicity == 88, NA, ethnicity),
  nonday_shift = ifelse(shift == 99, NA, as.integer(shift %in% 2:3)), hours_ge40 = as.integer(hours >= 40),
  high_stress = as.integer(stress_level >= 4), fair_poor_health = as.integer(overall <= 2),
  wearable_bl = device_activity_yn, any_app_bl = as.integer((nutrition_app_yn + device_sleep_yn + device_mindfulness_yn + device_exercise_yn) > 0),
  low_activity = as.integer(physical_activity <= 2), poor_sleep = as.integer(sleep_quality <= 2),
  top_motivation = as.integer(improve_health_motivation == 5), any_condition = as.integer(conditions___0 == 0)) |>
  left_join(risk |> transmute(subject_id, white = race, obese = as.integer(bmi_bl >= 30),
                              elevated_bp = as.integer(sys_bl >= 130 | dia_bl >= 80), prediab_plus = as.integer(a1c_bl >= 5.7),
                              hypertension_dx = hyperten_bl), by = "subject_id") |>
  left_join(c0, by = "subject_id") |> mutate(low_composite = as.integer(score0 < median(score0, na.rm = TRUE)))
modnames <- setdiff(names(mods), c("subject_id", "score0"))
cd <- comp |> filter(month > 0) |> inner_join(mods, by = "subject_id") |> mutate(m = factor(month))
hte <- map_dfr(modnames, function(mv) {
  d <- cd |> filter(!is.na(.data[[mv]]), !is.na(score0))
  prev <- mean(mods[[mv]], na.rm = TRUE)
  mm <- lmer(as.formula(paste("score ~ m + score0 + trt *", mv, "+ (1|subject_id)")), d)
  cf <- coef(summary(mm)); k <- paste0("trt:", mv)
  # weight % change modification
  dw <- risk |> select(subject_id, trt, wt_pct) |> inner_join(mods |> select(subject_id, all_of(mv)), by = "subject_id") |> na.omit()
  mw <- lm(as.formula(paste("wt_pct ~ trt *", mv)), dw); cw <- coef(summary(mw))
  tibble(modifier = mv, prevalence = prev,
         behav_eff_0 = cf["trt", 1], behav_eff_1 = cf["trt", 1] + cf[k, 1], behav_p_int = 2 * pnorm(-abs(cf[k, 3])),
         wt_eff_0 = cw["trt", 1], wt_eff_1 = cw["trt", 1] + cw[k, 1], wt_p_int = cw[k, 4])
}) |> mutate(behav_q = p.adjust(behav_p_int, "BH"), wt_q = p.adjust(wt_p_int, "BH")) |> arrange(behav_p_int)
cat("Behaviour composite (months 3-12, SD units) and % weight change, by modifier:\n")
print(rnd(hte), n = Inf); tab(hte, "06_heterogeneity_screen")

###############################################################################
# 7. MISSINGNESS MECHANISM
###############################################################################
hdr("7. Who is missing at month 12?")
md <- B |> transmute(subject_id, trt, age, female = as.integer(gender == 2), stress_level, overall,
                     physical_activity, device_activity_yn, nonday = as.integer(shift %in% 2:3)) |>
  left_join(R |> filter(month == 12) |> transmute(subject_id, resp12 = !is.na(physical_activity)), by = "subject_id") |>
  left_join(risk |> transmute(subject_id, bio12 = !is.na(a1c_12), bmi_bl), by = "subject_id") |>
  mutate(miss_survey = as.integer(is.na(resp12) | !resp12), miss_bio = as.integer(!bio12))
for (o in c("miss_survey", "miss_bio")) {
  m <- glm(as.formula(paste(o, "~ trt + scale(age) + female + stress_level + overall + physical_activity + device_activity_yn + nonday + scale(bmi_bl)")), binomial, md)
  cat("\n", o, "\n"); print(rnd(broom::tidy(m, exponentiate = TRUE) |> select(term, estimate, p.value)))
}
# outcome trajectory before dropout (do dropouts look different at last observed wave?)
last_obs <- comp |> group_by(subject_id) |> filter(month == max(month)) |> ungroup() |>
  left_join(md |> select(subject_id, miss_survey), by = "subject_id")
cat("\nBehaviour composite at month 3, completers vs month-12 non-responders:\n")
print(comp |> filter(month == 3) |> left_join(md |> select(subject_id, miss_survey), by = "subject_id") |>
        group_by(trt, miss_survey) |> summarise(n = n(), mean = mean(score)) |> rnd())

###############################################################################
# 8. INTERVENTION ARM: perceived value and uptake (non-randomised)
###############################################################################
hdr("8. Intervention arm: perceived value and component uptake")
hv <- c(fitbit_device_help_health = "device", fitbit_premium_help_health = "premium", firbit_coaching_help_health = "coaching")
hp <- R |> filter(trt == 1) |> select(subject_id, month, all_of(names(hv))) |>
  pivot_longer(all_of(names(hv)), names_to = "comp", values_to = "r") |> filter(!is.na(r)) |>
  mutate(comp = hv[comp])
print(hp |> group_by(comp, month) |> summarise(n = n(), agree = 100 * mean(r >= 4)) |> rnd(1) |>
        pivot_wider(id_cols = comp, names_from = month, values_from = agree))
# does month-3 perceived value of each component track later behaviour change? (associational)
hv3 <- hp |> filter(month == 3) |> select(subject_id, comp, r) |> pivot_wider(names_from = comp, values_from = r)
assoc <- comp |> filter(month == 12, trt == 1) |> left_join(c0, by = "subject_id") |> inner_join(hv3, by = "subject_id")
m <- lm(score ~ score0 + device + premium + coaching, assoc)
cat("\nMonth-12 behaviour composite ~ month-3 helpfulness (intervention arm only):\n"); print(rnd(broom::tidy(m)))

###############################################################################
# 9. FREE TEXT (keyword counts only — no content exported)
###############################################################################
hdr("9. Free-text themes (share of non-empty responses mentioning term)")
kw <- c(covid = "covid|pandemic|corona|quarantin|vaccin", work = "\\bwork|shift|job|hours|staff",
        stress = "stress|anxi|overwhelm|burn", time = "\\btime\\b|busy", injury = "injur|surgery|pain|knee|back|sick|ill\\b",
        family = "kid|child|family|caregiv|parent", weather = "weather|winter|cold|snow|summer",
        device = "fitbit|device|watch|tracker|app", coach = "coach", weight = "weight|pound|lbs")
ft <- free_text |> mutate(month = unname(wave[redcap_event_name])) |>
  inner_join(armtab, by = "subject_id") |> filter(month > 0) |>
  mutate(txt = tolower(paste(notes, goals_followup))) |> filter(nchar(trimws(txt)) > 0)
ft_tab <- map_dfr(names(kw), function(k) ft |> group_by(study_arm) |>
                    summarise(term = k, pct = 100 * mean(str_detect(txt, kw[[k]])), n = n()))
print(ft_tab |> mutate(arm = ifelse(study_arm == 1, "I", "C")) |> select(term, arm, pct) |>
        pivot_wider(names_from = arm, values_from = pct) |> rnd(1))
ft_m <- map_dfr(names(kw), function(k) ft |> group_by(month) |> summarise(term = k, pct = 100 * mean(str_detect(txt, kw[[k]]))))
tab(ft_m, "09_free_text_terms_by_wave"); tab(ft_tab, "09_free_text_terms_by_arm")

###############################################################################
# 10. BEHAVIOUR COMPOSITE TRAJECTORY FIGURE
###############################################################################
ct <- comp |> group_by(trt, month) |> summarise(mean = mean(score), se = sd(score) / sqrt(n())) |>
  mutate(arm = factor(ifelse(trt == 1, "Intervention", "Control"), c("Intervention", "Control")))
p <- ggplot(ct, aes(month, mean, colour = arm)) + geom_line() +
  geom_pointrange(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se)) + scale_colour_manual(values = arm_cols) +
  scale_x_continuous(breaks = c(0, 3, 6, 9, 12)) +
  labs(y = "Behaviour composite (pooled-SD units)", x = "Month", colour = NULL,
       title = "Composite of 13 self-reported behaviour items")
fig(p, "10_behaviour_composite", 7, 4.5)
hdr("Done"); cat("Outputs in", out, "\n")
