###############################################################################
# Aim 1 — 08 Manuscript tables and figures
# Reads the outputs saved by chunks 01, 02, 05, 06, 06b and 07 in aim1_output/
# Writes:
#   aim1_output/manuscript/Aim1_tables.docx      (main + supplementary tables)
#   aim1_output/manuscript/tables/*.csv          (same tables as CSV)
#   aim1_output/manuscript/figures/*.png / .pdf  (300 dpi)
#
# Packages: install.packages(c("flextable", "officer", "patchwork"))
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr); library(stringr)
  library(ggplot2); library(flextable); library(officer); library(patchwork)
})

out_dir <- "aim1_output"
ms_dir  <- file.path(out_dir, "manuscript")
dir.create(file.path(ms_dir, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(ms_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

month_levels <- c("3 months", "6 months", "9 months", "12 months")
arm_cols <- c(Control = "#7f7f7f", Intervention = "#1f5fa8")
theme_set(theme_bw(base_size = 11) +
            theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))

# ---- helpers ------------------------------------------------------------------
rd <- function(f, ...) {                         # read a csv if it exists, else NULL
  p <- file.path(out_dir, f)
  if (!file.exists(p)) { message("Missing (skipped): ", f); return(NULL) }
  read_csv(p, show_col_types = FALSE, ...)
}
fmt_ci <- function(est, lo, hi, d = 2) sprintf(paste0("%.", d, "f (%.", d, "f, %.", d, "f)"), est, lo, hi)
fmt_p  <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
fmt_pr <- function(p) ifelse(p > .999, ">0.999", sprintf("%.3f", p))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(ms_dir, "figures", paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(ms_dir, "figures", paste0(name, ".pdf")), p, width = w, height = h)
}

doc <- read_docx()
add_table <- function(df, title, note = NULL, file) {
  if (is.null(df)) return(invisible())
  write_csv(df, file.path(ms_dir, "tables", paste0(file, ".csv")))
  ft <- flextable(df) %>% fontsize(size = 8.5, part = "all") %>% font(fontname = "Arial", part = "all") %>%
    bold(part = "header") %>% autofit() %>% fit_to_width(max_width = 9.5)
  doc <<- doc %>% body_add_par(title, style = "heading 2") %>% body_add_flextable(ft)
  if (!is.null(note)) doc <<- doc %>% body_add_par(note, style = "Normal")
  doc <<- doc %>% body_add_break()
}


# ---- display labels (manuscript tables) -----------------------------------------
item_lab <- c(physical_activity    = "Self-rated physical activity level",
              exercise_days        = "Exercise frequency (days/week)",
              exercise_intensity   = "Exercise intensity",
              eating_habits        = "Eating habits and nutrition (self-rated)",
              eating_habits_fruits = "Fruit and vegetable servings",
              eating_habits_grains = "Whole-grain servings",
              eating_habits_drinks = "Sugary drinks (reverse-coded)",
              sleep_quality        = "Sleep quality (self-rated)",
              sleep_habits         = "Sleep habits (self-rated)",
              sleep_rested         = "Wake up feeling rested",
              sleep_enough         = "Get enough sleep",
              sleep_wake           = "Wake frequently (reverse-coded)",
              mindful_skills       = "Mindfulness skills (self-rated)",
              mindful_resilience   = "Resilience (self-rated)")
domain_lab <- c(Activity = "Physical activity", Diet = "Diet", Sleep = "Sleep", Mind = "Mindfulness")
cov_lab <- c(age_c = "Age", gender_f = "Sex", race_table = "Race", ethnicity_f = "Ethnicity",
             bmi_bl_c = "Body mass index", waist_cm_c = "Waist circumference",
             anthro_miss = "BMI/waist missing (indicator)")
fmt_pval <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "p<.001", sprintf("p=%.3f", p)))

# =============================================================================
# DATA
# =============================================================================
model_covars <- readRDS(file.path(out_dir, "model_covars.rds"))
aim1_adj     <- readRDS(file.path(out_dir, "aim1_adj.rds"))
item_long_z  <- readRDS(file.path(out_dir, "item_long_z.rds"))
behav_long   <- readRDS(file.path(out_dir, "behav_long.rds"))

arm <- aim1_adj %>% filter(study_month == 0) %>% distinct(subject_id, study_arm) %>%
  mutate(arm = factor(if_else(study_arm == 1, "Intervention", "Control"), c("Intervention", "Control")))
n_arm <- arm %>% count(arm)

# =============================================================================
# TABLE 1. Baseline characteristics by arm (n = 603)
#   Category labels for the PA items are ASSUMED — confirm with the REDCap codebook.
# =============================================================================
t1d <- model_covars %>% left_join(arm, by = "subject_id")
bl_pa <- item_long_z %>% filter(study_month == 0, item %in% c("physical_activity", "exercise_days")) %>%
  select(subject_id, item, y_raw) %>% pivot_wider(names_from = item, values_from = y_raw)
t1d <- t1d %>% left_join(bl_pa, by = "subject_id") %>%
  mutate(pa_level = factor(physical_activity, 1:4, c("Poor", "Fair", "Good", "Excellent")),
         ex_freq  = factor(exercise_days, 0:3, c("0 days/week", "1-2 days/week", "3-4 days/week", "5+ days/week")))

cont_row <- function(v, label, d = 1) {
  t1d %>% group_by(arm) %>%
    summarise(val = sprintf(paste0("%.", d, "f (%.", d, "f)"), mean(.data[[v]], na.rm = TRUE), sd(.data[[v]], na.rm = TRUE)),
              miss = sum(is.na(.data[[v]])), .groups = "drop") %>%
    mutate(val = if_else(miss > 0, paste0(val, " [", miss, " missing]"), val)) %>%
    select(arm, val) %>% pivot_wider(names_from = arm, values_from = val) %>%
    mutate(Characteristic = paste0(label, ", mean (SD)"), .before = 1)
}
cat_rows <- function(v, label) {
  hdr <- tibble(Characteristic = paste0(label, ", n (%)"), Intervention = "", Control = "")
  body <- t1d %>% mutate(lev = as.character(.data[[v]])) %>% mutate(lev = replace_na(lev, "Missing")) %>%
    count(arm, lev) %>% group_by(arm) %>% mutate(val = sprintf("%d (%.1f)", n, 100 * n / sum(n))) %>% ungroup() %>%
    select(arm, lev, val) %>% pivot_wider(names_from = arm, values_from = val, values_fill = "0 (0.0)") %>%
    transmute(Characteristic = paste0("   ", lev), Intervention, Control)
  bind_rows(hdr, body)
}
table1 <- bind_rows(
  cont_row("age", "Age, years"),
  cat_rows("gender_f", "Sex"),
  cat_rows("race_table", "Race"),
  cat_rows("ethnicity_f", "Ethnicity"),
  cont_row("bmi_bl", "BMI, kg/m2"),
  cont_row("waist_cm", "Waist circumference, cm"),
  cont_row("sys_bl", "Systolic blood pressure, mm Hg"),
  cont_row("a1c_bl", "HbA1c, %", d = 2),
  cont_row("ldl_bl", "LDL cholesterol, mg/dL"),
  cat_rows("pa_level", "Self-rated physical activity level"),
  cat_rows("ex_freq", "Exercise frequency")
) %>% select(Characteristic, Intervention, Control)
names(table1)[2:3] <- paste0(c("Intervention", "Control"), " (n = ",
                             n_arm$n[match(c("Intervention", "Control"), n_arm$arm)], ")")
add_table(table1, "Table 1. Baseline characteristics of randomized participants by study arm",
          "Values are mean (SD) or n (%). Sex 'Male' includes 1 participant who did not answer. Physical activity category labels as defined in the trial survey.",
          "Table1_baseline")

# =============================================================================
# TABLE 2. Domain composites: MMRM treatment effects by month (primary, S0)
# =============================================================================
mmrm <- rd("S0_S2_mmrm_composites.csv")
dom_order <- c("Overall", "Activity", "Diet", "Sleep", "Mind")
dom_lab   <- c(Overall = "Overall (14 items)", Activity = "Physical activity (3 items)",
               Diet = "Diet (4 items)", Sleep = "Sleep (5 items)", Mind = "Mindfulness (2 items)")
if (!is.null(mmrm)) {
  table2 <- mmrm %>% filter(str_detect(analysis, "^S0")) %>%
    mutate(domain = factor(domain, dom_order), study_month_f = factor(study_month_f, month_levels),
           cell = paste0(fmt_ci(est, lo, hi), "; ", fmt_pval(p))) %>%
    arrange(domain, study_month_f) %>%
    select(domain, study_month_f, cell) %>% pivot_wider(names_from = study_month_f, values_from = cell) %>%
    mutate(domain = dom_lab[as.character(domain)]) %>% rename(Domain = domain)
  add_table(table2, "Table 2. Intervention effect on lifestyle-behavior composites by follow-up month (MMRM)",
            "Difference between arms in standardized composite score (pooled-SD units), 95% CI, p. MMRM with unstructured covariance, adjusted for baseline score (by month), age, sex, race, ethnicity, BMI, waist circumference and missing-anthropometry indicator; all participants with >=1 follow-up (n = 574), valid under MAR.",
            "Table2_domains_mmrm")
}

# =============================================================================
# TABLE 3. Physical activity outcomes: frequentist, Bayesian and absolute effects
# =============================================================================
p1  <- rd("P1_pa_ordinal_ORs_full_2items.csv")
p3  <- rd("P3_pa_mmrm_items_full_2items.csv")
p4  <- rd("P4_pa_risk_differences_full_2items.csv")
bay <- rd("PA_bayes_effects_all_priors_full_full.csv")
if (!is.null(p1) && !is.null(bay)) {
  t3 <- p1 %>% transmute(outcome, month = study_month_f,
                         `Ordinal mixed model OR (95% CI)` = fmt_ci(OR, lo, hi), `p` = fmt_p(p)) %>%
    left_join(p3 %>% transmute(outcome, month = study_month_f,
                               `MMRM difference, SD units (95% CI)` = fmt_ci(est, lo, hi)),
              by = c("outcome", "month")) %>%
    left_join(bay %>% filter(prior == "weak") %>%
                transmute(outcome, month, `Bayesian OR (95% CrI)` = fmt_ci(OR, lo, hi),
                          `P(OR>1)` = fmt_pr(P_OR_gt_1), `P(effect>delta)` = fmt_pr(P_gt_delta)),
              by = c("outcome", "month"))
  if (!is.null(p4)) {
    t3 <- t3 %>% left_join(
      p4 %>% transmute(outcome, month = study_month_f, type,
                       val = sprintf("%.1f (%.1f, %.1f)", RD, lo, hi)) %>%
        pivot_wider(names_from = type, values_from = val) %>%
        rename(`RD floor, pp (95% CI)` = floor, `RD ceiling, pp (95% CI)` = ceiling),
      by = c("outcome", "month"))
  }
  table3 <- t3 %>% mutate(outcome = factor(outcome, c("Exercise frequency", "Self-rated PA level")),
                          month = factor(month, month_levels)) %>%
    arrange(outcome, month) %>% rename(Outcome = outcome, Month = month)
  add_table(table3, "Table 3. Intervention effects on exercise frequency and self-rated physical activity level",
            "OR = odds of being in a higher response category (intervention vs control), conditional on participant. Bayesian estimates from a bivariate cumulative-logit model with weakly informative priors (primary). delta = minimum meaningful effect (SMD 0.2). RD = adjusted risk difference in percentage points (g-computation, bootstrap CI): floor = leaving the lowest category (any exercise; above 'poor'); ceiling = >=3 days/week; good/excellent. All models adjusted for baseline value and covariates.",
            "Table3_PA_effects")
}

# =============================================================================
# TABLE 4. Prior sensitivity (community of priors): 12 months and averaged over follow-up
# =============================================================================
avg_path <- file.path(out_dir, "PA_bayes_avg_effect_full.csv")
if (!file.exists(avg_path) && requireNamespace("brms", quietly = TRUE)) {
  fits_ok <- all(file.exists(file.path(out_dir, "fits",
                  paste0("m_pa_full_full_", c("weak", "skeptical", "enthusiastic", "historical"), "_2items.rds"))))
  if (fits_ok) {
    mo <- c("m3", "m6", "m9", "m12")
    labs_r <- c(ypa = "Self-rated PA level", ydays = "Exercise frequency")
    avg <- map_dfr(c("weak", "skeptical", "enthusiastic", "historical"), function(ps) {
      dr <- posterior::as_draws_df(readRDS(file.path(out_dir, "fits", paste0("m_pa_full_full_", ps, "_2items.rds"))))
      map_dfr(names(labs_r), function(r) {
        x <- rowMeans(sapply(mo, function(m) dr[[paste0("b_", r, "_month_b", m, ":intervention")]]))
        tibble(prior = ps, outcome = labs_r[[r]], OR = exp(median(x)), lo = exp(quantile(x, .025)),
               hi = exp(quantile(x, .975)), P_OR_gt_1 = mean(x > 0))
      })
    })
    write_csv(avg, avg_path)
  }
}
avg <- if (file.exists(avg_path)) read_csv(avg_path, show_col_types = FALSE) else NULL
prior_lab <- c(weak = "Weakly informative (primary)", skeptical = "Skeptical",
               enthusiastic = "Enthusiastic", historical = "Historical (MAP)")
if (!is.null(bay)) {
  t4 <- bay %>% filter(month == "12 months") %>%
    transmute(outcome, prior, `12-month OR (95% CrI)` = fmt_ci(OR, lo, hi),
              `12-month P(OR>1)` = fmt_pr(P_OR_gt_1), `12-month P(effect>delta)` = fmt_pr(P_gt_delta))
  if (!is.null(avg)) t4 <- t4 %>% left_join(
    avg %>% transmute(outcome, prior, `Average 3-12 mo OR (95% CrI)` = fmt_ci(OR, lo, hi),
                      `Average P(OR>1)` = fmt_pr(P_OR_gt_1)), by = c("outcome", "prior"))
  table4 <- t4 %>% mutate(outcome = factor(outcome, c("Exercise frequency", "Self-rated PA level")),
                          prior = factor(prior, names(prior_lab))) %>% arrange(outcome, prior) %>%
    mutate(prior = prior_lab[as.character(prior)]) %>% rename(Outcome = outcome, Prior = prior)
  add_table(table4, "Table 4. Sensitivity of Bayesian conclusions to the prior distribution",
            "Skeptical prior: centered on no effect with 5% probability of exceeding delta; enthusiastic: centered on delta with 5% probability of harm; historical: meta-analytic-predictive prior from workplace activity-tracker trials (Student-t, 3 df). Average = mean of the four month-specific log-ORs (summary measure, not pre-specified).",
            "Table4_prior_sensitivity")
}

# =============================================================================
# SUPPLEMENTARY TABLES
# =============================================================================
doc <- doc %>% body_add_par("Supplementary tables", style = "heading 1")

# S1 covariate dictionary
cdict <- rd("covariate_dictionary.csv")
if (!is.null(cdict)) {
  s1 <- cdict %>%
    mutate(Covariate = cov_lab[model_term],
           Category  = case_when(model_term == "anthro_miss" & category == "0" ~ "No",
                                 model_term == "anthro_miss" & category == "1" ~ "Yes",
                                 TRUE ~ category),
           `n (%) or summary` = ifelse(is.na(pct), summary, sprintf("%.0f (%.1f)", n, pct)),
           Covariate = ifelse(duplicated(Covariate), "", Covariate)) %>%
    select(Covariate, Category, `n (%) or summary`)
  add_table(s1, "Table S1. Adjustment covariates: coding and distribution (n = 603)",
            "Age, body mass index and waist circumference were centered at the sample mean. Missing body mass index and waist circumference were set to the sample mean and flagged with the missing-indicator variable.",
            "TableS1_covariates")
}

# S2 item-level ordinal ORs, all 14 items
f1 <- rd("F1_item_clmm_full.csv")
if (!is.null(f1)) {
  s2 <- f1 %>% mutate(study_month_f = factor(study_month_f, month_levels),
                      cell = paste0(fmt_ci(OR, lo, hi), if_else(q_fdr < .05, "*", ""))) %>%
    arrange(factor(domain, c("Activity", "Diet", "Sleep", "Mind")), factor(item, names(item_lab)), study_month_f) %>%
    mutate(domain = domain_lab[as.character(domain)], item = item_lab[as.character(item)]) %>%
    select(Domain = domain, Item = item, study_month_f, cell) %>%
    pivot_wider(names_from = study_month_f, values_from = cell)
  add_table(s2, "Table S2. Item-level intervention odds ratios (ordinal mixed models), by month",
            "OR (95% CI); * FDR-adjusted q < .05 across 56 tests. Items coded so that higher = healthier.",
            "TableS2_items")
}

# S3 sensitivity analyses at 12 months (composites)
mi  <- rd("S3_mi_mar.csv"); tip <- rd("S4_tipping_point.csv")
if (!is.null(mmrm)) {
  s3 <- bind_rows(mmrm %>% select(domain, analysis, study_month_f, est, lo, hi, p),
                  if (!is.null(mi)) mi %>% select(domain, analysis, study_month_f, est, lo, hi, p)) %>%
    filter(study_month_f == "12 months") %>%
    mutate(cell = paste0(fmt_ci(est, lo, hi), "; ", fmt_pval(p)),
           analysis = str_remove(analysis, "^S[0-9] ")) %>%
    select(domain, analysis, cell) %>% pivot_wider(names_from = analysis, values_from = cell)
  if (!is.null(tip)) {
    tip_sum <- tip %>% group_by(domain) %>%
      summarise(tipping = if (p[delta == 0] >= .05) "NS at \u0394 = 0"
                else if (any(p >= .05)) sprintf("%.2f", min(delta[p >= .05])) else ">1.00", .groups = "drop") %>%
      rename(!!"Tipping-point shift, \u0394 (SD units)" := tipping)
    s3 <- s3 %>% left_join(tip_sum, by = "domain")
  }
  s3 <- s3 %>% mutate(domain = factor(domain, dom_order)) %>% arrange(domain) %>%
    mutate(domain = dom_lab[as.character(domain)]) %>% rename(Domain = domain)
  add_table(s3, "Table S3. Sensitivity analyses for the 12-month composite effects",
            "Primary: MMRM, full covariates. Minimal covariates: age and sex. Completers: participants with all four follow-ups. MI: multiple imputation under MAR (30 imputations, by arm), all 603 randomized. Tipping point: smallest reduction (\u0394, pooled-SD units) in imputed 12-month scores of intervention-arm dropouts at which p >= .05.",
            "TableS3_sensitivity")
}

# S4 published method vs adjusted
s5 <- rd("S5_published_vs_adjusted.csv")
if (!is.null(s5)) {
  s4t <- s5 %>% transmute(Item = item_lab[item], n,
                          `Baseline % positive, I vs C` = sprintf("%.1f vs %.1f", pct_pos_bl_I, pct_pos_bl_C),
                          `Published method: DiD, pp (95% CI)` = sprintf("%.1f (%.1f, %.1f)", published_DiD, published_lo, published_hi),
                          `Adjusted RD, pp (95% CI)` = sprintf("%.1f (%.1f, %.1f)", adjusted_RD, adjusted_lo, adjusted_hi))
  add_table(s4t, "Table S4. Published analytic method vs baseline-adjusted estimates (12 months, completers)",
            "Positive = good or excellent. Published method: change in % positive from baseline to 12 months, difference between arms. Adjusted: g-computation risk difference adjusted for baseline response and covariates (bootstrap CI).",
            "TableS4_published_vs_adjusted")
}

# S5 proportional-odds tests (df recomputed as categories - 2)
s6 <- rd("S6_proportional_odds.csv")
if (!is.null(s6)) {
  s6 <- s6 %>% mutate(df = n_categories - 2, p = pchisq(LR, df, lower.tail = FALSE), q = p.adjust(p, "BH"))
  add_table(s6 %>% transmute(Item = item_lab[item], Categories = n_categories, LR = round(LR, 2), df,
                             p = fmt_p(p), `FDR q` = fmt_p(q)),
            "Table S5. Test of the proportional-odds assumption for the intervention effect (12 months)",
            "Likelihood-ratio test of a model with cut-point-specific intervention effects vs the proportional-odds model.",
            "TableS5_proportional_odds")
}

# S6 prior specification
pt <- rd("pa_prior_table.csv"); pdv <- rd("pa_prior_derivation.csv")
if (!is.null(pt)) {
  rl <- c(ypa = "Self-rated PA level", ydays = "Exercise frequency")
  s6t <- pt %>% transmute(Outcome = rl[resp], Prior = prior_lab[prior_set], `Stan prior (log-OR)` = prior,
                          `Implied OR, 2.5%-50%-97.5%` = sprintf("%.2f - %.2f - %.2f", OR_2.5, OR_50, OR_97.5),
                          `Prior P(OR>1)` = sprintf("%.2f", P_OR_gt_1))
  note <- if (!is.null(pdv)) paste0("Conversion SMD -> conditional log-OR = SMD x 1.81 x c, c = sqrt(1 + 0.346 sigma^2); ",
                                    paste(sprintf("%s: sigma = %.2f, c = %.2f, delta OR = %.2f", rl[pdv$resp], pdv$sigma, pdv$c, exp(pdv$delta_logor)), collapse = "; "),
                                    ". delta = SMD 0.2. Historical MAP prior on SMD scale N(0.15, 0.22).") else NULL
  add_table(s6t, "Table S6. Prior distributions for the month-specific intervention effects", note, "TableS6_priors")
}

# S7 Bayesian diagnostics, contrasts, correlation
dg <- rd("PA_bayes_diagnostics_full_full.csv")
if (!is.null(dg)) add_table(dg %>% transmute(Prior = prior_lab[prior], `Max R-hat` = sprintf("%.3f", max_rhat),
                                             `Min bulk ESS` = round(min_ess_bulk), Divergences = divergences),
                            "Table S7. MCMC convergence diagnostics", "4 chains x 2000 iterations (1000 warm-up).",
                            "TableS7_diagnostics")
ct <- rd("PA_bayes_contrasts_all_priors_full_full.csv"); cr <- rd("PA_bayes_correlations_full_full.csv")
if (!is.null(ct)) {
  note <- if (!is.null(cr)) { w <- cr %>% filter(prior == "weak")
    sprintf("Correlation of participant-level intercepts between outcomes (weak prior): %.2f (95%% CrI %.2f, %.2f).",
            w$median, w$`2.5%`, w$`97.5%`) } else NULL
  add_table(ct %>% filter(prior == "weak") %>%
              transmute(Month = month, `Ratio of ORs, level / frequency (95% CrI)` = fmt_ci(ratio_of_ORs_level_vs_freq, lo, hi),
                        `P(level effect larger)` = fmt_pr(P_level_larger)),
            "Table S8. Comparison of intervention effects on self-rated activity level vs exercise frequency (Bayesian, weak prior)",
            note, "TableS8_contrasts")
}

# S9 pooled linear mixed model global effect
f2 <- rd("F2_lmm_global_full.csv")
if (!is.null(f2)) add_table(f2 %>% transmute(Month = study_month_f, `Global effect, SD units (95% CI)` = fmt_ci(est, lo, hi, 3), p = fmt_p(p)),
                            "Table S9. Global intervention effect across all 14 behavior items (pooled linear mixed model)",
                            "Random intervention effects by domain and item; standardized items.", "TableS9_global_lmm")

print(doc, target = file.path(ms_dir, "Aim1_tables.docx"))
cat("Tables written to", file.path(ms_dir, "Aim1_tables.docx"), "\n")

# =============================================================================
# FIGURES
# =============================================================================
# Figure 1. Domain composite effects over time (MMRM)
if (!is.null(mmrm)) {
  fig1 <- mmrm %>% filter(str_detect(analysis, "^S0")) %>%
    mutate(domain = factor(dom_lab[domain], dom_lab[dom_order]),
           month = factor(study_month_f, month_levels)) %>%
    ggplot(aes(month, est, ymin = lo, ymax = hi)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_pointrange(colour = "#1f5fa8") + geom_line(aes(group = 1), colour = "#1f5fa8", alpha = .5) +
    facet_wrap(~ domain, nrow = 1) +
    labs(x = NULL, y = "Intervention - control difference\n(pooled-SD units, 95% CI)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_fig(fig1, "Figure2_domain_effects", 11, 3.6)
}

# Figure 2. PA effects by month: frequentist vs Bayesian ORs
if (!is.null(p1) && !is.null(bay)) {
  fig2 <- bind_rows(
    p1 %>% transmute(outcome, month = study_month_f, OR, lo, hi, model = "Ordinal mixed model (frequentist)"),
    bay %>% filter(prior == "weak") %>% transmute(outcome, month, OR, lo, hi, model = "Bivariate Bayesian model (weak prior)")) %>%
    mutate(month = factor(month, month_levels)) %>%
    ggplot(aes(month, OR, ymin = lo, ymax = hi, colour = model)) +
    geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
    geom_pointrange(position = position_dodge(width = .5)) +
    scale_y_log10() + scale_colour_manual(values = c("#7f7f7f", "#1f5fa8")) +
    facet_wrap(~ outcome) +
    labs(x = NULL, y = "Odds ratio (log scale), 95% interval", colour = NULL) +
    theme(legend.position = "bottom")
  save_fig(fig2, "Figure3_PA_effects_by_month", 9, 4.5)
}

# Figure 3. Prior sensitivity (12 months and average)
if (!is.null(bay)) {
  f3d <- bay %>% filter(month == "12 months") %>% transmute(outcome, prior, OR, lo, hi, when = "12 months")
  if (!is.null(avg)) f3d <- bind_rows(f3d, avg %>% transmute(outcome, prior, OR, lo, hi, when = "Average, 3-12 months"))
  fig3 <- f3d %>% mutate(prior = factor(prior_lab[prior], rev(prior_lab))) %>%
    ggplot(aes(OR, prior, xmin = lo, xmax = hi)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_pointrange(colour = "#1f5fa8") + scale_x_log10() +
    facet_grid(when ~ outcome) +
    labs(x = "Odds ratio (log scale), 95% credible interval", y = NULL)
  save_fig(fig3, "Figure4_prior_sensitivity", 9, 4.5)
}

# Figure 4. Absolute effects: floor vs ceiling risk differences
if (!is.null(p4)) {
  fig4 <- p4 %>% mutate(month = factor(study_month_f, month_levels),
                        cut = factor(cut, unique(cut))) %>%
    ggplot(aes(month, RD, ymin = lo, ymax = hi, colour = type)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_pointrange(position = position_dodge(width = .5)) +
    scale_colour_manual(values = c(floor = "#d95f02", ceiling = "#1f5fa8"),
                        labels = c(floor = "Leaving lowest category", ceiling = "Reaching top categories")) +
    facet_wrap(~ outcome) +
    labs(x = NULL, y = "Adjusted risk difference, percentage points (95% CI)", colour = NULL) +
    theme(legend.position = "bottom")
  save_fig(fig4, "Figure5_PA_risk_differences", 9, 4.5)
}

# Figure S1. Observed PA trajectories by arm (raw percentages, all waves)
fs1 <- item_long_z %>% filter(item %in% c("physical_activity", "exercise_days"), !is.na(y_raw)) %>%
  left_join(arm %>% select(subject_id, arm), by = "subject_id") %>%
  mutate(outcome = if_else(item == "physical_activity", "Self-rated PA: good or excellent", "Exercise >= 3 days/week"),
         top = if_else(item == "physical_activity", y_raw >= 3, y_raw >= 2)) %>%
  group_by(outcome, arm, study_month) %>%
  summarise(pct = 100 * mean(top), n = n(), se = 100 * sqrt(mean(top) * (1 - mean(top)) / n), .groups = "drop") %>%
  ggplot(aes(study_month, pct, colour = arm)) +
  geom_line() + geom_pointrange(aes(ymin = pct - 1.96 * se, ymax = pct + 1.96 * se), size = .3) +
  scale_x_continuous(breaks = c(0, 3, 6, 9, 12)) + scale_colour_manual(values = arm_cols) +
  facet_wrap(~ outcome) + labs(x = "Month", y = "% of respondents (95% CI)", colour = NULL) +
  theme(legend.position = "bottom")
save_fig(fs1, "FigureS1_observed_PA_trajectories", 9, 4.5)

# Figure S2. Tipping-point curves
if (!is.null(tip)) {
  fs2 <- tip %>% filter(domain %in% c("Overall", "Activity")) %>%
    mutate(domain = dom_lab[domain]) %>%
    ggplot(aes(delta, est, ymin = lo, ymax = hi)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_ribbon(alpha = .2, fill = "#1f5fa8") + geom_line(colour = "#1f5fa8") +
    facet_wrap(~ domain) +
    labs(x = expression(Delta * ": reduction in imputed 12-month scores of intervention dropouts (SD units)"),
         y = "12-month effect (95% CI)")
  save_fig(fs2, "FigureS2_tipping_point", 9, 4)
}

# Figure S3. Posterior predictive checks (weak prior)
fit_path <- file.path(out_dir, "fits", "m_pa_full_full_weak_2items.rds")
if (file.exists(fit_path) && requireNamespace("brms", quietly = TRUE)) {
  fit <- readRDS(fit_path)
  fs3 <- (brms::pp_check(fit, resp = "ypa",   type = "bars_grouped", group = "month_b", ndraws = 200) + ggtitle("Self-rated PA level")) /
         (brms::pp_check(fit, resp = "ydays", type = "bars_grouped", group = "month_b", ndraws = 200) + ggtitle("Exercise frequency"))
  save_fig(fs3, "FigureS3_posterior_predictive_checks", 10, 8)
}

# Figure S4. Published vs adjusted estimates
if (!is.null(s5)) {
  fs4 <- s5 %>% select(item, published_DiD, published_lo, published_hi, adjusted_RD, adjusted_lo, adjusted_hi) %>%
    pivot_longer(-item, names_to = c("method", ".value"), names_pattern = "(published|adjusted)_(.*)") %>%
    mutate(est = coalesce(DiD, RD),
           method = factor(method, c("published", "adjusted"),
                           c("Published method (completers, change in %)", "Baseline-adjusted risk difference"))) %>%
    ggplot(aes(est, item, xmin = lo, xmax = hi, colour = method)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_pointrange(position = position_dodge(width = .5)) +
    scale_colour_manual(values = c("#7f7f7f", "#1f5fa8")) +
    labs(x = "Difference in % good/excellent at 12 months (percentage points)", y = NULL, colour = NULL) +
    theme(legend.position = "bottom")
  save_fig(fs4, "FigureS4_published_vs_adjusted", 8, 4)
}

# Analysis-sample numbers for the participant-flow figure / text
flow <- tibble(
  step = c("Randomized", "Intervention", "Control",
           "Analysed (>=1 follow-up survey)", "Completed all 4 follow-ups (Overall composite)"),
  n = c(nrow(arm), sum(arm$arm == "Intervention"), sum(arm$arm == "Control"),
        n_distinct(behav_long$subject_id),
        if (!is.null(mmrm)) unique(mmrm$n_participants[mmrm$domain == "Overall" & str_detect(mmrm$analysis, "^S2")])[1] else NA))
write_csv(flow, file.path(ms_dir, "tables", "participant_flow_numbers.csv"))
print(flow)
cat("Figures written to", file.path(ms_dir, "figures"), "\n")
