###############################################################################
# Aim 1 — 13 New and updated supplementary tables and figures (revision round)
# Run AFTER 11_pa_bayes_rd_diagnostics.R and 12_pa_item_mnar.R.
# Standalone: does not rerun or change 08_tables_figures.R.
#
# Writes to aim1_output/manuscript/:
#   Aim1_tables_revision.docx  : Table S7 (updated), Table S12, Table S13
#   tables/TableS7_diagnostics_ext.csv, TableS12_bayes_RD.csv, TableS13_item_mnar.csv
#   figures/FigureS7_ppc_by_arm.png/.pdf, figures/FigureS8_item_tipping.png/.pdf (300 dpi)
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr); library(stringr)
  library(ggplot2); library(flextable); library(officer)
})

out_dir <- "aim1_output"
ms_dir  <- file.path(out_dir, "manuscript")
dir.create(file.path(ms_dir, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(ms_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

month_levels <- c("3 months", "6 months", "9 months", "12 months")
prior_levels <- c("weak", "skeptical", "enthusiastic", "historical")
prior_lab    <- c(weak = "Weakly informative (primary)", skeptical = "Skeptical",
                  enthusiastic = "Enthusiastic", historical = "Historical")
arm_cols <- c(Control = "#7f7f7f", Intervention = "#1f5fa8")
theme_set(theme_bw(base_size = 11) +
            theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))

# ---- helpers (same formats as 08) --------------------------------------------
rd <- function(f) {
  p <- file.path(out_dir, f)
  if (!file.exists(p)) stop("Missing file: ", p, " (run scripts 11 and 12 first)")
  read_csv(p, show_col_types = FALSE)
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
  write_csv(df, file.path(ms_dir, "tables", paste0(file, ".csv")))
  ft <- flextable(df) %>% fontsize(size = 8.5, part = "all") %>% font(fontname = "Arial", part = "all") %>%
    bold(part = "header") %>% autofit() %>% fit_to_width(max_width = 9.5)
  doc <<- doc %>% body_add_par(title, style = "heading 2") %>% body_add_flextable(ft)
  if (!is.null(note)) doc <<- doc %>% body_add_par(note, style = "Normal")
  doc <<- doc %>% body_add_break()
}

# =============================================================================
# Table S7 (updated): MCMC diagnostics
# =============================================================================
dg <- rd("PA_bayes_diagnostics_ext_full_full.csv") %>%
  mutate(prior = factor(prior, prior_levels)) %>% arrange(prior)
add_table(
  dg %>% transmute(Prior = prior_lab[as.character(prior)],
                   `Max R-hat` = sprintf("%.3f", max_rhat),
                   `Min bulk ESS` = round(min_ess_bulk),
                   `Min tail ESS` = round(min_ess_tail),
                   `Divergent transitions` = divergences,
                   `Max tree-depth hits` = treedepth_hits,
                   `Min E-BFMI` = sprintf("%.2f", min_ebfmi)),
  "Table S7. MCMC convergence diagnostics for the Bayesian bivariate model under each prior",
  paste("4 chains x 2000 iterations (1000 warm-up); 4000 post-warm-up draws.",
        "R-hat, bulk and tail effective sample size (ESS) are the worst values over all parameters.",
        "Targets: R-hat < 1.01, ESS > 400, no divergent transitions, no iterations at the maximum",
        "tree depth (10), energy Bayesian fraction of missing information (E-BFMI) > 0.3 in every chain."),
  "TableS7_diagnostics_ext")

# =============================================================================
# Table S12: Bayesian population-average risk differences, all priors,
#            with the frequentist g-computation estimate alongside
# =============================================================================
rdb <- rd("PA_bayes_RD_all_priors_full_full.csv") %>%
  mutate(prior = factor(prior, prior_levels), study_month_f = factor(study_month_f, month_levels))
rdf <- rd("PA_bayes_RD_vs_freq_full_full.csv") %>%
  transmute(outcome, cut, study_month_f = factor(study_month_f, month_levels),
            `Frequentist g-computation (95% CI)` = fmt_ci(RD_freq, lo_freq, hi_freq, 1))

cut_order <- c("Above 'poor'", "Good or excellent", "Any exercise (not 0 days/week)", ">= 3 days/week")
cut_lab   <- c("Above 'poor'" = "Above poor",
               "Good or excellent" = "Good or excellent",
               "Any exercise (not 0 days/week)" = "Any weekly exercise (not 0 days)",
               ">= 3 days/week" = "Exercise on 3 or more days/week")

s12 <- rdb %>%
  mutate(cell = fmt_ci(RD, lo, hi, 1)) %>%
  select(outcome, cut, study_month_f, prior, cell) %>%
  pivot_wider(names_from = prior, values_from = cell) %>%
  left_join(rdb %>% filter(prior == "weak") %>%
              transmute(outcome, cut, study_month_f,
                        `Control, % (weak)` = sprintf("%.1f", pct_C),
                        `Intervention, % (weak)` = sprintf("%.1f", pct_I),
                        `P(RD > 0), weak` = fmt_pr(P_RD_gt_0)),
            by = c("outcome", "cut", "study_month_f")) %>%
  left_join(rdf, by = c("outcome", "cut", "study_month_f")) %>%
  mutate(outcome = factor(outcome, c("Exercise frequency", "Self-rated PA level")),
         cut = factor(cut, cut_order)) %>%
  arrange(outcome, cut, study_month_f) %>%
  transmute(Outcome = as.character(outcome), `Cut-point` = cut_lab[as.character(cut)],
            Month = as.character(study_month_f),
            `Control, % (weak)`, `Intervention, % (weak)`,
            `Weakly informative (95% CrI)` = weak, `P(RD > 0), weak`,
            `Skeptical (95% CrI)` = skeptical, `Enthusiastic (95% CrI)` = enthusiastic,
            `Historical (95% CrI)` = historical,
            `Frequentist g-computation (95% CI)`)
add_table(
  s12,
  "Table S12. Population-average risk differences (percentage points, intervention minus control) from the Bayesian bivariate model under each prior, with the frequentist g-computation estimates",
  paste("Bayesian estimates assume a common odds ratio across cut-points (proportional odds). For each posterior draw,",
        "predicted probabilities were integrated over the participant random intercept (Gauss-Hermite quadrature) and",
        "averaged over the participants observed at that month with everyone set to intervention and then to control;",
        "posterior medians with 95% equal-tailed credible intervals. Control and intervention percentages are the",
        "standardized percentages at or above the cut-point under the weakly informative prior. P(RD > 0) is identical",
        "for the two cut-points of an outcome because one coefficient sets the direction of the effect.",
        "Frequentist estimates (Table 3) come from a separate logistic model at each cut-point, with 500 bootstrap",
        "resamples. Bayesian estimates are standardized to visits at which both items were answered; frequentist",
        "estimates to each item's responders."),
  "TableS12_bayes_RD")

# =============================================================================
# Table S13: item-level missing-data sensitivity at 12 months
# =============================================================================
mn <- rd("S12_pa_item_mnar_full.csv")
show_delta <- c(0.5, 1, 1.5, 2)
s13 <- mn %>%
  filter(is.na(delta) | delta == 0 | round(delta, 1) %in% show_delta) %>%
  mutate(row_type = case_when(
           str_detect(analysis, "^Complete") ~ 1,
           str_detect(analysis, "mice") ~ 2,
           delta == 0 ~ 3,
           TRUE ~ 4),
         Analysis = case_when(
           row_type == 1 ~ "Complete case (12-month responders)",
           row_type == 2 ~ "Multiple imputation, MAR (predictive mean matching)",
           row_type == 3 ~ "Multiple imputation, MAR (proportional-odds re-imputation, δ = 0)",
           TRUE ~ sprintf("MNAR, δ = %.1f", delta)),
         `Odds of higher category for intervention dropouts, relative to MAR` =
           ifelse(is.na(delta), "", sprintf("%.2f", exp(-delta))),
         outcome = factor(outcome, c("Exercise frequency", "Self-rated PA level"))) %>%
  arrange(outcome, row_type, delta) %>%
  transmute(Outcome = as.character(outcome), Analysis,
            `Odds of higher category for intervention dropouts, relative to MAR`,
            `OR (95% CI)` = fmt_ci(OR, lo, hi), p = fmt_p(p))
tip <- rd("S12_pa_item_tipping_full.csv")
tip_note <- paste0(
  "Tipping point (smallest δ with p ≥ .05): ",
  paste(sprintf("%s, δ = %.1f", tip$outcome, tip$tipping_delta_p05), collapse = "; "), ".")
add_table(
  s13,
  "Table S13. Missing-data sensitivity analyses for the two physical activity items at 12 months (all 603 randomized participants)",
  paste("Single-visit cumulative-logit model at 12 months adjusted for the baseline value of the item and covariates;",
        "odds ratios have no participant random effect and are therefore closer to 1 than the mixed-model ORs in Table 3.",
        "Imputation was done separately within each arm (30 imputations) and results were combined with Rubin's rules.",
        "In the MNAR analyses, missing 12-month values of intervention-arm participants were imputed with the linear",
        "predictor shifted down by δ (log-odds), so that their odds of a higher category were exp(−δ) times",
        "those predicted under MAR; control-arm imputations were unchanged.", tip_note,
        "MAR, missing at random; MNAR, missing not at random."),
  "TableS13_item_mnar")

print(doc, target = file.path(ms_dir, "Aim1_tables_revision.docx"))
cat("Tables written to", file.path(ms_dir, "Aim1_tables_revision.docx"), "\n")

# =============================================================================
# Figure S7: posterior predictive check by arm and month (weak prior)
# =============================================================================
ppc <- rd("PA_bayes_ppc_by_arm_full_full.csv") %>%
  mutate(study_month_f = factor(study_month_f, month_levels),
         arm = factor(arm, c("Control", "Intervention")),
         outcome = recode(outcome, "Self-rated PA level" = "Self-rated activity level"),
         cat_lab = case_when(
           outcome == "Exercise frequency" ~ c("0", "1-2", "3-4", "5+")[category],
           TRUE ~ c("Poor", "Fair", "Good", "Excellent")[category]))
cat("\nFigure S7: observed proportion inside the 95% predictive interval in",
    sum(ppc$obs_inside_95), "of", nrow(ppc), "cells\n")

fig_s7 <- function(dat, xlab) {
  dat %>%
    ggplot(aes(x = factor(category), colour = arm)) +
    geom_pointrange(aes(y = pred, ymin = lo, ymax = hi),
                    position = position_dodge(width = 0.5), size = 0.25) +
    geom_point(aes(y = observed), shape = 4, size = 2.2, stroke = 0.9,
               position = position_dodge(width = 0.5)) +
    scale_x_discrete(labels = setNames(dat$cat_lab, dat$category)) +
    scale_colour_manual(values = arm_cols) +
    facet_wrap(~ study_month_f, nrow = 1) +
    labs(x = xlab, y = "Proportion of responses", colour = NULL) +
    theme(legend.position = "bottom")
}
pS7a <- fig_s7(filter(ppc, outcome == "Exercise frequency"), "Exercise frequency (days per week)") +
  labs(title = "A. Exercise frequency")
pS7b <- fig_s7(filter(ppc, outcome == "Self-rated activity level"), "Self-rated physical activity level") +
  labs(title = "B. Self-rated activity level")
if (requireNamespace("patchwork", quietly = TRUE)) {
  pS7 <- patchwork::wrap_plots(pS7a + theme(legend.position = "none"), pS7b, ncol = 1)
} else {
  pS7 <- ppc %>% ggplot(aes(x = factor(category), colour = arm)) +
    geom_pointrange(aes(y = pred, ymin = lo, ymax = hi), position = position_dodge(width = 0.5), size = 0.25) +
    geom_point(aes(y = observed), shape = 4, size = 2.2, stroke = 0.9, position = position_dodge(width = 0.5)) +
    scale_colour_manual(values = arm_cols) + facet_grid(outcome ~ study_month_f) +
    labs(x = "Response category", y = "Proportion of responses", colour = NULL) +
    theme(legend.position = "bottom")
}
save_fig(pS7, "FigureS7_ppc_by_arm", 10, 7)

# =============================================================================
# Figure S8: delta-adjusted tipping-point curves for the two items
# =============================================================================
tp <- mn %>% filter(!is.na(delta)) %>%
  mutate(outcome = recode(outcome, "Self-rated PA level" = "Self-rated activity level"),
         outcome = factor(outcome, c("Exercise frequency", "Self-rated activity level")))
tip_lines <- tip %>%
  mutate(outcome = recode(outcome, "Self-rated PA level" = "Self-rated activity level"),
         outcome = factor(outcome, levels(tp$outcome))) %>%
  filter(!is.na(tipping_delta_p05), tipping_delta_p05 > 0)
pS8 <- tp %>%
  ggplot(aes(x = delta, y = OR, ymin = lo, ymax = hi)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
  geom_ribbon(fill = "#1f5fa8", alpha = 0.15) +
  geom_line(colour = "#1f5fa8", linewidth = 0.8) +
  geom_vline(data = tip_lines, aes(xintercept = tipping_delta_p05),
             linetype = 3, colour = "grey30") +
  scale_y_log10() +
  scale_x_continuous(sec.axis = sec_axis(~ exp(-.x), breaks = c(1, 0.5, 0.25, 0.14),
                                         name = "Odds of a higher category for intervention dropouts, relative to MAR")) +
  facet_wrap(~ outcome) +
  labs(x = "δ (log-odds shift applied to intervention-arm participants missing at 12 months)",
       y = "12-month OR, intervention vs control (95% CI, log scale)")
save_fig(pS8, "FigureS8_item_tipping", 9, 4.5)

cat("Figures written to", file.path(ms_dir, "figures"), "\n")
