# =============================================================================
# 15_main_figures.R  -  Figures 2 to 5 of the manuscript, from the CURRENT Rmd outputs
#
# Why: the Figure 2-5 files you have were made on Dec 1 by the old script
# 08_tables_figures.R. Figures 3 and 4 still show the old bivariate Bayesian
# model, and Figure 5 shows the old risk differences, so they do not match
# Tables 3 and 4. The Rmd writes the tables but has no code for these figures.
#
# How to run: after the Rmd has run (chunks 05, 06 and 07 must have written their
# CSVs), paste this as a new chunk at the end of the Rmd, or run it with the
# working directory set to the folder that contains aim1_output/.
# Output: aim1_output/figures_main/Figure2..Figure5 (.png at 300 dpi and .pdf)
# =============================================================================
library(tidyverse)

out_dir <- "aim1_output"
fig_dir <- file.path(out_dir, "figures_main")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

month_levels <- c("3 months", "6 months", "9 months", "12 months")
theme_set(theme_bw(base_size = 12))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
}
need <- function(f) {
  p <- file.path(out_dir, f)
  if (!file.exists(p)) stop("Missing ", p, " - run the chunk that writes it first.")
  read_csv(p, show_col_types = FALSE)
}

# ---- inputs (all written by the Rmd) ----------------------------------------
mmrm <- need("S0_S2_mmrm_composites.csv")                # chunk 05
p1   <- need("P1_pa_ordinal_ORs_full_2items.csv")        # chunk 06
p4   <- need("P4_pa_risk_differences_full_2items.csv")   # chunk 06
eff  <- need("PA_bayes_effects_all_priors_full_full.csv")# chunk 07
avg  <- need("PA_bayes_avg_effect_full.csv")             # chunk 07

prior_lab <- c(weak = "Weakly informative (main)", skeptical = "Skeptical",
               enthusiastic = "Enthusiastic", historical = "Historical (MAP)")
dom_lab   <- c(Overall = "Overall (14 items)", Activity = "Physical activity (3 items)",
               Diet = "Diet (4 items)", Sleep = "Sleep (5 items)", Mind = "Mindfulness (2 items)")
outcomes  <- c("Exercise frequency", "Self-rated PA level")

# ---- Figure 2. Domain composite effects by month (MMRM, main analysis) --------
fig2 <- mmrm %>%
  filter(str_detect(analysis, "^S0")) %>%
  mutate(domain = factor(dom_lab[domain], dom_lab),
         month  = factor(study_month_f, month_levels)) %>%
  ggplot(aes(month, est, ymin = lo, ymax = hi)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_pointrange(colour = "#1f5fa8") +
  geom_line(aes(group = 1), colour = "#1f5fa8", alpha = .5) +
  facet_wrap(~ domain, nrow = 1) +
  labs(x = NULL, y = "Intervention - control difference\n(pooled-SD units, 95% CI)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(fig2, "Figure2_domain_effects", 11, 3.6)

# ---- Figure 3. PA effects by month: frequentist vs Bayesian (weak prior) -----
fig3 <- bind_rows(
  p1  %>% transmute(outcome, month = as.character(study_month_f), OR, lo, hi,
                    model = "Ordinal mixed model (frequentist, 95% CI)"),
  eff %>% filter(prior == "weak") %>%
    transmute(outcome, month, OR, lo, hi,
              model = "Bayesian ordinal mixed model, weakly informative prior (95% CrI)")) %>%
  mutate(month   = factor(month, month_levels),
         outcome = factor(outcome, outcomes),
         model   = factor(model, unique(model))) %>%
  ggplot(aes(month, OR, ymin = lo, ymax = hi, colour = model)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange(position = position_dodge(width = .5)) +
  scale_y_log10() +
  scale_colour_manual(values = c("#1f5fa8", "#7f7f7f")) +
  facet_wrap(~ outcome) +
  labs(x = NULL, y = "Odds ratio (log scale), 95% interval", colour = NULL) +
  theme(legend.position = "bottom", legend.direction = "vertical")
save_fig(fig3, "Figure3_PA_effects_by_month", 9, 5)

# ---- Figure 4. Prior sensitivity: 12 months and average over follow-up -------
f4d <- bind_rows(
  eff %>% filter(month == "12 months") %>% transmute(outcome, prior, OR, lo, hi, when = "12 months"),
  avg %>% transmute(outcome, prior, OR, lo, hi, when = "Average, 3-12 months")) %>%
  filter(prior %in% names(prior_lab)) %>%             # drops historical_noLinnan
  mutate(prior   = factor(prior_lab[prior], rev(prior_lab)),
         outcome = factor(outcome, outcomes),
         when    = factor(when, c("12 months", "Average, 3-12 months")))
fig4 <- f4d %>%
  ggplot(aes(OR, prior, xmin = lo, xmax = hi)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange(colour = "#1f5fa8") +
  scale_x_log10() +
  facet_grid(when ~ outcome) +
  labs(x = "Odds ratio (log scale), 95% credible interval", y = NULL)
save_fig(fig4, "Figure4_prior_sensitivity", 9, 4.5)

# ---- Figure 5. Adjusted risk differences (Firth + g-computation) -------------
fig5 <- p4 %>%
  mutate(month   = factor(study_month_f, month_levels),
         outcome = factor(outcome, outcomes),
         type    = factor(type, c("floor", "ceiling"))) %>%
  ggplot(aes(month, RD, ymin = lo, ymax = hi, colour = type)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_pointrange(position = position_dodge(width = .5)) +
  scale_colour_manual(values = c(floor = "#d95f02", ceiling = "#1f5fa8"),
                      labels = c(floor = "Leaving lowest category", ceiling = "Reaching top categories")) +
  facet_wrap(~ outcome) +
  labs(x = NULL, y = "Adjusted risk difference, percentage points (95% CI)", colour = NULL) +
  theme(legend.position = "bottom")
save_fig(fig5, "Figure5_PA_risk_differences", 9, 4.5)

# ---- quick check against Tables 3 and 4 ---------------------------------------
cat("\nFigure 4 values (compare with Table 4):\n")
print(f4d %>% arrange(outcome, when, desc(prior)) %>% mutate(across(c(OR, lo, hi), ~ round(.x, 2))), n = Inf)
cat("\nFigure 5 values at 12 months (compare with Table 3):\n")
print(p4 %>% filter(study_month_f == "12 months") %>% select(outcome, type, RD, lo, hi) %>%
        mutate(across(c(RD, lo, hi), ~ round(.x, 1))))
cat("\nFigures saved to", fig_dir, "\n")
