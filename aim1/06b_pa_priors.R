###############################################################################
# Aim 1 — 06b Prior specification for the PA Bayesian model (run BEFORE 07)
# Input: aim1_output/behav_long.rds, aim1_covsets.rds
# Output: aim1_output/pa_prior_table.rds / .csv  (read by 07_pa_brms_multivariate.R)
#
# Community of priors for each month-specific intervention log-OR:
#   weak         normal(0, 1)                                    primary
#   skeptical    normal(0, delta/1.645)        P(effect > delta) = 5%
#   enthusiastic normal(delta, delta/1.645)    P(effect < 0)     = 5%
#   historical   student_t(3, MAP mean, MAP sd)  meta-analytic-predictive prior
#                from workplace tracker trials (TRIPPA, CoAct, Song & Baicker),
#                SMD ~ N(0.15, 0.22)
# delta = minimum meaningful effect = SMD 0.2, converted to each outcome's
# participant-conditional log-OR scale:
#   log-OR (population-average) = 1.81 x SMD                 (Chinn 2000)
#   conditional = population-average x c,  c = sqrt(1 + 0.346 * sigma^2)
#   sigma = participant random-intercept SD from the ordinal mixed model
###############################################################################

suppressPackageStartupMessages({ library(dplyr); library(purrr); library(readr); library(ordinal) })

out_dir <- "aim1_output"
covset  <- "full"
delta_smd <- 0.20                     # minimum meaningful effect (SMD)
map_smd   <- c(mean = 0.15, sd = 0.22)  # historical MAP prior on the SMD scale

behav_long <- readRDS(file.path(out_dir, "behav_long.rds"))
covs <- readRDS(file.path(out_dir, "aim1_covsets.rds"))[[covset]]

items <- c(ypa = "physical_activity", ydays = "exercise_days")

# 1. participant random-intercept SD (sigma) for each outcome
sig <- map_dfr(names(items), function(r) {
  d <- behav_long %>% filter(item == items[[r]]) %>% droplevels()
  f <- as.formula(paste("ordered(y) ~ study_month_f + study_month_f:intervention + base_c +",
                        paste(covs, collapse = " + "), "+ (1 | subject_id)"))
  m <- clmm(f, data = d, nAGQ = 7)
  s <- as.numeric(sqrt(VarCorr(m)$subject_id))
  tibble(resp = r, item = items[[r]], sigma = s, c = sqrt(1 + 0.346 * s^2))
})
cat("Random-intercept SD and conversion factor by outcome:\n"); print(sig, digits = 3)

# 2. priors on each outcome's conditional log-OR scale
k <- 1.81
pri_tab <- sig %>% rowwise() %>% mutate(
  delta_logor = delta_smd * k * c,
  sd_skep     = delta_logor / 1.645,
  map_mean    = map_smd["mean"] * k * c,
  map_sd      = map_smd["sd"]   * k * c
) %>% ungroup()

pri_long <- bind_rows(
  pri_tab %>% transmute(resp, prior_set = "weak",         prior = "normal(0, 1)"),
  pri_tab %>% transmute(resp, prior_set = "skeptical",    prior = sprintf("normal(0, %.3f)", sd_skep)),
  pri_tab %>% transmute(resp, prior_set = "enthusiastic", prior = sprintf("normal(%.3f, %.3f)", delta_logor, sd_skep)),
  pri_tab %>% transmute(resp, prior_set = "historical",   prior = sprintf("student_t(3, %.3f, %.3f)", map_mean, map_sd))
) %>% arrange(resp, prior_set)

cat("\nMinimum meaningful effect (delta) on each outcome's scale:\n")
print(pri_tab %>% transmute(resp, delta_logor = round(delta_logor, 3), delta_OR = round(exp(delta_logor), 2)))
cat("\nPrior table used by 07:\n"); print(pri_long, n = Inf)

# 3. quick check of what each prior implies for the OR (2.5%, 50%, 97.5%)
implied <- pri_long %>% rowwise() %>% mutate(
  draws = list({
    p <- prior
    if (grepl("^normal", p)) { v <- as.numeric(regmatches(p, gregexpr("-?[0-9.]+", p))[[1]]); rnorm(1e5, v[1], v[2]) }
    else { v <- as.numeric(regmatches(p, gregexpr("-?[0-9.]+", p))[[1]]); v[2] + v[3] * rt(1e5, v[1]) }
  }),
  OR_2.5 = exp(quantile(draws, .025)), OR_50 = exp(median(draws)), OR_97.5 = exp(quantile(draws, .975)),
  P_OR_gt_1 = mean(draws > 0)
) %>% select(-draws) %>% ungroup()
cat("\nImplied prior distribution of the OR:\n"); print(implied, n = Inf, digits = 3)

saveRDS(pri_long, file.path(out_dir, "pa_prior_table.rds"))
write_csv(left_join(pri_long, implied %>% select(resp, prior_set, OR_2.5, OR_50, OR_97.5, P_OR_gt_1),
                    by = c("resp", "prior_set")),
          file.path(out_dir, "pa_prior_table.csv"))
write_csv(pri_tab, file.path(out_dir, "pa_prior_derivation.csv"))
cat("\nSaved pa_prior_table.rds/.csv and pa_prior_derivation.csv — keep these with your analysis plan.\n")
