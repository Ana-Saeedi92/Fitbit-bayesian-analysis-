###############################################################################
# Aim 1 — 05 Frequentist primary composite analysis + sensitivity analyses
# Inputs (from 01): item_long_z.rds, behav_long.rds, model_covars.rds,
#                   aim1_covsets.rds
#
# Outcomes: domain composites = mean of the standardised items (z) within
#   Activity, Diet, Sleep, Mind, and Overall (all 14 items), per participant
#   and month. Units: pooled-SD units (same scale as F2).
#
#   S0  Primary: MMRM, composites, "full" covariates, all available data (MAR)
#   S1  Covariate sensitivity: MMRM with "minimal" covariates
#   S2  Completers only: participants with all 4 follow-up waves
#   S3  Multiple imputation under MAR (all 603 randomized), ANCOVA per month
#   S4  Delta-adjusted tipping point (MNAR): intervention dropouts made worse
#       by delta until the 12-month effect is no longer significant
#   S5  Published method vs baseline-adjusted (4 general behaviour items)
#   S6  Proportional-odds check for the item-level ordinal models (F1)
#
# Packages: install.packages(c("mmrm", "mice")) if needed.
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
  library(mmrm); library(mice); library(ordinal)
})

out_dir        <- "aim1_output"
covset_primary <- "full"
m_imp          <- 30          # number of imputations
n_boot         <- 500         # bootstrap replicates for S5
set.seed(20201229)

item_long_z  <- readRDS(file.path(out_dir, "item_long_z.rds"))
behav_long   <- readRDS(file.path(out_dir, "behav_long.rds"))
model_covars <- readRDS(file.path(out_dir, "model_covars.rds"))
covsets      <- readRDS(file.path(out_dir, "aim1_covsets.rds"))
month_levels <- c("3 months", "6 months", "9 months", "12 months")
domains      <- c("Overall", "Activity", "Diet", "Sleep", "Mind")

# =============================================================================
# 1. Composite scores (wide: one row per participant x domain)
# =============================================================================
n_items_dom <- item_long_z %>% distinct(item, domain) %>% count(domain, name = "n_total") %>%
  mutate(domain = as.character(domain)) %>%
  bind_rows(tibble(domain = "Overall", n_total = n_distinct(item_long_z$item)))

comp <- bind_rows(
  item_long_z %>% mutate(domain = as.character(domain)),
  item_long_z %>% mutate(domain = "Overall")
) %>%
  filter(!is.na(z)) %>%
  group_by(subject_id, domain, study_month) %>%
  summarise(score = mean(z), n_items = n(), .groups = "drop") %>%
  left_join(n_items_dom, by = "domain") %>%
  filter(n_items >= ceiling(n_total / 2))          # at least half the domain's items answered

arm_tab <- item_long_z %>% distinct(subject_id, study_arm) %>%
  mutate(intervention = as.integer(study_arm == 1))
stopifnot(nrow(arm_tab) == 603)

comp_wide <- crossing(arm_tab, domain = domains) %>%
  left_join(comp %>% select(subject_id, domain, study_month, score) %>%
              pivot_wider(names_from = study_month, values_from = score, names_prefix = "m"),
            by = c("subject_id", "domain")) %>%
  rename(base_score = m0) %>%
  left_join(model_covars %>% select(subject_id, all_of(unique(unlist(covsets)))), by = "subject_id")

comp_fu <- comp_wide %>%
  pivot_longer(c(m3, m6, m9, m12), names_to = "visit", values_to = "score") %>%
  mutate(study_month   = as.numeric(sub("m", "", visit)),
         study_month_f = factor(study_month, levels = c(3, 6, 9, 12), labels = month_levels),
         subject_id    = factor(subject_id))

cat("Composite availability (participants with a score) by domain and month:\n")
print(comp_fu %>% group_by(domain, study_month_f) %>% summarise(n = sum(!is.na(score)), .groups = "drop") %>%
        pivot_wider(names_from = study_month_f, values_from = n))

# =============================================================================
# 2. MMRM helper
#    score ~ study_month_f + study_month_f:intervention + study_month_f:base_score
#            + covariates + us(study_month_f | subject_id)
#    -> month-specific treatment effects, baseline effect allowed to vary by month,
#       unstructured covariance, Satterthwaite df. Valid under MAR.
# =============================================================================
fit_mmrm <- function(dat, covs, label) {
  dat <- dat %>% filter(!is.na(base_score)) %>% droplevels() %>% as.data.frame()
  fml <- as.formula(paste(
    "score ~ study_month_f + study_month_f:intervention + study_month_f:base_score +",
    paste(covs, collapse = " + "), "+ us(study_month_f | subject_id)"))
  fit <- mmrm(fml, data = dat)
  cf  <- summary(fit)$coefficients
  idx <- grep("^study_month_f.*:intervention$", rownames(cf))
  tibble(analysis = label,
         study_month_f = factor(sub("^study_month_f(.*):intervention$", "\\1", rownames(cf)[idx]),
                                levels = month_levels),
         est = cf[idx, "Estimate"], se = cf[idx, "Std. Error"], df = cf[idx, "df"],
         p = cf[idx, "Pr(>|t|)"],
         n_participants = n_distinct(dat$subject_id[!is.na(dat$score)])) %>%
    mutate(lo = est - qt(.975, df) * se, hi = est + qt(.975, df) * se)
}

# =============================================================================
# S0 / S1 / S2: MMRM primary, minimal covariates, completers
# =============================================================================
completers <- comp_fu %>% group_by(subject_id, domain) %>%
  summarise(all4 = all(!is.na(score)), .groups = "drop")

mmrm_res <- map_dfr(domains, function(dm) {
  dd <- comp_fu %>% filter(domain == dm)
  dc <- dd %>% semi_join(completers %>% filter(domain == dm, all4), by = c("subject_id", "domain"))
  bind_rows(
    fit_mmrm(dd, covsets[[covset_primary]], "S0 MMRM primary (full covariates)"),
    fit_mmrm(dd, covsets[["minimal"]],      "S1 MMRM minimal covariates"),
    fit_mmrm(dc, covsets[[covset_primary]], "S2 MMRM completers only")
  ) %>% mutate(domain = dm, .before = 1)
})
write_csv(mmrm_res, file.path(out_dir, "S0_S2_mmrm_composites.csv"))
cat("\nS0-S2: MMRM treatment effects (pooled-SD units)\n")
print(mmrm_res %>% select(domain, analysis, study_month_f, est, lo, hi, p, n_participants) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)

# =============================================================================
# S3 / S4: Multiple imputation (MAR) and delta-adjusted tipping point (MNAR)
#   - all 603 randomized participants (including the 29 with no follow-up)
#   - imputation done separately within each arm (preserves arm differences)
#   - analysis: ANCOVA at each month, pooled with Rubin's rules
# =============================================================================
covs_p <- covsets[[covset_primary]]

impute_domain <- function(dm) {
  d <- comp_wide %>% filter(domain == dm) %>%
    select(subject_id, intervention, base_score, m3, m6, m9, m12, all_of(covs_p))
  per_arm <- map(c(1, 0), function(a) {
    da <- d %>% filter(intervention == a)
    imp <- mice(da %>% select(-subject_id, -intervention), m = m_imp, method = "pmm",
                printFlag = FALSE, seed = 20201229 + a)
    list(imp = imp, ids = da$subject_id, miss12 = is.na(da$m12), a = a)
  })
  # list of m completed datasets (both arms stacked) with a flag for imputed month-12 values
  map(seq_len(m_imp), function(k) map_dfr(per_arm, function(pa)
    complete(pa$imp, k) %>% mutate(subject_id = pa$ids, intervention = pa$a, miss12 = pa$miss12)))
}

pool_fit <- function(completed, outcome, delta = 0) {
  fml <- as.formula(paste(outcome, "~ intervention + base_score +", paste(covs_p, collapse = " + ")))
  fits <- map(completed, function(cd) {
    if (delta != 0) cd <- cd %>% mutate(m12 = if_else(intervention == 1 & miss12, m12 - delta, m12))
    m <- lm(fml, data = cd)
    c(est = unname(coef(m)["intervention"]), var = vcov(m)["intervention", "intervention"],
      df = m$df.residual)
  })
  Q <- map_dbl(fits, "est"); U <- map_dbl(fits, "var")
  pl <- pool.scalar(Q, U, n = nrow(completed[[1]]), k = length(coef(lm(fml, completed[[1]]))))
  tibble(est = pl$qbar, se = sqrt(pl$t), df = pl$df) %>%
    mutate(lo = est - qt(.975, df) * se, hi = est + qt(.975, df) * se,
           p = 2 * pt(-abs(est / se), df))
}

mi_res <- list(); tip_res <- list()
deltas <- seq(0, 1, by = 0.02)
for (dm in domains) {
  cat("Imputing", dm, "...\n")
  completed <- impute_domain(dm)
  mi_res[[dm]] <- map2_dfr(c("m3", "m6", "m9", "m12"), month_levels, function(o, lab)
    pool_fit(completed, o) %>% mutate(domain = dm, analysis = "S3 MI under MAR (n = 603)",
                                      study_month_f = factor(lab, month_levels), .before = 1))
  tip_res[[dm]] <- map_dfr(deltas, ~ pool_fit(completed, "m12", delta = .x) %>%
                             mutate(domain = dm, delta = .x, .before = 1))
}
mi_res  <- bind_rows(mi_res)
tip_res <- bind_rows(tip_res)
write_csv(mi_res,  file.path(out_dir, "S3_mi_mar.csv"))
write_csv(tip_res, file.path(out_dir, "S4_tipping_point.csv"))

cat("\nS3: MI under MAR, ANCOVA treatment effects (pooled-SD units)\n")
print(mi_res %>% select(domain, study_month_f, est, lo, hi, p) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)

tip_summary <- tip_res %>% group_by(domain) %>%
  summarise(effect_at_delta0 = est[delta == 0],
            p_at_delta0      = p[delta == 0],
            tipping_delta    = if (any(p >= .05)) min(delta[p >= .05]) else NA_real_,
            .groups = "drop")
cat("\nS4: tipping point — smallest delta (pooled-SD units subtracted from imputed 12-month\n",
    "scores of intervention dropouts only) at which the 12-month effect is no longer p < .05:\n")
print(tip_summary %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
cat("Interpretation: compare tipping_delta with effect_at_delta0. A tipping delta several\n",
    "times larger than the effect means implausibly bad dropouts would be needed to erase it.\n")

# =============================================================================
# S5: Published method vs baseline-adjusted (completers at 0 and 12 months)
#   "positive" = rating >= 3 (good / excellent) on the 4-level general items
# =============================================================================
rep_items <- c("physical_activity", "eating_habits", "sleep_habits", "mindful_skills")
rw <- item_long_z %>%
  filter(item %in% rep_items, study_month %in% c(0, 12)) %>%
  select(subject_id, study_arm, item, study_month, y_raw) %>%
  pivot_wider(names_from = study_month, values_from = y_raw, names_prefix = "m") %>%
  filter(!is.na(m0), !is.na(m12)) %>%
  mutate(intervention = as.integer(study_arm == 1),
         pos0 = as.integer(m0 >= 3), pos12 = as.integer(m12 >= 3)) %>%
  left_join(model_covars %>% select(subject_id, all_of(covs_p)), by = "subject_id")

gcomp_rd <- function(d) {
  m <- glm(as.formula(paste("pos12 ~ intervention + factor(m0) +", paste(covs_p, collapse = " + "))),
           family = binomial, data = d)
  100 * (mean(predict(m, transform(d, intervention = 1), type = "response")) -
         mean(predict(m, transform(d, intervention = 0), type = "response")))
}
s5 <- map_dfr(rep_items, function(it) {
  d <- rw %>% filter(item == it)
  chg <- d$pos12 - d$pos0
  did <- 100 * (mean(chg[d$intervention == 1]) - mean(chg[d$intervention == 0]))
  did_se <- 100 * sqrt(var(chg[d$intervention == 1]) / sum(d$intervention == 1) +
                       var(chg[d$intervention == 0]) / sum(d$intervention == 0))
  rd <- gcomp_rd(d)
  bt <- replicate(n_boot, gcomp_rd(d[sample(nrow(d), replace = TRUE), ]))
  tibble(item = it, n = nrow(d),
         pct_pos_bl_I = 100 * mean(d$pos0[d$intervention == 1]),
         pct_pos_bl_C = 100 * mean(d$pos0[d$intervention == 0]),
         published_DiD = did, published_lo = did - 1.96 * did_se, published_hi = did + 1.96 * did_se,
         adjusted_RD = rd, adjusted_lo = quantile(bt, .025), adjusted_hi = quantile(bt, .975))
})
write_csv(s5, file.path(out_dir, "S5_published_vs_adjusted.csv"))
cat("\nS5: % positive at 12 months — published difference-in-differences vs\n",
    "baseline- and covariate-adjusted risk difference (percentage points)\n")
print(s5 %>% mutate(across(where(is.numeric), ~ round(.x, 1))), width = Inf)

# =============================================================================
# S6: Proportional-odds check (12-month item models, fixed effects)
#   Small p = the intervention effect differs across category thresholds.
# =============================================================================
s6 <- map_dfr(levels(behav_long$item), function(it) {
  d12 <- behav_long %>% filter(item == it, study_month == 12) %>% droplevels()
  m <- clm(as.formula(paste("ordered(y) ~ intervention + base_c +", paste(covs_p, collapse = " + "))),
           data = d12)
  nt <- tryCatch(nominal_test(m, scope = ~ intervention), error = function(e) NULL)
  tibble(item = it,
         p_nonproportional_intervention = if (is.null(nt)) NA_real_ else nt["intervention", "Pr(>Chi)"])
}) %>% mutate(q_fdr = p.adjust(p_nonproportional_intervention, "BH"))
write_csv(s6, file.path(out_dir, "S6_proportional_odds.csv"))
cat("\nS6: proportional-odds test for the intervention term, 12 months\n")
print(s6 %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)

# =============================================================================
# Summary: Overall composite, 12 months, across analyses
# =============================================================================
summary_12 <- bind_rows(
  mmrm_res %>% filter(domain == "Overall", study_month_f == "12 months") %>%
    select(analysis, est, lo, hi, p),
  mi_res %>% filter(domain == "Overall", study_month_f == "12 months") %>%
    select(analysis, est, lo, hi, p)
)
cat("\n================ OVERALL COMPOSITE, 12 MONTHS ================\n")
print(summary_12 %>% mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf)
cat("Tipping-point delta (Overall):",
    tip_summary$tipping_delta[tip_summary$domain == "Overall"], "pooled-SD units\n")
write_csv(summary_12, file.path(out_dir, "S_summary_overall_12m.csv"))
cat("\nAlso rerun 02_frequentist.R with covset <- \"minimal\" for the item-level covariate sensitivity.\n")
