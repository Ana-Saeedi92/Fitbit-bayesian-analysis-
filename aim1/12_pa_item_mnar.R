###############################################################################
# Aim 1 — 12 Physical activity items: missing-data sensitivity at 12 months
#          (MAR multiple imputation and delta-adjusted MNAR tipping point)
# Revision plan item #8. Extends S3/S4 of 05 (composites) to the two ordinal
# PA items: self-rated PA level (physical_activity) and exercise frequency
# (exercise_days).
#
# Inputs (from 01): item_long_z.rds, model_covars.rds, aim1_covsets.rds
#
# Steps, for each item, separately within each arm (as in 05):
#   1. mice (pmm) imputes baseline and 3-12-month values for all 603 randomized
#      participants under MAR (m = 30).
#   2. Missing 12-month values are then re-imputed from a proportional-odds
#      model (MASS::polr) fitted to the observed 12-month values of that arm,
#      with predictors baseline, 3/6/9-month values and the covariates.
#      Parameters are drawn from their approximate posterior (proper imputation).
#      For intervention-arm participants with a missing 12-month value, the
#      linear predictor is shifted down by delta (log-odds): their odds of a
#      higher category are exp(-delta) times those predicted under MAR.
#      delta = 0 is MAR. The same random numbers are used for every delta, so
#      the curve is smooth.
#   3. Analysis model per completed dataset: single-visit cumulative-logit
#      model at 12 months, clm(m12 ~ intervention + baseline + covariates);
#      log-ORs pooled with Rubin's rules.
#   4. Tipping point: smallest delta at which p >= .05, and smallest delta at
#      which the pooled OR is <= 1.
# Reference rows: complete-case clm at 12 months; MAR with mice-pmm m12.
#
# NOTE: these ORs come from a single-visit model without random effects, so
# they are on a different (population-average-like) scale from the clmm ORs in
# Table 3 and are expected to be closer to 1. Compare within this script:
# delta = 0 vs complete case vs larger deltas.
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
  library(mice); library(ordinal); library(MASS); library(ggplot2)
})
select <- dplyr::select            # MASS masks dplyr::select

out_dir <- "aim1_output"
covset  <- "full"
m_imp   <- 30
deltas  <- seq(0, 2, by = 0.1)     # log-odds shift for intervention-arm dropouts
set.seed(20201229)

item_long_z  <- readRDS(file.path(out_dir, "item_long_z.rds"))
model_covars <- readRDS(file.path(out_dir, "model_covars.rds"))
covsets      <- readRDS(file.path(out_dir, "aim1_covsets.rds"))
covs         <- covsets[[covset]]
cov_str      <- paste(covs, collapse = " + ")

pa_labels <- c(physical_activity = "Self-rated PA level", exercise_days = "Exercise frequency")

arm_tab <- item_long_z %>% distinct(subject_id, study_arm) %>%
  mutate(intervention = as.integer(study_arm == 1))
stopifnot(nrow(arm_tab) == 603, !anyDuplicated(arm_tab$subject_id))

# -----------------------------------------------------------------------------
# Wide data for one item: one row per randomized participant
# -----------------------------------------------------------------------------
make_wide <- function(it) {
  w <- item_long_z %>%
    filter(item == it, study_month %in% c(0, 3, 6, 9, 12)) %>%
    select(subject_id, study_month, y) %>%
    pivot_wider(names_from = study_month, values_from = y, names_prefix = "m")
  out <- arm_tab %>%
    left_join(w, by = "subject_id") %>%
    left_join(model_covars %>% select(subject_id, all_of(covs)), by = "subject_id") %>%
    mutate(across(all_of(covs) & where(is.character), factor))   # same levels in both arms
  stopifnot(all(c("m0", "m3", "m6", "m9", "m12") %in% names(out)), nrow(out) == 603)
  out
}

# -----------------------------------------------------------------------------
# Draw a missing 12-month category from a polr fit, with a delta shift
#   fit   : polr fitted to observed m12 in one arm
#   theta : one parameter draw c(beta, zeta)
#   nd    : rows to impute;  u : one uniform per row (common random numbers)
# -----------------------------------------------------------------------------
draw_m12 <- function(fit, theta, nd, u, shift) {
  tt <- delete.response(terms(fit))
  X  <- model.matrix(tt, model.frame(tt, nd, xlev = fit$xlevels))
  beta <- theta[names(coef(fit))]
  zeta <- sort(theta[names(fit$zeta)])
  eta  <- drop(X[, names(beta), drop = FALSE] %*% beta) - shift
  cdf  <- plogis(outer(-eta, zeta, "+"))          # rows x (K-1): P(Y <= k)
  1L + rowSums(u > cdf)
}

analyse <- function(cd) {
  cd <- cd %>% mutate(m12 = factor(m12, levels = sort(unique(m12)), ordered = TRUE),
                      base_c = m0 - mean(m0))
  m <- clm(as.formula(paste("m12 ~ intervention + base_c +", cov_str)), data = cd)
  c(est = unname(coef(m)["intervention"]), var = vcov(m)["intervention", "intervention"])
}

pool_est <- function(fits, n) {
  Q <- map_dbl(fits, "est"); U <- map_dbl(fits, "var")
  pl <- pool.scalar(Q, U, n = n, k = length(covs) + 3)
  tibble(logOR = pl$qbar, se = sqrt(pl$t), df = pl$df) %>%
    mutate(OR = exp(logOR), lo = exp(logOR - qt(.975, df) * se),
           hi = exp(logOR + qt(.975, df) * se), p = 2 * pt(-abs(logOR / se), df))
}

# =============================================================================
# Run for each item
# =============================================================================
run_item <- function(it) {
  cat("\n==== Item:", pa_labels[[it]], "====\n")
  wide <- make_wide(it)
  K    <- max(wide$m12, na.rm = TRUE)
  cat("12-month value missing: intervention", sum(is.na(wide$m12[wide$intervention == 1])),
      "of", sum(wide$intervention == 1), "| control", sum(is.na(wide$m12[wide$intervention == 0])),
      "of", sum(wide$intervention == 0), "\n")

  # --- reference: complete case at 12 months --------------------------------
  cc <- wide %>% filter(!is.na(m12), !is.na(m0))
  cc_fit <- analyse(cc)                      # single fit: Wald CI, no pooling
  cc_res <- tibble(logOR = cc_fit[["est"]], se = sqrt(cc_fit[["var"]]), df = Inf) %>%
    mutate(OR = exp(logOR), lo = exp(logOR - qnorm(.975) * se),
           hi = exp(logOR + qnorm(.975) * se), p = 2 * pnorm(-abs(logOR / se)),
           analysis = "Complete case (12-month responders)", delta = NA_real_)

  # --- step 1: MAR imputation within arm --------------------------------------
  per_arm <- map(c(1, 0), function(a) {
    da  <- wide %>% filter(intervention == a)
    imp <- mice(da %>% select(m0, m3, m6, m9, m12, all_of(covs)), m = m_imp, method = "pmm",
                printFlag = FALSE, seed = 20201229 + a)
    list(imp = imp, da = da, miss12 = is.na(da$m12), a = a)
  })

  # MAR with mice-pmm 12-month values (reference)
  pmm_fits <- map(seq_len(m_imp), function(k)
    analyse(map_dfr(per_arm, function(pa) complete(pa$imp, k) %>% mutate(intervention = pa$a))))
  pmm_res <- pool_est(pmm_fits, 603) %>% mutate(analysis = "MI under MAR (mice pmm)", delta = NA_real_)

  # --- step 2: polr re-imputation of missing m12 with delta -------------------
  fml_imp <- as.formula(paste("factor(m12, levels = 1:", K, ", ordered = TRUE) ~ m0 + m3 + m6 + m9 +",
                              cov_str))
  # for each imputation k: completed data per arm + one parameter draw + uniforms
  prep <- map(seq_len(m_imp), function(k) {
    map(per_arm, function(pa) {
      cd <- complete(pa$imp, k) %>% mutate(intervention = pa$a)
      if (!any(pa$miss12)) return(list(cd = cd, miss = pa$miss12, draw = NULL))
      obs <- cd[!pa$miss12, ]
      fit <- tryCatch(polr(fml_imp, data = obs, Hess = TRUE),
                      error = function(e) {
                        message("polr with all covariates failed (", conditionMessage(e),
                                "); refitting with age and sex only")
                        polr(as.formula(paste("factor(m12, levels = 1:", K,
                                              ", ordered = TRUE) ~ m0 + m3 + m6 + m9 + age_c + gender_f")),
                             data = obs, Hess = TRUE)
                      })
      V <- vcov(fit)
      theta <- MASS::mvrnorm(1, c(coef(fit), fit$zeta), V)
      names(theta) <- c(names(coef(fit)), names(fit$zeta))
      list(cd = cd, miss = pa$miss12, fit = fit, theta = theta,
           u = runif(sum(pa$miss12)), a = pa$a)
    })
  })

  tip <- map_dfr(deltas, function(dl) {
    fits <- map(prep, function(arms) {
      cd_all <- map_dfr(arms, function(x) {
        cd <- x$cd
        if (any(x$miss)) {
          shift <- if (x$a == 1) dl else 0
          cd$m12[x$miss] <- draw_m12(x$fit, x$theta, cd[x$miss, ], x$u, shift)
        }
        cd
      })
      analyse(cd_all)
    })
    pool_est(fits, 603) %>% mutate(delta = dl)
  }) %>% mutate(analysis = ifelse(delta == 0, "MI under MAR (polr, delta = 0)",
                                  "Delta-adjusted MNAR (intervention dropouts worse)"))

  bind_rows(cc_res, pmm_res, tip) %>%
    mutate(outcome = pa_labels[[it]], OR_shift = exp(-delta), .before = 1)
}

res <- map_dfr(names(pa_labels), run_item)

tip_summary <- res %>% filter(!is.na(delta)) %>% group_by(outcome) %>%
  summarise(OR_at_delta0  = OR[delta == 0],
            p_at_delta0   = p[delta == 0],
            tipping_delta_p05 = if (any(p >= .05)) min(delta[p >= .05]) else NA_real_,
            tipping_delta_OR1 = if (any(OR <= 1)) min(delta[OR <= 1]) else NA_real_,
            .groups = "drop") %>%
  mutate(dropout_odds_ratio_at_tip = exp(-tipping_delta_p05))

# =============================================================================
# Print and save
# =============================================================================
cat("\n================ 12-MONTH OR: complete case, MAR, MNAR (single-visit clm) ================\n")
print(res %>% filter(is.na(delta) | delta %in% c(0, 0.5, 1, 1.5, 2)) %>%
        select(outcome, analysis, delta, OR, lo, hi, p) %>%
        mutate(across(c(OR, lo, hi), ~ round(.x, 2)), p = signif(p, 3)), n = Inf)

cat("\n================ TIPPING POINTS ================\n",
    "delta = log-odds shift for intervention-arm participants with a missing 12-month value;\n",
    "dropout_odds_ratio_at_tip = exp(-delta): their odds of a higher category relative to MAR.\n")
print(tip_summary %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

write_csv(res,         file.path(out_dir, paste0("S12_pa_item_mnar_", covset, ".csv")))
write_csv(tip_summary, file.path(out_dir, paste0("S12_pa_item_tipping_", covset, ".csv")))

p_tip <- res %>% filter(!is.na(delta)) %>%
  ggplot(aes(x = delta, y = OR, ymin = lo, ymax = hi)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
  geom_ribbon(alpha = 0.2) + geom_line() +
  scale_y_log10() + facet_wrap(~ outcome) +
  labs(x = "Delta (log-odds shift for intervention-arm participants missing at 12 months)",
       y = "12-month OR, intervention vs control (95% CI, log scale)",
       title = "Delta-adjusted tipping-point analysis, physical activity items") +
  theme_bw()
ggsave(file.path(out_dir, paste0("S12_pa_item_tipping_", covset, ".png")),
       p_tip, width = 9, height = 4.5, dpi = 150)

cat("\nSaved results and figure to", out_dir, "\n")
