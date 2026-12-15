###############################################################################
# Aim 1 — 11 Physical activity: Bayesian risk differences and extended
#          diagnostics from the saved bivariate fits (run AFTER 07, mode "full")
# Revision plan items #14 and #16.
#
# Inputs : aim1_output/fits/m_pa_<mode>_<covset>_<prior>_2items.rds  (from 07)
#          aim1_output/P4_pa_risk_differences_<covset>_2items.csv     (from 06; optional)
# Nothing is refitted: every result comes from the saved posterior draws.
#
# Part A  Posterior risk differences (percentage points), intervention - control,
#         at the same cut-points as P4 (06). For each posterior draw:
#           P(y >= k | x, arm) = integral of [1 - logit^-1(thr_(k-1) - eta - u)] N(u; 0, sd)
#         computed by Gauss–Hermite quadrature over the participant random
#         intercept (so the result is population-average, not conditional),
#         then averaged over the participants observed at that month with
#         everyone set to intervention, then to control (standardization).
#         Reported per prior: median RD, 95% CrI, P(RD > 0), and both arms'
#         standardized percentages.
# Part B  Extended diagnostics per prior: max R-hat, min bulk and tail ESS
#         (all parameters and the 8 treatment coefficients), divergences,
#         tree-depth saturation, E-BFMI per chain.
# Part C  Posterior predictive check by arm x month (weak prior): observed vs
#         predicted proportion in each response category, with 95% intervals.
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
  library(brms); library(posterior); library(ggplot2)
})

out_dir    <- "aim1_output"
mode       <- "full"      # must match the fits saved by 07
covset     <- "full"
prior_sets <- c("weak", "skeptical", "enthusiastic", "historical")
n_gh       <- 20          # Gauss–Hermite nodes for integrating over the random intercept
n_ppc      <- 500         # posterior draws used in Part C
max_td     <- 10          # brms/Stan default max_treedepth (07 does not change it)
set.seed(20201229)

lab    <- c(ypa = "Self-rated PA level", ydays = "Exercise frequency")
resps  <- names(lab)
mo_lab <- c(m3 = "3 months", m6 = "6 months", m9 = "9 months", m12 = "12 months")
trt_coefs <- as.vector(outer(resps, names(mo_lab),
                             function(r, mo) paste0("b_", r, "_month_b", mo, ":intervention")))

# same cut-points and labels as P4 in 06_pa_frequentist.R
cuts <- tribble(
  ~resp,   ~y_min, ~type,     ~cut,
  "ypa",   2,      "floor",   "Above 'poor'",
  "ypa",   3,      "ceiling", "Good or excellent",
  "ydays", 2,      "floor",   "Any exercise (not 0 days/week)",
  "ydays", 3,      "ceiling", ">= 3 days/week"
)

fit_path <- function(p) file.path(out_dir, "fits", paste0("m_pa_", mode, "_", covset, "_", p, "_2items.rds"))
missing_fits <- prior_sets[!file.exists(map_chr(prior_sets, fit_path))]
if (length(missing_fits) > 0)
  stop("Saved fits not found for: ", paste(missing_fits, collapse = ", "),
       ". Run 07_pa_brms_multivariate.R with mode = '", mode, "' first.")

# Gauss–Hermite nodes/weights for a standard normal (Golub–Welsch)
gh_normal <- function(n) {
  J <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1))
  J[cbind(1:(n - 1), 2:n)] <- off
  J[cbind(2:n, 1:(n - 1))] <- off
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}
gh <- gh_normal(n_gh)
stopifnot(abs(sum(gh$w) - 1) < 1e-8, abs(sum(gh$w * gh$x^2) - 1) < 1e-6)

# population-average P(y >= k) for each draw, averaged over the rows of nd
# eta: draws x rows (no thresholds, no random effects); thr_k: draws; sdv: draws
p_ge_avg <- function(eta, thr_k, sdv) {
  out <- matrix(0, nrow(eta), ncol(eta))
  for (j in seq_along(gh$x)) {
    u <- gh$x[j] * sdv                               # length = draws, recycles down columns
    out <- out + gh$w[j] * (1 - plogis(thr_k - eta - u))
  }
  rowMeans(out)
}

# =============================================================================
# Loop over priors
# =============================================================================
rd_all <- list(); diag_all <- list(); ppc_all <- NULL

for (p in prior_sets) {
  cat("\n==== Prior:", p, "====\n")
  fit <- readRDS(fit_path(p))
  d   <- fit$data
  stopifnot(all(c(resps, "month_b", "intervention", "subject_id") %in% names(d)),
            all(sort(unique(d$intervention)) == c(0, 1)))
  dr  <- as_draws_df(fit)

  # ---------------------------------------------------------------------------
  # Part A: posterior risk differences
  # ---------------------------------------------------------------------------
  rd_all[[p]] <- pmap_dfr(cuts, function(resp, y_min, type, cut) {
    thr_k <- dr[[paste0("b_", resp, "_Intercept[", y_min - 1, "]")]]
    sdv   <- dr[[paste0("sd_subject_id__", resp, "_Intercept")]]
    stopifnot(!is.null(thr_k), !is.null(sdv))
    map_dfr(names(mo_lab), function(mo) {
      nd <- d %>% filter(month_b == mo)
      eta1 <- posterior_linpred(fit, newdata = mutate(nd, intervention = 1), resp = resp,
                                re_formula = NA, incl_thres = FALSE)
      eta0 <- posterior_linpred(fit, newdata = mutate(nd, intervention = 0), resp = resp,
                                re_formula = NA, incl_thres = FALSE)
      stopifnot(nrow(eta1) == length(thr_k))
      p1 <- 100 * p_ge_avg(eta1, thr_k, sdv)
      p0 <- 100 * p_ge_avg(eta0, thr_k, sdv)
      rd <- p1 - p0
      tibble(prior = p, outcome = lab[[resp]], cut = cut, type = type,
             study_month_f = factor(mo_lab[[mo]], mo_lab), n = nrow(nd),
             pct_I = median(p1), pct_C = median(p0),
             RD = median(rd), lo = quantile(rd, .025), hi = quantile(rd, .975),
             P_RD_gt_0 = mean(rd > 0))
    })
  })

  # ---------------------------------------------------------------------------
  # Part B: extended diagnostics
  # ---------------------------------------------------------------------------
  sm  <- summarise_draws(dr, "rhat", "ess_bulk", "ess_tail")
  smt <- sm %>% filter(variable %in% trt_coefs)
  stopifnot(nrow(smt) == length(trt_coefs))
  np  <- nuts_params(fit)
  ebfmi <- np %>% filter(Parameter == "energy__") %>% arrange(Chain, Iteration) %>%
    group_by(Chain) %>%
    summarise(ebfmi = sum(diff(Value)^2) / sum((Value - mean(Value))^2), .groups = "drop")
  diag_all[[p]] <- tibble(
    prior            = p,
    n_draws          = nrow(dr),
    max_rhat         = max(sm$rhat, na.rm = TRUE),
    min_ess_bulk     = min(sm$ess_bulk, na.rm = TRUE),
    min_ess_tail     = min(sm$ess_tail, na.rm = TRUE),
    trt_max_rhat     = max(smt$rhat),
    trt_min_ess_bulk = min(smt$ess_bulk),
    trt_min_ess_tail = min(smt$ess_tail),
    divergences      = sum(np$Value[np$Parameter == "divergent__"]),
    treedepth_hits   = sum(np$Value[np$Parameter == "treedepth__"] >= max_td),
    min_ebfmi        = min(ebfmi$ebfmi)
  )

  # ---------------------------------------------------------------------------
  # Part C: posterior predictive check by arm x month (weak prior only)
  # ---------------------------------------------------------------------------
  if (p == "weak") {
    ids <- sample(nrow(dr), min(n_ppc, nrow(dr)))
    ppc_all <- map_dfr(resps, function(resp) {
      yrep <- posterior_predict(fit, resp = resp, draw_ids = ids)
      yobs <- d[[resp]]
      K    <- max(yobs)
      grid <- crossing(arm = c(0, 1), mo = names(mo_lab), k = seq_len(K))
      pmap_dfr(grid, function(arm, mo, k) {
        idx  <- which(d$intervention == arm & d$month_b == mo)
        prop <- rowMeans(yrep[, idx, drop = FALSE] == k)
        tibble(outcome = lab[[resp]], arm = ifelse(arm == 1, "Intervention", "Control"),
               study_month_f = factor(mo_lab[[mo]], mo_lab), category = k, n = length(idx),
               observed = mean(yobs[idx] == k),
               pred = median(prop), lo = quantile(prop, .025), hi = quantile(prop, .975),
               obs_inside_95 = observed >= lo & observed <= hi)
      })
    })
  }
  rm(fit, dr); gc()
}

rd_all   <- bind_rows(rd_all) %>% mutate(prior = factor(prior, prior_sets))
diag_all <- bind_rows(diag_all)

# =============================================================================
# Compare with the frequentist g-computation (P4), if available
# =============================================================================
p4_path <- file.path(out_dir, paste0("P4_pa_risk_differences_", covset, "_2items.csv"))
if (file.exists(p4_path)) {
  p4 <- read_csv(p4_path, show_col_types = FALSE) %>%
    transmute(outcome, cut, study_month_f = factor(study_month_f, mo_lab),
              RD_freq = RD, lo_freq = lo, hi_freq = hi, n_freq = n)
  rd_cmp <- rd_all %>% filter(prior == "weak") %>%
    left_join(p4, by = c("outcome", "cut", "study_month_f"))
} else {
  rd_cmp <- NULL
  cat("\n(P4 file not found; skipping comparison with frequentist risk differences)\n")
}

# =============================================================================
# Print and save
# =============================================================================
cat("\n================ EXTENDED DIAGNOSTICS ================\n",
    "Want: R-hat < 1.01, bulk and tail ESS > 400, 0 divergences, 0 tree-depth hits, E-BFMI > 0.3\n")
print(diag_all, width = Inf, digits = 3)

cat("\n================ BAYESIAN RISK DIFFERENCES, weak prior (percentage points) ================\n")
print(rd_all %>% filter(prior == "weak") %>% arrange(outcome, cut, study_month_f) %>%
        select(outcome, cut, study_month_f, n, pct_I, pct_C, RD, lo, hi, P_RD_gt_0) %>%
        mutate(across(c(pct_I, pct_C, RD, lo, hi), ~ round(.x, 1)), P_RD_gt_0 = round(P_RD_gt_0, 3)),
      n = Inf)

cat("\n================ 12-MONTH RISK DIFFERENCES BY PRIOR ================\n")
print(rd_all %>% filter(study_month_f == "12 months") %>% arrange(outcome, cut, prior) %>%
        select(outcome, cut, prior, RD, lo, hi, P_RD_gt_0) %>%
        mutate(across(c(RD, lo, hi), ~ round(.x, 1)), P_RD_gt_0 = round(P_RD_gt_0, 3)), n = Inf)

if (!is.null(rd_cmp)) {
  cat("\n================ BAYESIAN (weak) vs FREQUENTIST g-computation ================\n",
      "Bayesian: standardized to joint responders (both items) at each month;\n",
      "frequentist: standardized to each item's responders at each month.\n")
  print(rd_cmp %>% arrange(outcome, cut, study_month_f) %>%
          select(outcome, cut, study_month_f, RD, lo, hi, RD_freq, lo_freq, hi_freq) %>%
          mutate(across(where(is.numeric), ~ round(.x, 1))), n = Inf)
}

cat("\n================ PPC BY ARM x MONTH (weak prior) ================\n")
cat("Cells with the observed proportion inside the 95% predictive interval:",
    sum(ppc_all$obs_inside_95), "of", nrow(ppc_all), "\n")
print(ppc_all %>% filter(!obs_inside_95) %>%
        mutate(across(c(observed, pred, lo, hi), ~ round(.x, 3))), n = Inf)

tag_all <- paste0("_", mode, "_", covset)
write_csv(rd_all,   file.path(out_dir, paste0("PA_bayes_RD_all_priors", tag_all, ".csv")))
write_csv(diag_all, file.path(out_dir, paste0("PA_bayes_diagnostics_ext", tag_all, ".csv")))
write_csv(ppc_all,  file.path(out_dir, paste0("PA_bayes_ppc_by_arm", tag_all, ".csv")))
if (!is.null(rd_cmp))
  write_csv(rd_cmp, file.path(out_dir, paste0("PA_bayes_RD_vs_freq", tag_all, ".csv")))

# Figure: PPC by arm x month
p_ppc <- ppc_all %>%
  ggplot(aes(x = factor(category), y = pred, ymin = lo, ymax = hi, colour = arm)) +
  geom_pointrange(position = position_dodge(width = 0.5), size = 0.3) +
  geom_point(aes(y = observed), shape = 4, size = 2.5, stroke = 1,
             position = position_dodge(width = 0.5)) +
  facet_grid(outcome ~ study_month_f) +
  labs(x = "Response category", y = "Proportion",
       title = "Posterior predictive check by arm (weak prior)",
       subtitle = "Points and bars: predicted median and 95% interval; crosses: observed") +
  theme_bw()
ggsave(file.path(out_dir, paste0("PA_bayes_ppc_by_arm", tag_all, ".png")),
       p_ppc, width = 11, height = 6, dpi = 150)

# Figure: risk differences by prior
p_rd <- rd_all %>%
  ggplot(aes(x = study_month_f, y = RD, ymin = lo, ymax = hi, colour = prior)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_pointrange(position = position_dodge(width = 0.6), size = 0.3) +
  facet_wrap(~ outcome + cut, nrow = 2) +
  labs(x = NULL, y = "Risk difference, percentage points (95% CrI)",
       title = "Population-average risk differences under four priors") +
  theme_bw()
ggsave(file.path(out_dir, paste0("PA_bayes_RD_all_priors", tag_all, ".png")),
       p_rd, width = 11, height = 7, dpi = 150)

cat("\nSaved results and figures to", out_dir, "\n")
