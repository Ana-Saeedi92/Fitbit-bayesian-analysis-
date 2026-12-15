###############################################################################
# Aim 1 — 07 Physical activity: Bayesian bivariate ordinal model,
#          community of priors (run AFTER 06b_pa_priors.R)
# Inputs: aim1_output/behav_long.rds, aim1_covsets.rds,
#         pa_prior_table.rds, pa_prior_derivation.csv   (from 06b)
#
# Outcomes (one row per participant x follow-up month), modelled jointly:
#   ypa   : self-rated PA level (1-4)
#   ydays : exercise frequency  (1-4)
#   y ~ month + month:intervention + baseline value of that item + covariates
#       + (1 | p | subject_id)     # participant effects correlated across outcomes
#
# Priors on each month-specific intervention log-OR (built in 06b):
#   weak (primary), skeptical, enthusiastic, historical
# Reported per prior, outcome and month: OR (95% CrI), P(OR > 1),
#   P(effect > delta) where delta = minimum meaningful effect (SMD 0.2)
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
  library(brms); library(posterior); library(ggplot2); library(cmdstanr)
})

out_dir    <- "aim1_output"
mode       <- "dev"     # <- "dev" (150-person check, minutes) then "full" (all data, longer)
covset     <- "full"
prior_sets <- c("weak", "skeptical", "enthusiastic", "historical")

if (is.null(cmdstan_version(error_on_NA = FALSE)))
  stop("CmdStan is not installed. Run cmdstanr::install_cmdstan().")
dir.create(file.path(out_dir, "fits"), showWarnings = FALSE, recursive = TRUE)

behav_long <- readRDS(file.path(out_dir, "behav_long.rds"))
covs       <- readRDS(file.path(out_dir, "aim1_covsets.rds"))[[covset]]
cov_str    <- paste(covs, collapse = " + ")
pri_table  <- readRDS(file.path(out_dir, "pa_prior_table.rds"))
delta_tab  <- read_csv(file.path(out_dir, "pa_prior_derivation.csv"), show_col_types = FALSE)

item_key <- c(physical_activity = "pa", exercise_days = "days")
keys  <- unname(item_key)
resps <- paste0("y", keys)
lab   <- c(ypa = "Self-rated PA level", ydays = "Exercise frequency")
mo_lab <- c(m3 = "3 months", m6 = "6 months", m9 = "9 months", m12 = "12 months")
trt_coefs <- paste0("month_b", names(mo_lab), ":intervention")
col <- function(r, mo) paste0("b_", r, "_month_b", mo, ":intervention")

# -----------------------------------------------------------------------------
# Data: wide by outcome (one row per participant x month)
# -----------------------------------------------------------------------------
pa_w <- behav_long %>%
  filter(item %in% names(item_key)) %>%
  mutate(key = item_key[as.character(item)]) %>%
  select(subject_id, study_month_f, intervention, key, y, base_c, all_of(covs)) %>%
  pivot_wider(names_from = key, values_from = c(y, base_c), names_sep = "") %>%
  rename_with(~ sub("^base_c", "b", .x), starts_with("base_c")) %>%     # bpa, bdays
  mutate(month_b = factor(study_month_f, levels = levels(study_month_f),
                          labels = names(mo_lab))) %>%                    # space-free for brms
  filter(if_all(all_of(c(resps, paste0("b", keys))), ~ !is.na(.x))) %>%
  droplevels()

if (mode == "dev") {
  set.seed(20201229)
  pa_w <- pa_w %>% filter(subject_id %in% sample(levels(subject_id), 150)) %>% droplevels()
  iter <- 800; warmup <- 400; chains <- 2
} else {
  iter <- 2000; warmup <- 1000; chains <- 4
}
n_threads <- max(1, floor(parallel::detectCores() / chains))
cat("Mode:", mode, "| participant-months:", nrow(pa_w),
    "| participants:", n_distinct(pa_w$subject_id), "\n")

mk_bf <- function(key) bf(as.formula(paste0(
  "y", key, " ~ month_b + month_b:intervention + b", key, " + ", cov_str,
  " + (1 | p | subject_id)")), family = cumulative("logit"))
f_pa <- mk_bf("pa") + mk_bf("days") + set_rescor(FALSE)
stopifnot(all(trt_coefs %in% get_prior(f_pa, data = pa_w)$coef))

# -----------------------------------------------------------------------------
# Fit one model per prior and summarise
# -----------------------------------------------------------------------------
run_pa_bayes <- function(prior_set) {
  tag <- paste0("_", mode, "_", covset, "_", prior_set, "_2items")
  pri <- set_prior("lkj(2)", class = "cor")
  for (r in resps) {
    p_trt <- pri_table$prior[pri_table$resp == r & pri_table$prior_set == prior_set]
    stopifnot(length(p_trt) == 1)
    pri <- pri +
      set_prior("normal(0, 2.5)", class = "Intercept", resp = r) +
      set_prior("normal(0, 1)",   class = "b",         resp = r) +
      set_prior("exponential(1)", class = "sd",        resp = r)
    for (cf in trt_coefs) pri <- pri + set_prior(p_trt, class = "b", coef = cf, resp = r)
  }
  cat("\n==== Prior:", prior_set, "====\n")

  fit <- brm(f_pa, data = pa_w, prior = pri,
             chains = chains, iter = iter, warmup = warmup, cores = chains,
             threads = threading(n_threads), backend = "cmdstanr",
             init = 0, control = list(adapt_delta = 0.95), seed = 20201229,
             file = file.path(out_dir, "fits", paste0("m_pa", tag)), file_refit = "on_change")

  np <- nuts_params(fit)
  diag <- tibble(prior = prior_set,
                 max_rhat     = max(rhat(fit), na.rm = TRUE),
                 min_ess_bulk = min(summarise_draws(fit, "ess_bulk")$ess_bulk, na.rm = TRUE),
                 divergences  = sum(np$Value[np$Parameter == "divergent__"]))
  dr <- as_draws_df(fit)

  effects <- crossing(resp = resps, mo = names(mo_lab)) %>%
    pmap_dfr(function(resp, mo) {
      x <- dr[[col(resp, mo)]]
      d <- delta_tab$delta_logor[delta_tab$resp == resp]
      tibble(prior = prior_set, outcome = lab[[resp]], month = factor(mo_lab[[mo]], mo_lab),
             OR = exp(median(x)), lo = exp(quantile(x, .025)), hi = exp(quantile(x, .975)),
             P_OR_gt_1 = mean(x > 0), P_gt_delta = mean(x > d), delta_OR = exp(d))
    })

  contrasts <- map_dfr(names(mo_lab), function(mo) {
    d <- dr[[col("ypa", mo)]] - dr[[col("ydays", mo)]]
    tibble(prior = prior_set, month = factor(mo_lab[[mo]], mo_lab),
           ratio_of_ORs_level_vs_freq = exp(median(d)),
           lo = exp(quantile(d, .025)), hi = exp(quantile(d, .975)),
           P_level_larger = mean(d > 0))
  })

  cors <- summarise_draws(subset_draws(dr, variable = "^cor_subject_id__", regex = TRUE),
                          median, ~ quantile(.x, c(.025, .975))) %>% mutate(prior = prior_set)

  if (prior_set == "weak") {                      # posterior predictive checks once
    for (r in resps) {
      pp <- pp_check(fit, resp = r, type = "bars", ndraws = 100) + labs(title = paste("PPC:", lab[[r]]))
      ggsave(file.path(out_dir, paste0("PA_ppcheck_", r, tag, ".png")), pp, width = 6, height = 4, dpi = 120)
    }
  }
  list(diag = diag, effects = effects, contrasts = contrasts, cors = cors)
}

res <- map(prior_sets, run_pa_bayes)

diag_all      <- bind_rows(map(res, "diag"))
effects_all   <- bind_rows(map(res, "effects")) %>% mutate(prior = factor(prior, prior_sets))
contrasts_all <- bind_rows(map(res, "contrasts"))
cors_all      <- bind_rows(map(res, "cors"))

cat("\n================ DIAGNOSTICS (want Rhat < 1.01, ESS > 400, 0 divergences) ================\n")
print(diag_all, digits = 3)

cat("\n================ PRIMARY (weak prior) ================\n")
print(effects_all %>% filter(prior == "weak") %>% arrange(outcome, month), n = Inf, digits = 3)

cat("\n================ PRIOR SENSITIVITY: 12 months ================\n")
print(effects_all %>% filter(month == "12 months") %>% arrange(outcome, prior) %>%
        select(outcome, prior, OR, lo, hi, P_OR_gt_1, P_gt_delta), n = Inf, digits = 3)

cat("\n================ SELF-RATED LEVEL vs FREQUENCY (weak prior) ================\n")
print(contrasts_all %>% filter(prior == "weak"), digits = 3)

cat("\n================ CORRELATION OF PARTICIPANT EFFECTS (weak prior) ================\n")
print(cors_all %>% filter(prior == "weak"), digits = 3)

tag_all <- paste0("_", mode, "_", covset)
write_csv(diag_all,      file.path(out_dir, paste0("PA_bayes_diagnostics", tag_all, ".csv")))
write_csv(effects_all,   file.path(out_dir, paste0("PA_bayes_effects_all_priors", tag_all, ".csv")))
write_csv(contrasts_all, file.path(out_dir, paste0("PA_bayes_contrasts_all_priors", tag_all, ".csv")))
write_csv(cors_all,      file.path(out_dir, paste0("PA_bayes_correlations", tag_all, ".csv")))

# Figure: 12-month OR under each prior
p_sens <- effects_all %>%
  ggplot(aes(x = OR, y = prior, xmin = lo, xmax = hi)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange() + scale_x_log10() +
  facet_grid(outcome ~ month) +
  labs(x = "Odds ratio (log scale), 95% credible interval", y = NULL,
       title = "Intervention effect under four priors") +
  theme_bw()
ggsave(file.path(out_dir, paste0("PA_bayes_prior_sensitivity", tag_all, ".png")),
       p_sens, width = 11, height = 5, dpi = 150)
cat("\nSaved results and figure to", out_dir, "\n")
