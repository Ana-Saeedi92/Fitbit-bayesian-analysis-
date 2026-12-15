###############################################################################
# Aim 1 — 09 Simulation for the Bayesian physical activity analysis (v3, final)
#   Part A  Prior predictive simulation: what each prior implies for 12-month
#           differences between arms on the percentage scale (before any data)
#   Part B  Operating characteristics: how often each prior's decision rule
#           declares benefit when there is no effect (false positives) and when
#           there is a true effect (power); also bias and interval coverage
#
# Inputs (from 01, 06, 06b):
#   aim1_output/behav_long.rds
#   aim1_output/pa_prior_derivation.csv
#   aim1_output/P4_pa_risk_differences_full_2items.csv   (observed RDs, Part A reference)
# Outputs: aim1_output/sim/  (CSV tables, RDS of every simulated trial, figures)
#
# Design notes (state these in the Methods):
#  * Simulated trials mimic the 12-month data of each outcome: same arm sizes,
#    baseline distribution, thresholds and baseline effect (estimated from the
#    observed 12-month data with a baseline-adjusted cumulative-logit model).
#  * True effects were fixed in advance as multiples of the minimum meaningful
#    effect (small-effect benchmark) delta: 0, 0.5 delta, delta, 1.5 delta (no post hoc 'observed effect' scenario).
#  * Each simulated trial is analysed with the same baseline-adjusted
#    cumulative-logit model. The posterior under each prior is computed on a
#    fine grid using a normal approximation to the likelihood of the
#    intervention log-OR (validated against full brms fits if validate_brms = TRUE).
#  * Priors were set on the participant-conditional log-OR scale of the mixed
#    model. This single-time-point model estimates a population-average log-OR,
#    so the skeptical, enthusiastic and historical priors (and delta) are divided
#    by the conversion factor c from 06b. The weakly informative prior is kept
#    as normal(0, 1).
#  * Decision thresholds applied identically to every method:
#      P(OR > 1) > 0.95   (equivalent to one-sided alpha = 0.05)
#      P(OR > 1) > 0.975  (equivalent to one-sided alpha = 0.025,
#                          i.e. the upper tail of a two-sided 0.05 test)
#    For the frequentist analysis, 'P(OR > 1)' is 1 - one-sided p.
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
  library(ggplot2); library(ordinal)
})

# Save a PDF with cairo; fall back to the base pdf device if cairo is unavailable
save_pdf <- function(plot, file, width, height) {
  ok <- tryCatch({
    ggsave(file, plot, width = width, height = height, bg = "white", device = cairo_pdf); TRUE
  }, error = function(e) FALSE)
  if (!ok) ggsave(file, plot, width = width, height = height, bg = "white",
                  device = grDevices::pdf, encoding = "WinAnsi.enc", useDingbats = FALSE)
}

out_dir <- "aim1_output"
sim_dir <- file.path(out_dir, "sim")
dir.create(sim_dir, showWarnings = FALSE, recursive = TRUE)

mode          <- "full"    # "dev" = quick check (100 trials); "full" = 2000 trials
validate_brms <- TRUE      # check the grid approximation against brms (slow)
n_sim         <- if (mode == "dev") 100 else 2000
n_prior_draws <- 20000     # Part A
n_validate    <- if (mode == "dev") 5 else 30
set.seed(20201229)

items      <- c(ypa = "physical_activity", ydays = "exercise_days")
lab        <- c(ypa = "Self-rated PA level", ydays = "Exercise frequency")
prior_sets <- c("weak", "skeptical", "enthusiastic", "historical")
prior_lab  <- c(weak = "Weakly informative (primary)", skeptical = "Skeptical",
                enthusiastic = "Enthusiastic", historical = "Historical")
method_lab <- c(prior_lab, frequentist = "Frequentist")
cut_lab    <- c(ypa   = c(floor = "Above 'poor'", ceiling = "Good or excellent"),
                ydays = c(floor = "Any exercise", ceiling = ">= 3 days/week"))
scen_mult  <- c("No effect" = 0, "Half of minimum meaningful effect" = 0.5,
                "Minimum meaningful effect" = 1, "1.5 x minimum meaningful effect" = 1.5)

behav_long <- readRDS(file.path(out_dir, "behav_long.rds"))
pri_deriv  <- read_csv(file.path(out_dir, "pa_prior_derivation.csv"), show_col_types = FALSE)

# -----------------------------------------------------------------------------
# Priors on the population-average (marginal) log-OR scale
# -----------------------------------------------------------------------------
pri_m <- pri_deriv %>%
  transmute(resp, c,
            delta    = delta_logor / c,   # = 0.2 x 1.81 = 0.362 (OR ~ 1.44)
            sd_skep  = sd_skep / c,
            map_mean = map_mean / c,
            map_sd   = map_sd / c)

prior_spec <- function(resp, ps) {
  p <- pri_m[pri_m$resp == resp, ]
  switch(ps,
    weak         = list(type = "normal", m = 0,          s = 1),
    skeptical    = list(type = "normal", m = 0,          s = p$sd_skep),
    enthusiastic = list(type = "normal", m = p$delta,    s = p$sd_skep),
    historical   = list(type = "t", df = 3, m = p$map_mean, s = p$map_sd))
}
prior_draw <- function(sp, n) {
  if (sp$type == "normal") rnorm(n, sp$m, sp$s) else sp$m + sp$s * rt(n, sp$df)
}
prior_logdens <- function(sp, x) {
  if (sp$type == "normal") dnorm(x, sp$m, sp$s, log = TRUE)
  else dt((x - sp$m) / sp$s, sp$df, log = TRUE) - log(sp$s)
}
prior_string <- function(sp) {                    # brms syntax (validation only)
  if (sp$type == "normal") sprintf("normal(%.4f, %.4f)", sp$m, sp$s)
  else sprintf("student_t(%d, %.4f, %.4f)", sp$df, sp$m, sp$s)
}

prior_used <- crossing(resp = names(items), prior = prior_sets) %>%
  rowwise() %>%
  mutate(spec = list(prior_spec(resp, prior)),
         prior_marginal_scale = if (spec$type == "normal") sprintf("normal(%.3f, %.3f)", spec$m, spec$s)
                                else sprintf("student_t(3, %.3f, %.3f)", spec$m, spec$s)) %>%
  ungroup() %>% select(resp, prior, prior_marginal_scale)
cat("Priors on the marginal log-OR scale:\n"); print(prior_used, n = Inf)
write_csv(prior_used, file.path(sim_dir, "sim_priors_marginal_scale.csv"))

# -----------------------------------------------------------------------------
# Observed 12-month data and data-generating parameters, by outcome
# -----------------------------------------------------------------------------
d12 <- map(items, function(it) {
  behav_long %>%
    filter(item == it, study_month_f == "12 months") %>%
    transmute(subject_id, intervention, y, base) %>%
    filter(!is.na(y), !is.na(base)) %>%
    droplevels()
})

gen <- imap(d12, function(d, r) {
  K <- 4
  m <- clm(factor(y, levels = 1:K, ordered = TRUE) ~ base + intervention, data = d)
  list(resp = r, K = K,
       theta     = unname(m$alpha),               # thresholds: logit P(Y <= k) = theta_k - eta
       beta_base = unname(m$beta["base"]),
       gamma_obs = unname(m$beta["intervention"]),
       se_obs    = unname(sqrt(vcov(m)["intervention", "intervention"])),
       base_pool = d$base,
       nI = sum(d$intervention == 1), nC = sum(d$intervention == 0),
       pC = as.numeric(prop.table(table(factor(d$y[d$intervention == 0], levels = 1:K)))))
})

settings <- map_dfr(gen, function(g) tibble(
  resp = g$resp, outcome = lab[[g$resp]], n_intervention = g$nI, n_control = g$nC,
  thresholds = paste(round(g$theta, 3), collapse = ", "), beta_base = g$beta_base,
  observed_logOR = g$gamma_obs, observed_OR = exp(g$gamma_obs), observed_se = g$se_obs,
  delta_logOR = pri_m$delta[pri_m$resp == g$resp], delta_OR = exp(pri_m$delta[pri_m$resp == g$resp]),
  n_sim = n_sim))
cat("\nData-generating settings (12 months, baseline-adjusted cumulative-logit model):\n")
print(settings, width = Inf)
write_csv(settings, file.path(sim_dir, "sim_settings.csv"))

# =============================================================================
# PART A. Prior predictive simulation
# =============================================================================
implied_rd <- function(g, pC) {
  FC <- cumsum(pC)[1:3]                                         # control P(Y <= k)
  FI <- sapply(FC, function(f) plogis(qlogis(f) - g))           # intervention P(Y <= k)
  if (is.null(dim(FI))) FI <- matrix(FI, nrow = 1)
  tibble(floor   = 100 * (FC[1] - FI[, 1]),                     # % with y >= 2
         ceiling = 100 * (FC[2] - FI[, 2]))                     # % with y >= 3
}

ppd <- map_dfr(names(items), function(r) map_dfr(prior_sets, function(ps) {
  g <- prior_draw(prior_spec(r, ps), n_prior_draws)
  implied_rd(g, gen[[r]]$pC) %>%
    mutate(resp = r, prior = ps, OR = exp(g)) %>%
    pivot_longer(c(floor, ceiling), names_to = "cut", values_to = "RD")
}))

ppd_tab <- ppd %>%
  group_by(resp, prior, cut) %>%
  summarise(prior_median_OR = median(OR),
            RD_median = median(RD), RD_lo = quantile(RD, .025), RD_hi = quantile(RD, .975),
            P_RD_gt_10 = mean(RD > 10), P_RD_gt_20 = mean(RD > 20), P_RD_lt_m10 = mean(RD < -10),
            .groups = "drop") %>%
  mutate(outcome = lab[resp], cut_label = cut_lab[paste0(resp, ".", cut)],
         prior = factor(prior, prior_sets)) %>%
  arrange(outcome, cut, prior)

cat("\nPART A: implied 12-month risk differences (percentage points) under each prior\n")
print(ppd_tab %>% select(outcome, cut_label, prior, RD_median, RD_lo, RD_hi, P_RD_gt_10, P_RD_gt_20) %>%
        mutate(across(where(is.numeric), ~ round(.x, 2))), n = Inf)
write_csv(ppd_tab, file.path(sim_dir, "A_prior_predictive_RD.csv"))

obs_rd <- read_csv(file.path(out_dir, "P4_pa_risk_differences_full_2items.csv"), show_col_types = FALSE) %>%
  filter(study_month_f == "12 months") %>%
  mutate(resp = names(lab)[match(outcome, lab)]) %>%
  transmute(resp, cut = type, RD)

pA <- ppd %>%
  mutate(prior = factor(prior_lab[prior], prior_lab),
         panel = paste0(lab[resp], ": ", cut_lab[paste0(resp, ".", cut)])) %>%
  ggplot(aes(x = RD, colour = prior)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_density(linewidth = 0.8, adjust = 1.2) +
  geom_vline(data = obs_rd %>% mutate(panel = paste0(lab[resp], ": ", cut_lab[paste0(resp, ".", cut)])),
             aes(xintercept = RD), linetype = "dashed", colour = "black") +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  coord_cartesian(xlim = c(-40, 40)) +
  scale_colour_manual(values = c("#1F4E9A", "#B2182B", "#1B7837", "#E08214")) +
  labs(x = "Implied 12-month difference, intervention minus control (percentage points)",
       y = "Prior density", colour = NULL,
       title = "Prior plausibility assessment: implied 12-month intervention effects",
       caption = "Dashed line: observed adjusted risk difference (shown for reference only).") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", plot.caption = element_text(hjust = 0))
ggsave(file.path(sim_dir, "FigureS5_prior_predictive.png"), pA, width = 10, height = 7, dpi = 300, bg = "white")
save_pdf(pA, file.path(sim_dir, "FigureS5_prior_predictive.pdf"), 10, 7)

# =============================================================================
# PART B. Operating characteristics
# =============================================================================
simulate_trial <- function(g_true, gp) {
  n    <- gp$nI + gp$nC
  base <- sample(gp$base_pool, n, replace = TRUE)
  trt  <- rep(c(1L, 0L), c(gp$nI, gp$nC))
  eta  <- gp$beta_base * base + g_true * trt
  cum  <- sapply(gp$theta, function(t) plogis(t - eta))          # n x (K-1): P(Y <= k)
  y    <- 1L + rowSums(runif(n) > cum)
  data.frame(y = y, base = base, intervention = trt)
}

fit_trial <- function(d) {
  m <- tryCatch(suppressWarnings(clm(ordered(y) ~ base + intervention, data = d)),
                error = function(e) NULL)
  if (is.null(m) || m$convergence$code != 0) return(c(est = NA_real_, se = NA_real_))
  c(est = unname(m$beta["intervention"]),
    se  = unname(sqrt(vcov(m)["intervention", "intervention"])))
}

grid <- seq(-4, 4, by = 0.002)
post_grid <- function(est, se, sp, delta) {
  lp <- dnorm(est, grid, se, log = TRUE) + prior_logdens(sp, grid)
  w  <- exp(lp - max(lp)); w <- w / sum(w); cw <- cumsum(w)
  q  <- function(p) grid[which(cw >= p)[1]]
  c(med = q(.5), lo = q(.025), hi = q(.975),
    p_benefit = sum(w[grid > 0]), p_delta = sum(w[grid > delta]))
}

scenarios <- function(r) {
  dl <- pri_m$delta[pri_m$resp == r]
  tibble(scenario = names(scen_mult), g_true = unname(scen_mult) * dl)
}

t0 <- Sys.time()
sims <- map_dfr(names(items), function(r) {
  gp <- gen[[r]]; dl <- pri_m$delta[pri_m$resp == r]
  pmap_dfr(scenarios(r), function(scenario, g_true) {
    cat(sprintf("  %s | %s (true OR %.2f): %d trials\n", lab[[r]], scenario, exp(g_true), n_sim))
    map_dfr(seq_len(n_sim), function(i) {
      f <- fit_trial(simulate_trial(g_true, gp))
      base_row <- tibble(resp = r, scenario = scenario, g_true = g_true, sim = i,
                         est = f[["est"]], se = f[["se"]])
      if (is.na(f[["est"]])) return(base_row %>% crossing(method = c(prior_sets, "frequentist")))
      bayes <- map_dfr(prior_sets, function(ps) {
        pg <- post_grid(f[["est"]], f[["se"]], prior_spec(r, ps), dl)
        tibble(method = ps, med = pg[["med"]], lo = pg[["lo"]], hi = pg[["hi"]],
               p_benefit = pg[["p_benefit"]], p_delta = pg[["p_delta"]])
      })
      freq <- tibble(method = "frequentist", med = f[["est"]],
                     lo = f[["est"]] - 1.96 * f[["se"]], hi = f[["est"]] + 1.96 * f[["se"]],
                     p_benefit = pnorm(f[["est"]] / f[["se"]]),    # = 1 - one-sided p
                     p_delta = NA_real_)
      bind_cols(base_row[rep(1, 5), ], bind_rows(bayes, freq))
    })
  })
})
cat("Simulation time:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes\n")
saveRDS(sims, file.path(sim_dir, paste0("B_simulated_trials_", mode, ".rds")))

mcse <- function(p, n) sqrt(p * (1 - p) / n)
oc <- sims %>%
  group_by(resp, scenario, g_true, method) %>%
  summarise(
    n_ok          = sum(!is.na(med)),
    n_failed      = sum(is.na(med)),
    P_declare_95  = mean(p_benefit > 0.95,  na.rm = TRUE),   # one-sided alpha 0.05 equivalent
    P_declare_975 = mean(p_benefit > 0.975, na.rm = TRUE),   # one-sided alpha 0.025 equivalent
    P_delta_gt_50 = mean(p_delta > 0.5, na.rm = TRUE),
    bias_logOR    = mean(med - g_true, na.rm = TRUE),
    rmse_logOR    = sqrt(mean((med - g_true)^2, na.rm = TRUE)),
    coverage_95   = mean(lo <= g_true & g_true <= hi, na.rm = TRUE),
    mean_width    = mean(hi - lo, na.rm = TRUE),
    .groups = "drop") %>%
  mutate(MCSE_95   = mcse(P_declare_95, n_ok),
         MCSE_975  = mcse(P_declare_975, n_ok),
         outcome   = lab[resp],
         true_OR   = exp(g_true),
         scenario  = factor(scenario, names(scen_mult)),
         method    = factor(method, c(prior_sets, "frequentist"))) %>%
  arrange(outcome, scenario, method)

cat("\nPART B: operating characteristics\n",
    "P_declare_95  = proportion of trials with P(OR > 1) > 0.95  (one-sided alpha 0.05 equivalent)\n",
    "P_declare_975 = proportion of trials with P(OR > 1) > 0.975 (one-sided alpha 0.025 equivalent)\n",
    "Under 'No effect' these are false-positive rates; otherwise they are power.\n")
print(oc %>% select(outcome, scenario, true_OR, method, n_ok, P_declare_95, P_declare_975,
                    P_delta_gt_50, bias_logOR, coverage_95, MCSE_95) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf, width = Inf)
write_csv(oc, file.path(sim_dir, paste0("B_operating_characteristics_", mode, ".csv")))

# Figure: probability of declaring benefit, by scenario, method and threshold
scen_axis <- oc %>% distinct(resp, scenario, true_OR) %>%
  group_by(scenario) %>% summarise(OR = mean(true_OR), .groups = "drop") %>%
  mutate(lbl = sprintf("%s\n(OR %.2f)",
                       c("No effect", "0.5 x benchmark", "Benchmark", "1.5 x benchmark")[match(scenario, names(scen_mult))], OR))
pB <- oc %>%
  select(outcome, scenario, method, P_declare_95, P_declare_975) %>%
  pivot_longer(c(P_declare_95, P_declare_975), names_to = "rule", values_to = "P") %>%
  mutate(rule = factor(rule, c("P_declare_95", "P_declare_975"),
                       c("Rule: P(OR > 1) > 0.95\n(one-sided alpha = 0.05)",
                         "Rule: P(OR > 1) > 0.975\n(one-sided alpha = 0.025)")),
         method = factor(method_lab[as.character(method)], method_lab),
         scen_x = factor(scen_axis$lbl[match(scenario, scen_axis$scenario)], scen_axis$lbl)) %>%
  ggplot(aes(x = scen_x, y = P, colour = method, group = method)) +
  geom_hline(yintercept = c(0.05, 0.8), linetype = "dashed", colour = "grey60") +
  geom_line(position = position_dodge(width = 0.4), alpha = 0.5) +
  geom_point(size = 2.5, position = position_dodge(width = 0.4)) +
  facet_grid(rule ~ outcome) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_colour_manual(values = c("#1F4E9A", "#B2182B", "#1B7837", "#E08214", "black")) +
  labs(x = "True intervention effect", y = "Probability of declaring benefit", colour = NULL,
       title = "Operating characteristics of Bayesian and frequentist decision rules",
       caption = paste0("Simulated 12-month trials (", n_sim, " per scenario) matching the observed sample sizes and response distributions.\n",
                        "Under 'No effect' the value is the false-positive rate; otherwise it is power. Dashed lines: 0.05 and 0.80.\n",
                        "Benchmark = small-effect benchmark (standardized mean difference 0.2).")) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", plot.caption = element_text(hjust = 0),
        axis.text.x = element_text(size = 8.5), strip.text.y = element_text(size = 9))
ggsave(file.path(sim_dir, paste0("FigureS6_operating_characteristics_", mode, ".png")), pB,
       width = 12, height = 8, dpi = 300, bg = "white")
save_pdf(pB, file.path(sim_dir, paste0("FigureS6_operating_characteristics_", mode, ".pdf")), 12, 8)

# =============================================================================
# Optional: validate the grid approximation against full brms fits
# =============================================================================
if (validate_brms) {
  suppressPackageStartupMessages({ library(brms); library(cmdstanr) })
  r  <- "ydays"; gp <- gen[[r]]; dl <- pri_m$delta[pri_m$resp == r]
  val <- map_dfr(c("weak", "skeptical", "historical"), function(ps) {
    sp  <- prior_spec(r, ps)
    pri <- set_prior("normal(0, 2.5)", class = "Intercept") +
           set_prior("normal(0, 1)", class = "b") +
           set_prior(prior_string(sp), class = "b", coef = "intervention")
    d0  <- simulate_trial(0, gp)
    fit0 <- brm(y ~ base + intervention, data = d0, family = cumulative("logit"), prior = pri,
                chains = 2, iter = 2000, warmup = 1000, cores = 2, backend = "cmdstanr",
                refresh = 0, silent = 2, seed = 1)
    map_dfr(c(0, dl), function(g_true) map_dfr(seq_len(n_validate), function(i) {
      d  <- simulate_trial(g_true, gp)
      f  <- fit_trial(d)
      pg <- post_grid(f[["est"]], f[["se"]], sp, dl)
      fb <- update(fit0, newdata = d, recompile = FALSE, refresh = 0, silent = 2, seed = i)
      x  <- as_draws_df(fb)$b_intervention
      tibble(prior = ps, g_true = g_true, sim = i,
             grid_p_benefit = pg[["p_benefit"]], brms_p_benefit = mean(x > 0),
             grid_median = pg[["med"]], brms_median = median(x))
    }))
  })
  val_sum <- val %>% group_by(prior) %>%
    summarise(max_abs_diff_p_benefit  = max(abs(grid_p_benefit - brms_p_benefit)),
              mean_abs_diff_p_benefit = mean(abs(grid_p_benefit - brms_p_benefit)),
              max_abs_diff_median     = max(abs(grid_median - brms_median)), .groups = "drop")
  cat("\nValidation of the grid approximation against brms (exercise frequency):\n")
  print(val_sum, digits = 3)
  write_csv(val,     file.path(sim_dir, "B_validation_brms_vs_grid.csv"))
  write_csv(val_sum, file.path(sim_dir, "B_validation_summary.csv"))
}

cat("\nDone. Results in", sim_dir, "\n")
