###############################################################################
# Aim 1 — 14 Revision analyses (reviewer round 1, Tier 1)
#
# Run order (details of the edits are in 14_edits_to_existing_chunks.R):
#   1. Edit chunk 06b (historical prior: shared-control arms + no-Linnan prior) and run it
#   2. Edit chunk 07  (all 4000 draws; add "historical_noLinnan") and run it
#      -> only the historical models refit; the other fits load from aim1_output/fits
#   3. Edit chunk 09  (weakly informative prior divided by c) and run 09, the
#      Figure S5 chunk and chunk 10
#   4. Run THIS script
#   5. Rerun 08 and 13 to rebuild the tables
#
#   R1  Risk differences standardized to the full cohort (every participant in
#       the item's analysis set), not only to that month's responders
#       R1a frequentist g-computation (Firth/FLIC), participant-level
#           arm-stratified bootstrap (percentile intervals)
#       R1b Bayesian, all posterior draws, all priors: responders and full cohort,
#           with P(RD > 0) and P(RD > 5 percentage points)
#   R2  Do the time courses of the two PA effects differ? (joint linear mixed
#       model P2: 4-df test of no difference, 3-df test of a constant difference,
#       1-df test of a linear trend in the difference)
#   R3  Ordinal mixed models with the baseline value as a categorical variable
#   R4  Composite sensitivity: (a) SD from baseline only; (b) overall composite
#       = mean of the four domain scores (equal domain weights); (c) physical
#       activity composite without exercise intensity
#   R5  Historical prior without Linnan 2020 (summary of the refit from 07)
#
# Outputs: aim1_output/revision/*.csv
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
  library(lme4); library(mmrm); library(ordinal); library(brms); library(posterior)
})

out_dir <- "aim1_output"
fit_dir <- file.path(out_dir, "fits")
rev_dir <- file.path(out_dir, "revision")
dir.create(rev_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(20201229)

behav_long   <- readRDS(file.path(out_dir, "behav_long.rds"))
item_long_z  <- readRDS(file.path(out_dir, "item_long_z.rds"))
model_covars <- readRDS(file.path(out_dir, "model_covars.rds"))
covsets      <- readRDS(file.path(out_dir, "aim1_covsets.rds"))
covs         <- covsets[["full"]]
cov_str      <- paste(covs, collapse = " + ")
month_levels <- levels(behav_long$study_month_f)

pa_labels <- c(physical_activity = "Self-rated PA level", exercise_days = "Exercise frequency")
pa_items  <- names(pa_labels)
pa <- behav_long %>% filter(item %in% pa_items) %>% droplevels()

pr <- function(df, d = 3) print(as.data.frame(mutate(df, across(where(is.double), ~ round(.x, d)))),
                                row.names = FALSE)

# =============================================================================
# R1a. Frequentist risk differences standardized to the full cohort
#   Model: as P4 in 06 (fitted to that month's responders).
#   Standardization: predictions averaged over every participant in the item's
#   analysis set (baseline value and covariates), set to intervention, then control.
#   Bootstrap: participants resampled within arm from the full cohort; the model
#   is refitted on the resampled participants who responded at that month.
# =============================================================================
cuts <- tribble(
  ~item,               ~y_min, ~type,
  "physical_activity", 2L,     "lower",   # above 'poor'
  "physical_activity", 3L,     "upper",   # good or excellent
  "exercise_days",     2L,     "lower",   # any exercise
  "exercise_days",     3L,     "upper"    # >= 3 days/week
)
n_boot_rd <- 1000

gcomp_std <- function(fit_d, pop, y_min) {
  lv <- sort(unique(fit_d$base))
  if (!all(pop$base %in% lv)) return(NA_real_)          # baseline level absent from the fit data
  fit_d <- fit_d %>% mutate(ev = as.integer(y >= y_min), base_f = factor(base, levels = lv))
  pop   <- pop   %>% mutate(base_f = factor(base, levels = lv))
  fml <- as.formula(paste("ev ~ intervention + base_f +", cov_str))
  m   <- logistf::logistf(fml, data = fit_d, flic = TRUE, pl = FALSE)
  tt  <- delete.response(terms(fml))
  X1  <- model.matrix(tt, transform(pop, intervention = 1))
  X0  <- model.matrix(tt, transform(pop, intervention = 0))
  b   <- coef(m)[colnames(X1)]
  if (anyNA(b)) return(NA_real_)
  100 * (mean(plogis(X1 %*% b)) - mean(plogis(X0 %*% b)))
}

boot_once <- function(d_m, pop, y_min) {
  ids <- map_dfr(c(0L, 1L), function(a) {
    s <- as.character(pop$subject_id[pop$intervention == a])
    tibble(subject_id = sample(s, length(s), replace = TRUE))
  }) %>% mutate(copy = row_number())
  pop_b <- inner_join(ids, pop %>% mutate(subject_id = as.character(subject_id)), by = "subject_id")
  fit_b <- inner_join(ids, d_m %>% mutate(subject_id = as.character(subject_id)), by = "subject_id")
  gcomp_std(fit_b, pop_b, y_min)
}

r1a <- pmap_dfr(cuts, function(item, y_min, type) {
  d_it <- pa %>% filter(item == !!item)
  pop  <- d_it %>% distinct(subject_id, .keep_all = TRUE) %>%
    select(subject_id, intervention, base, all_of(covs))
  map_dfr(month_levels, function(mo) {
    d_m <- d_it %>% filter(study_month_f == mo) %>%
      select(subject_id, intervention, y, base, all_of(covs))
    est <- gcomp_std(d_m, pop, y_min)
    bt  <- replicate(n_boot_rd, tryCatch(boot_once(d_m, pop, y_min), error = function(e) NA_real_))
    tibble(outcome = pa_labels[[item]], type = type, study_month_f = mo,
           n_standardized = nrow(pop), n_fitted = nrow(d_m),
           RD_full = est, lo_full = quantile(bt, .025, na.rm = TRUE),
           hi_full = quantile(bt, .975, na.rm = TRUE), boot_failed = sum(is.na(bt)))
  })
})

p4 <- read_csv(file.path(out_dir, "P4_pa_risk_differences_full_2items.csv"), show_col_types = FALSE) %>%
  mutate(type = recode(type, floor = "lower", ceiling = "upper")) %>%
  transmute(outcome, type, study_month_f, RD_responders = RD, lo_resp = lo, hi_resp = hi)
r1a <- r1a %>% left_join(p4, by = c("outcome", "type", "study_month_f")) %>%
  mutate(study_month_f = factor(study_month_f, month_levels)) %>% arrange(outcome, type, study_month_f)
write_csv(r1a, file.path(rev_dir, "R1a_freq_RD_full_cohort.csv"))
cat("\nR1a: frequentist risk differences, full cohort vs responders (percentage points)\n")
pr(r1a, 1)

# =============================================================================
# R1b. Bayesian risk differences from the saved month-specific fits (07),
#   all posterior draws, standardized to (i) that month's responders and
#   (ii) every participant in the item's analysis set. Same Gauss-Hermite
#   integration over the random intercept as 07.
# =============================================================================
gh <- function(n) { i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE); list(x = e$values, w = e$vectors[1, ]^2) }   # u = sqrt(2) * sd * x
GH <- gh(20)
mo_lab     <- c(m3 = "3 months", m6 = "6 months", m9 = "9 months", m12 = "12 months")
lab        <- c(ypa = "Self-rated PA level", ydays = "Exercise frequency")
prior_sets <- c("weak", "skeptical", "enthusiastic", "historical", "historical_noLinnan")
rd_thr     <- 5      # percentage points

bayes_rd <- function(r, ps) {
  path <- file.path(fit_dir, paste0("pa_month_", r, "_", ps, ".rds"))
  if (!file.exists(path)) { message("Missing fit: ", path); return(NULL) }
  fit <- readRDS(path); d <- fit$data; dr <- as_draws_df(fit)
  sig <- dr$sd_subject_id__Intercept
  th  <- as.matrix(dr[, grep("^b_Intercept\\[", names(dr))])
  pop <- d %>% distinct(subject_id, .keep_all = TRUE)
  p_ge <- function(eta, k) Reduce(`+`, lapply(seq_along(GH$x), function(j)
    GH$w[j] * rowMeans(1 - plogis(th[, k - 1] - eta - sqrt(2) * sig * GH$x[j]))))
  out <- map_dfr(names(mo_lab), function(mo) {
    b_mo <- dr[[paste0("b_month_b", mo, ":intervention")]]
    sets <- list(responders  = d %>% filter(month_b == mo),
                 full_cohort = pop %>% mutate(month_b = factor(mo, levels = levels(d$month_b))))
    imap_dfr(sets, function(nd, std) {
      e1 <- posterior_linpred(fit, newdata = mutate(nd, intervention = 1L), re_formula = NA)
      e0 <- posterior_linpred(fit, newdata = mutate(nd, intervention = 0L), re_formula = NA)
      map_dfr(c(lower = 2L, upper = 3L), function(k) {
        p1 <- 100 * p_ge(e1, k); p0 <- 100 * p_ge(e0, k); rd <- p1 - p0
        tibble(standardized_to = std, type = if (k == 2L) "lower" else "upper",
               study_month_f = mo_lab[[mo]], n = nrow(nd),
               pct_I = median(p1), pct_C = median(p0), RD = median(rd),
               lo = quantile(rd, .025), hi = quantile(rd, .975),
               P_RD_gt_0 = mean(rd > 0), P_RD_gt_5 = mean(rd > rd_thr),
               P_OR_gt_1 = mean(b_mo > 0), n_draws = length(rd))
      })
    })
  })
  rm(fit, dr); gc(verbose = FALSE)
  bind_cols(tibble(prior = ps, outcome = lab[[r]]), out)
}

r1b <- map_dfr(names(lab), function(r) map_dfr(prior_sets, function(ps) bayes_rd(r, ps))) %>%
  mutate(study_month_f = factor(study_month_f, month_levels)) %>%
  arrange(outcome, prior, type, standardized_to, study_month_f)
write_csv(r1b, file.path(rev_dir, "R1b_bayes_RD_responders_and_full_cohort.csv"))

cat("\nR1b: Bayesian risk differences, weak prior (percentage points)\n")
pr(r1b %>% filter(prior == "weak") %>%
     select(outcome, type, study_month_f, standardized_to, n, RD, lo, hi, P_RD_gt_0, P_RD_gt_5), 3)
cat("\nCheck: P(RD > 0) should equal P(OR > 1) when all draws are used. Max abs difference:",
    round(max(abs(r1b$P_RD_gt_0 - r1b$P_OR_gt_1)), 4), "\n")

# =============================================================================
# R2. Do the time courses of the two PA effects differ?
#   Same joint linear mixed model as P2 in 06 (common residual variance).
#   d_m = effect(self-rated level) - effect(frequency) at month m.
# =============================================================================
fP2 <- as.formula(paste(
  "z ~ 0 + item:study_month_f + item:base_z +", cov_str,
  "+ item:study_month_f:intervention + (1 | subject_id) + (1 | subject_id:item)"))
mP2 <- lmer(fP2, data = pa, REML = TRUE)
fx  <- fixef(mP2); V <- as.matrix(vcov(mP2))
tn  <- function(it, mo) paste0("item", it, ":study_month_f", mo, ":intervention")
stopifnot(all(as.vector(outer(pa_items, month_levels, Vectorize(tn))) %in% names(fx)))

Ld <- t(sapply(month_levels, function(mo) {
  v <- setNames(numeric(length(fx)), names(fx))
  v[tn("physical_activity", mo)] <- 1; v[tn("exercise_days", mo)] <- -1; v
}))                                                     # 4 x p: the four differences d_m
wald <- function(L, label) {
  L <- matrix(L, ncol = length(fx)); est <- L %*% fx
  W <- as.numeric(t(est) %*% solve(L %*% V %*% t(L)) %*% est)
  tibble(test = label, chisq = W, df = nrow(L), p = pchisq(W, nrow(L), lower.tail = FALSE))
}
r2 <- bind_rows(
  wald(Ld, "No difference at any month (d3 = d6 = d9 = d12 = 0)"),
  wald(rbind(Ld[2, ] - Ld[1, ], Ld[3, ] - Ld[1, ], Ld[4, ] - Ld[1, ]),
       "Same difference at every month (time courses parallel)"),
  wald(colSums(c(-3, -1, 1, 3) * Ld), "Linear trend in the difference over months")
)
r2_diff <- tibble(study_month_f = month_levels, diff = as.numeric(Ld %*% fx),
                  se = sqrt(diag(Ld %*% V %*% t(Ld)))) %>%
  mutate(lo = diff - 1.96 * se, hi = diff + 1.96 * se, p = 2 * pnorm(-abs(diff / se)))
write_csv(r2,      file.path(rev_dir, "R2_trajectory_tests.csv"))
write_csv(r2_diff, file.path(rev_dir, "R2_monthly_differences.csv"))
cat("\nR2: self-rated level minus frequency (SD units), by month\n"); pr(r2_diff)
cat("\nR2: tests of the difference in time course\n"); pr(r2)

# =============================================================================
# R3. Ordinal mixed models with a categorical baseline value
# =============================================================================
f_cat <- as.formula(paste(
  "ordered(y) ~ study_month_f + study_month_f:intervention + factor(base) +", cov_str,
  "+ (1 | subject_id)"))
r3 <- map_dfr(pa_items, function(it) {
  di <- pa %>% filter(item == it) %>% droplevels()
  m  <- clmm(f_cat, data = di, link = "logit", nAGQ = 7)
  cf <- coef(summary(m)); idx <- grep("^study_month_f.*:intervention$", rownames(cf))
  tibble(outcome = pa_labels[[it]],
         study_month_f = sub("^study_month_f(.*):intervention$", "\\1", rownames(cf)[idx]),
         OR_cat = exp(cf[idx, "Estimate"]),
         lo_cat = exp(cf[idx, "Estimate"] - 1.96 * cf[idx, "Std. Error"]),
         hi_cat = exp(cf[idx, "Estimate"] + 1.96 * cf[idx, "Std. Error"]),
         p_cat  = cf[idx, "Pr(>|z|)"], AIC_cat = AIC(m))
})
f1 <- read_csv(file.path(out_dir, "F1_item_clmm_full.csv"), show_col_types = FALSE) %>%
  filter(item %in% pa_items) %>%
  transmute(outcome = pa_labels[item], study_month_f, OR_numeric = OR, lo_numeric = lo,
            hi_numeric = hi, p_numeric = p)
r3 <- r3 %>% left_join(f1, by = c("outcome", "study_month_f")) %>%
  mutate(study_month_f = factor(study_month_f, month_levels)) %>% arrange(outcome, study_month_f)
write_csv(r3, file.path(rev_dir, "R3_clmm_categorical_baseline.csv"))
cat("\nR3: ordinal mixed-model ORs, categorical vs numeric baseline\n"); pr(r3)

# =============================================================================
# R4. Composite sensitivity analyses (MMRM as S0 in 05)
#   (a) items standardized by the baseline SD instead of the SD pooled over waves
#   (b) overall composite = mean of the available domain scores (>= 2 of 4),
#       giving the four domains equal weight
#   (c) physical activity composite without exercise intensity (>= 1 of 2 items)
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

arm_tab <- item_long_z %>% distinct(subject_id, study_arm) %>%
  mutate(intervention = as.integer(study_arm == 1))
stopifnot(nrow(arm_tab) == 603)

make_comp_fu <- function(zl, overall = c("items", "domains")) {
  overall <- match.arg(overall)
  zl <- zl %>% mutate(domain = as.character(domain)) %>% filter(!is.na(z))
  n_dom <- zl %>% distinct(item, domain) %>% count(domain, name = "n_total")
  dom <- zl %>% group_by(subject_id, domain, study_month) %>%
    summarise(score = mean(z), n_items = n(), .groups = "drop") %>%
    left_join(n_dom, by = "domain") %>% filter(n_items >= ceiling(n_total / 2)) %>%
    select(subject_id, domain, study_month, score)
  ov <- if (overall == "items") {
    zl %>% group_by(subject_id, study_month) %>%
      summarise(score = mean(z), n_items = n(), .groups = "drop") %>%
      filter(n_items >= ceiling(n_distinct(zl$item) / 2))
  } else {
    dom %>% group_by(subject_id, study_month) %>%
      summarise(score = mean(score), n_items = n(), .groups = "drop") %>% filter(n_items >= 2)
  }
  comp <- bind_rows(dom, ov %>% transmute(subject_id, domain = "Overall", study_month, score))
  crossing(arm_tab, domain = unique(comp$domain)) %>%
    left_join(comp %>% pivot_wider(names_from = study_month, values_from = score, names_prefix = "m"),
              by = c("subject_id", "domain")) %>%
    rename(base_score = m0) %>%
    left_join(model_covars %>% select(subject_id, all_of(covs)), by = "subject_id") %>%
    pivot_longer(c(m3, m6, m9, m12), names_to = "visit", values_to = "score") %>%
    mutate(study_month_f = factor(as.numeric(sub("m", "", visit)), levels = c(3, 6, 9, 12),
                                  labels = month_levels),
           subject_id = factor(subject_id))
}

# (a) baseline SD
sd_bl <- item_long_z %>% filter(study_month == 0, !is.na(y)) %>%
  group_by(item) %>% summarise(sd_bl = sd(y), .groups = "drop")
zl_a  <- item_long_z %>% left_join(sd_bl, by = "item") %>% mutate(z = (y - base_mean) / sd_bl)
cf_a  <- make_comp_fu(zl_a, "items")
# (b) equal domain weights (original pooled-SD z)
cf_b  <- make_comp_fu(item_long_z, "domains")
# (c) PA composite without exercise intensity
cf_c  <- make_comp_fu(item_long_z %>% filter(item != "exercise_intensity"), "items")

r4 <- bind_rows(
  map_dfr(c("Overall", "Activity", "Diet", "Sleep", "Mind"), function(dm)
    fit_mmrm(filter(cf_a, domain == dm), covs, "Baseline-SD standardization") %>% mutate(domain = dm)),
  fit_mmrm(filter(cf_b, domain == "Overall"),  covs, "Equal domain weights")       %>% mutate(domain = "Overall"),
  fit_mmrm(filter(cf_c, domain == "Activity"), covs, "Without exercise intensity") %>% mutate(domain = "Activity")
) %>% relocate(domain)

s0 <- read_csv(file.path(out_dir, "S0_S2_mmrm_composites.csv"), show_col_types = FALSE) %>%
  filter(grepl("^S0", analysis)) %>% mutate(analysis = "Main analysis (S0)",
                                            study_month_f = factor(study_month_f, month_levels))
r4 <- bind_rows(s0 %>% select(any_of(names(r4))), r4) %>% arrange(domain, analysis, study_month_f)
write_csv(r4, file.path(rev_dir, "R4_composite_sensitivity.csv"))
cat("\nR4: composite sensitivity analyses, 12 months (standardized-item units)\n")
pr(r4 %>% filter(study_month_f == "12 months") %>%
     select(domain, analysis, est, lo, hi, p, n_participants))

# =============================================================================
# R5. Historical prior with and without Linnan 2020 (from 07 with the edited 06b)
# =============================================================================
eff <- read_csv(file.path(out_dir, "PA_bayes_effects_all_priors_full_full.csv"), show_col_types = FALSE)
avg <- read_csv(file.path(out_dir, "PA_bayes_avg_effect_full.csv"), show_col_types = FALSE)
r5 <- bind_rows(
  eff %>% filter(month == "12 months") %>% mutate(summary = "12 months"),
  avg %>% mutate(summary = "Average 3-12 months")
) %>% filter(prior %in% c("historical", "historical_noLinnan")) %>%
  select(outcome, summary, prior, OR, lo, hi, P_OR_gt_1, P_gt_delta) %>% arrange(outcome, summary, prior)
write_csv(r5, file.path(rev_dir, "R5_historical_prior_without_Linnan.csv"))
cat("\nR5: historical prior with and without Linnan 2020\n"); pr(r5)
cat("\nMeta-analysis inputs (after combining shared-control arms):\n")
print(read_csv(file.path(out_dir, "pa_hist_trials.csv"), show_col_types = FALSE))
cat("\nHistorical mixtures (conditional scale):\n")
print(read_csv(file.path(out_dir, "pa_hist_mixture.csv"), show_col_types = FALSE), n = Inf)

cat("\nSaved revision results to", normalizePath(rev_dir), "\n")
