###############################################################################
# Aim 1 — 06 Physical activity deep dive: frequentist
# Inputs (from 01/02): behav_long.rds, aim1_covsets.rds, F1_item_clmm_<covset>.csv
#
# Primary PA outcomes (follow-up months 3-12):
#   physical_activity  : self-rated PA level (recoded y 1-4; assumed Poor/Fair/Good/Excellent)
#   exercise_days      : exercise frequency  (recoded y 1-4; assumed 0 / 1-2 / 3-4 / 5+ days/week)
# Supplementary (include_intensity = TRUE):
#   exercise_intensity : exercise intensity  (recoded y 1-3; assumed light / moderate / vigorous)
#   -> CONFIRM category labels with the REDCap codebook.
#
#   P1  Item-level ordinal ORs by month (from F1, 02_frequentist.R)
#   P2  Joint linear mixed model of the PA items (standardised): item-specific,
#       month-specific effects; pairwise contrasts; equality test across items
#   P3  MMRM for each item separately (unstructured covariance)
#   P4  Population-average risk differences (g-computation, bootstrap CIs) at
#       "floor" (leaving the lowest category) and "ceiling" cut-points
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
  library(lme4); library(mmrm)
})

out_dir           <- "aim1_output"
covset            <- "full"
include_intensity <- FALSE      # <- TRUE for the supplementary 3-outcome version
n_boot            <- 500
set.seed(20201229)

behav_long <- readRDS(file.path(out_dir, "behav_long.rds"))
covsets    <- readRDS(file.path(out_dir, "aim1_covsets.rds"))
covs       <- covsets[[covset]]
cov_str    <- paste(covs, collapse = " + ")
month_levels <- levels(behav_long$study_month_f)

pa_labels <- c(physical_activity  = "Self-rated PA level",
               exercise_days      = "Exercise frequency",
               exercise_intensity = "Exercise intensity")
pa_items <- c("physical_activity", "exercise_days", if (include_intensity) "exercise_intensity")
tag      <- paste0("_", covset, if (include_intensity) "_3items" else "_2items")

pa <- behav_long %>% filter(item %in% pa_items) %>% droplevels()
cat("PA outcomes:", paste(pa_labels[pa_items], collapse = ", "), "\n")
cat("PA analysis rows:", nrow(pa), "| participants:", n_distinct(pa$subject_id), "\n")

# =============================================================================
# P1. Item-level ordinal ORs (from F1)
# =============================================================================
f1_path <- file.path(out_dir, paste0("F1_item_clmm_", covset, ".csv"))
if (!file.exists(f1_path)) stop("Run 02_frequentist.R with covset = '", covset, "' first.")
p1 <- read_csv(f1_path, show_col_types = FALSE) %>%
  filter(item %in% pa_items) %>%
  mutate(outcome = pa_labels[item],
         study_month_f = factor(study_month_f, levels = month_levels)) %>%
  select(outcome, study_month_f, OR, lo, hi, p) %>%
  arrange(outcome, study_month_f)
cat("\nP1: item-level ordinal odds ratios (conditional on participant)\n")
print(p1 %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
write_csv(p1, file.path(out_dir, paste0("P1_pa_ordinal_ORs", tag, ".csv")))

# =============================================================================
# P2. Joint model of the PA items with item-specific effects and contrasts
#   z ~ 0 + item:study_month_f + item:base_z + covariates
#       + item:study_month_f:intervention
#       + (1 | subject_id) + (1 | subject_id:item)
#   (A "rank deficient ... dropping 1 column" message is expected: with no
#    intercept, one covariate level duplicates the item x month means.)
# =============================================================================
fP2 <- as.formula(paste(
  "z ~ 0 + item:study_month_f + item:base_z +", cov_str,
  "+ item:study_month_f:intervention + (1 | subject_id) + (1 | subject_id:item)"))
mP2 <- lmer(fP2, data = pa, REML = TRUE)
fx  <- fixef(mP2)
V   <- as.matrix(vcov(mP2))

tn <- function(it, mo) paste0("item", it, ":study_month_f", mo, ":intervention")
needed <- as.vector(outer(pa_items, month_levels, Vectorize(tn)))
stopifnot(all(needed %in% names(fx)))

p2_eff <- crossing(item = pa_items, study_month_f = month_levels) %>%
  mutate(term = map2_chr(item, study_month_f, tn),
         est  = fx[term], se = sqrt(diag(V)[term]),
         lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)),
         outcome = pa_labels[item],
         study_month_f = factor(study_month_f, levels = month_levels)) %>%
  arrange(outcome, study_month_f)
cat("\nP2a: item-specific treatment effects, joint model (SD units)\n")
print(p2_eff %>% select(outcome, study_month_f, est, lo, hi, p) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)

pairs <- combn(pa_items, 2, simplify = FALSE)
p2_con <- map_dfr(month_levels, function(mo) map_dfr(pairs, function(pr) {
  a <- tn(pr[1], mo); b <- tn(pr[2], mo)
  d <- fx[a] - fx[b]; s <- sqrt(V[a, a] + V[b, b] - 2 * V[a, b])
  tibble(study_month_f = factor(mo, month_levels),
         contrast = paste(pa_labels[pr[1]], "minus", pa_labels[pr[2]]),
         diff = d, lo = d - 1.96 * s, hi = d + 1.96 * s, p = 2 * pnorm(-abs(d / s)))
}))
cat("\nP2b: pairwise differences between item effects (SD units)\n")
print(p2_con %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)

# Wald test: are the item effects equal at a given month? (df = number of items - 1)
k <- length(pa_items)
L <- cbind(1, -diag(k - 1))                   # item 1 vs each other item
p2_equal <- map_dfr(month_levels, function(mo) {
  tt <- map_chr(pa_items, tn, mo = mo)
  b  <- fx[tt]; Vt <- V[tt, tt]
  W  <- as.numeric(t(L %*% b) %*% solve(L %*% Vt %*% t(L)) %*% (L %*% b))
  tibble(study_month_f = factor(mo, month_levels), wald_chisq = W, df = k - 1,
         p_equal = pchisq(W, k - 1, lower.tail = FALSE))
})
cat("\nP2c: test that the PA effects are equal (small p = they differ)\n")
print(p2_equal %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

write_csv(p2_eff,   file.path(out_dir, paste0("P2_pa_joint_effects", tag, ".csv")))
write_csv(p2_con,   file.path(out_dir, paste0("P2_pa_contrasts", tag, ".csv")))
write_csv(p2_equal, file.path(out_dir, paste0("P2_pa_equality_test", tag, ".csv")))

# =============================================================================
# P3. MMRM for each PA item (standardised score, unstructured covariance)
# =============================================================================
fit_mmrm_item <- function(it) {
  d <- pa %>% filter(item == it) %>%
    transmute(subject_id = droplevels(subject_id), study_month_f, intervention,
              score = z, base_score = base_z, across(all_of(covs))) %>%
    as.data.frame()
  fml <- as.formula(paste(
    "score ~ study_month_f + study_month_f:intervention + study_month_f:base_score +",
    cov_str, "+ us(study_month_f | subject_id)"))
  fit <- mmrm(fml, data = d)
  cf  <- summary(fit)$coefficients
  idx <- grep("^study_month_f.*:intervention$", rownames(cf))
  tibble(outcome = pa_labels[it],
         study_month_f = factor(sub("^study_month_f(.*):intervention$", "\\1", rownames(cf)[idx]),
                                levels = month_levels),
         est = cf[idx, "Estimate"], se = cf[idx, "Std. Error"], df = cf[idx, "df"],
         p = cf[idx, "Pr(>|t|)"]) %>%
    mutate(lo = est - qt(.975, df) * se, hi = est + qt(.975, df) * se)
}
p3 <- map_dfr(pa_items, fit_mmrm_item)
write_csv(p3, file.path(out_dir, paste0("P3_pa_mmrm_items", tag, ".csv")))
cat("\nP3: MMRM by PA item (SD units)\n")
print(p3 %>% select(outcome, study_month_f, est, lo, hi, p) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)

# =============================================================================
# P4. Population-average risk differences (percentage points), g-computation
#   y >= y_min on the recoded 1..K scale. "floor" = leaving the lowest category.
# =============================================================================
cuts <- tribble(
  ~item,                ~y_min, ~type,     ~cut_label,
  "physical_activity",  2,      "floor",   "Above 'poor'",
  "physical_activity",  3,      "ceiling", "Good or excellent",
  "exercise_days",      2,      "floor",   "Any exercise (not 0 days/week)",
  "exercise_days",      3,      "ceiling", ">= 3 days/week",
  "exercise_intensity", 2,      "floor",   "Moderate or vigorous",
  "exercise_intensity", 3,      "ceiling", "Vigorous"
) %>% filter(item %in% pa_items)

gcomp_rd <- function(d, y_min) {
  m <- suppressWarnings(glm(as.formula(paste("I(y >= y_min) ~ intervention + base +", cov_str)),
                            family = binomial, data = d))
  100 * (mean(predict(m, transform(d, intervention = 1), type = "response")) -
         mean(predict(m, transform(d, intervention = 0), type = "response")))
}

p4 <- pmap_dfr(cuts, function(item, y_min, type, cut_label) {
  map_dfr(month_levels, function(mo) {
    d <- pa %>% filter(item == !!item, study_month_f == mo) %>% mutate(y_min = y_min)
    rd <- gcomp_rd(d, y_min)
    bt <- replicate(n_boot, gcomp_rd(d[sample(nrow(d), replace = TRUE), ], y_min))
    tibble(outcome = pa_labels[item], cut = cut_label, type = type,
           study_month_f = factor(mo, month_levels), n = nrow(d),
           pct_I = 100 * mean(d$y[d$intervention == 1] >= y_min),
           pct_C = 100 * mean(d$y[d$intervention == 0] >= y_min),
           RD = rd, lo = quantile(bt, .025), hi = quantile(bt, .975))
  })
})
write_csv(p4, file.path(out_dir, paste0("P4_pa_risk_differences", tag, ".csv")))
cat("\nP4: adjusted risk differences (percentage points), intervention - control\n")
print(p4 %>% mutate(across(where(is.numeric), ~ round(.x, 1))), n = Inf)

# =============================================================================
# Summary
# =============================================================================
cat("\n================ PA SUMMARY (joint model, SD units) ================\n")
print(p2_eff %>% select(outcome, study_month_f, est) %>%
        pivot_wider(names_from = study_month_f, values_from = est) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))))
print(p2_equal %>% select(study_month_f, p_equal) %>% mutate(p_equal = round(p_equal, 3)))
