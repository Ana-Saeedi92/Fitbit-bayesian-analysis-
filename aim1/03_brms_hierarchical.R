###############################################################################
# Aim 1 — 03 Bayesian hierarchical ordinal model of all 14 behaviour items (M1)
#             (input: aim1_output/behav_long.rds and aim1_covsets.rds from 01;
#              optional: aim1_output/F1_item_clmm_<covset>.csv from 02)
#
# Question: is there a GENERAL intervention effect shared across the lifestyle
# behaviours, and is the effect on physical activity larger than on the other
# domains once all 14 items are modelled together (partial pooling)?
#
#   y | thres(gr = item) ~ study_month_f + study_month_f:intervention   # global effect by month
#                          + item:base_c                                 # item-specific baseline slope
#                          + <covariates>                                # same set as 02
#                          + (1 | subject_id) + (1 | subject_id:item)
#                          + (0 + intervention | domain)                 # domain deviation
#                          + (0 + intervention | domain:item)            # item deviation
#
# - Each item keeps its own thresholds (thres(gr = item)) and its own baseline slope.
# - Domain and item deviations are constant across months, so the effect for
#   domain d at month m = global effect at month m + deviation of domain d.
# - Odds ratios are conditional on the participant and participant-by-item
#   random intercepts (close to, but not identical to, the scale of F1 in 02).
#
# Settings to change (top of the script):
#   mode     "dev"  = 120-person code check (minutes)
#            "full" = all data (several hours; run overnight)
#   covset   "full" (primary) or "minimal" (sensitivity)
#   het_rate rate of the exponential prior on the domain and item SDs
#            4 = primary (prior mean SD 0.25 log-OR)
#            2 = sensitivity (prior mean SD 0.50 log-OR, allows more heterogeneity)
#
# Outputs (aim1_output/, <tag> = _<mode>_<covset>_het<het_rate>):
#   M1_diagnostics<tag>.csv          R-hat, ESS, divergences, tree depth
#   M1_global<tag>.csv               global intervention effect by month
#   M1_heterogeneity<tag>.csv        SD of domain and item deviations
#   M1_domain_by_month<tag>.csv      domain effects at each month
#   M1_item_12m<tag>.csv             item effects at 12 months (partially pooled)
#   M1_PA_vs_domains<tag>.csv        physical activity vs each other domain
#   M1_vs_clmm_12m<tag>.csv          partially pooled vs separate (02) item effects
#   M1_ppcheck<tag>.png              posterior predictive check by item
#
# Backend: cmdstanr. One-time setup:
#   install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev",
#                                          "https://cloud.r-project.org"))
#   cmdstanr::check_cmdstan_toolchain(fix = TRUE)   # Windows: Rtools matching your R version
#   cmdstanr::install_cmdstan(cores = 4)
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr); library(stringr)
  library(brms); library(posterior); library(ggplot2); library(cmdstanr)
})

out_dir  <- "aim1_output"
mode     <- "dev"                  # <- "dev" (120-person code check) or "full" (all data, hours)
covset   <- "full"                 # <- "full" (primary) or "minimal" (sensitivity)
het_rate <- 4                      # <- 4 (primary) or 2 (heterogeneity-prior sensitivity)

if (is.null(cmdstan_version(error_on_NA = FALSE)))
  stop("CmdStan is not installed. Run cmdstanr::check_cmdstan_toolchain(fix = TRUE) ",
       "then cmdstanr::install_cmdstan().")

dir.create(file.path(out_dir, "fits"), showWarnings = FALSE, recursive = TRUE)
set.seed(20201229)

behav_long <- readRDS(file.path(out_dir, "behav_long.rds"))
covsets    <- readRDS(file.path(out_dir, "aim1_covsets.rds"))
stopifnot(covset %in% names(covsets), het_rate > 0)
cov_str <- paste(covsets[[covset]], collapse = " + ")
tag     <- paste0("_", mode, "_", covset, "_het", het_rate)
month_levels  <- levels(behav_long$study_month_f)
domain_levels <- levels(behav_long$domain)          # Activity, Diet, Sleep, Mind
stopifnot("Activity" %in% domain_levels)

if (mode == "dev") {
  keep <- sample(levels(behav_long$subject_id), 120)
  behav_long <- behav_long %>% filter(subject_id %in% keep) %>% droplevels()
  iter <- 600; warmup <- 300; chains <- 2
} else {
  iter <- 2000; warmup <- 1000; chains <- 4
}
n_cores   <- parallel::detectCores()
n_threads <- max(1, floor(n_cores / chains))      # spare cores -> within-chain threading
cat("Mode:", mode, "| covariates:", covset, "| heterogeneity prior: exponential(", het_rate, ")",
    "| rows:", nrow(behav_long), "| participants:", n_distinct(behav_long$subject_id),
    "| cores:", n_cores, "| threads per chain:", n_threads, "\n")

# every category 1..K must be present within each item's threshold group
chk <- behav_long %>% group_by(item) %>% summarise(K = max(y), n_cat = n_distinct(y), .groups = "drop")
if (!all(chk$K == chk$n_cat)) {
  print(chk %>% filter(K != n_cat))
  stop("Some items have empty response categories (common in dev mode with 120 people). ",
       "Change the seed or use mode = \"full\".")
}

# -----------------------------------------------------------------------------
# 1. Model and priors
# -----------------------------------------------------------------------------
f_m1 <- bf(as.formula(paste(
  "y | thres(gr = item) ~ study_month_f + study_month_f:intervention + item:base_c +", cov_str,
  "+ (1 | subject_id) + (1 | subject_id:item)",
  "+ (0 + intervention | domain) + (0 + intervention | domain:item)")))

het_prior <- paste0("exponential(", het_rate, ")")
pri <- c(
  prior(normal(0, 2.5), class = "Intercept"),                       # item thresholds
  prior(normal(0, 1),   class = "b"),                               # log-ORs (intervention + covariates)
  prior(exponential(1), class = "sd"),                              # participant / participant-item SDs
  set_prior(het_prior,  class = "sd", group = "domain"),            # domain heterogeneity
  set_prior(het_prior,  class = "sd", group = "domain:item")        # item heterogeneity
)
cat("\nFormula:\n"); print(f_m1)
cat("\nPriors:\n"); print(pri)

t0 <- Sys.time()
m1 <- brm(f_m1, data = behav_long, family = cumulative("logit"), prior = pri,
          chains = chains, iter = iter, warmup = warmup, cores = chains,
          threads = threading(n_threads),
          backend = "cmdstanr",
          init = 0, control = list(adapt_delta = 0.95, max_treedepth = 12),
          seed = 20201229,
          file = file.path(out_dir, "fits", paste0("m1", tag)), file_refit = "on_change")
cat("\nSampling time:", format(round(difftime(Sys.time(), t0, units = "mins"), 1)), "\n")

# -----------------------------------------------------------------------------
# 2. Diagnostics
# -----------------------------------------------------------------------------
np <- nuts_params(m1)
dsum <- summarise_draws(as_draws_df(m1), "rhat", "ess_bulk", "ess_tail")
diag <- tibble(
  max_rhat           = max(dsum$rhat, na.rm = TRUE),
  min_ess_bulk       = min(dsum$ess_bulk, na.rm = TRUE),
  min_ess_tail       = min(dsum$ess_tail, na.rm = TRUE),
  divergences        = sum(np$Value[np$Parameter == "divergent__"]),
  max_treedepth_hits = sum(np$Value[np$Parameter == "treedepth__"] >= 12))
cat("\nDiagnostics (want R-hat < 1.01, ESS > 400, 0 divergences):\n"); print(diag)
if (mode == "dev") cat("(dev mode: short chains, so ESS/R-hat warnings are expected)\n")
write_csv(diag, file.path(out_dir, paste0("M1_diagnostics", tag, ".csv")))

# -----------------------------------------------------------------------------
# 3. Posterior draws and helpers
# -----------------------------------------------------------------------------
dr  <- as_draws_df(m1)
vrs <- variables(dr)

getv <- function(name) {                          # one parameter's draws, by exact name
  if (!name %in% vrs) stop("Parameter not found in the fit: ", name)
  as.numeric(dr[[name]])
}
summ <- function(x, ...) tibble(
  ..., OR = exp(median(x)), lo = exp(quantile(x, .025)), hi = exp(quantile(x, .975)),
  P_OR_gt_1 = mean(x > 0))

# global intervention effect by month. brms drops spaces from level names
# ("12 months" -> "12months"); columns come in factor-level order.
month_cols <- vrs[grepl("^b_study_month_f.*:intervention$", vrs)]
stopifnot(length(month_cols) == length(month_levels))
names(month_cols) <- month_levels

# domain deviations: r_domain[<domain>,intervention]
dom_col <- setNames(paste0("r_domain[", domain_levels, ",intervention]"), domain_levels)
stopifnot(all(dom_col %in% vrs))

# item deviations: r_domain:item[<domain>_<item>,intervention]
item_cols <- vrs[startsWith(vrs, "r_domain:item[") & endsWith(vrs, ",intervention]")]
item_info <- tibble(col = item_cols) %>%
  mutate(label  = str_match(col, "^r_domain:item\\[(.*),intervention\\]$")[, 2],
         domain = str_extract(label, "^[^_]+"),          # domain names contain no "_"
         item   = str_remove(label, "^[^_]+_"))
stopifnot(nrow(item_info) == n_distinct(behav_long$item), all(item_info$domain %in% domain_levels))

# heterogeneity SDs (exact names; the item-level name contains ":")
sd_cols <- c(domain = "sd_domain__intervention", item = "sd_domain:item__intervention")
stopifnot(all(sd_cols %in% vrs))

# -----------------------------------------------------------------------------
# 4. Results
# -----------------------------------------------------------------------------
# (a) global effect by month
global <- imap_dfr(month_cols, ~ summ(getv(.x), month = .y))
cat("\n(a) Global intervention effect (odds ratio), by month:\n"); print(global, digits = 3)
write_csv(global, file.path(out_dir, paste0("M1_global", tag, ".csv")))

# (b) heterogeneity: SD of domain and item deviations (log-OR scale)
het <- imap_dfr(sd_cols, function(cc, lvl) {
  x <- getv(cc)
  tibble(level = lvl, sd_median = median(x), lo = quantile(x, .025), hi = quantile(x, .975))
})
cat("\n(b) Heterogeneity of the intervention effect (SD, log-OR scale):\n"); print(het, digits = 3)
write_csv(het, file.path(out_dir, paste0("M1_heterogeneity", tag, ".csv")))

# (c) domain effects at each month = global(month) + domain deviation
dom_month <- expand_grid(domain = domain_levels, month = month_levels) %>%
  pmap_dfr(function(domain, month)
    summ(getv(month_cols[[month]]) + getv(dom_col[[domain]]), domain = domain, month = month)) %>%
  mutate(month = factor(month, levels = month_levels), domain = factor(domain, levels = domain_levels))
cat("\n(c) Domain effects by month (partially pooled):\n"); print(dom_month, n = Inf, digits = 3)
write_csv(dom_month, file.path(out_dir, paste0("M1_domain_by_month", tag, ".csv")))

# (d) item effects at 12 months = global(12) + domain deviation + item deviation
g12 <- getv(month_cols[[length(month_cols)]])
item_12 <- pmap_dfr(item_info, function(col, label, domain, item)
  summ(g12 + getv(dom_col[[domain]]) + getv(col), domain = domain, item = item))
cat("\n(d) 12-month item effects (partially pooled):\n"); print(item_12, n = Inf, digits = 3)
write_csv(item_12, file.path(out_dir, paste0("M1_item_12m", tag, ".csv")))

# (e) physical activity vs the other domains (the global effect cancels)
pa_dev <- getv(dom_col[["Activity"]])
others <- setdiff(domain_levels, "Activity")
dev_mat <- sapply(domain_levels, function(d) getv(dom_col[[d]]))
pa_vs <- bind_rows(
  tibble(comparison = "Physical activity above the global effect",
         ratio_OR = exp(median(pa_dev)), lo = exp(quantile(pa_dev, .025)),
         hi = exp(quantile(pa_dev, .975)), probability = mean(pa_dev > 0)),
  map_dfr(others, function(d) {
    x <- pa_dev - getv(dom_col[[d]])
    tibble(comparison = paste("Physical activity vs", d),
           ratio_OR = exp(median(x)), lo = exp(quantile(x, .025)),
           hi = exp(quantile(x, .975)), probability = mean(x > 0))
  }),
  tibble(comparison = "Physical activity has the largest domain effect",
         ratio_OR = NA_real_, lo = NA_real_, hi = NA_real_,
         probability = mean(max.col(dev_mat, ties.method = "first") ==
                              which(domain_levels == "Activity")))
)
cat("\n(e) Physical activity vs other domains (ratio of ORs; probability that PA is larger):\n")
print(pa_vs, digits = 3)
write_csv(pa_vs, file.path(out_dir, paste0("M1_PA_vs_domains", tag, ".csv")))

# (f) compare with separate item-level models from 02 (no pooling), same covariate set
f1_path <- file.path(out_dir, paste0("F1_item_clmm_", covset, ".csv"))
if (mode == "full" && file.exists(f1_path)) {
  f1 <- read_csv(f1_path, show_col_types = FALSE) %>%
    filter(as.character(study_month_f) == "12 months") %>%
    transmute(item = as.character(item), OR_separate = OR, lo_separate = lo, hi_separate = hi)
  cmp <- item_12 %>%
    transmute(domain, item, OR_pooled = OR, lo_pooled = lo, hi_pooled = hi) %>%
    left_join(f1, by = "item")
  cat("\n(f) 12-month item effects: separate models (02) vs partial pooling (M1):\n")
  print(cmp, n = Inf, digits = 3)
  write_csv(cmp, file.path(out_dir, paste0("M1_vs_clmm_12m", tag, ".csv")))
} else if (mode == "full") {
  cat("\n(f) Skipped: ", f1_path, " not found (run 02 with the same covset first).\n", sep = "")
}

# -----------------------------------------------------------------------------
# 5. Posterior predictive check by item
# -----------------------------------------------------------------------------
pp <- pp_check(m1, type = "bars_grouped", group = "item", ndraws = 100) +
  labs(title = "Posterior predictive check by item (bars = observed, points = predicted)")
ggsave(file.path(out_dir, paste0("M1_ppcheck", tag, ".png")), pp, width = 14, height = 10, dpi = 120)

cat("\nDone. Fit cached at", file.path(out_dir, "fits", paste0("m1", tag, ".rds")), "\n")
