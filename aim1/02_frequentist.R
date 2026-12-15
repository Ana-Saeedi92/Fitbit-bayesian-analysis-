###############################################################################
# Aim 1 — 02 Frequentist models   (input: aim1_output/behav_long.rds from 01)
#
# F1. Item-by-item ordinal mixed models (no pooling across items)        [ordinal::clmm]
#       ordered(y) ~ study_month_f + study_month_f:intervention + base_c
#                    + <covariates> + (1 | subject_id)
#     -> 14 items x 4 months of baseline-adjusted odds ratios, BH-FDR.
#
# F2. Pooled linear mixed model on standardised items                     [lme4]
#       z ~ 0 + item:study_month_f + item:base_z + <covariates>
#           + study_month_f:intervention
#           + (1 | subject_id) + (1 | subject_id:item)
#           + (0 + intervention | domain) + (0 + intervention | item)
#     -> frequentist analogue of the hierarchical Bayesian model. With only
#        4 domains, REML usually cannot estimate the domain variance (singular).
#
# Covariate sets (defined in 01, aim1_covsets.rds):
#   "full"    : age_c, gender_f, race_table, ethnicity_f, bmi_bl_c, waist_cm_c, anthro_miss
#   "minimal" : age_c, gender_f
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr)
  library(ordinal); library(lme4)
})

out_dir <- "aim1_output"
covset  <- "full"                  # <- "full" (primary) or "minimal" (sensitivity)

behav_long <- readRDS(file.path(out_dir, "behav_long.rds"))
covsets    <- readRDS(file.path(out_dir, "aim1_covsets.rds"))
stopifnot(covset %in% names(covsets))
covs    <- covsets[[covset]]
cov_str <- paste(covs, collapse = " + ")
tag     <- paste0("_", covset)
month_levels <- levels(behav_long$study_month_f)
cat("Covariate set:", covset, "->", cov_str, "\n")

# helper: pull month-specific treatment terms "study_month_f<label>:intervention"
trt_terms <- function(nms) {
  idx <- grep("^study_month_f.*:intervention$", nms)
  stopifnot(length(idx) == length(month_levels))
  list(idx = idx,
       month = factor(sub("^study_month_f(.*):intervention$", "\\1", nms[idx]), levels = month_levels))
}

# -----------------------------------------------------------------------------
# F1. Item-specific ordinal mixed models
# -----------------------------------------------------------------------------
f1_formula <- as.formula(paste(
  "ordered(y) ~ study_month_f + study_month_f:intervention + base_c +", cov_str,
  "+ (1 | subject_id)"))

fit_item <- function(it) {
  di <- behav_long %>% filter(item == it) %>% droplevels()
  m  <- clmm(f1_formula, data = di, link = "logit",
             nAGQ = 7)   # adaptive quadrature; Laplace (nAGQ = 1) failed for 2 items
  cf <- coef(summary(m))
  tt <- trt_terms(rownames(cf))
  tibble(item = it, domain = as.character(di$domain[1]),
         study_month_f = tt$month,
         log_or = cf[tt$idx, "Estimate"], se = cf[tt$idx, "Std. Error"], p = cf[tt$idx, "Pr(>|z|)"],
         n_obs = nrow(di), n_participants = n_distinct(di$subject_id))
}

f1 <- map_dfr(levels(behav_long$item), fit_item) %>%
  mutate(OR = exp(log_or), lo = exp(log_or - 1.96 * se), hi = exp(log_or + 1.96 * se),
         q_fdr = p.adjust(p, "BH"))
write_csv(f1, file.path(out_dir, paste0("F1_item_clmm", tag, ".csv")))

cat("\nF1: item-level ordinal mixed models, 12 months\n")
print(f1 %>% filter(study_month_f == "12 months") %>%
        select(domain, item, OR, lo, hi, p, q_fdr) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
cat("Item x month estimates favouring intervention:", sum(f1$OR > 1), "of", nrow(f1),
    "| p<.05:", sum(f1$p < .05, na.rm = TRUE),
    "| FDR q<.05:", sum(f1$q_fdr < .05, na.rm = TRUE), "\n")

# -----------------------------------------------------------------------------
# F2. Pooled linear mixed model, hierarchical treatment effects
# -----------------------------------------------------------------------------
f2_formula <- as.formula(paste(
  "z ~ 0 + item:study_month_f + item:base_z +", cov_str,
  "+ study_month_f:intervention",
  "+ (1 | subject_id) + (1 | subject_id:item)",
  "+ (0 + intervention | domain) + (0 + intervention | item)"))
f2 <- lmer(f2_formula, data = behav_long, REML = TRUE,
           control = lmerControl(calc.derivs = FALSE))

fx <- fixef(f2); se <- sqrt(diag(vcov(f2)))
tt <- trt_terms(names(fx))
f2_global <- tibble(study_month_f = tt$month, est = fx[tt$idx], se = se[tt$idx]) %>%
  mutate(lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * pnorm(-abs(est / se)))
cat("\nF2: pooled LMM — global treatment effect by month (pooled-SD units)\n")
print(f2_global %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

cat("\nCovariate coefficients (precision adjustment only — do not interpret):\n")
print(round(fx[grepl(paste0("^(", paste(covs, collapse = "|"), ")"), names(fx))], 3))

cat("\nVariance components (treatment-effect heterogeneity across domain / item):\n")
print(as.data.frame(VarCorr(f2))[, c("grp", "var1", "sdcor")])
cat("isSingular:", isSingular(f2), "\n")
re <- ranef(f2)
cat("\nDeviations from the global effect (BLUPs, SD units):\n")
print(round(re$domain, 3)); print(round(re$item, 3))

write_csv(f2_global, file.path(out_dir, paste0("F2_lmm_global", tag, ".csv")))
saveRDS(f2, file.path(out_dir, paste0("F2_lmm", tag, ".rds")))
