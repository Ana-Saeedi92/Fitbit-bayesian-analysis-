###############################################################################
# Edits to existing chunks of aim1_analysis_revised1.Rmd before running
# 14_revision_analyses.R. Each edit shows the lines to REPLACE and the new code.
###############################################################################


# =============================================================================
# EDIT 1 — chunk 06b (prior specification), section "2. historical robust MAP prior"
# Why: van Wier 2009 and Bayerle 2022 each compared two intervention arms with ONE
# shared control group, so the two comparisons are correlated. Combining them by
# inverse variance as if independent made their standard errors too small.
# Also adds a second historical prior without Linnan 2020 (leave-one-out check).
# -----------------------------------------------------------------------------
# REPLACE this block:
#
#   # 2. historical robust MAP prior
#   #    Trial-level effects (population-average log-OR = 1.81 x Hedges g); arms of the
#   #    same trial (separate control groups) combined by inverse variance.
#   hist_trials <- data.frame(
#     ...
#     summarise(y = sum(y / se^2) / sum(1 / se^2), se = 1 / sqrt(sum(1 / se^2)), .groups = "drop")
#
# WITH:

# 2. historical robust MAP prior
#    Trial-level effects (population-average log-OR = 1.81 x Hedges g). Two trials
#    had two intervention arms compared with ONE shared control group (van Wier 2009:
#    phone and internet vs usual care; Bayerle 2022: device + consultation and device
#    only vs no support). The two comparisons are correlated, with
#    rho = 1 / sqrt((1 + nC/nA) * (1 + nC/nB))  (= 0.5 for equal arm sizes),
#    and are combined by generalized least squares.
hist_arms <- data.frame(
  trial = c("Reijonsaari 2012", "van Wier 2009", "van Wier 2009", "Slootmaker 2009", "Aittasalo 2012",
            "Bayerle 2022", "Bayerle 2022", "Linnan 2020"),
  y  = c(-0.219, 0.404, 0.201, 0.334, 0.564, 0.016, 0.374, 0.186),
  se = c(0.175, 0.194, 0.194, 0.402, 0.283, 0.472, 0.473, 0.190))
# Correlation between the two comparisons of each shared-control trial.
# 0.5 assumes roughly equal arm sizes; if you have the arm sizes, use
#   rho_from_n <- function(nA, nB, nC) 1 / sqrt((1 + nC / nA) * (1 + nC / nB))
rho_shared <- c("van Wier 2009" = 0.5, "Bayerle 2022" = 0.5)
combine_trial <- function(y, se, rho) {
  if (length(y) == 1) return(c(y = y, se = se))
  S  <- diag(se^2); S[1, 2] <- S[2, 1] <- rho * se[1] * se[2]
  Si <- solve(S); v <- 1 / sum(Si)
  c(y = v * sum(Si %*% y), se = sqrt(v))
}
hist_trials <- hist_arms %>%
  group_by(trial) %>%
  summarise(out = list(combine_trial(y, se, if (n() > 1) rho_shared[[trial[1]]] else 0)),
            .groups = "drop") %>%
  mutate(y = map_dbl(out, "y"), se = map_dbl(out, "se")) %>%
  select(trial, y, se)
print(hist_trials)
write_csv(hist_trials, file.path(out_dir, "pa_hist_trials.csv"))

# -----------------------------------------------------------------------------
# In the same chunk, REPLACE:
#
#   hist_mix <- if (exists("hist_mix_override")) hist_mix_override else list(historical = fit_map(hist_trials))
#
# WITH:
hist_mix <- if (exists("hist_mix_override")) hist_mix_override else
  list(historical          = fit_map(hist_trials),
       historical_noLinnan = fit_map(filter(hist_trials, trial != "Linnan 2020")))
# (Nothing else in 06b needs to change: the prior table and implied-OR summary
#  already loop over names(hist_mix).)


# =============================================================================
# EDIT 2 — chunk 07 (Bayesian models), settings at the top
# Why: (a) risk differences used 1,000 of the 4,000 draws, which is why
# P(RD > 0) in Table S11 differed slightly from P(OR > 1) in Table 3.
# (b) fit the leave-one-out historical prior.
# -----------------------------------------------------------------------------
# REPLACE:
#   n_draws_rd <- 1000          # posterior draws used for risk differences and PPC
#   prior_sets <- c("weak", "skeptical", "enthusiastic", "historical")
# WITH:
n_draws_rd <- 4000          # all posterior draws (P(RD > 0) then equals P(OR > 1))
prior_sets <- c("weak", "skeptical", "enthusiastic", "historical", "historical_noLinnan")
# Only the historical models are refitted (their prior changed); the others load
# from aim1_output/fits because file_refit = "on_change".
# Tables 3, 4 and S11 (chunks 08 and 13) keep only the four main priors, so the
# extra prior does not appear there; it is summarized by 14 (R5).


# =============================================================================
# EDIT 3 — chunk 09 (simulation), function prior_spec()
# Why: the skeptical, enthusiastic and historical priors were divided by c to put
# them on the population-average scale, but the weakly informative prior was not.
# -----------------------------------------------------------------------------
# REPLACE:
#     weak         = list(type = "normal", m = 0,          s = 1),
# WITH:
    weak         = list(type = "normal", m = 0,          s = 1 / p$c),
# and in the header comment replace
#   "The weakly informative prior is kept as normal(0, 1)."
# with
#   "The weakly informative prior normal(0, 1) is also divided by c."
# Then rerun 09 with mode <- "full". If time allows set validate_brms <- TRUE
# (the validation numbers in the Table S10 footnote depend on the weak prior).
# Then rerun the Figure S5 chunk and chunk 10.


# =============================================================================
# EDIT 4 — labels, so regenerated tables match the revised manuscript
# -----------------------------------------------------------------------------
# Chunks 08, 09, 10, 13 and the Figure S5 chunk:
#   "Weakly informative (primary)"  ->  "Weakly informative (main)"
# Chunk 08, Table 3:
#   rename(`RD floor, pp (95% CI)` = floor, `RD ceiling, pp (95% CI)` = ceiling)
#   -> rename(`RD lower cut-point, pp (95% CI)` = floor, `RD upper cut-point, pp (95% CI)` = ceiling)
#   and in the Table 3 note: "floor = " -> "lower cut-point = ", "ceiling = " -> "upper cut-point = ",
#   "(primary)" -> "(main)"
# Chunk 10, Table S11 (= Table S10 in Additional file 1) note:
#   "(0.95: one-sided alpha 0.05 equivalent; 0.975: two-sided alpha 0.05 equivalent)"
#   -> "(0.95 and 0.975 correspond to one-sided alpha of 0.05 and 0.025 under a flat prior
#       and an approximately normal likelihood)"
# Chunk 13, Table S13 (= Table S12) and Figure S7: rename the MNAR shift delta -> k
#   in labels and notes (and the x-axis label of the tipping-point figure in chunk 12).
