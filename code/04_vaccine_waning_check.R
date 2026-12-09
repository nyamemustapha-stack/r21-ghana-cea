# R21/Matrix-M waning check: model-implied efficacy at 18 months vs the phase 3 trial.
# Read-only check of the base-case waning assumption (no model inputs or results change).
#
# Uses the same waning formulas as 01_model_functions.R (initial_ve, ve_curve).
# Trial schedule: protection from 2 weeks after dose 3 (month 0), booster 12 months later.
# Targets (Datoo et al. Lancet 2024, seasonal sites; data/model_inputs.csv):
#   months 0-12      0.75 (0.71-0.79)  ve_r21_12m_seasonal  (used to set initial efficacy)
#   months 13-18     0.75 (0.71-0.79)  ve_r21_postboost_seasonal
#   months 0-18      0.74 (0.70-0.77)  ve_r21_18m_seasonal
#
# Run from the project root: Rscript code/04_vaccine_waning_check.R
# Outputs: output/halflife_check_18m.csv, halflife_fit_quarterly.csv (Table S6)

source("code/01_model_functions.R")

pars <- read_params()
out_dir <- file.path(root, "output")

# Trial estimate with its 95% CI, for one parameter row
trial_est <- function(id) {
  c(est = par_num(pars, id), lo = par_num(pars, id, "low"), hi = par_num(pars, id, "high"))
}
t12 <- trial_est("ve_r21_12m_seasonal")
t18 <- trial_est("ve_r21_18m_seasonal")
tpb <- trial_est("ve_r21_postboost_seasonal")
ve12 <- unname(t12["est"])

m <- seq(0.05, 17.95, by = 0.1)   # months since protection start, fine grid
rows <- lapply(1:5, function(h) {
  v0_uncapped <- initial_ve(ve12, h)
  # ve_curve caps efficacy at 0.999, as in the model
  ve <- ve_curve(m, v0_uncapped, h, start = 0, boost = 12)
  data.frame(halflife_yr = h,
             initial_ve_required = round(v0_uncapped, 3),
             initial_ve_exceeds_1 = v0_uncapped > 1,
             model_mean_0_12 = round(mean(ve[m < 12]), 3),
             model_mean_13_18_postboost = round(mean(ve[m >= 12]), 3),
             model_mean_0_18 = round(mean(ve), 3))
})
out <- do.call(rbind, rows)
out$within_trial_ci_0_18 <- out$model_mean_0_18 >= t18["lo"] & out$model_mean_0_18 <= t18["hi"]
out$within_trial_ci_13_18 <- out$model_mean_13_18_postboost >= tpb["lo"] &
                             out$model_mean_13_18_postboost <= tpb["hi"]
fmt_trial <- function(x) sprintf("%.2f (%.2f-%.2f)", x["est"], x["lo"], x["hi"])
out$trial_0_12 <- fmt_trial(t12)
out$trial_13_18 <- fmt_trial(tpb)
out$trial_0_18 <- fmt_trial(t18)

write.csv(out, file.path(out_dir, "halflife_check_18m.csv"), row.names = FALSE)
print(out)

# ---- Half-life implied by the trial's 3-month efficacy (Datoo 2024, Table 3, post hoc) ----
# Efficacy in months 1-3 and months 10-12 after dose 3; exponential decline between the
# period midpoints (9 months = 0.75 years apart). Uses the point estimates only.
fit <- do.call(rbind, lapply(c("seasonal", "standard"), function(site) {
  v_early <- par_num(pars, paste0("ve_r21_m1_3_", site))
  v_late <- par_num(pars, paste0("ve_r21_m10_12_", site))
  data.frame(site = site, ve_months_1_3 = v_early, ve_months_10_12 = v_late,
             implied_halflife_yr = round(0.75 * log(2) / log(v_early / v_late), 2))
}))
write.csv(fit, file.path(out_dir, "halflife_fit_quarterly.csv"), row.names = FALSE)
print(fit)
