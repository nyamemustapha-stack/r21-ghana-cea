# =============================================================================
# R21/Matrix-M cost-effectiveness in Ghana: base case, scenarios, one-way and
# probabilistic sensitivity analyses, price threshold and budget impact
# =============================================================================
# Run from the project root:  Rscript code/02_run_analysis.R
# Outputs: output/*.csv (about 10 minutes, most of it the PSA)
#
# Contents
#   1. Base case and efficient frontier
#   2. Scenario analyses
#   3. Validation checks
#   4. One-way sensitivity analysis
#   5. Price threshold
#   6. Probabilistic sensitivity analysis
#   7. Budget impact analysis, 2026-2030
#   8. Save results
# =============================================================================

source("code/01_model_functions.R")

out_dir <- file.path(root, "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pars <- read_params()
p_base <- build_inputs(pars)
epi_base <- derive_epi(p_base)

zones <- c("national", "seasonal", "perennial")
strategies <- c("current", "r21", "rtss")

par_lo <- function(id) par_num(pars, id, "low")
par_hi <- function(id) par_num(pars, id, "high")

zone_ratio_rdt <- par_num(pars, "prev_rdt_seasonal") / par_num(pars, "prev_rdt_perennial")

# Copy of the inputs for one zone
in_zone <- function(p, z) {
  p$zone <- z
  p
}

# The three pairwise comparisons reported for every zone and scenario
compare_all <- function(p) {
  rbind(compare(p, "r21"),
        compare(p, "rtss"),
        compare(p, "r21", "rtss"))
}


# ---- 1. Base case and efficient frontier ---------------------------------------------------------------

base_list <- list()
for (z in zones) {
  for (s in strategies) {
    r <- run_cohort(s, in_zone(p_base, z))
    r$zone <- z
    base_list[[length(base_list) + 1]] <- r
  }
}
base_strategies <- do.call(rbind, base_list)

# Incremental analysis along the efficient frontier. Strategies are sorted by
# cost; dominated strategies are removed first, then extendedly dominated ones,
# until no strategy is removed.
frontier <- function(d) {
  d <- d[order(d$cost_total), ]
  d$status <- "frontier"

  repeat {
    removed <- FALSE
    keep <- d[d$status == "frontier", ]

    # Strong dominance: more costly and no more effective than a cheaper strategy
    for (i in seq_len(nrow(keep))[-1]) {
      if (keep$dalys[i] >= min(keep$dalys[1:(i - 1)])) {
        d$status[d$strategy == keep$strategy[i]] <- "dominated"
        removed <- TRUE
        break
      }
    }
    if (removed) next

    # Extended dominance: ICER higher than that of the next, more effective strategy
    if (nrow(keep) >= 3) {
      icer <- c(NA, diff(keep$cost_total) / -diff(keep$dalys))
      for (i in 2:(nrow(keep) - 1)) {
        if (icer[i] > icer[i + 1]) {
          d$status[d$strategy == keep$strategy[i]] <- "extendedly dominated"
          removed <- TRUE
          break
        }
      }
    }
    if (!removed) break
  }

  keep <- d[d$status == "frontier", ]
  d$icer_frontier <- NA
  frontier_rows <- match(keep$strategy[-1], d$strategy)
  d$icer_frontier[frontier_rows] <- diff(keep$cost_total) / -diff(keep$dalys)
  d
}

frontier_tab <- do.call(rbind, lapply(split(base_strategies, base_strategies$zone), frontier))

pairwise_list <- list()
for (z in zones) {
  pairwise_list[[z]] <- compare_all(in_zone(p_base, z))
}
pairwise <- do.call(rbind, pairwise_list)
rownames(pairwise) <- NULL

# Cost-effectiveness thresholds (2025 US$ per DALY averted)
thresholds <- c(oc2018_daly2 = p_base$thr_oc2018_daly2,
                oc2018_daly1 = p_base$thr_oc2018_daly1,
                oc2018_daly3 = p_base$thr_oc2018_daly3,
                oc2018_daly4 = p_base$thr_oc2018_daly4,
                oc2015_low   = p_base$thr_oc2015_low,
                oc2015_s2    = p_base$thr_oc2015_s2,
                oc2015_s3    = p_base$thr_oc2015_s3,
                oc2015_high  = p_base$thr_oc2015_high,
                half_gdp     = 0.5 * p_base$gdp_pc,
                one_gdp      = p_base$gdp_pc)

# Incremental net monetary benefit at each threshold
for (nm in names(thresholds)) {
  pairwise[[paste0("inmb_", nm)]] <- thresholds[nm] * pairwise$dalys_averted - pairwise$inc_cost
}

# Results per fully vaccinated child (FVC); the cohort is 100 000 children
n_fvc <- 100000 * p_base$cov3
pairwise$cost_per_fvc <- pairwise$inc_cost / n_fvc
pairwise$cases_averted_per_1000_fvc <- pairwise$cases_averted / (100 * p_base$cov3)
pairwise$fvc_per_death_averted <- n_fvc / pairwise$deaths_averted


# ---- 2. Scenario analyses (R21 vs current; national and both zones) -----------------
# Each scenario changes one assumption of the base case and returns the modified
# inputs. The first group tests alternative schedules, efficacy, mortality and
# cost assumptions.

set_value <- function(p, name, value) {
  p[[name]] <- value
  p
}

scenario_defs <- list(
  "Base case" = function(p) p,

  # Alternative structural assumptions
  "Trial schedule (doses at 5, 6, 7 and 19 months)" =
    function(p) set_value(p, "r21_schedule", "trial"),
  "Seasonal delivery in the seasonal zone (efficacy 79%)" =
    function(p) set_value(p, "delivery", "seasonal"),
  "Efficacy for all trial ages (68% standard, 75% seasonal sites)" =
    function(p) {
      p$efficacy_age_group <- "all"
      p$delivery <- "seasonal"
      p
    },
  "Under-five share of deaths 50% (facility records)" =
    function(p) set_value(p, "u5_share_deaths", par_lo("u5_share_deaths_who")),
  "Delivery cost with introduction costs over pilot doses only" =
    function(p) set_value(p, "deliv_econ", p$deliv_rec_econ + p$deliv_intro_econ_pilot),
  "Recurrent delivery cost only" =
    function(p) set_value(p, "deliv_econ", p$deliv_rec_econ),
  "Local costs inflated with the US GDP deflator" =
    function(p) {
      q <- build_inputs(pars, inflate_local = "us")
      q$zone <- p$zone
      q
    },

  # Epidemiology and time horizon
  "Baseline incidence 25% lower (prevention coverage rises)" =
    function(p) set_value(p, "inc_mult", 0.75),
  "Baseline incidence 25% higher (prevention coverage falls)" =
    function(p) set_value(p, "inc_mult", 1.25),
  "Horizon to age 10 years (incidence after 5 from reported cases)" =
    function(p) set_value(p, "horizon_months", 120),
  "Horizon to age 10 years (under-five incidence after 5)" =
    function(p) {
      p$horizon_months <- 120
      p$over5_incidence <- "u5"
      p
    },

  # Coverage, costs and discounting
  "Dose 4 for 80% of children who completed dose 3" =
    function(p) set_value(p, "cov4_given3", 0.80),
  "Financial delivery cost" =
    function(p) set_value(p, "deliv_econ", p$deliv_fin),
  "Societal perspective" =
    function(p) set_value(p, "societal", TRUE),
  "R21 price US$3.90" =
    function(p) set_value(p, "price_r21", par_num(pars, "price_r21_2024")),
  "No discounting" =
    function(p) set_value(p, "disc", 0),
  "Discount rate 5%" =
    function(p) set_value(p, "disc", 0.05),

  # Vaccine waning and incidence inputs
  "R21 efficacy half-life 1 year (initial efficacy capped)" =
    function(p) set_value(p, "r21_halflife", 1),
  "R21 efficacy half-life 5 years" =
    function(p) set_value(p, "r21_halflife", 5),
  "Incidence not adjusted for care-seeking" =
    function(p) set_value(p, "adjust_incidence_for_care", FALSE),
  "Incidence from 2021 reported cases" =
    function(p) set_value(p, "u5_cases_reported", par_num(pars, "u5_cases_reported_2021")),
  "Zone ratio from RDT prevalence" =
    function(p) set_value(p, "zone_ratio", zone_ratio_rdt),

  # Malaria mortality
  "Recorded malaria deaths (HMIS 2022: 151)" =
    function(p) set_value(p, "deaths_who", par_num(pars, "deaths_recorded_2022")),
  "WHO malaria deaths doubled" =
    function(p) set_value(p, "deaths_who", 2 * p$deaths_who),

  # Both vaccines on equal terms (WHO efficacy, same waning)
  "WHO efficacy for both vaccines, equal waning (age-based)" =
    function(p) set_value(p, "vaccine_comparison", "who_equal"),
  "WHO efficacy for both vaccines, equal waning (seasonal delivery in north)" =
    function(p) {
      p$vaccine_comparison <- "who_equal"
      p$delivery <- "seasonal"
      p
    }
)

# Half-life fitted to the trial's post hoc standard-site waning (Datoo 2024, Table 3):
# efficacy fell from months 1-3 to months 10-12, 0.75 years apart
ve_months_1_3 <- par_num(pars, "ve_r21_m1_3_standard")
ve_months_10_12 <- par_num(pars, "ve_r21_m10_12_standard")
hl_standard <- 0.75 * log(2) / log(ve_months_1_3 / ve_months_10_12)
hl_label <- sprintf("R21 efficacy half-life %.1f years (fitted to standard-site waning)", hl_standard)
scenario_defs[[hl_label]] <- function(p) set_value(p, "r21_halflife", hl_standard)

scenario_list <- list()
for (nm in names(scenario_defs)) {
  for (z in zones) {
    p <- scenario_defs[[nm]](in_zone(p_base, z))
    r <- compare_all(p)
    r$scenario <- nm
    scenario_list[[length(scenario_list) + 1]] <- r
  }
}
scenarios <- do.call(rbind, scenario_list)


# ---- 3. Validation checks ---------------------------------------------------------

m_cur <- attr(run_cohort("current", p_base), "monthly")
deaths_per_1000_cy <- 1000 * sum(m_cur$deaths) / (sum(m_cur$alive) / 12)

r21_national <- pairwise$zone == "national" &
  pairwise$intervention == "r21" &
  pairwise$comparator == "current"

validation <- data.frame(
  check = c("Malaria deaths per 1,000 child-years, model comparator (target from WHO x U5 share)",
            "Clinical incidence per child-year (national, current prevention)",
            "Trial control incidence: standard / seasonal sites (all episodes)",
            "R21 cases averted per 1,000 fully vaccinated children (national)",
            "Share of all-cause deaths averted, R21 (national)",
            "Share of all-cause deaths averted, RTS,S (national); MVIP observed 13%",
            "Initial R21 efficacy (base case, before capping)"),
  value = c(sprintf("%.2f (target %.2f)", deaths_per_1000_cy, 1000 * epi_base$death_rate_target),
            sprintf("%.3f", epi_base$inc_national),
            sprintf("%.2f / %.2f", par_num(pars, "inc_trial_standard_ctrl"),
                    par_num(pars, "inc_trial_seasonal_ctrl")),
            sprintf("%.0f", pairwise$cases_averted_per_1000_fvc[r21_national]),
            sprintf("%.1f%%", 100 * allcause_share(p_base, "r21")),
            sprintf("%.1f%%", 100 * allcause_share(p_base, "rtss")),
            sprintf("%.3f", initial_ve(p_base$ve12_age, p_base$r21_halflife)))
)


# ---- 4. One-way sensitivity analysis (national, R21 vs current) ---------------------
# Each row: label, model input, low value, high value

u5_cases_max <- par_hi("u5_cases_reported_2022")   # highest annual count, 2018-2022

dsa_spec <- list(
  list("Reported under-five cases (2022 to 2018-2022 max)", "u5_cases_reported",
       p_base$u5_cases_reported, u5_cases_max),
  list("Care-seeking for fever", "care_seek",
       par_lo("care_seek_national"), par_hi("care_seek_national")),
  list("WHO malaria deaths (-25% / +25%)", "deaths_who",
       0.75 * p_base$deaths_who, 1.25 * p_base$deaths_who),
  list("Under-five share of malaria deaths", "u5_share_deaths",
       par_lo("u5_share_deaths_who"), par_hi("u5_share_deaths_who")),
  list("Severe cases reaching hospital", "p_admit",
       par_lo("p_admit_severe"), par_hi("p_admit_severe")),
  list("Inpatient case fatality", "cfr_in",
       par_lo("cfr_inpatient"), par_hi("cfr_inpatient")),
  list("Community case fatality", "cfr_comm",
       par_lo("cfr_community"), par_hi("cfr_community")),
  list("R21 efficacy, ages 5-17 months", "ve12_age",
       par_lo("ve_r21_young_standard"), par_hi("ve_r21_young_standard")),
  list("R21 efficacy half-life (years)", "r21_halflife",
       par_lo("r21_halflife_yr"), par_hi("r21_halflife_yr")),
  # We found no published range for dose-3 coverage, so we vary it by about
  # 10 percentage points either side
  list("Dose-3 coverage", "cov3", 0.60, 0.80),
  # Dose 4 among children who completed dose 3: lower limit of the programme
  # estimate, and 80%
  list("Dose-4 coverage among dose-3 completers", "cov4_given3",
       par_lo("cov_dose4") / p_base$cov3, 0.80),
  list("R21 price per dose (US$)", "price_r21",
       par_lo("price_r21_2025deal"), par_hi("price_r21_2025deal")),
  list("Vaccine wastage", "wastage",
       par_lo("r21_wastage"), par_hi("r21_wastage")),
  list("Delivery cost per dose (US$, 2025)", "deliv_econ",
       p_base$deliv_rec_econ, p_base$deliv_rec_econ + p_base$deliv_intro_econ_pilot),
  list("Outpatient treatment cost (-50% / +50%)", "c_out",
       0.5 * p_base$c_out, 1.5 * p_base$c_out),
  list("Inpatient treatment cost (-50% / +50%)", "c_hosp",
       0.5 * p_base$c_hosp, 1.5 * p_base$c_hosp),
  list("Zone incidence ratio", "zone_ratio",
       p_base$zone_ratio, zone_ratio_rdt),
  list("Disability weight, uncomplicated", "dw_mod",
       par_lo("dw_moderate"), par_hi("dw_moderate")),
  list("Disability weight, severe", "dw_sev",
       par_lo("dw_severe"), par_hi("dw_severe")),
  list("Episode duration (days)", "dur_days",
       par_lo("dur_episode"), par_hi("dur_episode")),
  list("Discount rate", "disc",
       par_lo("discount"), par_hi("discount")),
  list("Background mortality 5-60 months", "q_bg",
       par_lo("q_bg_5to60m"), par_hi("q_bg_5to60m"))
)

base_icer <- compare(p_base, "r21")$icer

dsa_list <- list()
for (s in dsa_spec) {
  label <- s[[1]]
  input <- s[[2]]
  low_value <- s[[3]]
  high_value <- s[[4]]

  p_low <- set_value(p_base, input, low_value)
  p_high <- set_value(p_base, input, high_value)

  dsa_list[[label]] <- data.frame(parameter = label, input = input,
                                  low_value = low_value, high_value = high_value,
                                  icer_low = compare(p_low, "r21")$icer,
                                  icer_high = compare(p_high, "r21")$icer,
                                  icer_base = base_icer)
}
dsa <- do.call(rbind, dsa_list)
rownames(dsa) <- NULL
dsa$range <- abs(dsa$icer_high - dsa$icer_low)
dsa <- dsa[order(-dsa$range), ]


# ---- 5. Price threshold ----------------------------------------------------------
# Maximum R21 price per dose at which R21 is cost-effective against current
# prevention, for each zone and threshold

price_list <- list()
for (z in zones) {
  p <- in_zone(p_base, z)
  max_price <- sapply(thresholds, function(t) price_threshold(p, t))
  price_list[[z]] <- data.frame(zone = z, threshold = names(thresholds),
                                threshold_value = unname(thresholds), max_price = max_price)
}
price_tab <- do.call(rbind, price_list)


# ---- 6. Probabilistic sensitivity analysis -----------------------------------------
# Distributions (as stated in the Methods):
#   beta (method of moments) for probabilities, shares and coverage
#   gamma for costs (SD = cost_se_frac x mean)
#   log-normal on (1 - efficacy), SE from the trial 95% CI
#   log-normal for the WHO death total, relative SD deaths_who_sd_frac (25%)
#   uniform for half-lives, episode duration, background mortality, the zone
#     incidence ratio and the reported-case count
# The probabilistic ICER is the ratio of mean incremental cost to mean DALYs averted;
# its interval comes from the per-draw ICERs.

beta_draw <- function(n, m, sd) {
  k <- m * (1 - m) / sd^2 - 1
  rbeta(n, m * k, (1 - m) * k)
}

gamma_draw <- function(n, m, sd) {
  rgamma(n, shape = (m / sd)^2, scale = sd^2 / m)
}

# Efficacy is drawn on the log scale of (1 - efficacy)
ve_draw <- function(n, ve, lo, hi) {
  se <- (log(1 - lo) - log(1 - hi)) / 3.92
  1 - exp(rnorm(n, log(1 - ve), se))
}

# Standard deviation implied by a 95% interval
sd_95 <- function(id) (par_hi(id) - par_lo(id)) / 3.92

# The draws below are taken in a fixed order after the seed, so changing their
# order changes the PSA results.
set.seed(20261206)
n_psa <- 10000
se_frac <- par_num(pars, "cost_se_frac")

draws <- data.frame(
  u5_cases_reported = runif(n_psa, p_base$u5_cases_reported, u5_cases_max),
  care_seek       = beta_draw(n_psa, p_base$care_seek, 0.02),
  zone_ratio      = runif(n_psa, p_base$zone_ratio, zone_ratio_rdt),
  deaths_who      = p_base$deaths_who * exp(rnorm(n_psa, 0, par_num(pars, "deaths_who_sd_frac"))),
  u5_share_deaths = beta_draw(n_psa, p_base$u5_share_deaths, sd_95("u5_share_deaths_who")),
  p_admit         = beta_draw(n_psa, p_base$p_admit, sd_95("p_admit_severe")),
  cfr_in          = beta_draw(n_psa, p_base$cfr_in, sd_95("cfr_inpatient")),
  cfr_comm        = beta_draw(n_psa, p_base$cfr_comm, sd_95("cfr_community")),
  ve12_age        = ve_draw(n_psa, p_base$ve12_age,
                            par_lo("ve_r21_young_standard"), par_hi("ve_r21_young_standard")),
  r21_halflife    = runif(n_psa, par_lo("r21_halflife_yr"), par_hi("r21_halflife_yr")),
  ve_rtss_48m     = ve_draw(n_psa, p_base$ve_rtss_48m,
                            par_lo("ve_rtss_4dose_48m"), par_hi("ve_rtss_4dose_48m")),
  rtss_halflife   = runif(n_psa, par_lo("rtss_halflife_yr"), par_hi("rtss_halflife_yr")),
  cov3            = beta_draw(n_psa, p_base$cov3, 0.03),
  cov4_given3     = beta_draw(n_psa, p_base$cov4_given3, sd_95("cov_dose4") / p_base$cov3),
  wastage         = beta_draw(n_psa, p_base$wastage, sd_95("r21_wastage")),
  freight         = beta_draw(n_psa, p_base$freight, sd_95("freight_frac")),
  supplies        = gamma_draw(n_psa, p_base$supplies, se_frac * p_base$supplies),
  deliv_econ      = gamma_draw(n_psa, p_base$deliv_econ, se_frac * p_base$deliv_econ),
  c_out           = gamma_draw(n_psa, p_base$c_out, se_frac * p_base$c_out),
  c_hosp          = gamma_draw(n_psa, p_base$c_hosp, se_frac * p_base$c_hosp),
  dw_mod          = beta_draw(n_psa, p_base$dw_mod, sd_95("dw_moderate")),
  dw_sev          = beta_draw(n_psa, p_base$dw_sev, sd_95("dw_severe")),
  dur_days        = runif(n_psa, par_lo("dur_episode"), par_hi("dur_episode")),
  q_bg            = runif(n_psa, par_lo("q_bg_5to60m"), par_hi("q_bg_5to60m"))
)

# Run the national model for each draw
psa_list <- vector("list", n_psa)
for (i in seq_len(n_psa)) {
  p <- p_base
  for (nm in names(draws)) {
    p[[nm]] <- draws[i, nm]
  }
  cur <- run_cohort("current", p)
  r21 <- run_cohort("r21", p)
  rts <- run_cohort("rtss", p)
  psa_list[[i]] <- data.frame(iter = i,
                              cost_current = cur$cost_total, dalys_current = cur$dalys,
                              cost_r21 = r21$cost_total, dalys_r21 = r21$dalys,
                              cost_rtss = rts$cost_total, dalys_rtss = rts$dalys)
}
psa <- do.call(rbind, psa_list)

# Flag draws in which initial efficacy had to be capped (see initial_ve)
psa$r21_ve0_capped <- initial_ve(draws$ve12_age, draws$r21_halflife) > 0.999
rtss_mean_at_cap <- function(v, h) {
  mean(ve_curve(seq(0.5, 47.5, by = 1), 0.999, h, start = 2.5, boost = 20)) < v
}
psa$rtss_ve0_capped <- mapply(rtss_mean_at_cap, draws$ve_rtss_48m, draws$rtss_halflife)

psa$inc_cost_r21 <- psa$cost_r21 - psa$cost_current
psa$dalys_averted_r21 <- psa$dalys_current - psa$dalys_r21
psa$icer_r21 <- psa$inc_cost_r21 / psa$dalys_averted_r21

# Cost-effectiveness acceptability curve: share of draws in which each strategy
# has the highest net monetary benefit
wtp_grid <- c(seq(0, 1000, by = 10), seq(1100, 4000, by = 100))
ceac_list <- list()
for (w in wtp_grid) {
  nmb <- cbind(current = -psa$cost_current - w * psa$dalys_current,
               r21     = -psa$cost_r21 - w * psa$dalys_r21,
               rtss    = -psa$cost_rtss - w * psa$dalys_rtss)
  best <- colnames(nmb)[max.col(nmb, ties.method = "first")]
  ceac_list[[length(ceac_list) + 1]] <- data.frame(wtp = w,
                                                   p_current = mean(best == "current"),
                                                   p_r21 = mean(best == "r21"),
                                                   p_rtss = mean(best == "rtss"))
}
ceac <- do.call(rbind, ceac_list)

psa_summary <- data.frame(
  metric = c("Incremental cost R21 vs current (per 100,000)",
             "DALYs averted R21 vs current",
             "ICER R21 vs current (ratio of means; interval from per-draw ICERs)"),
  mean = c(mean(psa$inc_cost_r21),
           mean(psa$dalys_averted_r21),
           mean(psa$inc_cost_r21) / mean(psa$dalys_averted_r21)),
  p2.5 = c(quantile(psa$inc_cost_r21, 0.025),
           quantile(psa$dalys_averted_r21, 0.025),
           quantile(psa$icer_r21, 0.025)),
  p97.5 = c(quantile(psa$inc_cost_r21, 0.975),
            quantile(psa$dalys_averted_r21, 0.975),
            quantile(psa$icer_r21, 0.975))
)

p_cost_effective <- sapply(thresholds, function(t) {
  mean(t * psa$dalys_averted_r21 - psa$inc_cost_r21 > 0)
})
prob_ce <- data.frame(threshold = names(thresholds), value = unname(thresholds),
                      p_r21_cost_effective_vs_current = p_cost_effective)


# ---- 7. Budget impact analysis, 2026-2030 -------------------------------------------
# Budget holder: the Government of Ghana (Ministry of Health / Ghana Health
# Service, via the Expanded Programme on Immunization), financial perspective,
# undiscounted 2025 US$ (Sullivan et al. 2014).
# Two budgets are projected each year:
#   current situation: RTS,S in the 93 districts already using it and R21 in the
#     43 districts that introduced it in 2024
#   national programme: as above, plus R21 in the remaining 125 districts
# Population: children who reach each dose age in each calendar year.
# Births are uniform over the year, so a cohort born in year y spends part of age
# a months in year y + floor(a / 12) and the rest in the following year. The cohort
# model starts at 5 months; it is scaled to births surviving to 5 months.
# We assume births are spread over districts in proportion to district counts.
# Costs: Ghana's share of the vaccine price (co-financing), supplies and freight,
# recurrent financial delivery cost per dose, and financial introduction cost
# charged once per district in its introduction year. Treatment costs
# averted are reported on a separate line.

births <- par_num(pars, "cbr_2024") / 1000 * par_num(pars, "pop_total_2025")

# Survival from birth to 5 months: all neonatal deaths plus the share of
# post-neonatal infant deaths that occur by 5 months (4 of 11 months)
imr <- par_num(pars, "imr_2024")
nmr <- par_num(pars, "nmr_2024")
surv_5m <- 1 - (nmr + (imr - nmr) * 4 / 11) / 1000

n_districts <- c(rtss = par_num(pars, "districts_rtss_2019") + par_num(pars, "districts_rtss_2023"),
                 r21 = par_num(pars, "districts_r21_2024"),
                 remaining = par_num(pars, "districts_remaining"))
total_districts <- sum(n_districts)
years <- 2026:2030

# Calendar-month projection. A child born in calendar month b is at age a months
# in calendar month b + a. In a district group introduced in month t0, the child is
# vaccinated only if dose 1 (6 months of age) falls on or after t0. Months are
# counted from January 2026 (month 0); births from 2021 onward cover every child
# who can be under five during 2026-2030.
month_of <- function(year, month = 1) (year - 2026) * 12 + (month - 1)

# Default prices: R21 at the initial price in 2026 and the new price afterwards;
# RTS,S at its 2026 price and then the price expected from 2027
default_prices <- list(r21 = c(par_num(pars, "price_r21_2024"), rep(p_base$price_r21, 4)),
                       rtss = c(par_num(pars, "price_rtss_2026"), rep(p_base$price_rtss, 4)))

# Gavi 6.0: Ghana's co-financing share rises linearly to 100% in 2030
default_cofin <- c(0.20, 0.40, 0.60, 0.80, 1.00)

bia_run <- function(prices = default_prices, cofin = default_cofin,
                    deliv = "recurrent_plus_intro", phasing = "immediate",
                    births_mult = 1, label = "Base case") {
  p <- p_base
  monthly <- list(current = attr(run_cohort("current", p), "monthly"),
                  r21 = attr(run_cohort("r21", p), "monthly"),
                  rtss = attr(run_cohort("rtss", p), "monthly"))

  # Per-child quantity by month of age, from the 100 000-child cohort
  per_child <- function(v, col) {
    setNames(monthly[[v]][[col]] / 100000, monthly[[v]]$age)
  }

  births_month <- births * births_mult * surv_5m / 12

  # Delivery cost per dose. Base case: recurrent cost, with introduction costs
  # charged separately once per district. Scenario: introduction costs spread
  # over every dose, as in the pilot costing.
  intro_once <- deliv == "recurrent_plus_intro"
  if (intro_once) {
    deliv_per_dose <- p$deliv_rec_fin
  } else {
    deliv_per_dose <- p$deliv_rec_fin + p$deliv_intro_fin_pilot
  }

  # District groups: share of births and month vaccination started
  groups <- data.frame(group = c("rtss", "r21_cur"),
                       vaccine = c("rtss", "r21"),
                       districts = c(n_districts["rtss"], n_districts["r21"]),
                       start = c(month_of(2019, 4), month_of(2024, 9)),
                       current = TRUE)
  if (phasing == "immediate") {
    new_groups <- data.frame(group = "r21_new", vaccine = "r21",
                             districts = n_districts["remaining"],
                             start = month_of(2026, 1), current = FALSE)
  } else {
    # Remaining districts introduced in four equal groups, 2026-2029
    new_groups <- data.frame(group = paste0("r21_new_", 2026:2029), vaccine = "r21",
                             districts = n_districts["remaining"] / 4,
                             start = month_of(2026:2029, 1), current = FALSE,
                             row.names = NULL)
  }
  groups <- rbind(groups, new_groups)
  groups$share <- groups$districts / total_districts

  # Annual total of a per-child quantity (by month of age) for district group g
  ages <- monthly$current$age
  birth_months <- month_of(2021, 1):month_of(2030, 12)
  annual <- function(g, per_child_by_age) {
    out <- numeric(length(years))
    for (b in birth_months) {
      if (b + 6 < groups$start[g]) next          # dose 1 before introduction
      year_index <- floor((b + ages) / 12) + 1
      in_window <- year_index >= 1 & year_index <= length(years)
      if (!any(in_window)) next
      for (i in seq_along(years)) {
        in_year <- in_window & year_index == i
        out[i] <- out[i] + sum(per_child_by_age[in_year])
      }
    }
    out * births_month * groups$share[g]
  }

  # Costs by district group and year
  group_results <- list()
  for (g in seq_len(nrow(groups))) {
    v <- groups$vaccine[g]
    doses <- annual(g, per_child(v, "doses"))
    averted <- annual(g, per_child("current", "treat_cost") - per_child(v, "treat_cost"))

    procurement <- doses * prices[[v]] * (1 + p$wastage) * (1 + p$freight)
    gov <- procurement * cofin +
      doses * p$supplies * (1 + p$supplies_wastage) +
      doses * deliv_per_dose

    intro <- numeric(length(years))
    if (intro_once && !groups$current[g]) {
      intro_year <- floor(groups$start[g] / 12) + 1
      intro[intro_year] <- groups$districts[g] * p$intro_fin_per_district
    }

    group_results[[g]] <- data.frame(doses = doses, proc = procurement, gov = gov + intro,
                                     intro = intro, averted = averted,
                                     current = groups$current[g])
  }

  # Sum a column over the current-situation groups (TRUE) or the new groups (FALSE)
  sum_groups <- function(col, current_groups) {
    total <- numeric(length(years))
    for (r in group_results) {
      if (any(r$current == current_groups)) total <- total + r[[col]]
    }
    total
  }

  incremental_gov <- sum_groups("gov", FALSE)
  incremental_averted <- sum_groups("averted", FALSE)
  districts_by_year <- sapply(years, function(y) {
    sum(groups$districts[groups$start <= month_of(y, 12)])
  })

  data.frame(
    scenario = label,
    year = years,
    births = births * births_mult,
    districts_vaccinating_current = sum(groups$districts[groups$current]),
    districts_vaccinating_programme = districts_by_year,
    doses_current = sum_groups("doses", TRUE),
    doses_programme = sum_groups("doses", TRUE) + sum_groups("doses", FALSE),
    cofinancing_share = cofin,
    procurement_full_price_current = sum_groups("proc", TRUE),
    procurement_full_price_programme = sum_groups("proc", TRUE) + sum_groups("proc", FALSE),
    gov_cost_current = sum_groups("gov", TRUE),
    gov_cost_programme = sum_groups("gov", TRUE) + incremental_gov,
    introduction_cost = sum_groups("intro", FALSE),
    treatment_costs_averted_current = sum_groups("averted", TRUE),
    treatment_costs_averted_programme = sum_groups("averted", TRUE) + incremental_averted,
    incremental_cost_without_savings = incremental_gov,
    incremental_treatment_costs_averted = incremental_averted,
    incremental_cost_with_savings = incremental_gov - incremental_averted,
    share_of_2025_cofinancing_obligation = incremental_gov / par_num(pars, "cofin_obligation_2025")
  )
}

price_2026_deal <- list(r21 = rep(p_base$price_r21, 5), rtss = default_prices$rtss)

bia <- rbind(
  bia_run(),
  bia_run(prices = price_2026_deal, label = "R21 price US$2.99 from 2026"),
  bia_run(cofin = c(0.40, 0.50, 0.60, 0.70, 0.80),
          label = "Gavi 2022 co-financing rule (introduction 2024)"),
  bia_run(cofin = rep(1, 5), label = "No Gavi support (full price from 2026)"),
  bia_run(deliv = "intro_every_dose", label = "Introduction cost in every dose"),
  bia_run(phasing = "phased", label = "Phased expansion, 2026-2029"),
  bia_run(births_mult = 0.9, label = "Birth cohort 10% smaller"),
  bia_run(births_mult = 1.1, label = "Birth cohort 10% larger")
)


# ---- 8. Save results -------------------------------------------------------------------------

save_csv <- function(x, file) {
  write.csv(x, file.path(out_dir, file), row.names = FALSE)
}

save_csv(base_strategies, "base_case_strategies.csv")
save_csv(frontier_tab, "base_case_frontier.csv")
save_csv(pairwise, "base_case_pairwise.csv")
save_csv(scenarios, "scenarios.csv")
save_csv(validation, "validation_checks.csv")
save_csv(dsa, "dsa_tornado.csv")
save_csv(price_tab, "price_threshold.csv")
save_csv(psa, "psa_draws.csv")
save_csv(ceac, "psa_ceac.csv")
save_csv(psa_summary, "psa_summary.csv")
save_csv(prob_ce, "psa_prob_cost_effective.csv")
save_csv(bia, "budget_impact.csv")

epi_table <- data.frame(name = names(unlist(epi_base)), value = unlist(epi_base))
save_csv(epi_table, "derived_epidemiology.csv")

inputs_table <- data.frame(name = names(p_base),
                           value = sapply(p_base, function(x) paste(x, collapse = ";")))
save_csv(inputs_table, "model_inputs_used.csv")

cat("Base-case ICER, R21 vs current prevention (national):",
    round(base_icer, 1), "US$ per DALY averted\n")
