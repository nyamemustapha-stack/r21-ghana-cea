# =============================================================================
# R21/Matrix-M cost-effectiveness in Ghana: inputs, cohort model and helpers
# =============================================================================
#
# Model
#   Monthly cohort state-transition model with an embedded decision tree for each
#   clinical malaria episode (Figure 1). A cohort of 100 000 children enters at
#   age 5 months and is followed to age 60 months (base case). Each month a child
#   can die of other causes, stay free of clinical malaria or have an episode; an
#   episode is severe with probability p_severe, and severe episodes end in death
#   with a case fatality weighted by access to inpatient care.
#
# Main assumptions
#   * Vaccines follow Ghana's schedule (doses at 6, 7, 9 and 18 months).
#   * Efficacy is the age-based (standard-site) value for children aged 5-17 months
#     in both zones; seasonal delivery in the north is a scenario.
#   * Under-five malaria deaths = WHO modelled deaths x WHO African Region
#     under-five share (75%).
#   * Dose-4 coverage is expressed among children who completed dose 3.
#   * Delivery cost per dose = recurrent cost + introduction cost spread over a
#     10-year programme life.
#   * Non-tradable costs are converted to 2025 US$ with the Turner et al. method.
#   * National results are the population-weighted sum of the two zone runs.
#
# Inputs: data/model_inputs.csv
# Sourced by the other scripts. Run every script from the project root.
#
# Contents
#   1. Parameter file and currency conversion
#   2. Base-case inputs
#   3. Derived epidemiology
#   4. Vaccine protection
#   5. Cohort model, one zone
#   6. Cohort model, any zone
#   7. Comparisons and helpers
# =============================================================================

root <- "."
param_dir <- file.path(root, "data")
if (!file.exists(file.path(param_dir, "model_inputs.csv"))) {
  stop("Run the scripts from the project root (the folder that contains code/ and data/).")
}

# ---- 1. Parameter file and currency conversion ---------------------------------

# One row per input: base value, range, distribution and source
read_params <- function() {
  pars <- read.csv(file.path(param_dir, "model_inputs.csv"), stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(pars$id))
  pars
}

par_num <- function(pars, id, col = "base") {
  x <- pars[pars$id == id, col]
  if (length(x) != 1 || is.na(suppressWarnings(as.numeric(x)))) {
    stop("Parameter ", id, " (", col, ") is missing or not numeric")
  }
  as.numeric(x)
}

# Series stored as "year=value;year=value"
par_series <- function(pars, id) {
  entries <- strsplit(strsplit(pars$base[pars$id == id], ";")[[1]], "=")
  setNames(as.numeric(sapply(entries, `[`, 2)), sapply(entries, `[`, 1))
}

pars_global <- read_params()
us_deflator <- par_series(pars_global, "us_gdp_defl")
gh_deflator <- par_series(pars_global, "gh_gdp_defl")
gh_fx       <- par_series(pars_global, "gh_fx")

# Tradable items (vaccines, supplies, thresholds reported in US$): US GDP deflator
to_2025 <- function(x, year) unname(x * us_deflator["2025"] / us_deflator[as.character(year)])

# Non-tradable items (local staff, facilities): Turner et al. 2019. Convert to cedis
# at the costing-year rate, inflate with Ghana's GDP deflator, convert back to US$
# at the 2025 rate.
to_2025_gh <- function(x, year) {
  y <- as.character(year)
  unname(x * gh_fx[y] * gh_deflator["2025"] / gh_deflator[y] / gh_fx["2025"])
}

# ---- 2. Base-case inputs ------------------------------------------------------

build_inputs <- function(pars, inflate_local = c("turner", "us")) {
  inflate_local <- match.arg(inflate_local)
  local_2025 <- if (inflate_local == "turner") to_2025_gh else to_2025
  p <- list()

  # Under-five population (World Bank population x age shares)
  u5 <- function(y) {
    par_num(pars, paste0("pop_f_", y)) * par_num(pars, paste0("share_u5_f_", y)) / 100 +
      par_num(pars, paste0("pop_m_", y)) * par_num(pars, paste0("share_u5_m_", y)) / 100
  }
  p$u5_pop_2022 <- unname(u5(2022))
  p$u5_pop_2024 <- unname(u5(2024))
  p$pop_2022 <- par_num(pars, "pop_f_2022") + par_num(pars, "pop_m_2022")

  # Clinical incidence: reported under-five cases / population, scaled up for
  # febrile children never taken for care (DHS 2022)
  p$u5_cases_reported <- par_num(pars, "u5_cases_reported_2022")
  p$cases_allage <- par_num(pars, "cases_allage_2022")
  p$care_seek <- par_num(pars, "care_seek_national")
  p$care_seek_seasonal <- par_num(pars, "care_seek_seasonal")
  p$care_seek_perennial <- par_num(pars, "care_seek_perennial")
  p$adjust_incidence_for_care <- TRUE
  p$inc_mult <- 1                       # baseline incidence multiplier (scenarios)

  # Zone incidence ratio (DHS 2022 microscopy prevalence) and population share
  p$zone_ratio <- par_num(pars, "prev_micro_seasonal") / par_num(pars, "prev_micro_perennial")
  p$share_seasonal <- par_num(pars, "pop_share_seasonal")

  # Mortality calibration: WHO-estimated deaths x under-five share (WHO estimate)
  p$deaths_who <- par_num(pars, "deaths_who_2024")
  p$u5_share_deaths <- par_num(pars, "u5_share_deaths_who")

  # Severe malaria outcomes
  p$p_admit <- par_num(pars, "p_admit_severe")
  p$cfr_in <- par_num(pars, "cfr_inpatient")
  p$cfr_comm <- par_num(pars, "cfr_community")

  # Background (non-malaria) mortality
  p$q_bg <- par_num(pars, "q_bg_5to60m")
  p$q_5to9 <- par_num(pars, "q_5to9")

  # Life expectancy (UN WPP 2024): remaining years at age 0 and 10, interpolated
  p$le0 <- par_num(pars, "le0_2023")
  p$le10 <- par_num(pars, "le10_total_2023") - 10

  # Vaccine efficacy against clinical malaria over the 12 months after dose 3
  p$ve12_age <- par_num(pars, "ve_r21_young_standard")          # 5-17 months, age-based
  p$ve12_age_seasonal <- par_num(pars, "ve_r21_young_seasonal")  # 5-17 months, seasonal
  p$ve12_all_standard <- par_num(pars, "ve_r21_12m_standard")    # all ages (scenario)
  p$ve12_all_seasonal <- par_num(pars, "ve_r21_12m_seasonal")
  p$efficacy_age_group <- "5-17m"       # "all" = all trial participants (scenario)
  p$delivery <- "age"                   # "seasonal" = seasonal delivery in the north
  p$r21_halflife <- par_num(pars, "r21_halflife_yr")
  p$ve_rtss_48m <- par_num(pars, "ve_rtss_4dose_48m")
  p$rtss_halflife <- par_num(pars, "rtss_halflife_yr")
  p$ve_rtss_who_age <- par_num(pars, "ve_rtss_who_age")
  p$ve_r21_who_age <- par_num(pars, "ve_r21_who_age")
  p$ve_who_seasonal <- par_num(pars, "ve_who_seasonal")
  p$vaccine_comparison <- "trial"       # "who_equal" = WHO efficacy, equal waning
  p$r21_schedule <- "ghana"             # "trial" = 5, 6, 7 months + dose 4 at 19 months

  # Coverage: dose 3 among eligible children; dose 4 among those who completed dose 3
  p$cov3 <- par_num(pars, "cov_dose3")
  p$cov4_given3 <- par_num(pars, "cov_dose4") / par_num(pars, "cov_dose3")

  # Vaccine costs (tradable, 2025 US$)
  p$price_r21 <- par_num(pars, "price_r21_2025deal")
  p$price_rtss <- par_num(pars, "price_rtss_2027_usd")
  p$wastage <- par_num(pars, "r21_wastage")
  p$freight <- par_num(pars, "freight_frac")
  p$supplies <- par_num(pars, "supplies_perdose")
  p$supplies_wastage <- par_num(pars, "supplies_wastage")

  # Delivery costs per dose (Baral 2023, Ghana, 2020 US$; non-tradable). The
  # source totals include one-time introduction costs spread over the 2019-2021
  # pilot doses. We spread the introduction share over a 10-year programme life
  # instead, so that the few pilot doses do not carry the whole start-up cost.
  rec_econ <- par_num(pars, "deliv_econ_perdose_gh", "low")     # recurrent only
  rec_fin <- par_num(pars, "deliv_fin_perdose_gh", "low")
  intro_econ <- par_num(pars, "deliv_econ_perdose_gh") - rec_econ
  intro_fin <- par_num(pars, "deliv_fin_perdose_gh") - rec_fin
  p$pilot_years <- par_num(pars, "pilot_years")
  p$prog_life <- par_num(pars, "prog_life_yr")
  p$deliv_rec_econ <- local_2025(rec_econ, 2020)
  p$deliv_rec_fin <- local_2025(rec_fin, 2020)
  p$deliv_intro_econ_pilot <- local_2025(intro_econ, 2020)   # per pilot dose
  p$deliv_intro_fin_pilot <- local_2025(intro_fin, 2020)
  p$deliv_econ <- p$deliv_rec_econ + p$deliv_intro_econ_pilot * p$pilot_years / p$prog_life
  p$deliv_fin <- p$deliv_rec_fin + p$deliv_intro_fin_pilot * p$pilot_years / p$prog_life
  # Financial introduction cost per district, for the budget impact analysis
  p$intro_fin_per_district <- p$deliv_intro_fin_pilot * par_num(pars, "pilot_doses_gh") /
                              par_num(pars, "pilot_districts_gh")

  # Treatment costs (Sicuri 2013, 2009 US$; non-tradable)
  p$c_out <- local_2025(par_num(pars, "cost_uncomp_hs"), 2009)
  p$c_hosp <- local_2025(par_num(pars, "cost_hosp_hs"), 2009)
  p$c_out_hh <- local_2025(par_num(pars, "cost_uncomp_hh"), 2009)
  p$c_hosp_hh <- local_2025(par_num(pars, "cost_hosp_hh"), 2009)

  # DALY inputs
  p$dw_mod <- par_num(pars, "dw_moderate")
  p$dw_sev <- par_num(pars, "dw_severe")
  p$dur_days <- par_num(pars, "dur_episode")
  p$disc <- par_num(pars, "discount")

  # Time horizon (months of age at which follow-up ends)
  p$horizon_months <- 60
  p$over5_incidence <- "reported"       # "u5" = keep under-five incidence after age 5

  # Thresholds (2025 US$). Primary: Ochalek, Lomas and Claxton, BMJ Glob Health
  # 2018, Ghana (2015 US$, DALY methods 1-4). Comparison: Ochalek et al. CHE
  # Research Paper 122 (2015), year-2000 international $.
  usd2015_to_2025 <- function(x) {
    unname(x * us_deflator["2025"] / par_num(pars, "us_gdp_deflator_2015"))
  }
  thr_2018 <- usd2015_to_2025(sapply(1:4, function(i) par_num(pars, paste0("thr_oc2018_daly", i))))
  for (i in 1:4) p[[paste0("thr_oc2018_daly", i)]] <- thr_2018[i]
  p$thr_oc2018_low <- min(thr_2018)
  p$thr_oc2018_high <- max(thr_2018)
  intl2000_to_2025 <- function(x) {
    plr <- par_num(pars, "gha_ppp_gdp_2000") / par_num(pars, "gha_fx_2000")
    unname(x * plr * us_deflator["2025"] / par_num(pars, "us_gdp_deflator_2000"))
  }
  p$thr_oc2015_low <- intl2000_to_2025(par_num(pars, "thr_ochalek_s2_low"))
  p$thr_oc2015_s2 <- intl2000_to_2025(par_num(pars, "thr_ochalek_s2_dal1"))
  p$thr_oc2015_s3 <- intl2000_to_2025(par_num(pars, "thr_ochalek_s3_dal1"))
  p$thr_oc2015_high <- intl2000_to_2025(par_num(pars, "thr_ochalek_s3_high"))
  p$gdp_pc <- par_num(pars, "gdp_pc_2025")

  p$societal <- FALSE
  p$zone <- "national"
  p
}

# ---- 3. Derived epidemiology ----------------------------------------------------

derive_epi <- function(p) {
  inc_reported <- p$u5_cases_reported / p$u5_pop_2022
  if (isTRUE(p$adjust_incidence_for_care)) {
    inc_national <- inc_reported / p$care_seek
  } else {
    inc_national <- inc_reported
  }
  inc_national <- inc_national * p$inc_mult

  # Zone split: population-weighted mean equals the national value and the
  # seasonal/perennial ratio follows microscopy prevalence
  inc_perennial <- inc_national / (p$share_seasonal * p$zone_ratio + 1 - p$share_seasonal)
  inc_seasonal <- inc_perennial * p$zone_ratio

  # Incidence after age 5 (extended-horizon scenario): reported cases at ages >= 5
  # per person aged >= 5, relative to the under-five reported rate
  inc_ratio_over5 <- ((p$cases_allage - p$u5_cases_reported) / (p$pop_2022 - p$u5_pop_2022)) /
                     inc_reported

  # We calibrate p_severe so that national under-five malaria deaths match the
  # target. Calibration uses the base-case incidence, so a scenario that changes
  # the incidence multiplier also changes the number of deaths.
  cfr_weighted <- p$p_admit * p$cfr_in + (1 - p$p_admit) * p$cfr_comm
  death_rate_target <- p$deaths_who * p$u5_share_deaths / p$u5_pop_2024
  p_severe <- death_rate_target / ((inc_national / p$inc_mult) * cfr_weighted)

  list(inc_reported = inc_reported, inc_national = inc_national,
       inc_seasonal = inc_seasonal, inc_perennial = inc_perennial,
       inc_ratio_over5 = inc_ratio_over5, cfr_weighted = cfr_weighted,
       death_rate_target = death_rate_target, p_severe = p_severe)
}

# ---- 4. Vaccine protection ---------------------------------------------------------

# Exponential waning: initial efficacy such that mean efficacy over the 12 months
# after protection starts equals the 12-month trial value. With fast waning the
# required value can exceed 1; it is then capped (ve_curve caps at 0.999), so the
# 12-month mean falls below the trial value.
initial_ve <- function(ve12, halflife_yr) {
  k <- log(2) / halflife_yr
  ve12 * k / (1 - exp(-k))
}

# Efficacy at each age in months; a booster restarts the decay from ve0
ve_curve <- function(ages, ve0, halflife_yr, start, boost = NA) {
  k <- log(2) / halflife_yr / 12          # per month
  ve <- ifelse(ages >= start, ve0 * exp(-k * (ages - start)), 0)
  if (!is.na(boost)) {
    after <- ages >= boost
    ve[after] <- ve0 * exp(-k * (ages[after] - boost))
  }
  pmax(pmin(ve, 0.999), 0)
}

# RTS,S: initial efficacy such that mean efficacy over months 0-48 of the phase 3
# trial (protection from month 2.5, dose 4 at month 20) equals 36.3%
initial_ve_rtss <- function(ve48, halflife_yr) {
  months <- seq(0.5, 47.5, by = 1)
  f <- function(ve0) mean(ve_curve(months, ve0, halflife_yr, start = 2.5, boost = 20)) - ve48
  if (f(0.999) < 0) return(0.999)          # cap; flagged per PSA draw
  uniroot(f, c(0.01, 0.999))$root
}

# 12-month efficacy of R21 in one zone ("seasonal" or "perennial")
r21_ve12 <- function(p, zone) {
  seasonal_delivery <- p$delivery == "seasonal" && zone == "seasonal"
  if (p$vaccine_comparison == "who_equal") {
    return(if (seasonal_delivery) p$ve_who_seasonal else p$ve_r21_who_age)
  }
  if (p$efficacy_age_group == "all") {
    return(if (seasonal_delivery) p$ve12_all_seasonal else p$ve12_all_standard)
  }
  if (seasonal_delivery) p$ve12_age_seasonal else p$ve12_age
}

# Dose ages, protection start, waning and price of one strategy
schedule <- function(strategy, p, zone) {
  if (strategy == "current") {
    return(list(dose_ages = numeric(0), booster_age = NA, start = NA, ve0 = 0,
                halflife = 1, price = 0))
  }
  if (strategy == "r21") {
    if (p$r21_schedule == "ghana") {
      ages <- list(d = c(6, 7, 9), b = 18)
    } else {
      ages <- list(d = c(5, 6, 7), b = 19)
    }
    return(list(dose_ages = ages$d, booster_age = ages$b, start = max(ages$d) + 0.5,
                ve0 = initial_ve(r21_ve12(p, zone), p$r21_halflife),
                halflife = p$r21_halflife, price = p$price_r21))
  }
  if (strategy == "rtss") {
    if (p$vaccine_comparison == "who_equal") {
      if (p$delivery == "seasonal" && zone == "seasonal") {
        ve12 <- p$ve_who_seasonal
      } else {
        ve12 <- p$ve_rtss_who_age
      }
      ve0 <- initial_ve(ve12, p$r21_halflife)
      hl <- p$r21_halflife
    } else {
      ve0 <- initial_ve_rtss(p$ve_rtss_48m, p$rtss_halflife)
      hl <- p$rtss_halflife
    }
    return(list(dose_ages = c(6, 7, 9), booster_age = 18, start = 9.5,
                ve0 = ve0, halflife = hl, price = p$price_rtss))
  }
  stop("Unknown strategy ", strategy)
}

# ---- 5. Cohort model, one zone ---------------------------------------------------------

run_zone <- function(strategy, p, zone, n0 = 100000) {
  epi <- derive_epi(p)
  inc_u5 <- if (zone == "seasonal") epi$inc_seasonal else epi$inc_perennial
  care <- if (zone == "seasonal") p$care_seek_seasonal else p$care_seek_perennial
  # When incidence is not scaled up for care-seeking, every modelled episode is a
  # reported (treated) episode
  if (!isTRUE(p$adjust_incidence_for_care)) care <- 1

  ages <- 5:(p$horizon_months - 1)              # age (months) at the start of each cycle
  n_cycles <- length(ages)
  under5 <- ages < 60
  over5_factor <- if (p$over5_incidence == "u5") 1 else epi$inc_ratio_over5
  inc <- ifelse(under5, inc_u5, inc_u5 * over5_factor)
  disc_month <- (1 + p$disc)^(-(seq_len(n_cycles) - 1) / 12)
  # Each background risk q becomes a constant monthly hazard: q_bg over 55 cycles
  # (ages 5-59 months), q_5to9 over 60 cycles (ages 60-119 months)
  h_bg <- ifelse(under5, -log(1 - p$q_bg) / 55, -log(1 - p$q_5to9) / 60)

  # Population-average protection: cov3 complete the primary series; of those,
  # cov4_given3 also receive dose 4
  sch <- schedule(strategy, p, zone)
  if (strategy == "current") {
    ve_avg <- rep(0, n_cycles)
  } else {
    ve_primary <- ve_curve(ages + 0.5, sch$ve0, sch$halflife, sch$start)
    ve_boosted <- ve_curve(ages + 0.5, sch$ve0, sch$halflife, sch$start, sch$booster_age)
    ve_avg <- p$cov3 * ((1 - p$cov4_given3) * ve_primary + p$cov4_given3 * ve_boosted)
  }

  # Remaining life expectancy, interpolated between ages 0 and 10, discounted
  le_remaining <- pmax(p$le0 + (p$le10 - p$le0) * (ages / 12) / 10, 0)
  r <- log(1 + p$disc)
  yll_per_death <- if (r > 0) (1 - exp(-r * le_remaining)) / r else le_remaining

  alive <- numeric(n_cycles + 1); alive[1] <- n0
  episodes <- severe <- deaths <- doses <- numeric(n_cycles)
  # Each month depends on the one before, so this stays a loop
  for (t in seq_len(n_cycles)) {
    episodes[t] <- alive[t] * inc[t] / 12 * (1 - ve_avg[t])
    severe[t] <- episodes[t] * epi$p_severe
    deaths[t] <- severe[t] * epi$cfr_weighted
    alive[t + 1] <- alive[t] - deaths[t] - alive[t] * (1 - exp(-h_bg[t]))
    if (strategy != "current") {
      if (ages[t] %in% sch$dose_ages) doses[t] <- alive[t] * p$cov3
      if (ages[t] == sch$booster_age) doses[t] <- alive[t] * p$cov3 * p$cov4_given3
    }
  }
  alive <- alive[seq_len(n_cycles)]

  # Costs (health system; household costs added under the societal perspective)
  vacc_material <- sch$price * (1 + p$wastage) * (1 + p$freight) +
    p$supplies * (1 + p$supplies_wastage)
  vacc_cost <- doses * (vacc_material + p$deliv_econ)
  uncomp <- episodes - severe
  treat_cost <- uncomp * care * p$c_out +
                severe * (p$p_admit * p$c_hosp + (1 - p$p_admit) * care * p$c_out)
  if (isTRUE(p$societal)) {
    treat_cost <- treat_cost + uncomp * care * p$c_out_hh +
                  severe * (p$p_admit * p$c_hosp_hh + (1 - p$p_admit) * care * p$c_out_hh)
  }

  # DALYs
  yld <- (uncomp * p$dw_mod + severe * p$dw_sev) * p$dur_days / 365
  yll <- deaths * yll_per_death

  monthly <- data.frame(age = ages, alive = alive, doses = doses, episodes = episodes,
                        severe = severe, deaths = deaths, treat_cost = treat_cost,
                        vacc_price_cost = doses * sch$price * (1 + p$wastage) * (1 + p$freight),
                        vacc_supplies_cost = doses * p$supplies * (1 + p$supplies_wastage))
  list(
    summary = data.frame(
      strategy = strategy,
      cost_vaccine = sum(vacc_cost * disc_month),
      cost_treatment = sum(treat_cost * disc_month),
      cost_total = sum((vacc_cost + treat_cost) * disc_month),
      dalys = sum((yld + yll) * disc_month),
      yld = sum(yld * disc_month),
      yll = sum(yll * disc_month),
      episodes = sum(episodes), severe = sum(severe), deaths = sum(deaths),
      doses = sum(doses), fully_vaccinated = n0 * p$cov3),
    monthly = monthly)
}

# ---- 6. Cohort model, any zone ---------------------------------------------------------
# The national result is the population-weighted sum of the seasonal and perennial
# runs, so national and zone rows of every table are consistent.

run_cohort <- function(strategy, p, n0 = 100000) {
  if (p$zone %in% c("seasonal", "perennial")) {
    z <- run_zone(strategy, p, p$zone, n0)
  } else {
    w <- c(seasonal = p$share_seasonal, perennial = 1 - p$share_seasonal)
    s <- run_zone(strategy, p, "seasonal", n0)
    q <- run_zone(strategy, p, "perennial", n0)
    num <- sapply(s$summary, is.numeric)
    summ <- s$summary
    summ[num] <- w["seasonal"] * s$summary[num] + w["perennial"] * q$summary[num]
    mon <- s$monthly
    mon[-1] <- w["seasonal"] * s$monthly[-1] + w["perennial"] * q$monthly[-1]
    z <- list(summary = summ, monthly = mon)
  }
  res <- z$summary
  attr(res, "monthly") <- z$monthly
  res
}

# Incremental comparison of an intervention against a comparator
compare <- function(p, intervention = "r21", comparator = "current") {
  a <- run_cohort(comparator, p)
  b <- run_cohort(intervention, p)
  data.frame(
    intervention = intervention, comparator = comparator, zone = p$zone,
    cost_comparator = a$cost_total, cost_intervention = b$cost_total,
    dalys_comparator = a$dalys, dalys_intervention = b$dalys,
    inc_cost = b$cost_total - a$cost_total,
    dalys_averted = a$dalys - b$dalys,
    cases_averted = a$episodes - b$episodes,
    severe_averted = a$severe - b$severe,
    deaths_averted = a$deaths - b$deaths,
    doses = b$doses,
    icer = (b$cost_total - a$cost_total) / (a$dalys - b$dalys)
  )
}

# ---- 7. Comparisons and helpers ---------------------------------------------------------

# Share of all-cause deaths (ages 5-60 months) averted by strategy s
allcause_share <- function(p, s) {
  cur <- run_cohort("current", p)
  int <- run_cohort(s, p)
  (cur$deaths - int$deaths) / (cur$deaths + 100000 * p$q_bg)
}

# Maximum R21 price per dose at which R21 is cost-effective at threshold thr
# (US$ per DALY). Incremental cost is linear in price, so two runs give the answer.
price_threshold <- function(p, thr) {
  at_0 <- compare(within(p, price_r21 <- 0), "r21")
  at_1 <- compare(within(p, price_r21 <- 1), "r21")
  (thr * at_0$dalys_averted - at_0$inc_cost) / (at_1$inc_cost - at_0$inc_cost)
}
