# R21/Matrix-M in Ghana: (1) scenario calibrated to the observed RTS,S mortality
# effect in the Malaria Vaccine Implementation Programme; (2) ranking of R21 against
# published cost per DALY averted for other prevention options.
#
# Run from the project root after 02_run_analysis.R.
# Outputs: output/mvip_scenario.csv, output/league_table.csv

source("code/01_model_functions.R")
out_dir <- file.path(root, "output")

pars <- read_params()
p_base <- build_inputs(pars)

# ---- 1. MVIP-calibrated mortality scenario ----------------------------------------------

# The MVIP cluster-randomised evaluation (Lancet 2026) observed a 13% reduction in
# all-cause (non-injury) mortality among age-eligible children with RTS,S at observed
# coverage. With WHO-attributed malaria deaths the model reproduces only about 5.5%.
# We scale the malaria death count until the model's RTS,S strategy reproduces 13%,
# treating the gap as malaria-related deaths not attributed to malaria. The implied
# mortality is an upper bound for comparison, not a national estimate.
mvip_target <- 0.13

gap <- function(mult) {
  p <- p_base
  p$deaths_who <- p_base$deaths_who * mult
  allcause_share(p, "rtss") - mvip_target
}
mult_mvip <- uniroot(gap, c(1, 20))$root

p_mvip <- p_base
p_mvip$deaths_who <- p_base$deaths_who * mult_mvip

thr <- c(oc2018_low = p_base$thr_oc2018_low, oc2018_high = p_base$thr_oc2018_high,
         oc2015_s3 = p_base$thr_oc2015_s3, oc2015_high = p_base$thr_oc2015_high,
         half_gdp = 0.5 * p_base$gdp_pc)

mvip <- do.call(rbind, lapply(c("national", "seasonal", "perennial"), function(z) {
  p <- p_mvip
  p$zone <- z
  r21 <- compare(p, "r21")
  rts <- compare(p, "rtss")
  data.frame(zone = z, death_multiplier = mult_mvip,
             malaria_deaths_u5_implied = p$deaths_who * p$u5_share_deaths,
             rtss_allcause_reduction = allcause_share(p, "rtss"),
             r21_allcause_reduction = allcause_share(p, "r21"),
             r21_inc_cost = r21$inc_cost, r21_dalys_averted = r21$dalys_averted,
             r21_deaths_averted = r21$deaths_averted, r21_icer = r21$icer,
             rtss_icer = rts$icer,
             r21_max_price_oc2018_low = price_threshold(p, thr["oc2018_low"]),
             r21_max_price_oc2018_high = price_threshold(p, thr["oc2018_high"]),
             r21_max_price_oc2015_s3 = price_threshold(p, thr["oc2015_s3"]),
             r21_max_price_oc2015_high = price_threshold(p, thr["oc2015_high"]),
             r21_max_price_half_gdp = price_threshold(p, thr["half_gdp"]))
}))
write.csv(mvip, file.path(out_dir, "mvip_scenario.csv"), row.names = FALSE)

# ---- 2. League table -----------------------------------------------------------------------

# Published estimates are inflated to 2025 USD with the US GDP deflator (to_2025() in
# 02). They come from different settings, comparators and years, so the ranking is
# indicative only.

pw <- read.csv(file.path(out_dir, "base_case_pairwise.csv"))
pick <- function(z, i, cmp = "current") {
  pw$icer[pw$zone == z & pw$intervention == i & pw$comparator == cmp]
}

league <- data.frame(
  intervention = c("Seasonal malaria chemoprevention (Sahel, 7 countries)",
                   "Insecticide-treated nets (systematic review median)",
                   "Indoor residual spraying (systematic review median)",
                   "R21 added to current prevention, seasonal north (this study)",
                   "R21 added to current prevention, national (this study)",
                   "R21 added to current prevention, perennial zone (this study)",
                   "R21, national, MVIP-calibrated mortality (this study)",
                   "RTS,S added to current prevention, national (this study)"),
  comparator = c("No SMC", "No ITN", "No IRS", rep("Current prevention", 3),
                 "Current prevention", "Current prevention"),
  icer_reported = c(NA, 27, 143, NA, NA, NA, NA, NA),
  low_reported = c(18.66, 8.15, 135, NA, NA, NA, NA, NA),
  high_reported = c(78.91, 110, 150, NA, NA, NA, NA, NA),
  price_year = c(2016, 2009, 2009, 2025, 2025, 2025, 2025, 2025),
  source = c("Gilmartin et al. Lancet Glob Health 2021;9:e199-e208 (range across countries)",
             "White et al. Malar J 2011;10:337 (median; range across studies)",
             "White et al. Malar J 2011;10:337 (median; range across studies)",
             rep("This analysis, base case", 3), "This analysis, MVIP scenario",
             "This analysis, base case")
)
published <- league$price_year != 2025
league$icer_2025 <- ifelse(published, to_2025(league$icer_reported, league$price_year), NA)
league$low_2025 <- ifelse(published, to_2025(league$low_reported, league$price_year), NA)
league$high_2025 <- ifelse(published, to_2025(league$high_reported, league$price_year), NA)
# This study's estimates (rows 4-8), already in 2025 US$
league$icer_2025[4:8] <- c(pick("seasonal", "r21"), pick("national", "r21"), pick("perennial", "r21"),
                           mvip$r21_icer[mvip$zone == "national"], pick("national", "rtss"))
# Rank by point estimate, or by the midpoint of the range when only a range is reported
league <- league[order(ifelse(is.na(league$icer_2025),
                              (league$low_2025 + league$high_2025) / 2, league$icer_2025)), ]
write.csv(league, file.path(out_dir, "league_table.csv"), row.names = FALSE)

print(mvip, digits = 4)
print(league[, c("intervention", "icer_2025", "low_2025", "high_2025")], digits = 4)
