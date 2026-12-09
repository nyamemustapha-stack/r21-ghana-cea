# Expected number of children reaching each branch end of the monthly tree (Figure 1),
# by strategy, summed over the 55 monthly cycles (ages 5-60 months), base case.
#
# Each month the cohort model rolls back the same tree: other-cause death, no clinical
# malaria or clinical malaria; clinical episodes are uncomplicated (treated or not) or
# severe (admitted or not, each survived or fatal). This script adds up the expected
# counts at each branch end. Counts are per 100 000 children aged 5 months and are not
# discounted. The malaria-death and episode totals must equal base_case_strategies.csv.
#
# Zones are run separately and the national result is their population-weighted sum.
#
# Run from the project root after 02_run_analysis.R:
#   Rscript code/05_decision_tree_branch_outcomes.R
# Output: output/branch_outcomes.csv (Table S7)

source("code/01_model_functions.R")

pars <- read_params()
p_base <- build_inputs(pars)
out_dir <- file.path(root, "output")
base <- read.csv(file.path(out_dir, "base_case_strategies.csv"))

rows <- list()
for (z in c("seasonal", "perennial")) {
  p <- p_base
  p$zone <- z
  epi <- derive_epi(p)
  care <- if (z == "seasonal") p$care_seek_seasonal else p$care_seek_perennial
  h_bg <- -log(1 - p$q_bg) / 55                  # same monthly background hazard as run_cohort()

  for (s in c("current", "r21", "rtss")) {
    m <- attr(run_cohort(s, p), "monthly")
    severe <- m$episodes * epi$p_severe
    uncomp <- m$episodes - severe
    admitted <- severe * p$p_admit
    not_admitted <- severe - admitted
    other_deaths <- m$alive * (1 - exp(-h_bg))

    counts <- c(
      other_cause_death        = sum(other_deaths),
      child_months_no_malaria  = sum(m$alive - other_deaths - m$episodes),
      clinical_episodes        = sum(m$episodes),
      uncomplicated_treated    = sum(uncomp * care),
      uncomplicated_not_treated = sum(uncomp * (1 - care)),
      severe_admitted_survived = sum(admitted * (1 - p$cfr_in)),
      severe_admitted_died     = sum(admitted * p$cfr_in),
      severe_not_admitted_survived = sum(not_admitted * (1 - p$cfr_comm)),
      severe_not_admitted_died = sum(not_admitted * p$cfr_comm),
      malaria_deaths           = sum(admitted * p$cfr_in + not_admitted * p$cfr_comm),
      alive_at_60_months       = m$alive[55] - m$deaths[55] - other_deaths[55]
    )

    # Check against the base-case results
    b <- base[base$zone == z & base$strategy == s, ]
    stopifnot(isTRUE(all.equal(unname(counts["clinical_episodes"]), b$episodes)),
              isTRUE(all.equal(unname(counts["malaria_deaths"]), b$deaths)),
              isTRUE(all.equal(sum(counts[c("uncomplicated_treated", "uncomplicated_not_treated",
                                            "severe_admitted_survived", "severe_admitted_died",
                                            "severe_not_admitted_survived", "severe_not_admitted_died")]),
                               b$episodes)))

    rows[[paste(z, s)]] <- data.frame(zone = z, strategy = s, branch_end = names(counts),
                                      expected_count = unname(counts))
  }
}

out <- do.call(rbind, rows)
# National = population-weighted sum of the two zones, as in run_cohort()
w <- c(seasonal = p_base$share_seasonal, perennial = 1 - p_base$share_seasonal)
nat <- out[out$zone == "seasonal", ]
nat$zone <- "national"
nat$expected_count <- w["seasonal"] * out$expected_count[out$zone == "seasonal"] +
                      w["perennial"] * out$expected_count[out$zone == "perennial"]
b <- base[base$zone == "national", ]
for (s in c("current", "r21", "rtss")) {
  stopifnot(isTRUE(all.equal(nat$expected_count[nat$strategy == s & nat$branch_end == "malaria_deaths"],
                             b$deaths[b$strategy == s])))
}
out <- rbind(nat, out)
write.csv(out, file.path(out_dir, "branch_outcomes.csv"), row.names = FALSE)

nat <- out[out$zone == "national", ]
nat_wide <- reshape(nat[, -1], idvar = "branch_end", timevar = "strategy", direction = "wide")
print(nat_wide, digits = 6)
