# Run the full analysis in order (about 15 minutes on a laptop).
# From the repository root:  Rscript run_all.R
# Needs R >= 4.3; ggplot2 is used for the figures only.

scripts <- c(
  "02_run_analysis.R",                            # base case, scenarios, DSA, PSA, price threshold, budget impact
  "03_mortality_upper_bound_and_league_table.R",  # MVIP-calibrated mortality scenario and league table
  "04_vaccine_waning_check.R",                    # model-implied efficacy vs trial (Additional file 2)
  "05_decision_tree_branch_outcomes.R",           # expected children at each branch of the tree
  "06_figures.R"                                  # Figures 1-5
)

for (s in scripts) {
  message("Running ", s)
  source(file.path("code", s), echo = FALSE)
}

writeLines(capture.output(sessionInfo()), file.path("output", "sessionInfo.txt"))
