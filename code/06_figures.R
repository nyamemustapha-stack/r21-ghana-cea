# R21/Matrix-M in Ghana: manuscript figures
#
# Run from the project root after 02_run_analysis.R and 03_mortality_upper_bound_and_league_table.R.
# Each figure is saved as 300-dpi TIFF (LZW), PDF and PNG in output/figures/.
# Colours: R21 #1baf7a, RTS,S #6250d6, current prevention #52514e; series are labelled
# directly on the plots rather than in legends.
#
# Contents
#   1. Figure 1. Model structure
#   2. Figure 2. Tornado diagram
#   3. Figure 3. Cost-effectiveness plane
#   4. Figure 4. Cost-effectiveness acceptability curve
#   5. Figure 5. Price threshold

library(ggplot2)

source("code/01_model_functions.R")   # model functions, for Figure 5

res_dir <- file.path(root, "output")
fig_dir <- file.path(res_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

col_r21 <- "#1baf7a"
col_rtss <- "#6250d6"
col_cur <- "#52514e"
ink <- "#0b0b0b"
ink2 <- "#52514e"
grid_col <- "#e6e5e1"

theme_journal <- function(base = 9) {
  theme_minimal(base_size = base, base_family = "sans") +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
          axis.text = element_text(colour = ink2),
          axis.title = element_text(colour = ink),
          plot.title = element_text(face = "bold", colour = ink, size = base + 1),
          plot.background = element_rect(fill = "white", colour = NA),
          legend.position = "none")
}

save_fig <- function(plot, name, width_in, height_in) {
  ggsave(file.path(fig_dir, paste0(name, ".tiff")), plot, width = width_in, height = height_in,
         dpi = 300, device = ragg::agg_tiff, compression = "lzw", bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".png")), plot, width = width_in, height = height_in,
         dpi = 300, device = ragg::agg_png, bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), plot, width = width_in, height = height_in,
         device = cairo_pdf, bg = "white")
}

inputs <- read.csv(file.path(res_dir, "model_inputs_used.csv"), stringsAsFactors = FALSE)
inp <- function(n) as.numeric(inputs$value[inputs$name == n])   # base-case model inputs
epi <- read.csv(file.path(res_dir, "derived_epidemiology.csv"))
ep <- function(n) epi$value[epi$name == n]                        # derived epidemiology
pct <- function(x, d = 0) paste0(formatC(100 * x, format = "f", digits = d), "%")

# ---- 1. Figure 1. Model structure ---------------------------------------------------------

# The same monthly chance tree is drawn under each strategy; only the incidence of clinical
# malaria differs between strategies. Positions are in plot units; each strategy's tree is
# drawn around its own vertical offset.

# One strategy's monthly tree: node positions relative to its Markov node, and its branches
tree_nodes <- data.frame(
  id = c("m", "clin", "unc", "sev", "adm", "nadm",
         "t_other", "t_nomal", "t_treat", "t_ntreat", "t_adm_s", "t_adm_d", "t_nadm_s", "t_nadm_d"),
  x = c(3.9, 6.1, 7.8, 7.8, 9.4, 9.4, 11.1, 11.1, 11.1, 11.1, 11.1, 11.1, 11.1, 11.1),
  y = c(0, -1.15, 0.65, -2.95, -1.9, -4.0, 3.45, 2.4, 1.2, 0.1, -1.4, -2.4, -3.5, -4.5),
  type = c("markov", rep("chance", 5), rep("terminal", 8))
)
tree_edges <- data.frame(
  from = c("m", "m", "m", "clin", "clin", "unc", "unc", "sev", "sev", "adm", "adm", "nadm", "nadm"),
  to = c("t_other", "t_nomal", "clin", "unc", "sev", "t_treat", "t_ntreat", "adm", "nadm",
         "t_adm_s", "t_adm_d", "t_nadm_s", "t_nadm_d"),
  label = c("Death from other causes", "No clinical malaria", "Clinical malaria",
            "Uncomplicated", "Severe", "Treated (outpatient)", "Not treated",
            "Admitted", "Not admitted", "Survives", "Dies", "Survives", "Dies"),
  prob = c(paste0(pct(inp("q_bg"), 1), " over ages 5–60 months"), "#", "",   # incidence set per strategy
           "#", paste0("p = ", pct(ep("p_severe"), 1), " (calibrated)"),
           paste0("Care-seeking ", pct(inp("care_seek_perennial")), "–", pct(inp("care_seek_seasonal")), " by zone"), "#",
           pct(inp("p_admit")), "#", "#", paste0("CFR ", pct(inp("cfr_in"))),
           "#", paste0("CFR ", pct(inp("cfr_comm"))))
)
term_lab <- c(t_other = "Dead (other cause)", t_nomal = "Alive → next month",
              t_treat = "Alive → next month", t_ntreat = "Alive → next month",
              t_adm_s = "Alive → next month", t_adm_d = "Malaria death",
              t_nadm_s = "Alive → next month", t_nadm_d = "Malaria death")

lambda <- formatC(ep("inc_national"), format = "f", digits = 2)
strategies <- data.frame(
  key = c("cur", "r21", "rts"),
  label = c("Current prevention", "Current prevention + R21", "Current prevention + RTS,S"),
  schedule = c("Cohort aged 5 months", "R21 at 6, 7, 9 + 18 months", "RTS,S at 6, 7, 9 + 18 months"),
  incidence = c(paste0("λ = ", lambda, " per child-year"),
                "λ × [1 − VE(t)], R21",
                "λ × [1 − VE(t)], RTS,S"),
  colour = c(col_cur, col_r21, col_rtss),
  y_off = c(9, 0, -9)
)

nodes <- data.frame(id = "dec", x = 0.2, y = 0, type = "decision", colour = ink)
edges <- data.frame()
for (i in seq_len(nrow(strategies))) {
  s <- strategies[i, ]
  nd_s <- tree_nodes
  nd_s$id <- paste(s$key, nd_s$id, sep = "_")
  nd_s$y <- nd_s$y + s$y_off
  nd_s$colour <- s$colour
  nodes <- rbind(nodes, nd_s)

  ed_s <- tree_edges
  ed_s$prob[ed_s$label == "Clinical malaria"] <- s$incidence
  ed_s$from <- paste(s$key, ed_s$from, sep = "_")
  ed_s$to <- paste(s$key, ed_s$to, sep = "_")
  edges <- rbind(edges, data.frame(from = "dec", to = paste0(s$key, "_m"), label = s$label, prob = s$schedule),
                 ed_s)
}

stub <- 0.25   # horizontal offset of the vertical connector from the parent node
seg <- merge(edges, setNames(nodes[, 1:3], c("from", "x0", "y0")), by = "from")
seg <- merge(seg, setNames(nodes[, 1:3], c("to", "x1", "y1")), by = "to")
seg$xv <- seg$x0 + stub
seg$xm <- (seg$xv + seg$x1) / 2
seg$xm[seg$from == "dec"] <- seg$xm[seg$from == "dec"] - 0.1   # keep labels clear of the M nodes
seg$prob_y <- seg$y1 - 0.3

terms <- nodes[nodes$type == "terminal", ]
terms$lab <- term_lab[sub("^[a-z0-9]+_", "", terms$id)]
markov <- nodes[nodes$type == "markov", ]

p1 <- ggplot() +
  geom_segment(data = seg, aes(x = x0, y = y0, xend = xv, yend = y0), colour = ink2, linewidth = 0.35) +
  geom_segment(data = seg, aes(x = xv, y = y0, xend = xv, yend = y1), colour = ink2, linewidth = 0.35) +
  geom_segment(data = seg, aes(x = xv, y = y1, xend = x1, yend = y1), colour = ink2, linewidth = 0.35) +
  geom_text(data = seg, aes(x = xm, y = y1 + 0.28, label = label), size = 2.4, colour = ink) +
  geom_text(data = seg, aes(x = xm, y = prob_y, label = prob), size = 2.1, colour = ink2) +
  # nodes
  geom_point(data = nodes[nodes$type == "decision", ], aes(x, y), shape = 22, size = 4, fill = ink, colour = ink) +
  geom_point(data = markov, aes(x, y), shape = 21, size = 5, fill = "white", colour = ink, stroke = 0.6) +
  geom_text(data = markov, aes(x, y, label = "M"), size = 2.2, fontface = "bold", colour = ink) +
  geom_point(data = nodes[nodes$type == "chance", ], aes(x, y, colour = colour), shape = 21, size = 3.2,
             fill = "white", stroke = 0.9) +
  scale_colour_identity() +
  geom_point(data = terms, aes(x, y), shape = 17, size = 2.3, colour = ink2) +
  geom_text(data = terms, aes(x = x + 0.2, y = y, label = lab), hjust = 0, size = 2.3, colour = ink) +
  annotate("text", x = 0.3, y = 0.55, label = "Decision", hjust = 1, size = 2.4, colour = ink) +
  coord_cartesian(xlim = c(-1.0, 13.6), ylim = c(-14.1, 13.0), expand = FALSE) +
  theme_void(base_family = "sans") +
  theme(plot.background = element_rect(fill = "white", colour = NA))
save_fig(p1, "Figure1_model_structure", 7.5, 9.5)

# ---- 2. Figure 2. Tornado diagram -----------------------------------------------------------

dsa <- read.csv(file.path(res_dir, "dsa_tornado.csv"))
top <- head(dsa, 12)
fmt_val <- function(x, input) {
  if (input %in% c("deliv_econ", "price_r21", "c_out", "c_hosp")) return(paste0("US$", formatC(x, format = "f", digits = 2)))
  if (input %in% c("deaths_who", "u5_cases_reported")) return(formatC(round(x), format = "d", big.mark = " "))
  if (input %in% c("r21_halflife", "dur_days")) return(formatC(x, format = "g"))
  if (input %in% c("dw_mod", "dw_sev")) return(formatC(x, format = "f", digits = 3))
  pct(x)
}
top$lab_low <- mapply(fmt_val, top$low_value, top$input)
top$lab_high <- mapply(fmt_val, top$high_value, top$input)
top$parameter <- factor(top$parameter, levels = rev(top$parameter))
base_icer <- top$icer_base[1]
tl <- rbind(data.frame(parameter = top$parameter, end = top$icer_low, which = "Low input value", lab = top$lab_low),
            data.frame(parameter = top$parameter, end = top$icer_high, which = "High input value", lab = top$lab_high))
# An input bound equal to the base case leaves the ICER unchanged; label it in the
# row name instead of drawing a zero-length bar label on top of the other one
tl$lab[abs(tl$end - base_icer) < 0.5] <- ""
# Axis range follows the results (leaves room for the value labels)
x_lim <- c(floor((min(tl$end) - 30) / 50) * 50, ceiling((max(tl$end) + 45) / 50) * 50)

p2 <- ggplot(tl) +
  geom_segment(aes(y = parameter, yend = parameter, x = base_icer, xend = end, colour = which),
               linewidth = 3.4, lineend = "butt") +
  geom_vline(xintercept = base_icer, colour = ink, linewidth = 0.4) +
  geom_text(aes(y = parameter, x = end + ifelse(end > base_icer, 6, -6), label = lab,
                hjust = ifelse(end > base_icer, 0, 1)), size = 2.3, colour = ink2) +
  scale_colour_manual(values = c("Low input value" = col_r21, "High input value" = col_rtss)) +
  annotate("text", x = base_icer + 3, y = 12.75, hjust = 0, label = paste0("Base case US$", round(base_icer)),
           size = 2.6, colour = ink) +
  annotate("point", x = x_lim[1] + c(0.02, 0.30) * diff(x_lim), y = 13.6, shape = 15, size = 2.2,
           colour = c(col_r21, col_rtss)) +
  annotate("text", x = x_lim[1] + c(0.04, 0.32) * diff(x_lim), y = 13.6, hjust = 0, size = 2.4, colour = ink,
           label = c("Low input value", "High input value")) +
  scale_x_continuous(limits = x_lim, breaks = seq(0, 1000, 50), labels = function(x) paste0("US$", x)) +
  coord_cartesian(ylim = c(0.2, 13.8), clip = "off") +
  labs(x = "ICER, R21 added to current prevention (2025 US$ per DALY averted)", y = NULL) +
  theme_journal() + theme(panel.grid.major.y = element_blank())
save_fig(p2, "Figure2_tornado", 7, 4.4)

# ---- 3. Figure 3. Cost-effectiveness plane ----------------------------------------------------

psa <- read.csv(file.path(res_dir, "psa_draws.csv"))
plane <- rbind(
  data.frame(strategy = "R21", d_daly = psa$dalys_averted_r21 / 100,
             d_cost = psa$inc_cost_r21 / 100),
  data.frame(strategy = "RTS,S", d_daly = (psa$dalys_current - psa$dalys_rtss) / 100,
             d_cost = (psa$cost_rtss - psa$cost_current) / 100))
means <- aggregate(cbind(d_daly, d_cost) ~ strategy, plane, mean)
# Opportunity-cost thresholds (2025 US$ per DALY): 2018 Ghana estimates are primary,
# the earlier 2015 estimates are shown for comparison
thr18_low <- inp("thr_oc2018_low")
thr18_high <- inp("thr_oc2018_high")
thr15_low <- inp("thr_oc2015_low")
thr15_high <- inp("thr_oc2015_high")
half_gdp <- 0.5 * inp("gdp_pc")
xmax <- max(plane$d_daly) * 1.05

p3 <- ggplot(plane, aes(d_daly, d_cost, colour = strategy)) +
  geom_point(size = 0.35, alpha = 0.25, stroke = 0) +
  geom_abline(slope = thr18_low, intercept = 0, colour = ink2, linewidth = 0.4, linetype = "22") +
  geom_abline(slope = half_gdp, intercept = 0, colour = ink2, linewidth = 0.4, linetype = "13") +
  geom_point(data = means, size = 2.8, shape = 21, fill = "white", stroke = 1.1) +
  # Short labels at the top end of each line; the legend defines both thresholds
  annotate("text", x = 0.97 * max(plane$d_cost) / thr18_low + 2, y = 0.97 * max(plane$d_cost), hjust = 0,
           size = 2.4, colour = ink2, label = paste0("US$", round(thr18_low), " per DALY")) +
  annotate("text", x = 0.93 * max(plane$d_cost) / half_gdp + 1.5, y = 0.93 * max(plane$d_cost), hjust = 0,
           size = 2.4, colour = ink2, label = paste0("US$", formatC(round(half_gdp), big.mark = " "), " per DALY")) +
  annotate("text", x = means$d_daly[means$strategy == "R21"], y = means$d_cost[means$strategy == "R21"],
           label = "R21", vjust = -1.3, colour = col_r21, fontface = "bold", size = 3) +
  annotate("text", x = means$d_daly[means$strategy == "RTS,S"], y = means$d_cost[means$strategy == "RTS,S"],
           label = "RTS,S", vjust = -1.3, colour = col_rtss, fontface = "bold", size = 3) +
  scale_colour_manual(values = c(R21 = col_r21, "RTS,S" = col_rtss)) +
  scale_y_continuous(labels = function(x) paste0("US$", formatC(x, big.mark = " ", format = "d")),
                     limits = c(0, NA)) +
  coord_cartesian(xlim = c(0, xmax), ylim = c(0, max(plane$d_cost) * 1.05)) +
  labs(x = "DALYs averted per 1 000 children", y = "Incremental cost per 1 000 children (2025 US$)") +
  theme_journal()
save_fig(p3, "Figure3_CE_plane", 6.5, 4.6)

# ---- 4. Figure 4. Cost-effectiveness acceptability curve -------------------------------------

ceac <- read.csv(file.path(res_dir, "psa_ceac.csv"))
ceac <- ceac[ceac$wtp <= 2000, ]
cl <- rbind(data.frame(wtp = ceac$wtp, p = ceac$p_current, strategy = "Current prevention"),
            data.frame(wtp = ceac$wtp, p = ceac$p_r21, strategy = "Current prevention + R21"),
            data.frame(wtp = ceac$wtp, p = ceac$p_rtss, strategy = "Current prevention + RTS,S"))
p4 <- ggplot(cl, aes(wtp, p, colour = strategy)) +
  annotate("rect", xmin = thr18_low, xmax = thr18_high, ymin = -Inf, ymax = Inf, fill = "#e6e5e1") +
  annotate("rect", xmin = thr15_low, xmax = thr15_high, ymin = -Inf, ymax = Inf, fill = "#f0efec") +
  annotate("text", x = (thr18_low + thr18_high) / 2, y = 0.55, angle = 90, size = 2.3, colour = ink2,
           label = "Ghana opportunity-cost thresholds") +
  annotate("text", x = thr15_high + 12, y = 0.55, angle = 90, size = 2.1, colour = ink2, vjust = 1,
           label = "Earlier (2015) estimates") +
  geom_vline(xintercept = half_gdp, colour = ink2, linewidth = 0.4, linetype = "13") +
  annotate("text", x = half_gdp + 25, y = 0.55, angle = 90, size = 2.3, colour = ink2, vjust = 1,
           label = "0.5 \u00d7 GDP per capita") +
  geom_line(linewidth = 0.7) +
  annotate("text", x = 700, y = 0.90, label = "Current prevention + R21", hjust = 0, colour = col_r21, size = 2.7, fontface = "bold") +
  annotate("text", x = 700, y = 0.16, label = "Current prevention", hjust = 0, colour = col_cur, size = 2.7, fontface = "bold") +
  annotate("text", x = 700, y = 0.06, label = "Current prevention + RTS,S", hjust = 0, colour = col_rtss, size = 2.7, fontface = "bold") +
  scale_colour_manual(values = c("Current prevention" = col_cur, "Current prevention + R21" = col_r21,
                                 "Current prevention + RTS,S" = col_rtss)) +
  scale_x_continuous(labels = function(x) paste0("US$", formatC(x, big.mark = " ", format = "d")),
                     breaks = seq(0, 2000, 250)) +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%"), limits = c(0, 1)) +
  labs(x = "Willingness to pay per DALY averted (2025 US$)",
       y = "Probability strategy is optimal") +
  theme_journal()
save_fig(p4, "Figure4_CEAC", 6.5, 4.2)

# ---- 5. Figure 5. Price threshold ---------------------------------------------------------------

p_base <- build_inputs(read_params())
wtp <- seq(0, 2000, by = 10)
pc <- do.call(rbind, lapply(c("seasonal", "national", "perennial"), function(z) {
  p <- p_base
  p$zone <- z
  data.frame(zone = z, wtp = wtp, price = price_threshold(p, wtp))
}))
zone_col <- c(seasonal = "#0e6b48", national = col_r21, perennial = "#7fd0ae")
zone_lab <- c(seasonal = "Seasonal north", national = "Ghana (national)", perennial = "Perennial zone")

p5 <- ggplot(pc, aes(wtp, price, colour = zone)) +
  annotate("rect", xmin = thr18_low, xmax = thr18_high, ymin = -Inf, ymax = Inf, fill = "#e6e5e1") +
  annotate("rect", xmin = thr15_low, xmax = thr15_high, ymin = -Inf, ymax = Inf, fill = "#f0efec") +
  geom_hline(yintercept = inp("price_r21"), colour = ink, linewidth = 0.4, linetype = "22") +
  annotate("text", x = 2000, y = inp("price_r21"), vjust = -0.6, hjust = 1, size = 2.4, colour = ink,
           label = paste0("R21 price US$", formatC(inp("price_r21"), format = "f", digits = 2), " per dose")) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3) +
  geom_line(linewidth = 0.8) +
  geom_text(data = pc[pc$wtp == 2000, ], aes(x = 2030, label = zone_lab[zone]), hjust = 0,
            size = 2.6, fontface = "bold") +
  annotate("text", x = (thr18_low + thr18_high) / 2, y = 0.72 * max(pc$price), angle = 90, size = 2.3, colour = ink2,
           label = "Ghana opportunity-cost thresholds") +
  annotate("text", x = thr15_high + 12, y = 0.72 * max(pc$price), angle = 90, size = 2.1, colour = ink2, vjust = 1,
           label = "Earlier (2015) estimates") +
  scale_colour_manual(values = zone_col) +
  scale_x_continuous(labels = function(x) paste0("US$", formatC(x, big.mark = " ", format = "d")),
                     breaks = seq(0, 2000, 250)) +
  scale_y_continuous(labels = function(x) paste0("US$", x)) +
  coord_cartesian(xlim = c(0, 2450), clip = "off") +
  labs(x = "Willingness to pay per DALY averted (2025 US$)",
       y = "Maximum cost-effective R21 price per dose") +
  theme_journal()
save_fig(p5, "Figure5_price_threshold", 6.5, 4.2)

cat("Figures written to", fig_dir, "\n")
