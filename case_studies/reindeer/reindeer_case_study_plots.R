# reindeer simulation plots
# setup workspace --------------------------------------------------------- ####
library(here)
# load custom functions
source(here("functions/utility_functions.R"))
sourceDir(here("functions"))                             # ud_from_beta(), eval_ud(), jack_se(), ...
sourceDir(here("case_studies/reindeer/R/"))  
# Load necessary packages
load_lib(terra, dplyr, tidyr, lubridate, stringr,  # data
         ggplot2, patchwork, scales, grid)  # plots

# settings ---------------------------------------------------------------- ####
exp_name       <- "thinning_fixed_hour"   # as in reindeer_fit.R
fits_dir       <- here("case_studies/reindeer/fitted_estimates/experiments", exp_name)
score_dir      <- file.path(fits_dir, "scores")  # UD scores cached here between runs
metrics        <- c("logdens", "kstar", "logdens_kstar",  # magnitude-sensitive (main)
                    "auc", "cbi", "tss")#,                  # rank-only (supplementary)
# "UDcor")                              # ud overlap
ref_interval   <- 3                       # native GPS interval: reference for drift
anchor_legacy  <- 12                      # as in reindeer_fit.R (fits without anchor_h)
converged_only <- TRUE                    # drop non-converged fits from summaries
results_dir    <- here("case_studies/reindeer/results")  # summaries (figures go to figures/, below)
make_path(results_dir)
make_path(score_dir)

# custom functions
# standardise output file names
out <- function(suffix) file.path(results_dir, paste0(exp_name, "_", suffix))
# format method title 
method_title <- function(method) {
  case_when(method == "bbis"  ~ "DGE",
            method == "euler" ~ "EM",
            method == "ssf"   ~ "SSF",
            method == "ssf_conv" ~ "SSF (conv.)",  # steady state with the SSF step kernel
            # method == "ssf_sim"  ~ "SSF (sim.)")   # simulated steady state of the fitted SSF
            method == "ssf_sim"  ~ "SSF")   # simulated steady state of the fitted SSF
}
# coef_title() (covariate title) in R/reindeer_data.R

# load data --------------------------------------------------------------- ####
covs_raw    <- rast(here("case_studies/reindeer/data/reindeer_covariates.tiff"))
covs_smooth <- rast(here("case_studies/reindeer/data/smoothed/reindeer_covariates_smooth_0.5km.tif")) |>
  setNames(names(covs_raw))
cov_fields  <- list(`0` = covs_raw, `0.5` = covs_smooth)  # as in reindeer_fit.R
tracks <- load_reindeer_tracks(covs_raw)

# import sim result summaries --------------------------------------------- ####
results_dir  <- here("case_studies/reindeer/results")
fits         <- read.csv(out("fits.csv"))
betas        <- read.csv(out("betas.csv"))
beta_sm      <- read.csv(out("beta_summary.csv"))
beta_phase   <- read.csv(out("beta_phase.csv"))
beta_drift   <- read.csv(out("beta_drift.csv"))
beta_shift   <- read.csv(out("beta_shift.csv"))
scores       <- read.csv(out("scores.csv"))
score_sm     <- read.csv(out("score_summary.csv"))
score_rel    <- read.csv(out("score_vs_bbis.csv"))
diag_sm      <- read.csv(out("diagnostic_summary.csv"))
beta_trend   <- read.csv(out("beta_trend.csv"))
beta_trend_p <- read.csv(out("beta_trend_pooled.csv"))
ud_shift     <- read.csv(out("ud_shift.csv"))
sim_tracks   <- if (file.exists(out("ssf_sim_example_tracks.csv"))) read.csv(out("ssf_sim_example_tracks.csv"))
# import UD rasters
ud_stack     <- rast(out("mean_UDs.tif"))

# define plot specs ------------------------------------------------------- ####
dodge   <- 0.3  # horizontal spread so methods don't overlap
sub     <- "phase-averaged; mean +/- 2 jackknife SE over leave-one-out folds"
x_lvls  <- sort(unique(fits$interval))
x_labs  <- paste(x_lvls, "h")

# plot output directory
results_dir    <- here("case_studies/reindeer/figures")

# plot: Estimate vs interval ---------------------------------------------- ####
# error bars are ± 2 jackknife SE over leave-one-out folds (phase-averaged)
# change titles
beta_sm <- beta_sm %>%
  mutate(coef = coef_title(coef), method = method_title(method)) 

# generate plot
p_betas <- ggplot(beta_sm, aes(factor(interval, x_lvls, x_lvls), mean,
                               colour = method, group = method)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") +   # zero line
  geom_line(position = position_dodge(width = dodge)) +
  geom_pointrange(aes(ymin = mean - 2 * se_jack, ymax = mean + 2 * se_jack),
                  position = position_dodge(width = dodge), size = 0.1) +
  scale_colour_viridis_d(end = 0.9) +
  facet_wrap(~ coef, scales = "free_y") +
  labs(x = "Fix interval (h)", y = "Estimate", 
       colour = "Method") +
  theme_bw()
# p_betas

# save
ggsave(out("betas.png"), p_betas, width = 7, height = 5); #browseURL(out("betas.png"))

# plot: trend of estimates with fix interval ------------------------------ ####
# main: r = change per doubling of the fix interval / mean|beta| of the fold (< 0:
# toward 0), +/- 2 jackknife SE over folds. Scale-free, so not inflated by animals
# that shift the level but shrink alike, and comparable / poolable across covariates;
# continuous through 0 (~ slope of log|beta| where beta keeps its sign); hollow =
# unoriented where folds disagree on the sign. Pooled index on the right
p_trend <- plot_beta_trend(beta_trend, beta_trend_p, method_title, coef_title, dodge = dodge,
                           stat = "r")
# p_trend
# supplementary: s = change in beta per doubling, oriented by the sign of the mean
# estimate (> 0: away from 0); hollow = b (unoriented) where folds disagree on the sign
p_trend_s <- plot_beta_trend(beta_trend, beta_trend_p, method_title, coef_title, dodge = dodge)

# save
ggsave(out("beta_trend.png"),   p_trend,   width = 7, height = 3.5); #browseURL(out("beta_trend.png"))
ggsave(out("beta_trend_s.png"), p_trend_s, width = 7, height = 3.5)

# plot: time-of-day effect ------------------------------------------------ ####
# betas per clock phase of the coarsest schedule (one fix a day, at that UTC hour)
# error bars are ± 2 jackknife SE over leave-one-out folds

# change titles
beta_phase <- beta_phase %>%
  mutate(coef = coef_title(coef), method = method_title(method)) 

p_phase <- ggplot(filter(beta_phase, interval == max(x_lvls)),
                  aes(anchor_h, mean, colour = method, group = method)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") +
  geom_line(position = position_dodge(width = 1)) +
  geom_pointrange(aes(ymin = mean - 2 * se_jack, ymax = mean + 2 * se_jack),
                  position = position_dodge(width = 1), size = 0.1) +
  scale_x_continuous(breaks = seq(0, 21, by = 3)) +
  scale_colour_viridis_d(end = 0.9) +
  facet_wrap(~ coef, scales = "free_y") +
  labs(x = "Start hour (UTC)", y = "Estimate", colour = "Method") +
  theme_bw()
# p_phase

# save
ggsave(out("beta_phase.png"), p_phase, width = 7, height = 5); #browseURL(out("beta_phase.png"))

# plot: out-of-sample UD performance vs interval -------------------------- ####
# mean score +/- 2 SE over withheld animals (phase-averaged)
# mean(log(UD)) 
# (mean log(predicted UD) across locations of left-out animal); 
# mean ± 2*se calculated across 12 folds and phases: mean/se(group_by(score_fold, method, interval, metric))

pp <- filter(score_sm, metric == "logdens") %>% 
  mutate(metric = "Log density",
         method = method_title(method)) %>% 
  # filter just simulation-based ssf prediction
  filter(method %in% c("DGE", "EM", "SSF (sim.)")) %>% 
  mutate(method = case_when(method == "SSF (sim.)" ~ "SSF",
                            .default = method))

p_perf <- ggplot(pp, aes(factor(interval, x_lvls, x_lvls), mean,
                         colour = method, group = method)) +
  geom_line(position = position_dodge(width = dodge)) +
  geom_pointrange(aes(ymin = mean - 2 * se, ymax = mean + 2 * se),
                  position = position_dodge(width = dodge), size = 0.1) +
  scale_colour_viridis_d(end = 0.9) +
  labs(x = "Fix interval (h)", y = "Mean out-of-sample\nlog-density", colour = "Method") +
  theme_bw()
# p_perf

# save
ggsave(out("performance.png"), p_perf, width = 3.5, height = 2.25); #browseURL(out("performance.png"))

# plot: UD shift from 3 h ------------------------------------------------- ####
# mass moved between the 3 h and coarser UDs, per fold (phase-averaged UDs),
# mean +/- 2 jackknife SE over folds, on the logit scale (both lie in [0, 1]);
# BA = 1 and TV = 0 = identical to 3 h
pp_shift <- ud_shift %>%
  pivot_longer(c(BA_mean, TV_mean), names_to = "metric", values_to = "mean") %>%
  mutate(se = ifelse(metric == "BA_mean", BA_se, TV_se),
         ci_bounded(mean, se, lower = 0, upper = 1),
         metric = ifelse(metric == "BA_mean", "Bhattacharyya affinity",
                         "Total variation (mass moved)"),
         method = method_title(method)) %>% 
# filter just simulation-based ssf prediction
filter(method %in% c("DGE", "EM", "SSF (sim.)")) %>% 
  mutate(method = case_when(method == "SSF (sim.)" ~ "SSF",
                            .default = method)) %>% 
  filter(metric == "Total variation (mass moved)")

p_shift <- ggplot(pp_shift, aes(factor(interval, x_lvls, x_lvls), mean,
                                colour = method, group = method)) +
  geom_line(position = position_dodge(width = dodge)) +
  geom_pointrange(aes(ymin = lo, ymax = hi),
                  position = position_dodge(width = dodge), size = 0.1) +
  scale_x_discrete(drop = TRUE) +
  scale_colour_viridis_d(end = 0.9) +
  # facet_wrap(~ metric, scales = "free_y") +
  labs(x = "Fix interval (h)", y = "UD mass moved", colour = "Method") +
  theme_bw()
p_shift

# save
ggsave(out("ud_shift.png"), p_shift, width = 3, height = 2);# browseURL(out("ud_shift.png"))

# rank-only metrics (blind to the size of beta), for the supplement
# mean +/- 2 SE over withheld animals (phase-averaged), on the logit scale of
# each metric's range: [0, 1] for BA, D, AUC; [-1, 1] for Spearman, CBI, TSS
pp_rank <- filter(score_sm, metric %in% 
                    c(#"UDCor_BA", "UDCor_D", "UDCor_spearman", 
                      "auc", "cbi", "tss")) %>% 
  mutate(ci_bounded(mean, se, upper = 1,
                    lower = ifelse(metric %in% c("UDCor_spearman", "cbi", "tss"), -1, 0)),
         method = method_title(method),
         metric = str_to_upper(metric))  %>% 
  # filter just simulation-based ssf prediction
  filter(method %in% c("DGE", "EM", "SSF (sim.)")) %>% 
  mutate(method = case_when(method == "SSF (sim.)" ~ "SSF",
                            .default = method))

p_perf_rank <- ggplot(pp_rank,
                      aes(factor(interval, x_lvls, x_lvls), mean,
                          colour = method, group = method)) +
  geom_line(position = position_dodge(width = dodge)) +
  geom_pointrange(aes(ymin = lo, ymax = hi),
                  position = position_dodge(width = dodge), size = 0.1) +
  scale_colour_viridis_d(end = 0.9) +
  facet_wrap(~ metric, scales = "free_y") +
  labs(x = "Fix interval (h)", y = "Metric value", colour = "Method") +
  theme_bw() + 
  theme(strip.text = element_text(size = 6))
p_perf_rank

# save
ggsave(out("performance_rank.png"), p_perf_rank, width = 5.75, height = 2);# browseURL(out("performance_rank.png"))

# plot: mean UD maps ------------------------------------------------------ ####

# naive SSF kept for reference; ssf_sim once simulated
methods <- intersect(c("bbis", "euler", "ssf", "ssf_conv", "ssf_sim"), sub(" \\|.*", "", names(ud_stack)))
# filter just simulation-based ssf prediction
methods <- c("bbis", "euler", "ssf_sim")
# filter(method %in% c("DGE", "EM", "SSF (sim.)")) %>% 
#   mutate(method = case_when(method == "SSF (sim.)" ~ "SSF",
#                             .default = method))
# Rasters: row 1 = 3 h, row 2 = 24 h - 3 h
r3h <- lapply(methods, function(m) ud_stack[[paste(m, "| 3 h")]])
dUD <- lapply(methods, function(m) {
  ud_stack[[paste(m, "| 24 h")]] - ud_stack[[paste(m, "| 3 h")]]
})
frUD <- lapply(methods, function(m) {
  ud_stack[[paste(m, "| 24 h")]] / ud_stack[[paste(m, "| 3 h")]]
})

# Raster -> long data frame (x/y are needed by geom_raster; axes are hidden)
rast_to_df <- function(r) {setNames(as.data.frame(r, xy = TRUE), c("x", "y", "value"))}

df_row1 <- lapply(r3h, rast_to_df)
df_row2 <- lapply(frUD, rast_to_df)

# Shared scale bars
fill_ud <- scale_fill_gradientn(
  colours  = hcl.colors(100, "viridis"),
  limits   = c(0, 9e-6),
  breaks   = seq(0, 9e-6, by = 3e-6),
  labels   = label_scientific(digits = 1),
  name     = NULL,
  oob      = squish,  # ssf_conv is more peaked: cells above the limit get the top colour
  na.value = "transparent",
  guide    = guide_colourbar(barheight = unit(2, "in"), barwidth = unit(0.25, "in"))
)
# divergent
fill_diff <- scale_fill_ratio(range(bind_rows(df_row2)$value),
                 transform = "log",
                 name     = NULL, 
                 breaks = c(0.01, 0.1, 1, 10, 100, 1000),
                 labels = c(0.01, 0.1, 1, 10, 100, 1000))


panel <- function(df, sc, title = NULL) {
  ggplot(df, aes(x, y, fill = value)) +
    geom_raster() +
    sc +
    coord_equal(expand = FALSE) +
    labs(title = title) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, size = 10),
          plot.margin = margin(2, 1, 2, 2))
}

p_row1 <- Map(function(df, m) panel(df, fill_ud, method_title(m)), df_row1, methods)
p_row2 <- lapply(df_row2, function(df) panel(df, fill_diff))

# Each row collects its shared legend onto the right
row1 <- wrap_plots(p_row1, nrow = 1, guides = "collect") & theme(legend.position = "right", legend.justification = 0)
row2 <- wrap_plots(p_row2, nrow = 1, guides = "collect") & theme(legend.position = "right", legend.justification = 0)

# Rotated row titles on the left
row_lab <- function(lbl) {
  wrap_elements(full = textGrob(lbl, rot = 90, gp = gpar(fontsize = 10)))
}

top <- (row_lab(expression(nu^("3 h")))  | row1) + plot_layout(widths = c(0.02, 1))
# bot <- (row_lab(expression(Delta * (nu)[": 24 h - 3 h"])) | row2) + plot_layout(widths = c(0.01, 1))
# bot <- (row_lab(expression(nu["24 h"]/nu ["3 h"])) | row2) + plot_layout(widths = c(0.01, 1))
bot <- (row_lab(expression(nu^("24 h")/nu^("3 h"))) | row2) + plot_layout(widths = c(0.02, 1))
fig <- top / bot

# one column per method (naive SSF and its steady states side by side)
ggsave(out("dUD_panels_gg.pdf"), plot = fig, device = cairo_pdf,
       width = 1.9 * length(methods), height = 4.8, dpi = 150, bg = "white");  browseURL(out("dUD_panels_gg.pdf"))

# plot: spatial covariate maps -------------------------------------------- ####
# the nine modelled (standardised) covariates; raw fields as used by the SSF
# (DGE & EM fitted to the 0.5 km smoothed fields, covs_smooth).
# panels named & ordered as in the estimate plot (p_betas)
covs_ord <- names(covs_raw)[order(coef_title(names(covs_raw)))]

# one colour bar per panel (covariates on different scales)
p_covs <- lapply(covs_ord, function(cov) {
  panel(rast_to_df(covs_raw[[cov]]),
        scale_fill_gradientn(colours  = hcl.colors(100, "viridis"),
                             name     = NULL,
                             na.value = "transparent",
                             guide    = guide_colourbar(barheight = unit(1, "in"),
                                                        barwidth  = unit(0.12, "in"))),
        coef_title(cov))
})
fig_covs <- wrap_plots(p_covs, nrow = 3, ncol = 3)

ggsave(out("covariates_gg.pdf"), plot = fig_covs, device = cairo_pdf,
       width = 6, height = 6.6, bg = "white");  #browseURL(out("covariates_gg.pdf"))

# plot: example simulated SSF tracks -------------------------------------- ####
# simulated from the fitted SSF of one fold (reindeer_ssf_simulate.R), same start
# and duration at 3 h and 24 h, with the withheld animal's observed track (white);
# background = the 3 h SSF (conv.) mean UD
if (!is.null(sim_tracks)) {
  ex_ext <- ext(c(range(sim_tracks$x) + c(-3, 3), range(sim_tracks$y) + c(-3, 3)))
  bg_ex  <- rast_to_df(crop(ud_stack[["ssf_conv | 3 h"]], ex_ext))
  col_tracks <- c(`0` = "white", `1` = "#E41A1C", `2` = "#FF7F00", `3` = "#F781BF")
  p_tracks <- ggplot(sim_tracks %>% mutate(panel = factor(paste(interval, "h"), paste(sort(unique(interval)), "h"))),
                     aes(x, y)) +
    geom_raster(data = bg_ex, aes(x, y, fill = value), inherit.aes = FALSE) +
    fill_ud +
    geom_path(aes(group = interaction(source, track), colour = factor(track)), linewidth = 0.3) +
    geom_point(data = ~ filter(.x, step == 0), colour = "black", size = 1.5) +   # start
    scale_colour_manual(values = col_tracks, labels = c("observed", "sim. 1", "sim. 2", "sim. 3"),
                        name = NULL) +
    facet_wrap(~ panel) +
    coord_equal(expand = FALSE) +
    theme_void(base_size = 11) +
    theme(strip.text = element_text(size = 10),
          legend.key = element_rect(fill = "grey40", colour = NA))  # white observed track visible
  # p_tracks
  
  # save
  ggsave(out("ssf_sim_example_tracks.png"), p_tracks, width = 8, height = 4.5, dpi = 200, bg = "white")
}


