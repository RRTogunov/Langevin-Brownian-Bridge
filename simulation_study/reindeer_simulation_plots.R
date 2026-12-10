# reindeer simulation plots
# setup workspace --------------------------------------------------------- ####
library(here)
# load custom functions
source(here("functions/utility_functions.R"))
sourceDir(here("functions"))                             # ud_from_beta(), eval_ud(), jack_se(), ...
sourceDir(here("case_studies/reindeer/R"))
# Load necessary packages
load_lib(terra, dplyr, tidyr, lubridate, stringr,  # data
         ggplot2, patchwork, scales)               # plots

# settings ---------------------------------------------------------------- ####
results_dir <- here("simulation_study/outputs/reindeer_simulation")
rd_results  <- here("case_studies/reindeer/results")   # reindeer fits for comparison
rd_exp      <- "thinning_fixed_hour"                   # matching reindeer experiment

# custom functions
# standardise output file names: out("estimates.png") etc.
out <- function(suffix) file.path(results_dir, paste0("reindeer_simulation_", suffix))
# format method title
method_title <- function(method) {
  case_when(method == "bbis"     ~ "DGE",
            method == "euler"    ~ "EM",
            method == "ssf"      ~ "SSF",
            method == "ssf_conv" ~ "SSF conv")
}
# method colours, fixed so a method keeps its colour in every plot
meth_col <- c(setNames(scales::viridis_pal(end = 0.9)(3), method_title(c("bbis", "euler", "ssf"))),
              `SSF conv` = "#E8853D")
# format covariate title
coef_title <- function(coef) {
  coef <- str_replace_all(coef, "_", " ") %>% str_to_sentence() %>%
    str_replace("Resevoirs", "Reservoirs")  # fix typo in source column name
  ifelse(str_detect(coef, "2$"),  # quadratics
         str_replace(coef, "2$", "²"), coef)
}

# read results ------------------------------------------------------------ ####
# estimates of all replicates (fitted on the server): one row per
# sim x method x sampling interval
est <- list.files(results_dir, pattern = "^reindeer_landscape_estimates_sim\\d+\\.csv$",
                  full.names = TRUE) %>%
  lapply(read.csv) %>%
  bind_rows() %>%
  # optim code 0 = converged (bbis); euler is closed form, stored as 1
  mutate(converged = method == "euler" | convergence == 0)
true_pars <- read.csv(file.path(results_dir, "true_pars.csv"))

# quick checks: replicates, convergence and compute time per method x interval
est %>%
  group_by(method, delta) %>%
  summarise(n_sim = n(), converged = mean(converged), n_obs = mean(n_obs),
            median_mins = median(time) / 60, .groups = "drop")

# long format: one row per sim x method x interval x parameter, with the truth
est_long <- est %>%
  pivot_longer(c(starts_with("beta_"), gammasq), names_to = "par", values_to = "estimate") %>%
  left_join(true_pars, by = "par") %>%
  mutate(par = sub("^beta_", "", par),
         bias = estimate - true)

# reindeer comparison estimates: the same change from 3 h in the real data (BBIS);
# the fixed-hour thinning run if it has been summarised, else the first thinning
# run (M = 200; its 6-24 h levels used the old rolling thinning, ~21 h at "24 h")
rd_file <- file.path(rd_results, paste0(rd_exp, "_beta_summary.csv"))
rd <- if (file.exists(rd_file)) {
  read.csv(rd_file) %>%
    filter(method == "bbis")
} else {
  read.csv(file.path(rd_results, "thinning_beta_summary.csv")) %>%
    filter(method == "bbis", lvl_M == 200) %>%
    rename(interval = lvl_interval)
}
rd_shift <- rd %>%
  group_by(coef) %>%
  mutate(d_3h = mean - mean[interval == min(interval)]) %>%
  ungroup() %>%
  filter(interval != min(interval)) %>%
  select(par = coef, delta = interval, d_3h)

# habitat betas only (drop dist2_centre so it matches the reindeer vector)
hab <- setdiff(sub("^beta_", "", grep("^beta_", true_pars$par, value = TRUE)), "dist2_centre")

# trend of estimates with sampling interval ------------------------------- ####
# as in reindeer_summarise.R (beta_trend()): per replicate, slope b of the estimate
# on log2(delta / 3 h) = change per doubling; oriented by the sign of the TRUE beta,
# s = b * sign(true) (> 0: away from 0), and relative trend r = s / mean|beta| over
# the replicate's intervals (scale-free, continuous through 0). Replicates are independent simulations, so
# ordinary SE = sd / sqrt(n_sim). Habitat betas, converged fits only; true beta = 0
# has no sign: b only, left out of the pooled index
se <- function(x) { x <- x[is.finite(x)]; sd(x) / sqrt(length(x)) }
trend_ref <- true_pars %>%
  transmute(coef = sub("^beta_", "", par), ref = true, flag = true == 0) %>%
  filter(coef %in% hab) %>%
  tidyr::crossing(method = unique(est$method))
beta_trend_l <- est_long %>%
  filter(converged, par %in% hab) %>%
  transmute(method, coef = par, unit = sim, interval = delta, beta = estimate) %>%
  beta_trend(trend_ref, se_fun = se, ref_interval = 3)
# save
write.csv(beta_trend_l$coef,   out("beta_trend.csv"),        row.names = FALSE)
write.csv(beta_trend_l$pooled, out("beta_trend_pooled.csv"), row.names = FALSE)

# define plot specs ------------------------------------------------------- ####
dodge <- 0.3  # horizontal spread so methods don't overlap
sim_var <- unique(est_long$delta)  # sampling intervals (h)
# x-axis factor levels and labels: sim_var (hours) -> "3 h" etc
x_lvls <- sim_var
x_labs <- paste(sim_var, "h")

# plot output directory
results_dir <- here("simulation_study/figures")

# plot: estimates vs sampling interval ------------------------------------ ####
# every converged replicate as a box; dashed line = true value
# change titles + drop extreme outliers (per facet, > 6 * MAD from median)
# (a function: also used for the SSF simulation below)
plot_est <- function(est_long) {
cut <- est_long %>%
  filter(converged, par %!in% c("dist2_centre", "gammasq")) %>%
  mutate(par = coef_title(par), method = method_title(method)) %>%
  group_by(par) %>%
  mutate(med = median(estimate), lim = 6 * mad(estimate)) %>%
  ungroup()
pp_est <- filter(cut, abs(estimate - med) <= lim)
# tally the trimmed points per facet x delta x method, above vs below
excl <- cut %>%
  filter(abs(estimate - med) > lim) %>%
  mutate(side = ifelse(estimate > med, "hi", "lo")) %>%
  count(par, delta, method, side)

# generate plot
p_est <- ggplot(pp_est, aes(factor(delta, x_lvls, x_labs), estimate,
                            colour = method, fill = method)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "black") +               # zero line
  geom_boxplot(outlier.size = 0.3, alpha = 0.4,
               outlier.stroke = 0.3, 
               box.linewidth = 0.3, median.linewidth = 0.4,
               position = position_dodge(width = 0.8)) +
  geom_hline(aes(yintercept = true), linetype = "dashed", colour = "#C43733") +   # truth
  geom_text(data = filter(excl, side == "hi"),
            aes(factor(delta, x_lvls, x_labs), Inf,
                label = paste0("\u25B2", n), colour = method, group = method),
            inherit.aes = FALSE, position = position_dodge(width = 0.8),
            vjust = 1.1, size = 2.2, show.legend = FALSE) +
  geom_text(data = filter(excl, side == "lo"),
            aes(factor(delta, x_lvls, x_labs), -Inf,
                label = paste0("\u25BC", n), colour = method, group = method),
            inherit.aes = FALSE, position = position_dodge(width = 0.8),
            vjust = -0.1, size = 2.2, show.legend = FALSE) +
  scale_colour_manual(values = meth_col) +
  scale_fill_manual(values = meth_col) +
  facet_wrap(~ par, scales = "free_y") +
  labs(x = "Sampling interval", y = "Estimate",
       colour = "Method", fill = "Method") +
  theme_bw()
}
p_est <- plot_est(est_long)
# p_est

# save
ggsave(out("beta_est.png"), p_est, width = 7, height = 5); #browseURL(out("beta_est.png"))

# plot: trend of estimates with sampling interval ------------------------- ####
# main: r = change per doubling of the interval / mean|beta| (< 0: toward 0),
# oriented by the sign of the true beta, +/- 2 SE over replicates; scale-free, so
# comparable and poolable across covariates; hollow = unoriented where true beta = 0.
# Pooled index on the right
p_trend <- plot_beta_trend(beta_trend_l$coef, beta_trend_l$pooled, method_title, coef_title,
                           dodge = dodge, stat = "r") +
  scale_colour_manual(values = meth_col)
# p_trend
# supplementary: s = change in beta per doubling, oriented by the sign of the true beta
p_trend_s <- plot_beta_trend(beta_trend_l$coef, beta_trend_l$pooled, method_title, coef_title,
                             dodge = dodge) +
  scale_colour_manual(values = meth_col)

# save
ggsave(out("beta_trend.png"),   p_trend,   width = 7, height = 3.5); #browseURL(out("beta_trend.png"))
ggsave(out("beta_trend_s.png"), p_trend_s, width = 7, height = 3.5)
# SSF simulation: iSSF truth, fitted with the SSF --------------------------- ####
# the case-study 3 h iSSF simulated at 3 h steps and thinned (BBIS_simulation_reindeer.R);
# does the SSF drift with the interval when it is the true model?
out_dir   <- here("simulation_study/outputs/reindeer_simulation")  # (results_dir now = figures)
true_ssf  <- read.csv(file.path(out_dir, "true_pars_ssf.csv"))
est_ssf <- list.files(out_dir, pattern = "^reindeer_ssf_estimates_sim\\d+\\.csv$", full.names = TRUE) %>%
  lapply(read.csv) %>%
  bind_rows() %>%
  mutate(converged = convergence == 0)
est_ssf_long <- est_ssf %>%
  pivot_longer(starts_with("beta_"), names_to = "par", values_to = "estimate") %>%
  left_join(true_ssf, by = "par") %>%
  mutate(par = sub("^beta_", "", par), bias = estimate - true)
beta_trend_ssf <- est_ssf_long %>%
  filter(converged, par %in% hab) %>%
  transmute(method, coef = par, unit = sim, interval = delta, beta = estimate) %>%
  beta_trend(true_ssf %>%
               transmute(coef = sub("^beta_", "", par), ref = true, flag = true == 0) %>%
               filter(coef %in% hab) %>%
               mutate(method = "ssf"),
             se_fun = se, ref_interval = 3)
write.csv(beta_trend_ssf$coef,   file.path(out_dir, "reindeer_simulation_ssf_beta_trend.csv"),        row.names = FALSE)
write.csv(beta_trend_ssf$pooled, file.path(out_dir, "reindeer_simulation_ssf_beta_trend_pooled.csv"), row.names = FALSE)
print(beta_trend_ssf$pooled)

ggsave(out("ssf_beta_est.png"), plot_est(est_ssf_long), width = 7, height = 5)
ggsave(out("ssf_beta_trend.png"),
       plot_beta_trend(beta_trend_ssf$coef, beta_trend_ssf$pooled, method_title, coef_title,
                       dodge = dodge, stat = "r") + scale_colour_manual(values = meth_col),
       width = 7, height = 3.5)

# UDs vs the true UD and vs 3 h ------------------------------------------- ####
# per replicate x method x interval: TV distance (share of mass that moves) of the
# fitted UD from the true UD, and from the same replicate's 3 h UD of that method.
#   Langevin simulation: true UD = exp(beta . c) on the smoothed covariates (the
#     field the tracks were simulated on), the exact Langevin UD, also used for the
#     DGE and EM fits; SSF fits: naive exp(beta . c) and ssf_conv (Barnett &
#     Moorcroft steady state with the fitted step kernel), as in the case study
#   SSF simulation: true UD = ssf_conv of the true iSSF on the raw covariates;
#     SSF fits: naive and ssf_conv
# cached per replicate in out_dir/ud_scores (delete to recompute)
ud_dir <- file.path(out_dir, "ud_scores"); make_path(ud_dir)
covs_raw    <- rast(here("case_studies/reindeer/data/reindeer_covariates.tiff"))
covs_smooth <- rast(here("case_studies/reindeer/data/smoothed/reindeer_covariates_smooth_0.5km.tif")) %>%
  setNames(names(covs_raw))
device <- if (requireNamespace("torch", quietly = TRUE) && torch::cuda_is_available()) "cuda" else "cpu"
## step kernel of a fitted (or true) iSSF on the covariate grid, as in reindeer_summarise.R
fit_kernel <- function(sl_distr, move) {
  ssf_kernel(ssf_sl_mixture(sl_distr, move), yres(covs_raw), xres(covs_raw), p_max = 0.999,
             max_krad = dim(covs_raw)[1:2] - 1, device = device)
}
true_ud <- list(
  landscape = ud_from_beta(setNames(true_pars$true[match(paste0("beta_", hab), true_pars$par)], hab),
                           covs_smooth),
  ssf = with(readRDS(file.path(out_dir, "true_ssf.rds")),
             ud_from_beta(beta, covs_raw, kernel = fit_kernel(sl_distr, move), device = device)))

ud_scores_rep <- function(sim, ik) {
  file <- file.path(ud_dir, sprintf("ud_%s_sim%03d.rds", sim, ik))
  if (file.exists(file)) return(readRDS(file))
  cv  <- if (sim == "landscape") covs_smooth else covs_raw
  ssf <- readRDS(file.path(out_dir, sprintf("reindeer_%s_ssf_fits_sim%03d.rds", sim, ik)))
  # fitted UDs, named "<method> <interval>"
  uds <- list()
  for (d in names(ssf)) {
    uds[[paste("ssf", d)]]      <- ud_from_beta(ssf[[d]]$beta, cv)
    uds[[paste("ssf_conv", d)]] <- tryCatch(
      ud_from_beta(ssf[[d]]$beta, cv, kernel = fit_kernel(ssf[[d]]$sl_distr, ssf[[d]]$move),
                   device = device),
      error = function(e) NULL)  # e.g. updated gamma not valid
  }
  if (sim == "landscape") {
    e <- filter(est, sim == ik, method %in% c("bbis", "euler"), converged)
    for (i in seq_len(nrow(e)))
      uds[[paste(e$method[i], e$delta[i])]] <- ud_from_beta(setNames(unlist(e[i, paste0("beta_", hab)]), hab), cv)
  }
  key <- do.call(rbind, strsplit(names(uds), " "))
  res <- bind_rows(lapply(seq_along(uds), function(i) {
    if (is.null(uds[[i]])) return(NULL)
    ref <- uds[[paste(key[i, 1], 3)]]
    data.frame(sim = sim, rep = ik, method = key[i, 1], delta = as.numeric(key[i, 2]),
               TV_true = 1 - ud_overlap(uds[[i]], true_ud[[sim]])[["D"]],
               TV_3h   = if (is.null(ref)) NA_real_ else 1 - ud_overlap(uds[[i]], ref)[["D"]])
  }))
  saveRDS(res, file)
  res
}
reps <- list(landscape = sort(unique(est$sim)), ssf = sort(unique(est_ssf$sim)))
ud_scores <- bind_rows(lapply(names(reps), function(sim)
  bind_rows(lapply(reps[[sim]], function(ik) ud_scores_rep(sim, ik)))))
ud_sm <- ud_scores %>%
  pivot_longer(c(TV_true, TV_3h), names_to = "metric", values_to = "TV") %>%
  group_by(sim, method, delta, metric) %>%
  summarise(n = sum(is.finite(TV)), mean = mean(TV, na.rm = TRUE), se = se(TV), .groups = "drop")
write.csv(ud_sm, file.path(out_dir, "reindeer_simulation_ud_tv.csv"), row.names = FALSE)
print(as.data.frame(ud_sm), digits = 3)

# plot: TV from the truth and from 3 h, mean +/- 2 SE over replicates
p_ud <- ud_sm %>%
  filter(!(metric == "TV_3h" & delta == 3)) %>%
  mutate(sim = factor(sim, c("landscape", "ssf"), c("Langevin simulation", "SSF simulation")),
         metric = factor(metric, c("TV_true", "TV_3h"), c("TV from the true UD", "TV from the 3 h UD")),
         method = method_title(method)) %>%
  ggplot(aes(factor(delta, x_lvls, x_labs), mean, colour = method, group = method)) +
  geom_line(position = position_dodge(width = dodge), linewidth = 0.3) +
  geom_pointrange(aes(ymin = mean - 2 * se, ymax = mean + 2 * se),
                  position = position_dodge(width = dodge), size = 0.2) +
  scale_colour_manual(values = meth_col) +
  facet_grid(metric ~ sim, scales = "free_y") +
  labs(x = "Sampling interval", y = "Total variation distance", colour = "Method") +
  theme_bw()
# p_ud
ggsave(out("ud_tv.png"), p_ud, width = 7, height = 5)

# 
# # plot: simulated tracks over a covariate --------------------------------- ####
# ids     <- c(1:4)             # simulated animals to plot (1..n_animals)
# cov     <- "mountain_veg"     # covariate drawn under the tracks
# id_cols <- c(`1` = "white",   `2` = "#E41A1C",
#              `3` = "#FF7F00", `4` = "#F781BF")   # colour per animal
# 
# # selected animals at each sampling schedule
# X_sel <- X_full[X_full$ID %in% ids, ]
# tracks_plot <- bind_rows(
#   mutate(X_fine[X_fine$ID %in% ids, ], schedule = "simulated (10 min)"),
#   mutate(thin_track(X_sel, 3),  schedule = "3 h"),
#   mutate(thin_track(X_sel, 12), schedule = "12 h"),
#   mutate(thin_track(X_sel, 24), schedule = "24 h")) %>%
#   mutate(schedule = factor(schedule, c("simulated (10 min)", "3 h", "12 h", "24 h")),
#          ID = factor(ID))
# 
# # fixes per animal at each schedule, for the subtitle
# n_fix <- table(droplevels(tracks_plot$schedule[tracks_plot$schedule != "simulated (10 min)"])) /
#   length(ids)
# 
# # covariate cropped to the tracks (+ 3 km), as a data.frame for ggplot
# bb     <- ext(range(tracks_plot$x) + c(-3, 3), range(tracks_plot$y) + c(-3, 3))
# cov_df <- as.data.frame(crop(covs[[cov]], bb), xy = TRUE) %>%
#   setNames(c("x", "y", "value"))
# 
# # generate plot
# p_tracks <- ggplot(tracks_plot, aes(x, y, colour = ID, group = ID)) +
#   # covariate, greyscale so the tracks stand out
#   geom_raster(data = cov_df, aes(x, y, fill = value), inherit.aes = FALSE) +
#   # scale_fill_gradient(low = "black", high = "grey90", name = cov) +
#   # tracks: path for all, points for the sampled fixes only
#   geom_path(linewidth = 0.2, alpha = 0.8) +
#   geom_point(data = filter(tracks_plot, schedule != "simulated (10 min)"), size = 0.4) +
#   # start locations
#   geom_point(data = slice(group_by(tracks_plot, schedule, ID), 1),
#              shape = 17, size = 2) +
#   scale_colour_manual(values = id_cols, name = "Simulated ID") +
#   facet_wrap(~ schedule, nrow = 1) +
#   coord_equal(expand = FALSE) +
#   labs(x = "Easting (km)", y = "Northing (km)",
#        subtitle = sprintf("replicate %d, %g-day tracks; fixes per animal: %s", ik, track_days,
#                           paste(names(n_fix), round(n_fix), sep = " = ", collapse = ", "))) +
#   theme_bw()
# # p_tracks
# 
# # save
# ggsave(out("tracks.png"), p_tracks, width = 11, height = 4); browseURL(out("tracks.png"))
