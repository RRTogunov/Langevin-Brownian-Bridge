# Simulation study: reindeer landscape
# simulation replication of reindeer case study
# simulate reindeer movement over landscape using parameters from case study, 
# using random points from empirical tracks as starting locations
# 100 simulations; per replicate, animals of up to 180 days at a 1 minute
# resolution, until the replicate has as many 3 h fixes as 6 animals x 180 days
# (the last animal is cut to fit, but kept at >= min_days).
# A track stops when it leaves the map (as amt::simulate_path(); Signer et al.
# 2024) and tracks shorter than min_days are re-drawn (no confining covariate).
# fit at 3 h, 6 h, 12 h, and 24 h
# thin tracks to different sampling intervals, fit Euler, BBIS, and SSF to data 
# BBIS is started at the Euler estimate and, from 6 h, also at the BBIS estimate
# of the previous (finer) interval, keeping the higher log-likelihood (same
# bridges); both starts are available for real data, and they avoid the poor
# local optimum near beta = 0 that a start at zero can reach
#
# SSF simulation: the case-study iSSF at 3 h (mean of the fold fits, raw
# covariates) is simulated at 3 h steps (ssf_simulate_ud(); a track stops when
# a candidate step falls outside the map, amt's default tolerance.outside = 0),
# thinned the same way and fitted with the SSF only
# (reindeer_ssf_estimates_simXXX.csv; true values in true_pars_ssf.csv)
# 
# simulate and fit on Sigma2 servers using:
# Rscript simulation_study/BBIS_simulation_reindeer.R [sim]
#   [sim] one replicate (e.g. SLURM_ARRAY_TASK_ID); omit to run all n_sim
#
# warm-start re-fit of BBIS fits stuck at a worse optimum (first run, which
# started BBIS at beta = 0 and used a confining dist2_centre covariate) (road_density and
# resevoirs both > -0.3, as in the reindeer case study; listed in
# simulation_study/reindeer_simulation_warmstart_list.csv as sim, delta):
# Rscript simulation_study/BBIS_simulation_reindeer.R warm <i>   # Saga, row i
#   re-simulates replicate sim (same seed -> same tracks), re-fits BBIS at delta
#   with the bridges of the first attempt, starting at the median of the
#   non-stuck BBIS estimates at delta, and evaluates the original estimate on
#   the same bridges (loglik_orig). BBIS_RESTART=TRUE starts from the previous
#   warm-start result instead (e.g. after convergence code 52).
#   sbatch --array=1-10 bash/reindeer_simulation_warmstart.sh
# Rscript simulation_study/BBIS_simulation_reindeer.R swap        # local
#   replaces the BBIS row of each listed fit whose warm start converged with a
#   higher loglik (original csv copied to outputs/reindeer_simulation_superseded/);
#   a restart that ends in code 52 without improving the loglik counts as
#   converged (stalled at the optimum)

message(sprintf("%s: %s", Sys.time(), "reindeer landscape simulation study"))
# prep workspace ---------------------------------------------------------- ####
library(here)
# custom functions
source(here("functions/utility_functions.R"))  # custom general perpose functions
sourceDir("functions")  # custom function to load all functions in folder
source(here("case_studies/reindeer/R/reindeer_data.R"))  # load_reindeer_tracks()
load_lib(mvnfast, parallel, terra, dplyr,
         Rcpp, amt, survival)
cpp_path <- here("functions/compute_lik_grad_full.cpp")
Rcpp::sourceCpp(cpp_path)

output_path <- "simulation_study/outputs/reindeer_simulation"
make_path(output_path)

# run mode: fit replicates (default), warm-start re-fit, or swap in re-fits
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) && args[1] %in% c("warm", "swap")) args[1] else "fit"
warm_list <- read.csv(here("simulation_study/reindeer_simulation_warmstart_list.csv"))
warm_dir  <- file.path(output_path, "bbis_warmstart")
old_dir   <- paste0(output_path, "_superseded")  # originals of swapped replicate csvs
sim_file  <- function(ik) file.path(output_path, sprintf("reindeer_landscape_estimates_sim%03d.csv", ik))
ssf_sim_file <- function(ik) file.path(output_path, sprintf("reindeer_ssf_estimates_sim%03d.csv", ik))
# SSF fits (beta, move, sl_distr per interval) for the SSF UDs; sim = "landscape" or "ssf"
ssf_fit_file <- function(ik, sim) file.path(output_path, sprintf("reindeer_%s_ssf_fits_sim%03d.rds", sim, ik))
warm_file <- function(ik, delta) file.path(warm_dir, sprintf("warmstart_sim%03d_delta%g.rds", ik, delta))

# swap converged warm starts with a higher loglik into the replicate csvs ---- ####
if (mode == "swap") {
  make_path(old_dir)
  swap <- bind_rows(lapply(seq_len(nrow(warm_list)), function(i) {
    ik <- warm_list$sim[i]; delta <- warm_list$delta[i]
    out <- data.frame(sim = ik, delta = delta)
    if (!file.exists(warm_file(ik, delta))) return(mutate(out, status = "no result"))
    res <- readRDS(warm_file(ik, delta))
    est <- read.csv(sim_file(ik))
    row <- which(est$method == "bbis" & est$delta == delta)
    par_cols <- c(paste0("beta_", names(res$beta)), "gammasq")
    gain <- res$loglik - res$loglik_orig
    # L-BFGS-B code 52 (line search failed) on a restart that made no progress
    # (loglik within 0.01 of the run it restarted from) = already at the optimum;
    # the Monte Carlo likelihood's gradient is not exact enough for the line search
    prev_file <- sub("\\.rds$", "_prev.rds", warm_file(ik, delta))
    stalled <- res$convergence == 52 && isTRUE(res$restart) && file.exists(prev_file) &&
      abs(res$loglik - readRDS(prev_file)$loglik) < 0.01
    status <- if (!isTRUE(all.equal(unname(unlist(est[row, par_cols])), unname(res$orig_par))))
      "already replaced" else if (res$convergence != 0 && !stalled) "not converged"
      else if (!(gain > 0)) "no gain" else if (stalled) "replaced (code 52, stalled at optimum)"
      else "replaced"
    if (startsWith(status, "replaced")) {
      res$convergence <- 0  # stalled at the optimum counts as converged (see above)
      old_fp <- file.path(old_dir, basename(sim_file(ik)))
      if (!file.exists(old_fp)) file.copy(sim_file(ik), old_fp)
      est[row, par_cols] <- c(res$beta, res$sigma)
      est[row, c("convergence", "iterations", "time")] <- c(res$convergence, res$iterations, res$time_secs)
      write.csv(est, sim_file(ik), row.names = FALSE)
    }
    mutate(out, status = status, loglik_gain = gain,
           road_density = res$beta[["road_density"]], resevoirs = res$beta[["resevoirs"]])
  }))
  print(swap, digits = 3)
  quit(save = "no")
}
# Define parameters up front ---------------------------------------------- ####
## track pars
dt          <- 1/60  # temporal resolution of simulated tracks (fraction of 1 hour)
n_animals   <- 6     # sets the data per replicate: n_animals x track_days of 3 h fixes
track_days  <- 180   # maximum duration of each simulated track (days)
min_days    <- 10    # shorter tracks (stopped at the map edge) are re-drawn
n_fix_target <- n_animals * track_days * 24 / 3  # 3 h fixes per replicate
# speed and habitat betas are taken from the reindeer fit (below)

## default estimation pars (same as case_studies/reindeer/reindeer_fit.R)
n_sim   <- 100  # number of simulations
ncores  <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK",
                                 unset = as.character(parallel::detectCores() - 2)))  # cores for BBIS
M       <- 200  # number of bridges
dt_max  <- 0.5  # max hours between BBIS nodes
max_retries <- 4  # BBIS refits with fresh bridges if not converged
sim_var <- c(3, 6, 12, 24)  # sampling intervals (h); 3 h = reindeer GPS schedule
oneimpact_lib <- "/cluster/projects/nn11017k/BioDivMapping/R"  # oneimpact on Saga
if (!dir.exists(oneimpact_lib)) oneimpact_lib <- NULL

# iSSF
ssf_n_control <- 10     # random steps per used step
ssf_tol_frac  <- 1 / 6  # resampling tolerance, fraction of the interval
# iSSF simulation (as reindeer_ssf_simulate.R)
ssf_n_ctrl_sim  <- 100  # candidate steps per simulated step
ssf_tol_outside <- 0    # share of candidates allowed outside the map (amt default)

# reindeer covariates ----------------------------------------------------- ####
# the 0.5 km smoothed field used by the reindeer BBIS & Euler fits
covs <- rast(here("case_studies/reindeer/data/smoothed/reindeer_covariates_smooth_0.5km.tif"))
names(covs) <- names(rast(here("case_studies/reindeer/data/reindeer_covariates.tiff")))

# reindeer tracks: simulated animals start at random observed fixes
tracks <- load_reindeer_tracks(covs, lib = oneimpact_lib)

# no confining covariate: the landscape is only 63 x 88 km, so tracks that
# leave it are stopped and the replicate topped up with new animals (see loop)
covlist <- spatRast_to_covlist(covs)

# reindeer movement parameters -------------------------------------------- ####
# BBIS at the native 3 h, M = 200, mean over the leave-one-out folds of the
# first thinning experiment (the 3 h level keeps every fix, so it is unaffected
# by the change to fixed-clock-hour thinning)
fit_3h <- read.csv(here("case_studies/reindeer/results/thinning_betas.csv")) %>%
  filter(method == "bbis", lvl_interval == 3, lvl_M == 200, converged) %>%
  group_by(coef) %>%
  summarise(beta = mean(beta))
speed <- read.csv(here("case_studies/reindeer/results/thinning_diagnostics.csv")) %>%
  filter(method == "bbis", lvl_interval == 3, lvl_M == 200, converged) %>%
  pull(sigma) %>%
  mean()  # gamma2 (km^2 per hour)
beta <- setNames(fit_3h$beta, fit_3h$coef)[names(covlist)]  # in covlist order

# save true values alongside the estimates
write.csv(data.frame(par = c(paste0("beta_", names(beta)), "gammasq"),
                     true = c(beta, speed)),
          file.path(output_path, "true_pars.csv"), row.names = FALSE)

# true iSSF for the SSF simulation ------------------------------------------ ####
# case-study SSF at the native 3 h (raw covariates, as in reindeer_fit.R): mean
# over the leave-one-out folds of the habitat and movement coefs and of each
# animal's tentative step-length and turn-angle distributions
covs_raw <- rast(here("case_studies/reindeer/data/reindeer_covariates.tiff"))
ssf_3h <- collect_checkpoints(here("case_studies/reindeer/fitted_estimates/experiments/thinning_fixed_hour"),
                              pattern = "^fit_ssf_int3_.*\\.rds$") %>%
  Filter(function(r) isTRUE(r$converged), .)
beta_ssf <- colMeans(do.call(rbind, lapply(ssf_3h, function(r) r$beta[names(covs_raw)])))
move_ssf <- colMeans(do.call(rbind, lapply(ssf_3h, `[[`, "move")))
sl_ssf   <- bind_rows(lapply(ssf_3h, `[[`, "sl_distr")) %>%
  group_by(ID) %>%
  summarise(across(c(n_used, shape, scale, ta_kappa, ta_mu), mean))
mix_ssf  <- ssf_sl_mixture(sl_ssf, move_ssf)  # updated kernel per animal
w_ssf    <- ud_from_beta(beta_ssf, covs_raw)  # habitat weight exp(beta . c)
write.csv(data.frame(par = c(paste0("beta_", names(beta_ssf)), names(move_ssf)),
                     true = c(beta_ssf, move_ssf)),
          file.path(output_path, "true_pars_ssf.csv"), row.names = FALSE)
saveRDS(list(beta = beta_ssf, move = move_ssf, sl_distr = sl_ssf, mix = mix_ssf),
        file.path(output_path, "true_ssf.rds"))  # for the true SSF UD (ssf_conv)

# define result data.frame column names
col_names <- c(
  "sim",
  "method",  # (euler/bbis)
  "dt",
  "Tmax",   # total hours tracked (all animals)
  "delta",  # sampling interval (h)
  "n_obs",
  "N",      # approx. nodes per step (delta / dt_max)
  "M",
  "convergence",
  "iterations",
  "time",   # compute time (s)
  paste0("beta_", names(covlist)),
  "gammasq",
  "init"    # bbis: start kept (euler / finer = estimate at the previous interval)
)

# Sim: reindeer landscape, varying delta_t (fixed duration) ---------------- ####
print("reindeer landscape, varying delta_t, fixed duration")
if (mode == "warm") {
  i <- as.integer(args[2])
  if (is.na(i) || i < 1 || i > nrow(warm_list))
    stop(sprintf("warm row must be in 1..%d (got '%s')", nrow(warm_list), args[2]))
  make_path(warm_dir)
  restart <- as.logical(Sys.getenv("BBIS_RESTART", unset = "FALSE"))
  sims    <- warm_list$sim[i]
  deltas  <- warm_list$delta[i]
  # all replicate estimates: the original fit and the warm start (median of the
  # non-stuck BBIS fits at delta)
  est_all <- bind_rows(lapply(list.files(output_path, "^reindeer_landscape_estimates_sim\\d+\\.csv$",
                                         full.names = TRUE), read.csv))
  par_cols <- c(paste0("beta_", names(covlist)), "gammasq")
  bbis_d   <- filter(est_all, method == "bbis", delta == deltas)
  orig_par <- unlist(filter(bbis_d, sim == sims)[, par_cols])
  stuck    <- bbis_d$beta_road_density > -0.3 & bbis_d$beta_resevoirs > -0.3
  init_beta <- apply(bbis_d[!stuck & !bbis_d$sim %in% warm_list$sim[warm_list$delta == deltas],
                            paste0("beta_", names(covlist))], 2, median)
} else {
  sims   <- if (length(args)) as.integer(args[1]) else seq_len(n_sim)
  deltas <- sim_var
}
message(sprintf("Starting %d replicate(s): %s", length(sims), paste(sims, collapse = ", ")))
for (ik in sims) {
  set.seed(123 + ik)
  sim_results <- data.frame()  # refresh result target
  bbis        <- NULL            # BBIS fit at the previous interval (a start value)
  ssf_fits    <- list()          # SSF fits per interval, for the SSF UDs
  n_obs_sim <- round(track_days * 24 / dt) + 1
  min_fix   <- min_days * 24 / 3 + 1  # 3 h fixes of the shortest kept track
  
  # simulate animals until the replicate has n_fix_target 3 h fixes; each starts
  # at a random observed fix (and its clock time) and stops when it leaves the map
  X_full <- data.frame()
  X_fine <- data.frame()  # 10-min copy of the simulated tracks, for plotting
  a <- 0
  while (nrow(X_full) < n_fix_target) {
    start <- tracks[sample(nrow(tracks), 1), c("x", "y", "time")]
    X <- simLMM(dt, speed, covlist, beta, c(start$x, start$y), n_obs_sim, stop_outside = TRUE)
    if (nrow(X) < min_days * 24 / dt) next  # stopped at the edge soon after the start: re-draw
    a <- a + 1
    X <- data.frame(x = X[, 1], y = X[, 2],
                    time = start$time + round((seq_len(nrow(X)) - 1) * dt * 3600),
                    ID = a)
    X_fine <- rbind(X_fine, X[seq(1, nrow(X), 10), ])  # every 10th step
    # reindeer GPS schedule: one fix every 3 h on the clock; the last animal is
    # cut to top the replicate up to n_fix_target fixes, but not below min_fix
    # (a few fixes leave no steps at 24 h), so a replicate can exceed the target
    # by < min_fix fixes (< 1%)
    X_full <- rbind(X_full, head(thin_track(X, 3), max(n_fix_target - nrow(X_full), min_fix)))
  }
  # total hours tracked (all animals)
  Tmax <- sum(tapply(as.numeric(X_full$time), X_full$ID, function(t) diff(range(t)))) / 3600
  message(sprintf("Replicate %d: %d animals, %.0f days tracked", ik, a, Tmax / 24))
  print(nrow(X_full))
  
  for (jk in which(sim_var %in% deltas)) {
    message(sprintf("Fitting replicate %d, delta = %g h", ik, sim_var[jk]))
    # set up simulation parameters
    delta <- sim_var[jk]
    N_sim <- delta / dt_max
    
    # thinning track: fixed clock hours, as for the reindeer
    X_thin <- thin_track(X_full, delta)
    
    # warm-start re-fit of one stuck BBIS fit (same bridges as its first attempt)
    if (mode == "warm") {
      if (nrow(X_thin) != filter(bbis_d, sim == ik)$n_obs) stop("re-simulated track differs from the original")
      init_sigma <- fit_euler(X_thin, covlist)$gamma2
      out_file   <- warm_file(ik, delta)
      if (restart) {
        # continue from the previous warm-start result, which is kept as *_prev.rds
        prev <- readRDS(out_file)
        file.copy(out_file, sub("\\.rds$", "_prev.rds", out_file), overwrite = TRUE)
        init_beta  <- prev$beta
        init_sigma <- prev$sigma
      }
      bbis <- fit_langevin_bbis_retry(X_thin, covlist, M = M, dt_max = dt_max,
                                      dt_units = "hours", seed = 1000 * ik + delta,
                                      ncores = ncores, init_sigma = init_sigma,
                                      init_beta = unname(init_beta), max_retries = 0,
                                      diagnostics = FALSE, eval_par = orig_par)
      if (is.null(bbis$fit)) stop("BBIS warm-start fit failed")
      res <- list(sim = ik, delta = delta, init_beta = init_beta, orig_par = orig_par,
                  loglik_orig = bbis$fit$loglik_eval,
                  beta = bbis$fit$beta, sigma = bbis$fit$sigma, loglik = bbis$fit$loglik,
                  convergence = bbis$fit$convergence, iterations = as.numeric(bbis$fit$counts[1]),
                  time_secs = bbis$wall_secs, restart = restart)
      saveRDS(res, out_file)
      print(round(rbind(original = c(orig_par, loglik = res$loglik_orig),
                        warm     = c(res$beta, res$sigma, loglik = res$loglik)), 3))
      message(sprintf("loglik warm - original = %.2f (> 0: original stopped at a worse optimum); convergence %d",
                      res$loglik - res$loglik_orig, res$convergence))
      next
    }
    
    # step duration = the thinned interval 
    # estimate with ssf
    ssf <- fit_ssf(X_thin, covs, resample_rate = delta,
                   tolerance = delta * ssf_tol_frac,
                   n_control = ssf_n_control, seed = ik)
    ssf_fits[[as.character(delta)]] <- ssf[c("beta", "move", "sl_distr", "loglik", "n_steps")]
    sim_results <- data.frame(ik, "ssf",   # sim & method
                              dt, Tmax,  # sim conditions
                              delta, nrow(X_thin), NA, NA,   # fit conditions
                              ssf$convergence, NA,     # convergence, iterations
                              ssf$time_secs,  # compute time
                              matrix(c(ssf$beta, NA), nrow = 1), NA) %>%
      setNames(col_names) %>%
      rbind(sim_results, .)
    
    # estimate with euler
    euler <- fit_euler(X_thin, covlist)
    ## extract & store euler outputs
    sim_results <- data.frame(ik, "euler",   # sim & method
                              dt, Tmax,  # sim conditions
                              delta, nrow(X_thin), NA, NA,   # fit conditions
                              1, NA,     # convergence, iterations
                              euler$time_secs,  # compute time
                              matrix(c(euler$beta, euler$gamma2), nrow = 1), NA) %>%
      setNames(col_names) %>%
      rbind(sim_results, .)
    
    # estimate with bbis (Euler gamma2 seeds init_sigma, as in reindeer_fit.R).
    # The DGE likelihood is not convex and a start at beta = 0 can stop at a poor
    # local optimum (road and reservoirs near 0), so start at the Euler betas and
    # at the previous interval's BBIS betas, and keep the higher log-likelihood
    starts <- list(euler = unname(euler$beta))
    if (!is.null(bbis$fit)) starts$finer <- unname(bbis$fit$beta)
    bbis <- fit_langevin_bbis_retry(X_thin, covlist, M = M, dt_max = dt_max,
                                    dt_units = "hours", seed = 1000 * ik + delta,
                                    ncores = ncores, init_sigma = euler$gamma2,
                                    init_beta = starts,
                                    max_retries = max_retries, diagnostics = FALSE)
    
    ## extract & store bbis outputs
    sim_results <- data.frame(ik, "bbis",   # sim, method
                              dt, Tmax,  # sim conditions
                              delta, nrow(X_thin), N_sim, M,  # fit conditions
                              bbis$fit$convergence,  # convergence
                              as.numeric((bbis$fit$counts)[1]),  # iterations
                              as.numeric(bbis$fit$time, units = "secs"),  # compute time
                              matrix(bbis$fit$par, nrow = 1),   # estimates
                              bbis$start) %>%                   # start kept
      setNames(col_names) %>%
      rbind(sim_results, .)
  }
  if (mode != "fit") next
  write.csv(sim_results, file = sim_file(ik), row.names = FALSE)
  saveRDS(ssf_fits, ssf_fit_file(ik, "landscape"))
  
  # SSF simulation: true iSSF at 3 h steps, fitted with the SSF ----------- ####
  # animals as above: start at a random observed fix, stop when a candidate step
  # falls outside the map (ssf_tol_outside), top up to n_fix_target 3 h fixes
  X_ssf <- data.frame()
  a <- 0
  while (nrow(X_ssf) < n_fix_target) {
    start <- tracks[sample(nrow(tracks), 1), c("x", "y", "time")]
    s <- ssf_simulate_ud(w_ssf, mix_ssf, n_tracks = 1, n_steps = track_days * 24 / 3,
                         burn_in = 0, n_ctrl = ssf_n_ctrl_sim, thin = track_days * 24 / 3,
                         # start in the cell of the observed fix
                         start = rasterize(vect(as.matrix(start[, c("x", "y")]), crs = crs(covs_raw)),
                                           covs_raw),
                         keep_tracks = 1, tol_outside = ssf_tol_outside)
    X <- filter(attr(s, "tracks"), !is.na(x))
    if (nrow(X) < min_fix) next  # stopped at the edge soon after the start: re-draw
    a <- a + 1
    # 3 h steps on the clock, from the start time rounded to the 3 h schedule
    X <- data.frame(x = X$x, y = X$y,
                    time = lubridate::round_date(start$time, "3 hours") + X$step * 3 * 3600,
                    ID = a)
    X_ssf <- rbind(X_ssf, head(thin_track(X, 3), max(n_fix_target - nrow(X_ssf), min_fix)))  # as above
  }
  Tmax_ssf <- sum(tapply(as.numeric(X_ssf$time), X_ssf$ID, function(t) diff(range(t)))) / 3600
  message(sprintf("Replicate %d, SSF simulation: %d animals, %.0f days tracked", ik, a, Tmax_ssf / 24))
  
  ssf_results <- data.frame()
  ssf_fits    <- list()
  for (delta in sim_var) {
    message(sprintf("Fitting SSF simulation, replicate %d, delta = %g h", ik, delta))
    X_thin <- thin_track(X_ssf, delta)
    ssf <- fit_ssf(X_thin, covs_raw, resample_rate = delta,
                   tolerance = delta * ssf_tol_frac,
                   n_control = ssf_n_control, seed = ik)
    ssf_fits[[as.character(delta)]] <- ssf[c("beta", "move", "sl_distr", "loglik", "n_steps")]
    ssf_results <- data.frame(ik, "ssf",   # sim & method
                              3, Tmax_ssf,  # sim conditions (dt = 3 h simulation step)
                              delta, nrow(X_thin), NA, NA,   # fit conditions
                              ssf$convergence, NA,     # convergence, iterations
                              ssf$time_secs,  # compute time
                              matrix(c(ssf$beta[names(covlist)], NA), nrow = 1), NA) %>%
      setNames(col_names) %>%
      rbind(ssf_results, .)
  }
  write.csv(ssf_results, file = ssf_sim_file(ik), row.names = FALSE)
  saveRDS(ssf_fits, ssf_fit_file(ik, "ssf"))
}
message(sprintf("Finished %d replicate(s): %s", length(sims), paste(sims, collapse = ", ")))

# stop here on the server --------------------------------------------------- ####
# everything below is local exploration (plots need the local session)
if (Sys.info()[["sysname"]] == "Linux") quit(save = "no")

# check: simulated tracks over a covariate -------------------------------- ####
# plots the animals of the last replicate simulated in the loop above
library(ggplot2)
ids     <- c(1:4)          # simulated animals to plot (1..n_animals)
cov     <- "mountain_veg"   # covariate drawn under the tracks
id_cols <- c(`1` = "white", `2` = "#E41A1C", `3` = "#FF7F00", `4` = "#F781BF")  # colour per animal

# selected animals at each sampling schedule
X_sel <- X_full[X_full$ID %in% ids, ]
tracks_plot <- bind_rows(
  mutate(X_fine[X_fine$ID %in% ids, ], schedule = "simulated (10 min)"),
  mutate(thin_track(X_sel, 3),  schedule = "3 h"),
  mutate(thin_track(X_sel, 12), schedule = "12 h"),
  mutate(thin_track(X_sel, 24), schedule = "24 h")) %>%
  mutate(schedule = factor(schedule, c("simulated (10 min)", "3 h", "12 h", "24 h")),
         ID = factor(ID))

# fixes per animal at each schedule, for the subtitle
n_fix <- table(droplevels(tracks_plot$schedule[tracks_plot$schedule != "simulated (10 min)"])) /
  length(ids)

# covariate cropped to the tracks (+ 3 km), as a data.frame for ggplot
bb     <- ext(range(tracks_plot$x) + c(-3, 3), range(tracks_plot$y) + c(-3, 3))
cov_df <- as.data.frame(crop(covs[[cov]], bb), xy = TRUE) %>%
  setNames(c("x", "y", "value"))

ggplot(tracks_plot, aes(x, y, colour = ID, group = ID)) +
  # covariate, greyscale so the tracks stand out
  geom_raster(data = cov_df, aes(x, y, fill = value), inherit.aes = FALSE) +
  # scale_fill_gradient(low = "black", high = "grey90", name = cov) +
  # tracks: path for all, points for the sampled fixes only
  geom_path(linewidth = 0.2, alpha = 0.8) +
  geom_point(data = filter(tracks_plot, schedule != "simulated (10 min)"), size = 0.4) +
  # start locations
  geom_point(data = slice(group_by(tracks_plot, schedule, ID), 1), shape = 17, size = 2) +
  scale_colour_manual(values = id_cols, name = "simulated ID") +
  facet_wrap(~ schedule, nrow = 1) +
  coord_equal(expand = FALSE) +
  labs(x = "Easting (km)", y = "Northing (km)",
       subtitle = sprintf("replicate %d, tracks of up to %g days; fixes per animal: %s", ik, track_days,
                          paste(names(n_fix), round(n_fix), sep = " = ", collapse = ", "))) +
  theme_bw()

# import simulation outputs ----------------------------------------------- ####
# estimates of all replicates (fitted on the server): one row per
# sim x method x sampling interval; run from here after the setup blocks
load_lib(ggplot2, tidyr)
est <- list.files(output_path, pattern = "^reindeer_landscape_estimates_sim\\d+\\.csv$",
                  full.names = TRUE) %>%
  lapply(read.csv) %>%
  bind_rows() %>%
  # optim code 0 = converged (bbis); euler is closed form, stored as 1
  mutate(converged = method == "euler" | convergence == 0)
true_pars <- read.csv(file.path(output_path, "true_pars.csv"))
# closure to keep output file names consistent: out("estimates.png") etc.
out <- function(suffix) file.path(output_path, paste0("reindeer_landscape_", suffix))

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

# reindeer comparison --------------------------------------------------------- ####
# the same change from 3 h in the real data (BBIS): the fixed-hour thinning run
# if it has been summarised, else the first thinning run (M = 200; its 6-24 h
# levels used the old rolling thinning, ~21 h at "24 h")
rd_file <- here("case_studies/reindeer/results/thinning_fixed_hour_beta_summary.csv")
rd <- if (file.exists(rd_file)) {
  read.csv(rd_file) %>%
    filter(method == "bbis")
} else {
  read.csv(here("case_studies/reindeer/results/thinning_beta_summary.csv")) %>%
    filter(method == "bbis", lvl_M == 200) %>%
    rename(interval = lvl_interval)
}
rd_shift <- rd %>%
  group_by(coef) %>%
  mutate(d_3h = mean - mean[interval == min(interval)]) %>%
  ungroup() %>%
  filter(interval != min(interval)) %>%
  select(par = coef, delta = interval, d_3h)

# estimates vs sampling interval ------------------------------------------ ####
# every replicate as a point, mean as a line; dashed = true value
dodge    <- 0.4
meth_col <- viridis::viridis(length(unique(est$method)),
                             end = 0.9, direction = -1) %>% 
  setNames(unique(est$method))
x_labs   <- paste(sim_var, "h")

p_est <- est_long %>% 
  filter(converged, par %!in% c("dist2_centre", "gammasq")) %>% 
  ggplot(aes(factor(delta, sim_var, x_labs), estimate, colour = method, fill = method)) +
  # truth
  geom_hline(aes(yintercept = true), linetype = "dashed", colour = "grey30") +
  geom_hline(aes(yintercept = 0),  colour = "black") +
  # replicates and their mean
  # geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = dodge),
  #            size = 0.6, alpha = 0.4) +
  # stat_summary(aes(group = method), fun = mean, geom = "line",
  #              position = position_dodge(width = dodge)) +
  # stat_summary(fun = mean, geom = "point", size = 1.8,
  #              position = position_dodge(width = dodge)) +
  # stat_summary(fun.data = mean_sdl, fun.args = list(mult = 2/sqrt(n_sim)),
  #              geom = "errorbar", width = 0.1, 
  #              position = position_dodge(width = dodge)) +
  geom_boxplot(outlier.size = 0.6, alpha = 0.4, position = position_dodge(width = 0.8)) +
  scale_colour_manual(values = meth_col) +  scale_fill_manual(values = meth_col) +
  facet_wrap(~ par, scales = "free_y") +
  labs(x = "sampling interval", y = "estimate",
       title = "Simulated reindeer: estimates vs sampling interval",
       subtitle = sprintf("%d replicates x %d 3 h fixes; dashed = true value",
                          n_distinct(est$sim), n_fix_target)) +
  theme_bw()
p_est
ggsave(out("estimates.png"), p_est, width = 11, height = 8)

# change from 3 h, simulation vs reindeer --------------------------------- ####
hab <- setdiff(sub("^beta_", "", grep("^beta_", true_pars$par, value = TRUE)), "dist2_centre")
# change from 3 h within each replicate: the same simulated tracks are thinned,
# so pairing removes the between-replicate noise (the question is the drift)
est_shift <- est_long %>%
  filter(converged) %>%
  group_by(sim, method, par) %>%
  mutate(d_3h = estimate - estimate[delta == min(sim_var)][1]) %>%
  ungroup() %>%
  filter(delta != min(sim_var))
shift_sm <- est_shift %>%
  group_by(method, delta, par) %>%
  summarise(mean_d = mean(d_3h, na.rm = TRUE), se_d = sd(d_3h, na.rm = TRUE) / sqrt(sum(!is.na(d_3h))),
            .groups = "drop") %>%
  mutate(z = mean_d / se_d)
write.csv(shift_sm,  out("shift_from_3h.csv"),    row.names = FALSE)

# mean paired change +/- 2 SE over replicates; black diamonds = real reindeer (BBIS)
p_shift <- ggplot(filter(shift_sm, par %in% hab),
                  aes(factor(delta, sim_var, x_labs), mean_d, colour = method)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_pointrange(aes(ymin = mean_d - 2 * se_d, ymax = mean_d + 2 * se_d),
                  position = position_dodge(width = dodge), size = 0.3) +
  # reindeer
  geom_point(data = filter(rd_shift, par %in% hab),
             aes(factor(delta, sim_var, x_labs), d_3h), inherit.aes = FALSE,
             shape = 18, size = 3) +
  scale_colour_manual(values = meth_col) +
  facet_wrap(~ par, scales = "free_y") +
  labs(x = "sampling interval", y = "change in beta from 3 h",
       title = "Drift with sampling interval: correctly specified simulation vs reindeer",
       subtitle = "simulation: mean paired change +/- 2 SE; diamonds: reindeer BBIS") +
  theme_bw()
p_shift
ggsave(out("shift_from_3h.png"), p_shift, width = 11, height = 8)

# whole-vector rotation from 3 h ------------------------------------------ ####
# mean +/- SE over replicates, and bias relative to the truth
est_sm <- est_long %>%
  filter(converged) %>%
  group_by(method, delta, par, true) %>%
  summarise(mean = mean(estimate), sd = sd(estimate), n = n(), .groups = "drop") %>%
  mutate(se = sd / sqrt(n),
         bias = mean - true,
         bias_z = bias / se)   # |z| > 2: bias distinguishable from MC noise
write.csv(est_sm,    out("estimate_summary.csv"), row.names = FALSE)

# whole-vector shift of the habitat betas from 3 h (L2 and angle), per replicate;
# dist2_centre is left out, so this compares directly with the reindeer
vec_shift <- est_long %>%
  filter(converged, par %in% hab) %>%
  select(sim, method, delta, par, estimate) %>%
  group_by(sim, method, par) %>%
  mutate(ref = estimate[delta == min(sim_var)][1]) %>%
  group_by(sim, method, delta) %>%
  summarise(L2 = sqrt(sum((estimate - ref)^2)),
            angle_deg = acos(pmin(1, sum(estimate * ref) /
                                    sqrt(sum(estimate^2) * sum(ref^2)))) * 180 / pi,
            .groups = "drop") %>%
  filter(delta != min(sim_var))
write.csv(vec_shift, out("vector_shift.csv"),     row.names = FALSE)

# the same rotation for the replicate-MEAN betas: per-replicate angles carry the
# estimation noise of ~1/10 of the reindeer data, so this is the fair comparison
mean_rot <- est_sm %>%
  filter(par %in% hab) %>%
  group_by(method, par) %>%
  mutate(ref = mean[delta == min(sim_var)]) %>%
  group_by(method, delta) %>%
  summarise(angle_deg = acos(pmin(1, sum(mean * ref) / sqrt(sum(mean^2) * sum(ref^2)))) * 180 / pi,
            .groups = "drop") %>%
  filter(delta != min(sim_var))
write.csv(mean_rot,  out("mean_rotation.csv"),    row.names = FALSE)

# boxes: per-replicate rotation (includes estimation noise); coloured line: rotation
# of the replicate-mean betas; black line: reindeer rotation (BBIS)
rd_angle <- rd %>%
  filter(coef %in% hab) %>%
  group_by(coef) %>%
  mutate(ref = mean[interval == min(interval)]) %>%
  group_by(delta = interval) %>%
  summarise(angle_deg = acos(pmin(1, sum(mean * ref) / sqrt(sum(mean^2) * sum(ref^2)))) * 180 / pi) %>%
  filter(delta != min(delta))

p_angle <- ggplot(vec_shift, aes(factor(delta, sim_var, x_labs), angle_deg, fill = method)) +
  geom_boxplot(outlier.size = 0.6, alpha = 0.5, position = position_dodge(width = 0.8)) +
  # simulation, replicate-mean betas
  geom_line(data = mean_rot, aes(factor(delta, sim_var, x_labs), angle_deg,
                                 colour = method, group = method),
            inherit.aes = FALSE, position = position_dodge(width = 0.8)) +
  geom_point(data = mean_rot, aes(factor(delta, sim_var, x_labs), angle_deg, colour = method),
             inherit.aes = FALSE, size = 2, position = position_dodge(width = 0.8)) +
  scale_colour_manual(values = meth_col, guide = "none") +
  # reindeer
  geom_line(data = rd_angle, aes(factor(delta, sim_var, x_labs), angle_deg, group = 1),
            inherit.aes = FALSE) +
  geom_point(data = rd_angle, aes(factor(delta, sim_var, x_labs), angle_deg),
             inherit.aes = FALSE, shape = 18, size = 3) +
  scale_fill_manual(values = meth_col) +
  labs(x = "sampling interval", y = "angle between habitat-beta vectors and 3 h (deg)",
       title = "Rotation of the habitat-selection vector with thinning",
       subtitle = "boxes: replicates; coloured: replicate-mean betas; black: reindeer BBIS") +
  theme_bw()
p_angle
ggsave(out("vector_rotation.png"), p_angle, width = 7, height = 5)
