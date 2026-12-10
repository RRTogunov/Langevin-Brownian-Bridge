# reindeer case study: simulated SSF utilisation distributions (ssf_sim)
# For each SSF fit, simulate the fitted iSSF (habitat at the step end, updated
# gamma step length and von Mises turn angle; ssf_simulate_ud()) and save its
# occupancy UD, scored in reindeer_summarise.R as the pseudo-method "ssf_sim".
# This is the steady state of the fitted model itself (Signer et al. 2017), incl.
# the turn-angle term that the Barnett & Moorcroft steady state (ssf_conv) leaves
# out. Runs without the turn angle (use_ta = FALSE, "_nota") check the simulation
# against ssf_conv, which is exact in that case.
#
# Run as K parallel R processes; worker k takes every K-th job (in priority order):
#   Rscript case_studies/reindeer/reindeer_ssf_simulate.R <k> <K>
# Jobs already on disk are skipped, so re-running resumes.
# setup workspace --------------------------------------------------------- ####
library(here)
source(here("functions/utility_functions.R"))
sourceDir(here("functions"))                 # ssf_sl_mixture(), ssf_simulate_ud(), ud_from_beta()
sourceDir(here("case_studies/reindeer/R"))   # ssf_kernel(), potential_GPU()
load_lib(terra, dplyr, lubridate)

# settings ---------------------------------------------------------------- ####
exp_name  <- "thinning_fixed_hour"         # as in reindeer_fit.R
fits_dir  <- here("case_studies/reindeer/fitted_estimates/experiments", exp_name)
sim_dir   <- file.path(fits_dir, "ssf_sim")  # one <label>.tif per fit
n_tracks  <- 1000                          # tracks simulated together (vectorised)
n_ctrl    <- 100                           # candidate steps per step
thin      <- 5                             # record occupancy every thin steps
burn_frac <- 0.25                          # share of steps dropped as burn-in
# steps per track by interval (h): more for shorter steps (similar mixing in km);
# runs start at the no-turn-angle steady state, so they only need to equilibrate
# locally (laptop, ~0.1 s per step for 1000 tracks: 3 h ~20 min, 24 h ~5 min per fit)
n_steps   <- c(`3` = 12000, `6` = 8000, `12` = 5000, `24` = 3000)
nota_folds <- 2                            # no-turn-angle check runs: first folds, earliest anchor
ex_fold   <- 33580                         # example tracks: fold (withheld animal) ...
ex_days   <- 60                            # ... days simulated per track ...
ex_n      <- 3                             # ... and tracks per interval
device    <- "cpu"
make_path(sim_dir)

# worker k of K (command line, else env, else 1 of 1)
args <- commandArgs(trailingOnly = TRUE)
k <- as.integer(if (length(args) >= 1) args[1] else Sys.getenv("SIM_WORKER", "1"))
K <- as.integer(if (length(args) >= 2) args[2] else Sys.getenv("SIM_WORKERS", "1"))

# load data --------------------------------------------------------------- ####
covs_raw <- rast(here("case_studies/reindeer/data/reindeer_covariates.tiff"))
recs <- collect_checkpoints(fits_dir, pattern = "^fit_ssf_.*\\.rds$")
recs <- Filter(function(r) isTRUE(r$converged) && !is.null(r$sl_distr$ta_kappa), recs)
names(recs) <- vapply(recs, `[[`, "", "label")
if (!length(recs)) stop("no SSF checkpoints with ta_kappa: re-fit with FIT_METHODS=ssf BBIS_OVERWRITE=TRUE")

# jobs in priority order: earliest anchor of each interval x fold first, then the
# no-turn-angle checks, then the other anchors
jobs <- bind_rows(lapply(recs, function(r) {
  data.frame(label = r$label, interval = r$interval, fold = r$fold,
             anchor_h = if (is.null(r$anchor_h)) -1 else r$anchor_h)  # legacy fits first
})) %>%
  group_by(interval, fold) %>%
  mutate(first = anchor_h == min(anchor_h)) %>%
  ungroup()
nota <- jobs %>%
  filter(first, fold %in% head(sort(unique(fold)), nota_folds)) %>%
  mutate(use_ta = FALSE, priority = 2)
jobs <- bind_rows(mutate(jobs, use_ta = TRUE, priority = ifelse(first, 1, 3)), nota) %>%
  arrange(priority, interval, fold, anchor_h) %>%
  mutate(file = file.path(sim_dir, paste0(label, ifelse(use_ta, "", "_nota"), ".tif")))
message(sprintf("worker %d of %d: %d jobs in total, %d on disk", k, K, nrow(jobs),
                sum(file.exists(jobs$file))))

# simulate ---------------------------------------------------------------- ####
for (i in seq(k, nrow(jobs), by = K)) {
  if (file.exists(jobs$file[i])) next
  r   <- recs[[jobs$label[i]]]
  mix <- ssf_sl_mixture(r$sl_distr, r$move)
  w   <- ud_from_beta(r$beta, covs_raw)
  # start from the no-turn-angle steady state (ssf_conv) to shorten the burn-in;
  # half1 vs half2 of the recorded steps checks convergence
  kern  <- ssf_kernel(mix, yres(covs_raw), xres(covs_raw),
                      max_krad = dim(covs_raw)[1:2] - 1, device = device)
  start <- ud_from_beta(r$beta, covs_raw, kernel = kern, device = device)
  ns  <- n_steps[[as.character(r$interval)]]
  t0  <- Sys.time()
  s <- ssf_simulate_ud(w, mix, n_tracks = n_tracks, n_steps = ns,
                       burn_in = round(burn_frac * ns), n_ctrl = n_ctrl,
                       use_ta = jobs$use_ta[i], start = start, thin = thin, seed = r$seed)
  # write atomically (tmp + rename), so a stopped run never leaves a partial file
  tmp <- sub("\\.tif$", sprintf("_tmp%d.tif", Sys.getpid()), jobs$file[i])
  writeRaster(s, tmp, overwrite = TRUE, gdal = "COMPRESS=DEFLATE")
  file.rename(tmp, jobs$file[i])
  message(sprintf("%s  %s%s: %d steps, %.1f min, TV(half1, half2) = %.3f",
                  format(Sys.time(), "%H:%M"), jobs$label[i], ifelse(jobs$use_ta[i], "", " (no ta)"),
                  ns, as.numeric(difftime(Sys.time(), t0, units = "mins")),
                  0.5 * global(abs(s$half1 - s$half2), "sum", na.rm = TRUE)[[1]]))
}
message("worker ", k, " done")

# example tracks ---------------------------------------------------------- ####
# a few simulated tracks per interval (3 h, 24 h) for one fold, ex_days each, all
# starting at the withheld animal's first fix, plus that animal's observed track
# thinned the same way (plotted in reindeer_case_study_plots.R)
ex_file <- here("case_studies/reindeer/results", paste0(exp_name, "_ssf_sim_example_tracks.csv"))
if (k == 1 && !file.exists(ex_file)) {
  obs <- load_reindeer_tracks(covs_raw) %>%
    filter(ID == ex_fold, time <= min(time) + ex_days * 86400)
  # start raster: 1 at the first fix, NA elsewhere
  start <- rasterize(vect(obs[1, ], geom = c("x", "y"), crs = crs(covs_raw)), covs_raw)
  ex <- bind_rows(lapply(c(3, 24), function(int) {
    rs <- Filter(function(r) r$interval == int && r$fold == ex_fold, recs)
    r  <- rs[[which.min(vapply(rs, function(q) if (is.null(q$anchor_h)) -1 else q$anchor_h, 0))]]
    s  <- ssf_simulate_ud(ud_from_beta(r$beta, covs_raw), ssf_sl_mixture(r$sl_distr, r$move),
                          n_tracks = ex_n, n_steps = ex_days * 24 / int, burn_in = 0,
                          n_ctrl = n_ctrl, start = start, seed = r$seed, keep_tracks = ex_n)
    bind_rows(mutate(attr(s, "tracks"), interval = int, source = "simulated"),
              # observed track at the same interval (fixes on the hour grid)
              obs %>%
                filter(hour(time) %% int == 0) %>%
                transmute(track = 0, step = row_number() - 1, x, y, animal = ex_fold,
                          interval = int, source = "observed"))
  }))
  write.csv(ex, ex_file, row.names = FALSE)
  message("example tracks written: ", ex_file)
}
