# reindeer case study: warm-start check of BBIS (DGE) fits stuck at a worse optimum
# Stuck fits have road_density and resevoirs both ~ -0.1 (> -0.3) while the other
# coefficients are normal; the other fits of the same interval have ~ -0.8. Every
# one reported convergence 0. Each listed fit is re-fitted with the same training
# data and seed (same bridges, so the log-likelihoods are comparable), starting
# the betas at the median estimate of the non-stuck fits of the same interval
# instead of 0. Higher loglik -> the original fit stopped at a worse optimum.
# No retries: a retry draws fresh bridges and breaks the comparison.
# BBIS_RESTART=TRUE: start instead from the previous warm-start result (same
# bridges), for a warm start that ended without converging (e.g. code 52).
#
# Fits to check: reindeer_bbis_check_list.csv (label, interval, anchor_h, fold),
# one row per array task. The 3 h folds 33610 / 33611 were done on 2026-11-23.
#
# Usage (repo root):
#   Rscript case_studies/reindeer/reindeer_bbis_check.R n       # number of listed fits
#   Rscript case_studies/reindeer/reindeer_bbis_check.R <i>     # re-fit row i (Saga, 10 cores)
#   Rscript case_studies/reindeer/reindeer_bbis_check.R swap    # local, after download:
#     replace each checkpoint whose warm start converged with a higher loglik
#     (original moved to <fits_dir>_superseded/, betas kept as beta_prev; its cached
#     scores moved to scores/_superseded_bbis_warmstart/); then re-run
#     reindeer_summarise.R and reindeer_case_study_plots.R
#   sbatch --array=1-28 bash/reindeer_bbis_check.sh
#   BBIS_RESTART=TRUE sbatch --array=<i> bash/reindeer_bbis_check.sh   # restart row i
# setup workspace --------------------------------------------------------- ####
library(here)
source(here("functions/utility_functions.R"))
sourceDir(here("functions"))                             # thin_track(), fit_langevin_bbis_retry()
source(here("case_studies/reindeer/R/reindeer_data.R"))  # load_reindeer_tracks()
load_lib(mvnfast, parallel, Rcpp,  # BBIS likelihood
         terra, dplyr, lubridate)  # data

# settings (as in reindeer_fit.R) ----------------------------------------- ####
exp_name  <- "thinning_fixed_hour"
fits_dir  <- here("case_studies/reindeer/fitted_estimates/experiments", exp_name)
out_dir   <- paste0(fits_dir, "_bbis_check")
old_dir   <- paste0(fits_dir, "_superseded")  # originals of replaced checkpoints
score_dir <- file.path(fits_dir, "scores")     # UD scores cached by reindeer_summarise.R
old_scores <- file.path(score_dir, "_superseded_bbis_warmstart")  # scores of replaced fits
check_list <- read.csv(here("case_studies/reindeer/reindeer_bbis_check_list.csv"))
M         <- 200
dt_max    <- 0.5
ncores    <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "10"))
restart   <- as.logical(Sys.getenv("BBIS_RESTART", unset = "FALSE"))
oneimpact_lib <- "/cluster/projects/nn11017k/BioDivMapping/R"  # oneimpact on Saga
if (!dir.exists(oneimpact_lib)) oneimpact_lib <- NULL
make_path(out_dir)

# result file of one listed fit
out_path <- function(label) file.path(out_dir, sprintf("warmstart_%s.rds", label))

#' Is a fit stuck at the near-zero barrier optimum?
#' @param beta named betas
#' @return logical
is_stuck <- function(beta) unname(beta["road_density"] > -0.3 & beta["resevoirs"] > -0.3)

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: reindeer_bbis_check.R <n | i | swap>")
if (args[1] == "n") {
  cat(nrow(check_list), "\n")
  quit(save = "no")
}

# swap improved fits into the checkpoints (local) ------------------------ ####
if (args[1] == "swap") {
  make_path(old_dir); make_path(old_scores)
  swap <- bind_rows(lapply(check_list$label, function(label) {
    if (!file.exists(out_path(label))) return(data.frame(label = label, status = "no result"))
    res  <- readRDS(out_path(label))
    fp   <- checkpoint_path(fits_dir, label)
    orig <- readRDS(fp)
    gain <- res$loglik - res$orig_loglik
    status <- if (!isTRUE(all.equal(orig$beta, res$orig_beta))) "already replaced"
      else if (res$convergence != 0) "not converged"
      else if (!(gain > 0)) "no gain" else "replaced"
    if (status == "replaced") {
      old_fp <- file.path(old_dir, basename(fp))
      if (!file.exists(old_fp)) file.copy(fp, old_fp)
      orig[c("beta", "sigma", "loglik", "convergence", "converged", "time_secs", "ess")] <-
        list(res$beta[names(orig$beta)], res$sigma, res$loglik, res$convergence, TRUE,
             res$time_secs, res$ess)
      orig$beta_prev <- res$orig_beta
      orig$note <- sprintf("warm start (reindeer_bbis_check.R, %s): loglik gain %.1f", Sys.Date(), gain)
      write_checkpoint(orig, fits_dir, label)
      # move the cached scores of the replaced fit aside, so summarise re-scores it
      cached <- file.path(score_dir, c(paste0(label, c(".rds", "_UDCor.rds")),
                                       sprintf("ud_shift_bbis_fold%s.rds", orig$fold)))
      cached <- cached[file.exists(cached)]
      file.rename(cached, file.path(old_scores, basename(cached)))
    }
    data.frame(label = label, status = status, loglik_gain = gain,
               road_density = res$beta[["road_density"]], resevoirs = res$beta[["resevoirs"]])
  }))
  print(swap, digits = 3)
  quit(save = "no")
}

# fit to check ------------------------------------------------------------ ####
i <- as.integer(args[1])
if (is.na(i) || i < 1 || i > nrow(check_list))
  stop(sprintf("row must be in 1..%d (got '%s')", nrow(check_list), args[1]))
row <- check_list[i, ]

# load data --------------------------------------------------------------- ####
covs_raw    <- rast(here("case_studies/reindeer/data/reindeer_covariates.tiff"))
covs_smooth <- rast(here("case_studies/reindeer/data/smoothed/reindeer_covariates_smooth_0.5km.tif")) |>
  setNames(names(covs_raw))
tracks <- load_reindeer_tracks(covs_raw, lib = oneimpact_lib)

# original fit, its Euler (init_sigma) and the warm start: median betas of the
# non-stuck BBIS fits of the same interval
orig <- readRDS(checkpoint_path(fits_dir, row$label))
eul  <- readRDS(checkpoint_path(fits_dir, sub("^bbis", "euler", row$label)))
others <- collect_checkpoints(fits_dir, pattern = sprintf("^fit_bbis_int%g_.*\\.rds$", row$interval))
others <- Filter(function(r) !r$label %in% check_list$label && !is_stuck(r$beta), others)
init_beta  <- apply(do.call(rbind, lapply(others, function(r) r$beta[names(covs_raw)])), 2, median)
init_sigma <- eul$sigma
out_file <- out_path(row$label)
if (restart) {
  # continue from the previous warm-start result, which is kept as *_prev.rds
  prev <- readRDS(out_file)
  file.copy(out_file, sub("\\.rds$", "_prev.rds", out_file), overwrite = TRUE)
  init_beta  <- prev$beta[names(covs_raw)]
  init_sigma <- prev$sigma
}

# re-fit ------------------------------------------------------------------ ####
train <- thin_track(tracks[tracks$ID != row$fold, ], row$interval, row$anchor_h)
if (nrow(train) != orig$n_train)
  stop(sprintf("%s: %d training fixes, checkpoint has %d", row$label, nrow(train), orig$n_train))
message(sprintf("%s: %d fixes, seed %d, %d cores, warm start from %d fits",
                row$label, nrow(train), orig$seed, ncores, length(others)))
r <- fit_langevin_bbis_retry(train, covs_smooth, M = M, dt_max = dt_max, dt_units = "hours",
                             seed = orig$seed, ncores = ncores, init_sigma = init_sigma,
                             init_beta = init_beta, max_retries = 0, diagnostics = TRUE)
if (is.null(r$fit)) stop("BBIS warm-start fit failed")

# compare and save -------------------------------------------------------- ####
res <- list(label = row$label, fold = row$fold, seed = orig$seed, init_beta = init_beta,
            orig_beta = orig$beta, orig_sigma = orig$sigma, orig_loglik = orig$loglik,
            beta = r$fit$beta, sigma = r$fit$sigma, loglik = r$fit$loglik,
            convergence = r$fit$convergence, time_secs = r$wall_secs,
            ess = ess_summary(r$fit$diagnostics), restart = restart)
saveRDS(res, out_file)
print(round(rbind(original = c(orig$beta[names(covs_raw)], loglik = orig$loglik),
                  warm     = c(r$fit$beta[names(covs_raw)], loglik = r$fit$loglik),
                  init     = c(init_beta, loglik = NA)), 3))
message(sprintf("loglik warm - original = %.2f (> 0: original stopped at a worse optimum); convergence %d",
                r$fit$loglik - orig$loglik, r$fit$convergence))
