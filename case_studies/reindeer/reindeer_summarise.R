# Reindeer case study - thinning experiment: summarise 
# load fits from reindeer_fit.R, score UDs, average over clock phases, summarise, write csvs
# Betas and scores are first averaged over the clock phases in each leave-one-out 
# CV fold, then summarised over the folds:
#   * betas: jackknife SE (folds share all but one animal, so their sd
#     understates the uncertainty; see jack_se())
#   * scores: SE over withheld animals (each fold scores a different animal),
#     and paired differences from BBIS (removes how predictable each animal is)
# Each SSF fit gives two UDs: "ssf" (naive, exp(beta . c)) and the pseudo-method
# "ssf_conv" (Barnett & Moorcroft 2008 steady state with the fitted step kernel)

# setup workspace --------------------------------------------------------- ####
library(here)
# load custom functions
source(here("functions/utility_functions.R"))
sourceDir(here("functions"))                             # ud_from_beta(), eval_ud(), jack_se(), ...
source(here("case_studies/reindeer/R/reindeer_data.R"))  # load_reindeer_tracks()
source(here("case_studies/reindeer/R/kernelSmoothing.R"))  # potential_GPU(), ssf_kernel()
# Load necessary packages
load_lib(terra, dplyr, tidyr, lubridate,  # data
         ggplot2)                         # visualisation

# settings ---------------------------------------------------------------- ####
exp_name       <- "thinning_fixed_hour"   # as in reindeer_fit.R
fits_dir       <- here("case_studies/reindeer/fitted_estimates/experiments", exp_name)
score_dir      <- file.path(fits_dir, "scores")  # UD scores cached here between runs
results_dir    <- here("case_studies/reindeer/results")
metrics        <- c("logdens", "kstar", "logdens_kstar",  # magnitude-sensitive (main)
                    "auc", "cbi", "tss")#,                  # rank-only (supplementary)
                    # "UDcor")                              # ud overlap
ref_interval   <- 3                       # native GPS interval: reference for drift
anchor_legacy  <- 12                      # as in reindeer_fit.R (fits without anchor_h)
converged_only <- TRUE                    # drop non-converged fits from summaries
conv_p_max     <- 0.999                   # ssf_conv kernel radius: this step-length quantile
sim_floor      <- 1e-3                    # ssf_sim: share of mass spread evenly (cells never reached are not 0)
device         <- if (requireNamespace("torch", quietly = TRUE) &&
                      torch::cuda_is_available()) "cuda" else "cpu"  # torch device (KDE, ssf_conv)
make_path(results_dir)
make_path(score_dir)

# helper functions
## generate output file paths
out <- function(suffix) file.path(results_dir, paste0(exp_name, "_", suffix))

## overlap between two UD rasters: ud_overlap() in functions/ud.R

## restrict a table to converged fits
use <- function(df) if (converged_only) df[df$converged, , drop = FALSE] else df

## step kernel of a fit on the covariate grid (ssf_conv only; NULL otherwise),
## built once per fit (kernel_cache) as the UDs are needed in several blocks
kernel_cache <- new.env()
rec_kernel <- function(rec) {
  if (is.null(rec$mix)) return(NULL)
  if (is.null(kernel_cache[[rec$label]]))
    kernel_cache[[rec$label]] <- ssf_kernel(rec$mix, yres(covs_raw), xres(covs_raw),
                                            p_max = conv_p_max,
                                            max_krad = dim(covs_raw)[1:2] - 1, device = device)
  kernel_cache[[rec$label]]
}

## predicted UD of a fit on the method's own covariate field
rec_ud <- function(rec) {
  # ssf_sim: simulated occupancy (reindeer_ssf_simulate.R) plus an even floor
  if (!is.null(rec$sim_file)) {
    u <- rast(rec$sim_file)[["ud"]]
    return(normalise_ud(u + sim_floor / global(!is.na(u), "sum")[[1]]))
  }
  ud_from_beta(rec$beta, cov_fields[[as.character(rec$smooth_km)]],
               kernel = rec_kernel(rec), device = device)
}

## mean UD over fits (as mean_ud(), but via rec_ud(), so it covers every pseudo-method)
recs_mean_ud <- function(rs) {
  rs <- Filter(function(r) all(is.finite(unlist(r$beta))), rs)
  if (!length(rs)) return(NULL)
  normalise_ud(terra::mean(rast(lapply(rs, rec_ud))))
}

# load data --------------------------------------------------------------- ####
covs_raw    <- rast(here("case_studies/reindeer/data/reindeer_covariates.tiff"))
covs_smooth <- rast(here("case_studies/reindeer/data/smoothed/reindeer_covariates_smooth_0.5km.tif")) |>
  setNames(names(covs_raw))
cov_fields  <- list(`0` = covs_raw, `0.5` = covs_smooth)  # as in reindeer_fit.R
tracks <- load_reindeer_tracks(covs_raw)

# load checkpoints -------------------------------------------------------- ####
# one record per fit: the data set (method, interval, anchor_h, fold, ...) + the fit
recs <- collect_checkpoints(fits_dir)
if (!length(recs)) stop("no checkpoints in ", fits_dir)
message(sprintf("%s: %d fits read", exp_name, length(recs)))
# fits run before anchors were added carry no anchor_h: they used 12:00 UTC
recs <- lapply(recs, function(r) {
  if (is.null(r$anchor_h)) r$anchor_h <- anchor_legacy %% r$interval
  r
})

# per-fit table: data set, fit scalars and bridge-ESS summary
fits <- bind_rows(lapply(recs, function(r) {
  data.frame(r[c("method", "interval", "anchor_h", "fold", "smooth_km", "M", "label", "n_train",
                 "sigma", "loglik", "convergence", "converged", "n_attempts", "time_secs")],
             as.list(r$ess))
}))
# save
write.csv(fits, out("fits.csv"), row.names = FALSE)

# estimated coefficients: one row per fit x covariate
betas <- bind_rows(lapply(recs, function(r) {
  data.frame(method = r$method, interval = r$interval, anchor_h = r$anchor_h, fold = r$fold,
             converged = r$converged, coef = names(r$beta), beta = unname(r$beta))
}))
# save
write.csv(betas, out("betas.csv"), row.names = FALSE)

# ssf_conv pseudo-method -------------------------------------------------- ####
# steady-state UD of each SSF fit, u propto w (psi * w), w = exp(beta . c), psi =
# the step kernel the fit implies: per-animal tentative gammas updated with the
# fitted sl_ / log_sl_ and pooled by used steps (ssf_sl_mixture()). Same betas as
# "ssf", so it only enters the UD summaries (scores, UD maps), not fits / betas
ssf_recs  <- Filter(function(r) r$method == "ssf", recs)
no_kernel <- vapply(ssf_recs, function(r) is.null(r$sl_distr) || is.null(r$move), logical(1))
if (any(no_kernel))
  warning(sprintf(paste("%d of %d SSF fits have no movement kernel (fitted before fit_ssf()",
                        "kept it), so no ssf_conv for them; re-fit them with",
                        "FIT_METHODS=ssf BBIS_OVERWRITE=TRUE (see reindeer_fit.R)"),
                  sum(no_kernel), length(no_kernel)))
conv_recs <- lapply(ssf_recs[!no_kernel], function(r) {
  r$method <- "ssf_conv"
  r$label  <- sub("^ssf", "ssf_conv", r$label)  # own score cache; naive ones reused
  r$mix    <- ssf_sl_mixture(r$sl_distr, r$move)
  r
})

# ssf_sim pseudo-method ---------------------------------------------------- ####
# simulated UD of each SSF fit (reindeer_ssf_simulate.R): the steady state of the
# fitted iSSF itself, incl. the turn angle that ssf_conv leaves out. Picked up
# for the fits simulated so far
sim_dir  <- file.path(fits_dir, "ssf_sim")
sim_recs <- Filter(Negate(is.null), lapply(ssf_recs, function(r) {
  f <- file.path(sim_dir, paste0(r$label, ".tif"))
  if (!file.exists(f)) return(NULL)
  r$method   <- "ssf_sim"
  r$label    <- sub("^ssf", "ssf_sim", r$label)  # own score cache
  r$sim_file <- f
  r
}))
message(sprintf("ssf_sim: %d of %d SSF fits simulated", length(sim_recs), length(ssf_recs)))
recs_ud <- c(recs, conv_recs, sim_recs)  # fits whose UDs are scored and mapped

# score UDs --------------------------------------------------------------- ####
# stationary UD exp(beta . c) on the method's own covariate field, scored
# against the withheld animal's full 3 h fixes (out-of-sample)
message("scoring UDs (cached in ", score_dir, ") ...")
scores <- bind_rows(lapply(recs_ud, function(rec_i) {
  file <- file.path(score_dir, paste0(rec_i$label, ".rds"))
  score_i <- if (file.exists(file)) readRDS(file)
  # score if not cached, or cached before a metric was added
  if (!all(metrics %in% names(score_i))) {
    score_i <- setNames(rep(NA_real_, length(metrics)), metrics)
    if (all(is.finite(rec_i$beta))) {
      ud   <- rec_ud(rec_i)
      test <- tracks[tracks$ID == rec_i$fold, ]
      score_i    <- eval_ud(ud, vect(as.matrix(test[, c("x", "y")]), crs = crs(ud)),
                      metrics = metrics)
    }
    saveRDS(score_i, file)
  }
  score_i <- score_i[metrics]
  data.frame(method = rec_i$method, interval = rec_i$interval, 
             anchor_h = rec_i$anchor_h, fold = rec_i$fold,
             converged = rec_i$converged, metric = names(score_i), 
             value = unname(score_i))
}))

# UD correlation score
## individual KDE
KDE <- list()
for (i in unique(tracks$ID)) {
  KDE[[as.character(i)]] <-
    # pull track & convert to spatial
    filter(tracks, ID == i) %>% 
    dplyr::select(x, y) %>% 
    as.matrix() %>% 
    vect(crs = crs(cov_fields[[1]], T)) %>% 
    rasterize(cov_fields[["0"]][[1]], fun = "length", background = 0) %>% 
    potential_GPU(shape = "gaus", 
                  alpha = dist_to_alpha(1, "gaus"), device = device)
}
KDE <- rast(KDE) %>% 
  setNames(as.character(unique(tracks$ID)))

# calculate UD correlation score
# (cached in score_dir like the scores: <label>_UDCor.rds)
UDCor_scores <- bind_rows(lapply(recs_ud, function(rec_i) {
    file <- file.path(score_dir, paste0(rec_i$label, "_UDCor.rds"))
    score_i <- if (file.exists(file)) readRDS(file)
    if (is.null(score_i)) {
      score_i <- c(spearman = NA_real_, BA = NA_real_, D = NA_real_)
      if (all(is.finite(rec_i$beta))) {
        ud <- rec_ud(rec_i)
        score_i <- ud_overlap(ud,
                          KDE[[as.character(rec_i$fold)]])
        # score_i <- ud_overlap(values(ud, ID = F),
        #                   values(KDE[[as.character(rec_i$fold)]], ID = F))[[1]]
      }
      saveRDS(score_i, file)
    }
  data.frame(method = rec_i$method, interval = rec_i$interval, 
             anchor_h = rec_i$anchor_h, fold = rec_i$fold,
             converged = rec_i$converged,
             metric = sprintf("UDCor_%s", names(score_i)), 
             value = unname(score_i))
}))

scores <- bind_rows(scores, UDCor_scores)

# save
write.csv(scores, out("scores.csv"), row.names = FALSE)


# summarise betas --------------------------------------------------------- ####
# phase-averaged estimate per fold: mean over the clock phases (anchors) of a schedule
beta_fold <- use(betas) %>%
  group_by(method, interval, fold, coef) %>%
  summarise(beta = mean(beta), n_anchor = n(), .groups = "drop")

# mean +/- jackknife SE over leave-one-out folds, per method x interval
beta_sm <- beta_fold %>%
  group_by(method, interval, coef) %>%
  summarise(mean = mean(beta), sd = sd(beta), n = n(), se_jack = jack_se(beta),
            n_anchor = mean(n_anchor), .groups = "drop")
# save
write.csv(beta_sm, out("beta_summary.csv"), row.names = FALSE)

# time-of-day effect: betas per clock phase (UTC hour kept), before averaging
beta_phase <- use(betas) %>%
  group_by(method, interval, anchor_h, coef) %>%
  summarise(mean = mean(beta), n = n(), se_jack = jack_se(beta), .groups = "drop")
# save
write.csv(beta_phase, out("beta_phase.csv"), row.names = FALSE)

# drift from the native 3 h, paired by fold (same withheld animal):
#   d     = beta - beta_3h       signed change
#   d_abs = |beta| - |beta_3h|   > 0: further from 0 (stronger selection/avoidance);
#                                misleading where the mean sign switches (sign_switch)
beta_drift <- beta_fold %>%
  group_by(method, fold, coef) %>%
  mutate(b_ref = beta[interval == ref_interval][1]) %>%
  ungroup() %>%
  filter(interval != ref_interval) %>%
  mutate(d = beta - b_ref, d_abs = abs(beta) - abs(b_ref)) %>%
  group_by(method, interval, coef) %>%
  summarise(sign_switch = sign(mean(beta)) != sign(mean(b_ref, na.rm = TRUE)),
            across(c(d, d_abs), list(mean = ~ mean(.x, na.rm = TRUE), se = jack_se)),
            .groups = "drop") %>%
  mutate(z = d_mean / d_se, z_abs = d_abs_mean / d_abs_se)
# save
write.csv(beta_drift, out("beta_drift.csv"), row.names = FALSE)

# trend with the fix interval, over all intervals (beta_trend()): per fold, slope b
# of the phase-averaged beta on log2(interval / 3 h) = change per doubling; oriented
# by the sign of the mean estimate over all intervals, s = b * sign(beta) (> 0: away
# from 0), and relative trend r = s / mean|beta| over the fold's intervals (scale-
# free, ~ slope of log|beta|, but continuous through 0; n_cross = folds that change
# sign). Jackknife SEs (training sets share 11 of
# 12 animals), no fold random effects.
# The trend is paired within folds, so it only needs the folds to agree on the sign,
# not the 3 h mean to be 2 SE_jack from 0 (old flag: that SE is the between-animal
# uncertainty of the level, inflated by one influential animal, e.g. euler
# road_density, and says nothing about the within-fold change). Flagged (b only, not
# pooled): folds whose mean betas differ in sign.
# (replaces the old beta_trends.csv, whose code is not in the repo)
trend_ref <- beta_fold %>%
  group_by(method, coef, fold) %>%
  summarise(beta = mean(beta), .groups = "drop") %>%              # per fold, over intervals
  group_by(method, coef) %>%
  summarise(ref = mean(beta), flag = n_distinct(sign(beta)) > 1, .groups = "drop")
beta_trend_l <- beta_trend(rename(beta_fold, unit = fold), trend_ref, se_fun = jack_se,
                           ref_interval = ref_interval)
# save
write.csv(beta_trend_l$coef,   out("beta_trend.csv"),        row.names = FALSE)
write.csv(beta_trend_l$pooled, out("beta_trend_pooled.csv"), row.names = FALSE)

# whole-vector shift from the native 3 h betas: L2 distance and angle.
# (mean |beta| is not used: it cancels betas moving in opposite directions)
beta_ref <- beta_sm %>%
  filter(interval == ref_interval) %>%
  select(method, coef, ref = mean)
beta_shift <- beta_sm %>%
  left_join(beta_ref, by = c("method", "coef")) %>%
  group_by(method, interval) %>%
  summarise(L2 = sqrt(sum((mean - ref)^2)),
            angle_deg = acos(pmin(1, sum(mean * ref) / sqrt(sum(mean^2) * sum(ref^2)))) * 180 / pi,
            .groups = "drop")
# save
write.csv(beta_shift, out("beta_shift.csv"), row.names = FALSE)

# summarise scores -------------------------------------------------------- ####
# per fold (= withheld animal): mean over the clock phases
score_fold <- scores %>%
  group_by(method, interval, fold, metric) %>%
  summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
  mutate(value = ifelse(is.nan(value), NA, value))

# mean +/- SE over withheld animals (each fold scores a different animal)
score_sm <- score_fold %>%
  group_by(method, interval, metric) %>%
  summarise(mean = mean(value, na.rm = TRUE), sd = sd(value, na.rm = TRUE),
            n = sum(is.finite(value)), .groups = "drop") %>%
  mutate(se = sd / sqrt(n))
# save
write.csv(score_sm, out("score_summary.csv"), row.names = FALSE)

# paired by withheld animal: each method minus BBIS (removes how predictable each
# animal is, which dominates the spread of the raw scores)
score_rel <- score_fold %>%
  group_by(interval, fold, metric) %>%
  mutate(value = value - value[method == "bbis"][1]) %>%
  group_by(method, interval, metric) %>%
  summarise(mean = mean(value, na.rm = TRUE), sd = sd(value, na.rm = TRUE),
            n = sum(is.finite(value)), .groups = "drop") %>%
  mutate(se = sd / sqrt(n), z = mean / se)
# save
write.csv(score_rel, out("score_vs_bbis.csv"), row.names = FALSE)

# fit diagnostics --------------------------------------------------------- ####
# per level, pooled over clock phases; beta_se = jackknife SE (mean over covariates)
beta_spread <- beta_sm %>%
  group_by(method, interval) %>%
  summarise(beta_se = mean(se_jack, na.rm = TRUE), .groups = "drop")
diag_sm <- fits %>%
  group_by(method, interval) %>%
  summarise(n_fits = n(),
            converged_rate = mean(converged),
            n_attempts = mean(n_attempts, na.rm = TRUE),
            n_train = mean(n_train),
            sigma = mean(sigma[converged], na.rm = TRUE),
            time_secs = mean(time_secs, na.rm = TRUE),
            ess_frac_mean = mean(ess_frac_mean, na.rm = TRUE),
            frac_ess_lt10 = mean(frac_ess_lt10, na.rm = TRUE),
            N_mean = mean(N_mean, na.rm = TRUE),
            .groups = "drop") %>%
  left_join(beta_spread, by = c("method", "interval")) %>%
  mutate(across(where(is.numeric), ~ ifelse(is.nan(.x), NA, .x)))
# save
write.csv(diag_sm, out("diagnostic_summary.csv"), row.names = FALSE)

# predict UD maps --------------------------------------------------------- ####
# predicted UD averaged over folds and clock phases, per method x interval,
# on a shared colour scale
fits_ud <- bind_rows(lapply(recs_ud, function(r) data.frame(r[c("method", "interval",
                                                                 "smooth_km", "converged")])))
keys <- distinct(use(fits_ud), method, interval, smooth_km) %>% arrange(method, interval)
uds <- lapply(seq_len(nrow(keys)), function(i) {
  rs <- Filter(function(r) r$method == keys$method[i] && r$interval == keys$interval[i] &&
                 (!converged_only || isTRUE(r$converged)), recs_ud)
  recs_mean_ud(rs)
})
keep <- !vapply(uds, is.null, logical(1))
ud_stack <- rast(uds[keep])
names(ud_stack) <- sprintf("%s | %g h", keys$method[keep], keys$interval[keep])
writeRaster(ud_stack, out("mean_UDs.tif"), overwrite = TRUE)

# UD shift from the 3 h fit ----------------------------------------------- ####
# how much predicted probability mass moves between the 3 h and coarser fits, per
# method: per fold, UD = mean_ud() over that fold's clock-phase fits (phases first,
# then folds, as for betas and scores), compared with the fold's 3 h UD by
#   BA = sum(sqrt(p q))        Bhattacharyya affinity (1 = identical)
#   TV = 1/2 sum(|p - q|)      total variation = share of mass that moves (= 1 - D)
# mass-based, not cell-by-cell (cells are spatially autocorrelated). Mean +/-
# jackknife SE over folds (training sets share 11 of 12 animals). Methods are taken
# from recs_ud, so ssf_conv is included when present. Per fold and method cached in
# score_dir (ud_shift_<method>_fold<fold>.rds)
## mean UD of one method x interval x fold, over its clock phases
fold_ud <- function(m, int, f) {
  rs <- Filter(function(r) r$method == m && r$interval == int && r$fold == f &&
                 (!converged_only || isTRUE(r$converged)), recs_ud)
  recs_mean_ud(rs)
}
# check: a UD against itself gives BA = 1 and TV = 0
chk <- ud_overlap(rec_ud(recs[[1]]), rec_ud(recs[[1]]))
stopifnot(abs(chk[["BA"]] - 1) < 1e-9, abs(1 - chk[["D"]]) < 1e-9)

message("UD shift from 3 h (cached in ", score_dir, ") ...")
shift_keys <- distinct(use(fits_ud), method) %>%
  tidyr::crossing(fold = sort(unique(tracks$ID)))
ud_shift_fold <- bind_rows(lapply(seq_len(nrow(shift_keys)), function(i) {
  m <- shift_keys$method[i]
  f <- shift_keys$fold[i]
  file <- file.path(score_dir, sprintf("ud_shift_%s_fold%s.rds", m, f))
  if (file.exists(file)) return(readRDS(file))
  u_ref <- fold_ud(m, ref_interval, f)
  res <- bind_rows(lapply(setdiff(sort(unique(fits_ud$interval)), ref_interval), function(int) {
    u <- fold_ud(m, int, f)
    ov <- if (is.null(u) || is.null(u_ref)) c(BA = NA_real_, D = NA_real_) else ud_overlap(u, u_ref)
    data.frame(method = m, interval = int, fold = f, BA = ov[["BA"]], TV = 1 - ov[["D"]])
  }))
  saveRDS(res, file)
  res
}))
# mean +/- jackknife SE over folds
ud_shift <- ud_shift_fold %>%
  group_by(method, interval) %>%
  summarise(n = sum(is.finite(TV)),
            across(c(BA, TV), list(mean = ~ mean(.x, na.rm = TRUE), se = jack_se)),
            .groups = "drop")
print(ud_shift)
# save
write.csv(ud_shift, out("ud_shift.csv"), row.names = FALSE)

# sanity checks: ssf_conv ------------------------------------------------- ####
# reported here, not in the main figures
# step kernel per interval: median and 95% step radius vs the raster resolution
kern_sm <- bind_rows(lapply(conv_recs, function(r) {
  data.frame(interval = r$interval, r50 = qssf_sl(0.5, r$mix), r95 = qssf_sl(0.95, r$mix))
})) %>%
  group_by(interval) %>%
  summarise(n = n(), across(c(r50, r95), list(mean = mean, min = min, max = max)),
            .groups = "drop") %>%
  mutate(res_km = xres(covs_raw),
         r50_cells = r50_mean / res_km, r95_cells = r95_mean / res_km)
print(kern_sm)
write.csv(kern_sm, out("ssf_conv_kernel.csv"), row.names = FALSE)

# naive (w), ssf_conv (u) and the narrow-kernel limit w^2 = exp(2 beta . c) for a
# few fits (2 folds x each interval, earliest anchor). u should lie between w and
# w^2 (slope of log u on log w in [1, 2]) and move toward w as steps get longer
sanity_recs <- Filter(function(r) r$fold %in% head(sort(unique(tracks$ID)), 2), conv_recs)
first_anchor <- vapply(sanity_recs, function(r) {
  r$anchor_h == min(vapply(Filter(function(q) q$interval == r$interval && q$fold == r$fold,
                                  sanity_recs), `[[`, numeric(1), "anchor_h"))
}, logical(1))
conv_sanity <- bind_rows(lapply(sanity_recs[first_anchor], function(r) {
  cov  <- cov_fields[[as.character(r$smooth_km)]]
  w    <- ud_from_beta(r$beta, cov)      # naive
  w2   <- ud_from_beta(2 * r$beta, cov)  # narrow-kernel limit
  u    <- rec_ud(r)                      # ssf_conv
  lv   <- as.data.frame(na.omit(log(cbind(w = values(w, mat = FALSE),
                                          u = values(u, mat = FALSE)))))
  test <- vect(as.matrix(tracks[tracks$ID == r$fold, c("x", "y")]), crs = crs(w))
  data.frame(interval = r$interval, anchor_h = r$anchor_h, fold = r$fold,
             slope_logu_logw = unname(coef(lm(u ~ w, data = lv))[2]),  # 1 = naive, 2 = w^2
             D_u_naive = ud_overlap(u, w)[["D"]], D_u_w2 = ud_overlap(u, w2)[["D"]],
             logdens_naive = eval_ud(w,  test, metrics = "logdens")[[1]],
             logdens_conv  = eval_ud(u,  test, metrics = "logdens")[[1]],
             logdens_w2    = eval_ud(w2, test, metrics = "logdens")[[1]])
})) %>% arrange(fold, interval)
print(conv_sanity)
write.csv(conv_sanity, out("ssf_conv_sanity.csv"), row.names = FALSE)

# ssf_sim checks, at 1 km (aggregated, to average out Monte Carlo noise):
# convergence (first vs second half of the recorded steps) for every simulated fit,
# and for the no-turn-angle runs: simulation vs ssf_conv (exact without the turn
# angle) and the effect of the turn angle (sim vs sim without it)
agg_tv <- function(a, b) {
  f <- function(x) { x <- aggregate(x, 10, sum, na.rm = TRUE); x / global(x, "sum", na.rm = TRUE)[[1]] }
  0.5 * global(abs(f(a) - f(b)), "sum", na.rm = TRUE)[[1]]
}
sim_check <- bind_rows(lapply(sim_recs, function(r) {
  s  <- rast(r$sim_file)
  f0 <- sub("\\.tif$", "_nota.tif", r$sim_file)
  out <- data.frame(label = r$label, interval = r$interval, fold = r$fold,
                    TV_halves = agg_tv(s$half1, s$half2))
  if (file.exists(f0)) {
    s0 <- rast(f0)
    rc <- r
    rc$sim_file <- NULL
    rc$label <- sub("^ssf_sim", "ssf_conv", r$label)
    rc$mix   <- ssf_sl_mixture(r$sl_distr, r$move)
    u_conv <- rec_ud(rc)
    out <- mutate(out, TV_nota_vs_conv = agg_tv(s0$ud, u_conv), TV_sim_vs_conv = agg_tv(s$ud, u_conv),
                  TV_sim_vs_nota = agg_tv(s$ud, s0$ud), TV_halves_nota = agg_tv(s0$half1, s0$half2))
  }
  out
}))
if (nrow(sim_check)) {
  print(sim_check %>% group_by(interval) %>%
          summarise(n = n(), across(starts_with("TV_"), ~ mean(.x, na.rm = TRUE)), .groups = "drop"))
  write.csv(sim_check, out("ssf_sim_checks.csv"), row.names = FALSE)
}

# re-fitted betas vs the checkpoints they replaced (beta_prev, see reindeer_fit.R)
# (if any differ, delete their cached scores in score_dir, which are keyed by label)
refit <- bind_rows(lapply(Filter(function(r) !is.null(r$beta_prev), recs), function(r) {
  data.frame(method = r$method, label = r$label, max_abs_diff = max(abs(r$beta - r$beta_prev)))
}))
if (nrow(refit)) {
  message(sprintf("re-fits: %d of %d reproduce their previous betas (max |diff| < 1e-6)",
                  sum(refit$max_abs_diff < 1e-6, na.rm = TRUE), nrow(refit)))
  print(filter(refit, !(max_abs_diff < 1e-6)))
  write.csv(refit, out("refit_beta_check.csv"), row.names = FALSE)
}

# # plot: shared settings --------------------------------------------------- ####
# dodge   <- 0.3  # horizontal spread so methods don't overlap
# sub     <- "phase-averaged; mean +/- 2 jackknife SE over leave-one-out folds"
# x_lvls  <- sort(unique(fits$interval))
# x_labs  <- paste(x_lvls, "h")
# 
# # plot: estimated coefficients vs interval -------------------------------- ####
# p_betas <- ggplot(beta_sm, aes(factor(interval, x_lvls, x_labs), mean,
#                                colour = method, group = method)) +
#   geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") +   # zero line
#   geom_line(position = position_dodge(width = dodge)) +
#   geom_pointrange(aes(ymin = mean - 2 * se_jack, ymax = mean + 2 * se_jack),
#                   position = position_dodge(width = dodge), size = 0.3) +
#   scale_colour_viridis_d(end = 0.9) +
#   facet_wrap(~ coef, scales = "free_y") +
#   labs(x = "training fix interval", y = "Estimated beta",
#        title = paste(exp_name, "- estimated betas"), subtitle = sub) +
#   theme_bw()
# p_betas
# 
# # plot: time-of-day effect ------------------------------------------------ ####
# # betas per clock phase of the coarsest schedule (one fix a day, at that UTC hour)
# p_phase <- ggplot(filter(beta_phase, interval == max(x_lvls)),
#                   aes(anchor_h, mean, colour = method, group = method)) +
#   geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") +
#   geom_line(position = position_dodge(width = 1)) +
#   geom_pointrange(aes(ymin = mean - 2 * se_jack, ymax = mean + 2 * se_jack),
#                   position = position_dodge(width = 1), size = 0.3) +
#   scale_x_continuous(breaks = seq(0, 21, by = 3)) +
#   scale_colour_viridis_d(end = 0.9) +
#   facet_wrap(~ coef, scales = "free_y") +
#   labs(x = "clock hour kept (UTC)", y = "Estimated beta",
#        title = sprintf("%s - betas by clock phase (%g h schedule)", exp_name, max(x_lvls)),
#        subtitle = "mean +/- 2 jackknife SE over leave-one-out folds") +
#   theme_bw()
# p_phase
# 
# # plot: drift from 3 h ---------------------------------------------------- ####
# # change in |beta| from 3 h, paired by fold; > 0 = further from 0. Open symbols:
# # the mean sign differs from 3 h, so the change in |beta| is misleading there
# p_drift <- ggplot(beta_drift, aes(factor(interval, x_lvls, x_labs), d_abs_mean,
#                                   colour = method, group = method)) +
#   geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") +
#   geom_line(position = position_dodge(width = dodge)) +
#   geom_pointrange(aes(ymin = d_abs_mean - 2 * d_abs_se, ymax = d_abs_mean + 2 * d_abs_se,
#                       shape = sign_switch),
#                   position = position_dodge(width = dodge), size = 0.3) +
#   scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), name = "sign switch") +
#   scale_colour_viridis_d(end = 0.9) +
#   facet_wrap(~ coef, scales = "free_y") +
#   labs(x = "training fix interval", y = sprintf("|beta| - |beta at %g h|", ref_interval),
#        title = paste(exp_name, "- drift of |beta| from", ref_interval, "h"),
#        subtitle = "phase-averaged; paired by fold, mean +/- 2 jackknife SE") +
#   theme_bw()
# p_drift
# # plot: out-of-sample UD performance vs interval -------------------------- ####
# # k* (1 = betas the right size) and the log scores minus BBIS (paired by withheld
# # animal; < 0 = worse than BBIS); the log score at k* only judges beta's direction
# panel_labs <- c(logdens       = "log score",
#                 kstar         = "k* (calibration slope; 1 = right size)",
#                 logdens_rel   = "log score minus BBIS",
#                 logdens_kstar = "log score at k* minus BBIS (direction only)")
# pp <- bind_rows(filter(score_sm, metric == "logdens"),
#                 filter(score_sm, metric == "kstar"),
#                 filter(score_rel, metric == "logdens") %>% mutate(metric = "logdens_rel"),
#                 filter(score_rel, metric == "logdens_kstar")) %>% 
#   mutate(panel = factor(panel_labs[metric], panel_labs))
# p_perf <- ggplot(pp, aes(factor(interval, x_lvls, x_labs), mean,
#                          colour = method, group = method)) +
#   geom_hline(data = data.frame(panel = factor(panel_labs, panel_labs), y = c(NA, 1, 0, 0)),
#              aes(yintercept = y), inherit.aes = FALSE, linewidth = 0.3, colour = "grey50") +
#   geom_line(position = position_dodge(width = dodge)) +
#   geom_pointrange(aes(ymin = mean - 2 * se, ymax = mean + 2 * se),
#                   position = position_dodge(width = dodge), size = 0.3) +
#   scale_colour_viridis_d(end = 0.9) +
#   facet_wrap(~ panel, scales = "free_y") +
#   labs(x = "training fix interval", y = NULL,
#        title = paste(exp_name, "- out-of-sample UD performance"),
#        subtitle = "phase-averaged; mean +/- 2 SE over withheld animals") +
#   theme_bw()
# p_perf
# 
# # rank-only metrics (blind to the size of beta), for the supplement
# p_perf_rank <- ggplot(filter(score_sm, metric %in% 
#                                c("UDCor_BA", "UDCor_D", "UDCor_spearman", 
#                                  "auc", "cbi", "tss")),
#                       aes(factor(interval, x_lvls, x_labs), mean,
#                           colour = method, group = method)) +
#   geom_line(position = position_dodge(width = dodge)) +
#   geom_pointrange(aes(ymin = mean - 2 * se, ymax = mean + 2 * se),
#                   position = position_dodge(width = dodge), size = 0.3) +
#   scale_colour_viridis_d(end = 0.9) +
#   facet_wrap(~ metric, scales = "free_y") +
#   labs(x = "training fix interval", y = NULL,
#        title = paste(exp_name, "- rank-based UD metrics"),
#        subtitle = "phase-averaged; mean +/- 2 SE over withheld animals; insensitive to the size of beta") +
#   theme_bw()
# p_perf_rank
# 
# # plot: fit diagnostics vs interval --------------------------------------- ####
# # one column per diagnostic, so pivot to long first; no SE here
# dp <- diag_sm %>%
#   pivot_longer(c(converged_rate, n_attempts, sigma, beta_se, ess_frac_mean, time_secs),
#                names_to = "metric", values_to = "mean")
# p_diag <- ggplot(dp, aes(factor(interval, x_lvls, x_labs), mean,
#                          colour = method, group = method)) +
#   geom_line(position = position_dodge(width = dodge)) +
#   geom_point(position = position_dodge(width = dodge)) +
#   scale_colour_viridis_d(end = 0.9) +
#   facet_wrap(~ metric, scales = "free_y") +
#   labs(x = "training fix interval", y = NULL,
#        title = paste(exp_name, "- fit diagnostics"),
#        subtitle = "pooled over clock phases; beta_se = jackknife SE (mean over covariates)") +
#   theme_bw()
# p_diag
# 
# # write the figures
# ggsave(out("betas.png"),            p_betas,     width = 11, height = 8)
# ggsave(out("beta_phase.png"),       p_phase,     width = 11, height = 8)
# ggsave(out("beta_drift.png"),       p_drift,     width = 11, height = 8)
# ggsave(out("performance.png"),      p_perf,      width = 11, height = 4)
# ggsave(out("performance_rank.png"), p_perf_rank, width = 11, height = 4)
# ggsave(out("diagnostics.png"),      p_diag,      width = 10, height = 7)
# 
# # plot: mean UD maps ------------------------------------------------------ ####
# # predicted UD averaged over folds and clock phases, per method x interval,
# # on a shared colour scale
# keys <- distinct(use(fits), method, interval, smooth_km) %>% arrange(method, interval)
# uds <- lapply(seq_len(nrow(keys)), function(i) {
#   rs <- Filter(function(r) r$method == keys$method[i] && r$interval == keys$interval[i] &&
#                  (!converged_only || isTRUE(r$converged)), recs)
#   mean_ud(lapply(rs, `[[`, "beta"), cov_fields[[as.character(keys$smooth_km[i])]])
# })
# keep <- !vapply(uds, is.null, logical(1))
# ud_stack <- rast(uds[keep])
# names(ud_stack) <- sprintf("%s | %g h", keys$method[keep], keys$interval[keep])
# writeRaster(ud_stack, out("mean_UDs.tif"), overwrite = TRUE)
# 
# # multi-panel PNG: one column per interval, ~450 px panels
# ncol_ud  <- length(x_lvls)
# nr       <- ceiling(nlyr(ud_stack) / ncol_ud)
# panel_px <- 450
# png(out("mean_UDs.png"), width = round(panel_px * 1.25) * ncol_ud,
#     height = (panel_px + 40) * nr, res = 120)
# plot(ud_stack, col = hcl.colors(100, "viridis"), axes = FALSE, nc = ncol_ud, nr = nr,
#      range = range(minmax(ud_stack), na.rm = TRUE))
# dev.off()
# 
# # change
# names(ud_stack)
# rast_dUD_bbis <- ud_stack$`bbis | 24 h` - ud_stack$`bbis | 3 h`
# rast_dUD_euler <- ud_stack$`euler | 24 h` - ud_stack$`euler | 3 h`
# rast_dUD_ssf <- ud_stack$`ssf | 24 h` - ud_stack$`ssf | 3 h`
# 
# rast_dUD <- c(rast_dUD_bbis, rast_dUD_euler, rast_dUD_ssf) %>% 
#   setNames(c("bbis", "euler", "ssf"))
# plot(rast_dUD, range = range(minmax(rast_dUD), na.rm = TRUE))
# 
# 
# # save summary object ----------------------------------------------------- ####
# # one bundle of everything, for write-ups and interactive poking
# saveRDS(list(fits = fits, betas = betas, scores = scores, beta_summary = beta_sm,
#              beta_phase = beta_phase, beta_drift = beta_drift, beta_shift = beta_shift,
#              score_summary = score_sm, score_vs_bbis = score_rel, diagnostic_summary = diag_sm,
#              plots = list(betas = p_betas, phase = p_phase, drift = p_drift,
#                           performance = p_perf, performance_rank = p_perf_rank,
#                           diagnostics = p_diag)),
#         out("summary.rds"))

