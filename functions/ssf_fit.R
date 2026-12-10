#' Fit an iSSF to a track set
#' Per ID: resample to a regular rate (amt), keep bursts with >= min_n fixes,
#' build steps, draw n_control random steps, extract covariates at step ends and
#' fit a conditional logistic model with habitat + movement terms.
#'
#' @param track         data.frame with x, y, time (POSIXct), ID
#' @param covs          SpatRaster of habitat covariates (evaluated at step ends)
#' @param resample_rate target step duration in hours
#' @param tolerance     resampling tolerance in hours
#' @param n_control     random (available) steps per used step
#' @param hab_terms     habitat covariate names (default all layers)
#' @param move_terms    movement-kernel terms (sl_, log_sl_, cos_ta_)
#' @param min_n         minimum fixes per burst
#' @param seed          optional RNG seed for random_steps()
#' @return list(beta (habitat, named by hab_terms), move (movement coefs),
#'              sl_distr (data.frame ID, n_used, shape, scale, ta_kappa, ta_mu:
#'              tentative gamma step-length and von Mises turn-angle
#'              distributions of random_steps() per ID, and the number of used
#'              steps of that ID), sigma (NA), loglik,
#'              convergence (0), n_steps, time_secs)
fit_ssf <- function(track, covs, resample_rate, tolerance, n_control = 10,
                    hab_terms = names(covs),
                    move_terms = c("sl_", "log_sl_", "cos_ta_"),
                    min_n = 3, seed = NULL) {
  t0 <- Sys.time()
  if (!is.null(seed)) set.seed(seed)
  # Hours (numeric) to a lubridate Period, rounded to whole minutes
  rate <- lubridate::minutes(round(resample_rate * 60))
  tol <- lubridate::minutes(round(tolerance * 60))
  # prep data with amt, make tracks
  st <- amt::make_track(track, x, y, time, crs = terra::crs(covs), all_cols = TRUE) %>%
    tidyr::nest(.by = ID) %>%   # group by ID
    dplyr::mutate(steps = purrr::map(data, function(d) {
      d %>%
        amt::track_resample(rate = rate, tolerance = tol) %>%  # subsample to tol
        amt::filter_min_n_burst(min_n = min_n) %>%
        amt::steps_by_burst(keep_cols = "start") %>%
        amt::random_steps(n_control = n_control)  # generate control locs
    }))
  # tentative step-length (gamma) and turn-angle (von Mises) distributions per ID:
  # random_steps() fits them to the ID's observed steps and keeps them as attributes
  # "sl_" and "ta_" (amt_distr); with the movement coefs they give the fitted
  # movement kernel (ssf_sl_mixture(), ssf_simulate_ud())
  sl_distr <- dplyr::bind_rows(lapply(seq_len(nrow(st)), function(i) {
    d  <- attr(st$steps[[i]], "sl_")
    da <- attr(st$steps[[i]], "ta_")
    if (is.null(d) || d$name != "gamma")
      stop(sprintf("fit_ssf: no gamma tentative step-length distribution for ID %s",
                   st$ID[i]))
    data.frame(ID = st$ID[i], n_used = sum(st$steps[[i]]$case_),
               shape = d$params$shape, scale = d$params$scale,
               ta_kappa = if (!is.null(da) && da$name == "vonmises") da$params$kappa else NA_real_,
               ta_mu    = if (!is.null(da) && da$name == "vonmises") da$params$mu    else NA_real_)
  }))
  st <- st %>%
    dplyr::select(-data) %>% 
    tidyr::unnest(steps) %>%
    # add step_id for clogit strata
    dplyr::mutate(step_id = paste(ID, burst_, step_id_, sep = "_"))
  # print number of steps that will be modelled
  cat(length(unique(st$step_id)))
  # convert tracks to spatVect & extract covs
  ev <- terra::vect(as.matrix(st[, c("x2_", "y2_")]), type = "points",
                    crs = terra::crs(covs))
  st <- dplyr::bind_cols(st, terra::extract(covs[[hab_terms]], ev, ID = FALSE))
  # define step & turn angle vars for model
  st <- dplyr::mutate(st, log_sl_ = log(sl_), cos_ta_ = cos(ta_))
  # generate issf formula for clogit
  form <- stats::reformulate(c(hab_terms, move_terms, "strata(step_id)"),
                             response = "case_")
  m  <- survival::clogit(form, data = st)  # fit model
  cf <- stats::coef(m)  # extract covs 
  # combine outputs
  list(beta = setNames(as.numeric(cf[hab_terms]), hab_terms),  # named beta estimates
       move = cf[intersect(move_terms, names(cf))],  # movement coefs
       sl_distr = sl_distr,                           # tentative gamma per ID
       # diagnostics
       sigma = NA, loglik = as.numeric(m$loglik[2]), convergence = 0L,  
       n_steps = sum(st$case_),
       time_secs = as.numeric(Sys.time() - t0, units = "secs"))
}

#' Step-length distribution implied by a fitted iSSF
#'
#' Updates each ID's tentative gamma with the fitted movement coefs, as in
#' amt::update_gamma(): shape + beta_log_sl_, scale = 1 / (1 / scale - beta_sl_),
#' and pools the IDs as a mixture weighted by their used steps (the habitat and
#' movement coefs are pooled over IDs in the same way, so this is the kernel the
#' pooled clogit fit implies). cos_ta_ is ignored: the steady state in
#' ud_from_beta() assumes a kernel that depends on step length only.
#'
#' @param sl_distr data.frame ID, n_used, shape, scale (fit_ssf()$sl_distr)
#' @param move     named movement coefs (sl_, log_sl_; missing ones taken as 0)
#' @return data.frame ID, weight (sums to 1), shape, scale (updated gamma), kappa
#'         (updated von Mises concentration of the turn angle; used by
#'         ssf_simulate_ud(), not by the step-length-only kernel)
ssf_sl_mixture <- function(sl_distr, move) {
  b_sl  <- if ("sl_" %in% names(move)) unname(move[["sl_"]]) else 0
  b_lsl <- if ("log_sl_" %in% names(move)) unname(move[["log_sl_"]]) else 0
  shape <- sl_distr$shape + b_lsl
  rate  <- 1 / sl_distr$scale - b_sl
  bad   <- shape <= 0 | rate <= 0 | !is.finite(shape) | !is.finite(rate)
  if (any(bad))
    stop(sprintf(paste("ssf_sl_mixture: updated gamma not valid for ID %s",
                       "(shape %s, rate %s; beta_sl_ = %g, beta_log_sl_ = %g)"),
                 paste(sl_distr$ID[bad], collapse = ", "),
                 paste(signif(shape[bad], 3), collapse = ", "),
                 paste(signif(rate[bad], 3), collapse = ", "), b_sl, b_lsl))
  # updated turn-angle concentration, as in amt::update_vonmises(): kappa + beta_cos_ta_
  # (NA for fits from before fit_ssf() kept the tentative von Mises)
  b_cos <- if ("cos_ta_" %in% names(move)) unname(move[["cos_ta_"]]) else 0
  kappa <- if (!is.null(sl_distr$ta_kappa)) sl_distr$ta_kappa + b_cos else NA_real_
  data.frame(ID = sl_distr$ID, weight = sl_distr$n_used / sum(sl_distr$n_used),
             shape = shape, scale = 1 / rate, kappa = kappa)
}

#' Density, cdf and quantile of a step-length mixture (ssf_sl_mixture())
#' @param r step lengths; @param p probabilities; @param mix mixture data.frame
dssf_sl <- function(r, mix) {
  Reduce(`+`, Map(function(w, a, s) w * stats::dgamma(r, a, scale = s),
                  mix$weight, mix$shape, mix$scale))
}
pssf_sl <- function(r, mix) {
  Reduce(`+`, Map(function(w, a, s) w * stats::pgamma(r, a, scale = s),
                  mix$weight, mix$shape, mix$scale))
}
qssf_sl <- function(p, mix) {
  # the mixture quantile lies below the largest component quantile
  vapply(p, function(pp) {
    hi <- 1.01 * max(stats::qgamma(pp, mix$shape, scale = mix$scale))
    stats::uniroot(function(r) pssf_sl(r, mix) - pp, c(0, hi), tol = 1e-10 * hi,
                   extendInt = "upX")$root
  }, numeric(1))
}

#' Utilisation distribution of a fitted iSSF by simulation
#'
#' Simulates the fitted iSSF as a Markov chain and returns its occupancy: the
#' steady state of the fitted model including the turn-angle term, which the
#' Barnett & Moorcroft steady state (ssf_kernel() + ud_from_beta()) leaves out.
#' Each track follows one animal's updated movement kernel (drawn by its share of
#' the used steps, as in ssf_sl_mixture()). Each step, n_ctrl candidate steps are
#' drawn with step length ~ updated gamma and turn angle ~ uniform, and one is
#' chosen with probability proportional to w(endpoint) * exp(kappa * cos(ta)),
#' w = exp(beta . c) (Gumbel-max sampling), i.e. a sample from the fitted
#' redistribution kernel up to the finite n_ctrl. Occupancy is Rao-Blackwellised
#' (candidates weighted by their selection probability). Endpoints outside the raster or
#' on NA cells are never chosen (steps kept inside the study area, as in the
#' convolution); if all candidates fall outside, the track stays put. With
#' tol_outside set, a track instead stops (as amt::simulate_path() with
#' redistribution_kernel(tolerance.outside); Signer et al. 2024) at the first step
#' where more than tol_outside of its candidate endpoints are outside; its path is
#' NA from then on and it adds no more occupancy.
#'
#' @param w        SpatRaster, habitat weight exp(beta . c) (e.g. ud_from_beta())
#' @param mix      data.frame weight, shape, scale, kappa (ssf_sl_mixture())
#' @param n_tracks tracks simulated in parallel (vectorised)
#' @param n_steps  steps per track, including burn_in
#' @param burn_in  steps dropped before recording occupancy
#' @param n_ctrl   candidate steps per step
#' @param use_ta   FALSE: kappa = 0 (no turn-angle term; should match the convolution)
#' @param start    NULL (start uniformly over valid cells) or a SpatRaster to draw
#'                 start cells from (e.g. a UD)
#' @param thin     record occupancy every thin steps
#' @param seed     RNG seed
#' @param keep_tracks number of tracks whose paths are kept (all steps, from t = 0)
#' @param tol_outside NULL (never stop; outside candidates are not chosen) or the
#'                 share of candidate endpoints allowed outside before the track
#'                 stops (amt default: 0)
#' @return SpatRaster: ud (all recorded steps), half1, half2 (first and second half
#'         of the recorded steps, for a convergence check), each summing to 1;
#'         attribute n_rec = recorded track-steps; attribute tracks = data.frame
#'         track, step, x, y, animal (ID of the movement kernel) if keep_tracks > 0
ssf_simulate_ud <- function(w, mix, n_tracks = 1000, n_steps = 10000, burn_in = 2000,
                            n_ctrl = 100, use_ta = TRUE, start = NULL, thin = 1,
                            seed = NULL, keep_tracks = 0, tol_outside = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (use_ta && anyNA(mix$kappa))
    stop("ssf_simulate_ud: no turn-angle kappa in mix (re-fit the SSF with fit_ssf() ",
         "that keeps ta_kappa), or use use_ta = FALSE")
  lw <- log(as.matrix(w, wide = TRUE))  # rows top to bottom
  lw[!is.finite(lw)] <- -Inf            # outside the study area: never chosen
  nr <- nrow(lw); nc <- ncol(lw)
  xmin <- terra::xmin(w); ymax <- terra::ymax(w)
  rx <- terra::xres(w); ry <- terra::yres(w)
  ## index into lw (column-major) of points x, y; NA outside the raster
  cell_of <- function(x, y) {
    r <- floor((ymax - y) / ry) + 1
    c <- floor((x - xmin) / rx) + 1
    i <- r + (c - 1) * nr
    i[r < 1 | r > nr | c < 1 | c > nc] <- NA
    i
  }
  # movement kernel per track; candidates laid out as an n_tracks x n_ctrl matrix
  comp  <- sample(nrow(mix), n_tracks, replace = TRUE, prob = mix$weight)
  shape <- rep(mix$shape[comp], n_ctrl)
  scale <- rep(mix$scale[comp], n_ctrl)
  kappa <- if (use_ta) mix$kappa[comp] else rep(0, n_tracks)
  # start positions: random points in cells drawn from start (default: uniform)
  p0 <- if (is.null(start)) as.numeric(is.finite(lw)) else as.numeric(as.matrix(start, wide = TRUE))
  p0[!is.finite(p0) | !is.finite(lw)] <- 0
  ci <- sample(length(p0), n_tracks, replace = TRUE, prob = p0)
  x  <- xmin + ((ci - 1) %/% nr + stats::runif(n_tracks)) * rx
  y  <- ymax - ((ci - 1) %% nr + stats::runif(n_tracks)) * ry
  hd <- stats::runif(n_tracks, -pi, pi)  # heading of the previous step
  alive <- rep(TRUE, n_tracks)           # FALSE once stopped by tol_outside
  # paths of the first keep_tracks tracks (row 1 = start)
  nk <- min(keep_tracks, n_tracks)
  if (nk > 0) {
    px <- py <- matrix(NA_real_, n_steps + 1, nk)
    px[1, ] <- x[seq_len(nk)]
    py[1, ] <- y[seq_len(nk)]
  }
  # occupancy of the first and second half of the recorded steps
  counts <- matrix(0, length(lw), 2)
  half   <- burn_in + (n_steps - burn_in) / 2
  for (t in seq_len(n_steps)) {
    sl  <- stats::rgamma(n_tracks * n_ctrl, shape = shape, scale = scale)
    ta  <- stats::runif(n_tracks * n_ctrl, -pi, pi)
    dir <- hd + ta
    xe  <- x + sl * cos(dir)
    ye  <- y + sl * sin(dir)
    ce  <- cell_of(xe, ye)
    lp  <- lw[ce]
    lp[is.na(lp)] <- -Inf
    # stop tracks with too much of the movement kernel outside the map
    if (!is.null(tol_outside))
      alive <- alive & rowMeans(matrix(!is.finite(lp), n_tracks)) <= tol_outside
    lp  <- lp + kappa * cos(ta)  # kappa recycles over candidates (column-major)
    # Gumbel-max: candidate j chosen with probability proportional to exp(lp)
    j <- max.col(matrix(lp - log(-log(stats::runif(length(lp)))), n_tracks),
                 ties.method = "first")
    k <- seq_len(n_tracks) + (j - 1) * n_tracks
    mv <- is.finite(lp[k]) & alive  # all candidates outside (or stopped): stay
    x[mv]  <- xe[k][mv]
    y[mv]  <- ye[k][mv]
    hd[mv] <- dir[k][mv]
    if (nk > 0) {
      px[t + 1, ] <- ifelse(alive[seq_len(nk)], x[seq_len(nk)], NA)
      py[t + 1, ] <- ifelse(alive[seq_len(nk)], y[seq_len(nk)], NA)
    }
    # occupancy, Rao-Blackwellised: every candidate endpoint weighted by its
    # selection probability (same expectation as counting the chosen position,
    # far fewer empty cells); tracks that stayed put count their own cell
    if (t > burn_in && (t - burn_in) %% thin == 0) {
      h <- 1 + (t > half)
      P <- matrix(lp, n_tracks)
      P <- exp(P - P[cbind(seq_len(n_tracks), max.col(P, ties.method = "first"))])
      P <- P / rowSums(P)
      ok <- is.finite(P) & P > 0 & alive  # alive recycles over the rows (tracks)
      g  <- rowsum(P[ok], ce[ok])
      gi <- as.integer(rownames(g))
      counts[gi, h] <- counts[gi, h] + g[, 1]
      counts[, h] <- counts[, h] + tabulate(cell_of(x, y)[!mv & alive], nbins = length(lw))
    }
  }
  # to rasters (terra cells are row-major), each summing to 1
  to_rast <- function(v) {
    r <- w
    v <- as.vector(t(matrix(v, nr, nc)))
    v[!is.finite(terra::values(w, mat = FALSE))] <- NA
    terra::values(r) <- v / sum(v, na.rm = TRUE)
    r
  }
  out <- c(to_rast(counts[, 1] + counts[, 2]), to_rast(counts[, 1]), to_rast(counts[, 2]))
  names(out) <- c("ud", "half1", "half2")
  attr(out, "n_rec") <- n_tracks * floor((n_steps - burn_in) / thin)
  if (nk > 0)
    attr(out, "tracks") <- data.frame(track = rep(seq_len(nk), each = n_steps + 1),
                                      step  = rep(0:n_steps, nk),
                                      x = as.vector(px), y = as.vector(py),
                                      animal = rep(mix$ID[comp[seq_len(nk)]], each = n_steps + 1))
  out
}
