# Covariate structure metrics: scale of heterogeneity, gradient concentration and
# track exposure, i.e. properties of the landscape that the Langevin likelihood
# (drift = beta * grad c) is sensitive to when integrated along bridges (DGE).

#' Gradient of each covariate layer (central differences)
#'
#' @param r SpatRaster (planar; units of the CRS, e.g. km)
#' @return list of SpatRasters: gx, gy (d c / d x, d c / d y)
grad_rast <- function(r) {
  rx <- terra::res(r)[1]; ry <- terra::res(r)[2]
  # focal rows run north -> south
  wx  <- matrix(c(0, 0, 0, -1, 0, 1, 0, 0, 0), 3, byrow = TRUE) / (2 * rx)
  wy  <- matrix(c(0, 1, 0,  0, 0, 0, 0, -1, 0), 3, byrow = TRUE) / (2 * ry)
  lapply(list(gx = wx, gy = wy),
         function(w) terra::focal(r, w, fun = "sum", na.rm = FALSE))
}

#' Isotropic autocorrelation range of a single-layer raster (FFT, NA-aware)
#'
#' Correlogram from the zero-padded FFT of the centred field, divided by the
#' number of overlapping (non-NA) cell pairs at each lag; radially averaged.
#' @param r      single-layer SpatRaster
#' @param thresh correlation that defines the range (default 1/e: e-folding)
#' @param min_overlap lags with fewer than this share of the max pair count are dropped
#' @return distance (CRS units) where the correlogram first falls below
#'         `thresh`; NA if it never does within the usable lags (field
#'         correlated over the whole window, e.g. a smooth trend)
acf_range <- function(r, thresh = exp(-1), min_overlap = 0.25) {
  z  <- terra::as.matrix(r, wide = TRUE)
  m  <- !is.na(z)
  z  <- z - mean(z[m]); z[!m] <- 0
  nr <- nrow(z); nc <- ncol(z)
  pad <- function(a) { p <- matrix(0, 2 * nr, 2 * nc); p[1:nr, 1:nc] <- a; p }
  num <- Re(fft(Mod(fft(pad(z)))^2, inverse = TRUE))
  den <- Re(fft(Mod(fft(pad(m * 1)))^2, inverse = TRUE))
  # lag distances (fft order: 0, +, -)
  lr  <- c(0:(nr - 1), -nr:-1) * terra::res(r)[2]
  lc  <- c(0:(nc - 1), -nc:-1) * terra::res(r)[1]
  d   <- sqrt(outer(lr^2, lc^2, "+"))
  ok  <- den > min_overlap * max(den)
  rho <- (num / pmax(den, 1)) / (num[1, 1] / den[1, 1])
  # radial average in bins of one cell
  bin <- floor(d[ok] / terra::res(r)[1])
  rad <- tapply(rho[ok], bin, mean)
  dd  <- as.numeric(names(rad)) * terra::res(r)[1]
  i   <- which(rad < thresh)[1]
  if (is.na(i)) return(NA_real_)
  # linear interpolation between the bracketing bins
  approx(rad[c(i - 1, i)], dd[c(i - 1, i)], xout = thresh)$y
}

#' Share of the landscape holding a given share of the total gradient magnitude
#'
#' Small values = gradient (i.e. drift information) concentrated in few cells
#' (clustered / patchy covariate, e.g. reservoirs); 0.5 = uniform.
#' @param g vector of |grad c| over cells
#' @param p share of total gradient magnitude (default 0.5)
area_share <- function(g, p = 0.5) {
  g <- sort(g[is.finite(g)], decreasing = TRUE)
  which(cumsum(g) >= p * sum(g))[1] / length(g)
}

#' Landscape metrics of covariate structure, one row per layer
#'
#' @param r       SpatRaster of covariates (planar, km)
#' @param hot_q   quantile of |grad c| above which a cell is a gradient hotspot
#' @return data.frame: cov, sd, rms_grad, l_grad (sd / RMS|grad|: length over
#'         which the covariate changes by one sd), l_acf (1/e autocorrelation
#'         range: typical patch / feature size), a50 (area share holding half of the total
#'         |grad c|), hot_area (mean area of contiguous hotspot patches, km^2)
cov_structure <- function(r, hot_q = 0.9) {
  g <- grad_rast(r)
  do.call(rbind, lapply(names(r), function(k) {
    gm  <- sqrt(g$gx[[k]]^2 + g$gy[[k]]^2)
    gv  <- terra::values(gm, mat = FALSE)
    sdk <- terra::global(r[[k]], "sd", na.rm = TRUE)[[1]]
    rms_grad <- sqrt(mean(gv^2, na.rm = TRUE))
    # hotspot patches (rook neighbours)
    hot <- terra::classify(gm >= quantile(gv, hot_q, na.rm = TRUE), cbind(0, NA))
    pat <- terra::patches(hot, directions = 4)
    n_pat <- length(unique(na.omit(terra::values(pat, mat = FALSE))))
    data.frame(cov      = k,
               sd       = sdk,
               rms_grad = rms_grad,
               l_grad   = sdk / rms_grad,
               l_acf    = acf_range(r[[k]]),
               a50      = area_share(gv),
               hot_area = sum(!is.na(terra::values(hot))) * prod(terra::res(r)) / n_pat)
  }))
}

#' Track exposure to covariate gradients, one row per layer x interval
#'
#' @param r      SpatRaster of covariates (planar CRS in km; terra::distance
#'               converts from the CRS units, so a unit-free "local" CRS is not supported)
#' @param tracks named list of tracks (one per fix interval; names = interval
#'               labels) with x, y and step (distance to next fix, NA on last)
#' @param hot_q  quantile of |grad c| defining hotspots (as in cov_structure)
#' @return data.frame: cov, interval, n_steps, step_med (km), grad_exposure
#'         (RMS|grad c| at fixes / RMS|grad c| over the landscape: < 1 = tracks
#'         sit where the covariate is flat), d_hot_med (median distance of fixes
#'         to the nearest hotspot, km), p_reach (share of steps whose start is
#'         within one step length of a hotspot: steps that can carry drift
#'         information from it)
track_exposure <- function(r, tracks, hot_q = 0.9) {
  g <- grad_rast(r)
  do.call(rbind, lapply(names(r), function(k) {
    gm    <- sqrt(g$gx[[k]]^2 + g$gy[[k]]^2)
    gv    <- terra::values(gm, mat = FALSE)
    hot   <- terra::classify(gm >= quantile(gv, hot_q, na.rm = TRUE), cbind(0, NA))
    d_hot <- terra::distance(hot, unit = "km")
    rms_land <- sqrt(mean(gv^2, na.rm = TRUE))
    do.call(rbind, Map(function(tr, lab) {
      xy  <- as.matrix(tr[, c("x", "y")])
      g_i <- terra::extract(gm, xy)[[1]]
      d_i <- terra::extract(d_hot, xy)[[1]]
      st  <- !is.na(tr$step)
      data.frame(cov           = k,
                 interval      = lab,
                 n_steps       = sum(st),
                 step_med      = median(tr$step[st]),
                 grad_exposure = sqrt(mean(g_i^2, na.rm = TRUE)) / rms_land,
                 d_hot_med     = median(d_i, na.rm = TRUE),
                 p_reach       = mean(d_i[st] <= tr$step[st], na.rm = TRUE))
    }, tracks, names(tracks)))
  }))
}
