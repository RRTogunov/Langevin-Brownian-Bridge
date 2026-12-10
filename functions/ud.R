#' Normalise a raster to sum to 1
#' @param r SpatRaster (non-negative)
#' @return SpatRaster summing to 1 over finite cells
normalise_ud <- function(r) {
  r / terra::global(r, "sum", na.rm = TRUE)[[1]]
}

#' Stationary UD from habitat-selection coefficients
#'
#' Naive UD w = exp(beta . c) by default. With a step kernel psi (e.g. the one
#' implied by a fitted iSSF, ssf_kernel()), the Barnett & Moorcroft (2008)
#' steady state (reviewed in Potts & Borger 2022, J Anim Ecol)
#'   u(x) propto w(x) * sum_z psi(x - z) w(z)
#' i.e. the habitat weight at x times the habitat weight within a step of x.
#'
#' @param beta      numeric vector named by covariate (names must match layers;
#'                  unnamed = taken in layer order)
#' @param cov_stack SpatRaster of covariates the betas were estimated on
#' @param kernel    NULL (naive UD) or a 2-D step kernel matrix on the grid of
#'                  cov_stack (convolved with potential_GPU(), in
#'                  case_studies/reindeer/R/kernelSmoothing.R)
#' @param device    torch device for the convolution ("cpu" or "cuda")
#' @return single-layer SpatRaster, normalised to sum 1
ud_from_beta <- function(beta, cov_stack, kernel = NULL, device = "cpu") {
  beta <- unlist(beta)
  b <- if (is.null(names(beta))) setNames(as.numeric(beta), names(cov_stack))
       else setNames(as.numeric(beta), names(beta))[names(cov_stack)]
  if (anyNA(b)) stop("ud_from_beta: betas missing for layer(s): ",
                     paste(names(cov_stack)[is.na(b)], collapse = ", "))
  w <- normalise_ud(exp(sum(cov_stack * b)))
  if (is.null(kernel)) return(w)
  # psi * w by FFT, in double (w spans many orders of magnitude), with w = 0 outside
  # the study area. Not renormalised: for steps kept inside the area (redistribution
  # normalised over the area), detailed balance gives u propto w (psi * w) with the
  # plain convolution; dividing by the kernel mass on valid cells would over-weight
  # cells near the edge (checked against ssf_simulate_ud(): TV 0.017 vs 0.037 at 1 km)
  conv <- potential_GPU(w, kernel = kernel, device = device, dtype = "double",
                        renormalise = FALSE)
  normalise_ud(w * terra::clamp(conv, lower = 0, values = TRUE))  # clamp FFT round-off
}

#' Mean UD across a set of fits (e.g. CV folds), renormalised
#'
#' @param beta_list  list of named beta vectors (non-finite ones are dropped)
#' @param cov_stacks one SpatRaster used for all, or a list parallel to beta_list
#' @param kernels    NULL (naive UDs), one kernel matrix for all, or a list
#'                   parallel to beta_list (see ud_from_beta())
#' @param device     torch device for the convolutions
#' @return SpatRaster (sum 1), or NULL if no finite betas
mean_ud <- function(beta_list, cov_stacks, kernels = NULL, device = "cpu") {
  if (inherits(cov_stacks, "SpatRaster"))
    cov_stacks <- rep(list(cov_stacks), length(beta_list))
  if (is.null(kernels) || is.matrix(kernels))
    kernels <- rep(list(kernels), length(beta_list))
  ok <- vapply(beta_list, function(b) all(is.finite(unlist(b))), logical(1))
  if (!any(ok)) return(NULL)
  uds <- terra::rast(Map(ud_from_beta, beta_list[ok], cov_stacks[ok], kernels[ok],
                         MoreArgs = list(device = device)))
  normalise_ud(terra::mean(uds))
}

#' Overlap between two UD rasters (same grid)
#' @param r1,r2 SpatRasters; negatives (smoothing round-off) clamped to 0, each
#'              normalised to probability mass over cells finite in both
#' @return c(spearman, BA = Bhattacharyya affinity sum(sqrt(p q)),
#'           D = Schoener's D = 1 - TV, with TV = 1/2 sum|p - q|)
ud_overlap <- function(r1, r2) {
  v  <- stats::na.omit(cbind(terra::values(r1, mat = FALSE), terra::values(r2, mat = FALSE)))
  a  <- pmax(v[, 1], 0); b <- pmax(v[, 2], 0)      # clamp smoothing negatives
  p  <- a / sum(a);      q <- b / sum(b)           # normalise to prob mass
  c(spearman = stats::cor(a, b, method = "spearman"),
    BA       = sum(sqrt(p * q)),                   # Bhattacharyya affinity
    D        = 1 - 0.5 * sum(abs(p - q)))          # Schoener's D  ( = VI )
}
