#' spatRast_to_covlist
#'
#' @param rast terra spatRaster Description of argument
#'
#' @return returns covariates as list formatted for BBIS fitting
#'
#' @export
spatRast_to_covlist <- function(rast) {
  xgrid  <- terra::xFromCol(rast, col = 1:terra::ncol(rast))
  ygrid  <- terra::yFromRow(rast, row = terra::nrow(rast):1)
  
  covlist <- lapply(seq_len(terra::nlyr(rast)), function(i) {
    z <- terra::as.matrix(rast[[i]], wide = TRUE)
    z <- t(apply(z, 2, rev))  # flip vertically then transpose (matches raster::as.matrix path)
    list(x = xgrid, y = ygrid, z = z)
  })
  names(covlist) <- names(rast)
  covlist
}


#' covlist_to_spatRast (inverse of spatRast_to_covlist)
#'
#' @param covlist list of list(x, y, z) covariates (z[i, j] at x[i], y[j])
#' @param crs     CRS of the grid (default "local": planar, unit-free)
#'
#' @return SpatRaster, one layer per covariate (names kept)
#'
#' @export
covlist_to_spatRast <- function(covlist, crs = "local") {
  r <- terra::rast(lapply(covlist, function(cv) {
    terra::rast(cbind(expand.grid(x = cv$x, y = cv$y), z = as.vector(cv$z)),
                type = "xyz", crs = crs)
  }))
  if (!is.null(names(covlist))) names(r) <- names(covlist)
  r
}
