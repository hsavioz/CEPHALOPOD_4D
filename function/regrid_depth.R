#' =============================================================================
#' @name regrid_depth
#' @description Linear interpolation, cell by cell, of an array (lon, lat, depth) onto new depth levels.
#' No extrapolation: levels outside the native depth range, or next to an NA native level, are NA.
#' @param A array (lon, lat, native depth)
#' @param depth native depths (m)
#' @param levels target depths (m)
#' @return array (lon, lat, level)

regrid_depth <- function(A, depth, levels){
  
  # --- 1. Sort the native depths from the surface to the bottom
  depth <- as.numeric(depth)
  o <- order(depth)
  depth <- depth[o]
  A <- A[, , o, drop = FALSE]
  n <- length(depth)
  
  # --- 2. Interpolate level by level
  out <- array(NA_real_, dim = c(dim(A)[1:2], length(levels)))
  for(j in seq_along(levels)){
    z <- levels[j]
    if(z < depth[1] - 1e-6 | z > depth[n] + 1e-6) next # outside the native range: NA
    k <- findInterval(z + 1e-6, depth) # last native depth <= z
    if(abs(depth[k] - z) < 1e-6){
      out[, , j] <- A[, , k] # native depth: copied, even if the next level is NA
    } else {
      w <- (z - depth[k]) / (depth[k + 1] - depth[k])
      out[, , j] <- (1 - w) * A[, , k] + w * A[, , k + 1]
    }
  }
  return(out)
}