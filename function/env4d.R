#' =============================================================================
#' Helpers for depth-resolved environmental data (MODEL_4D = TRUE)
#' ENV_DATA[[month]] is a SpatRaster with the layers "variable@depth" for the depth-resolved
#' variables (ENV_VAR_3D) and "variable" for the 2D variables, which are stored once.
#' =============================================================================

# --- 1. Layer name of a depth-resolved variable at depth z (vectorised)
env_layer_name <- function(v, z) paste0(v, "@", z)

# --- 2. All variables at depth Z as a 2D stack, layers named after the variables
env_slice <- function(R, Z, ENV_VAR, ENV_VAR_3D){
  r <- R[[ifelse(ENV_VAR %in% ENV_VAR_3D, env_layer_name(ENV_VAR, Z), ENV_VAR)]]
  names(r) <- ENV_VAR
  return(r)
}

# --- 3. Synchronise the NAs across variables within each level, never across levels
# 2D variables keep the version synchronised at the shallowest level (valid wherever the ocean is valid)
env_sync_levels <- function(R, ENV_VAR, ENV_VAR_3D, DEPTH_LEVELS){
  s <- lapply(DEPTH_LEVELS, function(z) synchroniseNA(env_slice(R, z, ENV_VAR, ENV_VAR_3D)))
  
  # Reassemble in the original order: var@z1, var@z2, ... for depth-resolved variables, var for 2D variables
  r <- lapply(ENV_VAR, function(v){
    if(v %in% ENV_VAR_3D){
      y <- rast(lapply(s, function(l) l[[v]]))
      names(y) <- env_layer_name(v, DEPTH_LEVELS)
    } else {
      y <- s[[1]][[v]]
    }
    return(y)
  })
  return(rast(r))
}

# --- 4. Synchronise the NAs across months, level by level
# The mask of a level is built with the first depth-resolved variable; 2D variables use the mask of the shallowest level
env_sync_months <- function(ENV_DATA, ENV_VAR, ENV_VAR_3D, DEPTH_LEVELS){
  mask <- lapply(DEPTH_LEVELS, function(z){
    m <- synchroniseNA(rast(lapply(ENV_DATA, function(x) x[[env_layer_name(ENV_VAR_3D[1], z)]])))[[1]]
    terra::ifel(is.na(m), NA, 1)
  })
  mask_3d <- rast(mask)
  
  lapply(ENV_DATA, function(x){
    r <- lapply(ENV_VAR, function(v){
      if(v %in% ENV_VAR_3D){
        y <- x[[env_layer_name(v, DEPTH_LEVELS)]] * mask_3d
        names(y) <- env_layer_name(v, DEPTH_LEVELS)
      } else {
        y <- x[[v]] * mask[[1]]
        names(y) <- v
      }
      return(y)
    })
    return(rast(r))
  })
}

# --- 5. Values of all layers at the points XY (matrix: lon, lat), without the ID column
env_extract <- function(R, XY){
  v <- terra::extract(R, XY)
  return(as.matrix(v[, names(v) != "ID", drop = FALSE]))
}

# --- 6. Bracketing levels of each depth: index k of the last level <= depth and weight w of level k + 1
env_bracket <- function(DEPTH, DEPTH_LEVELS){
  k <- pmin(findInterval(DEPTH + 1e-9, DEPTH_LEVELS), length(DEPTH_LEVELS) - 1)
  w <- (DEPTH - DEPTH_LEVELS[k]) / (DEPTH_LEVELS[k + 1] - DEPTH_LEVELS[k])
  w[abs(w) < 1e-9] <- 0
  w[abs(w - 1) < 1e-9] <- 1
  return(list(k = k, w = w))
}

# --- 7. Predictors at the sample depths: linear interpolation between the two bracketing levels
# V: matrix of layer values (rows = samples, columns = layers named variable@depth or variable)
env_interp <- function(V, DEPTH, ENV_VAR, ENV_VAR_3D, DEPTH_LEVELS){
  b <- env_bracket(DEPTH, DEPTH_LEVELS)
  X <- matrix(NA_real_, nrow(V), length(ENV_VAR), dimnames = list(NULL, ENV_VAR))
  for(v in ENV_VAR){
    if(v %in% ENV_VAR_3D){
      c_lo <- match(env_layer_name(v, DEPTH_LEVELS[b$k]), colnames(V))
      c_hi <- match(env_layer_name(v, DEPTH_LEVELS[b$k + 1]), colnames(V))
      if(anyNA(c_lo) | anyNA(c_hi)) stop("env_interp: layer of ", v, " not found")
      lo <- V[cbind(seq_len(nrow(V)), c_lo)]
      hi <- V[cbind(seq_len(nrow(V)), c_hi)]
      X[, v] <- ifelse(b$w == 0, lo, ifelse(b$w == 1, hi, (1 - b$w) * lo + b$w * hi))
    } else {
      X[, v] <- V[, v]
    }
  }
  return(X)
}

# --- 8. Predictions of a list of fitted models on one level of one month
# Valid cells = all selected predictors valid at this level (2D variables mask every level)
env_predict_level <- function(R, Z, VARS, VARS_3D, FITS, DEPTH_AS_PREDICTOR){
  
  v <- terra::values(env_slice(R, Z, VARS, VARS_3D), dataframe = TRUE)
  ok <- which(stats::complete.cases(v))
  ############
  if(length(ok) == 0) return(list(ok = ok, pred = matrix(numeric(0), nrow = 0, ncol = length(FITS))))
  ############
  d <- v[ok, , drop = FALSE]
  if(DEPTH_AS_PREDICTOR) d$depth <- Z
  
  pred <- vapply(FITS, function(f) predict(f, d)$.pred, numeric(nrow(d)))
  
  return(list(ok = ok, pred = matrix(pred, nrow = nrow(d))))
}

# --- 8b. Predictions of a list of fitted models on all levels of one month
# The valid cells of all levels are stacked in one table, so that each model is called
# once per month instead of once per level (same predictions, less workflow overhead)
# Returns idx (matrix: cell, level index) and pred (matrix: rows of idx x models)
env_predict_month <- function(R, LEVELS, VARS, VARS_3D, FITS, DEPTH_AS_PREDICTOR){
  
  # Valid cells of each level (all selected predictors valid at this level)
  d <- lapply(seq_along(LEVELS), function(zi){
    v <- terra::values(env_slice(R, LEVELS[zi], VARS, VARS_3D), dataframe = TRUE)
    ok <- which(stats::complete.cases(v))
    v <- v[ok, , drop = FALSE]
    if(DEPTH_AS_PREDICTOR) v$depth <- rep(LEVELS[zi], length(ok))
    return(list(v = v, idx = cbind(ok, rep(zi, length(ok)))))
  })
  
  # Stack the levels
  idx <- do.call(rbind, lapply(d, function(x) x$idx))
  d <- do.call(rbind, lapply(d, function(x) x$v))
  if(nrow(d) == 0) return(list(idx = idx, pred = matrix(numeric(0), nrow = 0, ncol = length(FITS))))
  
  # One prediction per model on the stacked table
  pred <- vapply(FITS, function(f) predict(f, d)$.pred, numeric(nrow(d)))
  
  return(list(idx = idx, pred = matrix(pred, nrow = nrow(d))))
}

# --- 9. Check whether the 4D predictors have their deepest common depth deeper than the deepest depth level specified
env_check_levels <- function(R, ENV_VAR_3D, DEPTH_LEVELS){
  zmax <- sapply(ENV_VAR_3D, function(v){
    n <- sapply(DEPTH_LEVELS, function(z) terra::global(R[[env_layer_name(v, z)]], "notNA")[1, 1])
    if(all(n == 0)) NA_real_ else max(DEPTH_LEVELS[n > 0])
  })
  names(zmax) <- ENV_VAR_3D
  zc <- min(zmax, na.rm = TRUE)
  if(anyNA(zmax) || any(DEPTH_LEVELS > zc))
    stop("MODEL_4D: some DEPTH_LEVELS are deeper than the shallowest common depth of the depth-resolved predictors (", zc, " m).\n",
         paste(names(zmax), zmax, collapse = "; "), "\nReduce DEPTH_LEVELS to <= ", zc, " m or change the predictors.")
  invisible(zmax)
}
