#' =============================================================================
#' @name array_to_nc
#' @description Write CEPHALOPOD projection arrays to NetCDF.
#'
#'
#' =============================================================================


write_proj_netcdf <- function(vars,
                              fn_out,
                              lon,
                              lat,
                              depth,
                              month,
                              field_sd = NULL,
                              save_bootstraps = FALSE,
                              units = "",
                              longname = "CEPHALOPOD",
                              layer_depth_range = NULL,
                              compression = 4) {
  nlon <- length(lon)
  nlat <- length(lat)
  nz <- length(depth)
  nm <- length(month)
  st <- NULL
  
  # --- 1. Array with a bootstrap dimension [cell, depth, boot, month]: mean, SD (and NSD) over bootstraps
  boot <- names(vars)[vapply(vars, function(a) length(dim(a)) == 4, logical(1))]
  if (length(boot) > 1) stop("Only one array with a bootstrap dimension per file.")
  if (length(boot) == 1) {
    A <- vars[[boot]]; nb <- dim(A)[3]; vars[[boot]] <- NULL
    B <- aperm(A, c(1, 2, 4, 3)); dim(B) <- c(prod(dim(A)[-3]), nb)
    n <- rowSums(!is.na(B)); mu <- rowMeans(B, na.rm = TRUE); s <- sqrt(rowSums((B - mu)^2, na.rm = TRUE) / (n - 1)); rm(B)
    mu[n == 0] <- NA
    s[n < 2] <- NA
    st <- list(mean = array(mu, dim(A)[-3]), sd = array(s, dim(A)[-3]))
    if (!is.null(field_sd)){
      st$nsd <- sweep(st$sd, 2, field_sd, "/")
    } 
    vars <- c(st, vars)
    if (save_bootstraps){
      vars[[boot]] <- A
    } 
    rm(A)
  }
  
  # --- 2. Dimension checks
  for (v in names(vars)) {
    d <- dim(vars[[v]])
    if (d[1] != nlon * nlat || d[2] != nz || d[length(d)] != nm){
      stop("Dimension mismatch for '", v, "': ", paste(d, collapse = " x "), " vs ", nlon * nlat, " cells, ", nz, " depths, ", nm, " months.")
    }
  }
  
  # --- 3. Dimensions and variables
  dims <- list(ncdf4::ncdim_def("lon", "degrees_east", lon, longname = "Longitude"),
               ncdf4::ncdim_def("lat", "degrees_north", lat, longname = "Latitude"),
               ncdf4::ncdim_def("depth", "m", depth, longname = "Depth"),
               ncdf4::ncdim_def("month", "1", month, longname = "Calendar month"))
  if (save_bootstraps && length(boot) == 1){
    dim_boot <- ncdf4::ncdim_def("bootstrap", "1", seq_len(nb), longname = "Bootstrap replicate")
  }
  defs <- lapply(names(vars), function(v) {
    b4 <- length(dim(vars[[v]])) == 4
    ncdf4::ncvar_def(v,
                     if (v %in% c("nsd", "mess")) "1" else units,
                     if (b4) c(dims, list(dim_boot)) else dims,
                     missval = -9999,
                     longname = paste(longname, v),
                     prec = "double",
                     chunksizes = if (b4) c(nlon, nlat, 1, 1, 1) else c(nlon, nlat, 1, 1),
                     compression = compression)
  })
  names(defs) <- names(vars)
  
  # --- 4. Write: terra cell order (row major, north -> south) -> [lon west -> east, lat south -> north]
  to_lonlat <- function(x) { 
    mat <- t(matrix(x, nrow = nlat, ncol = nlon, byrow = TRUE)[nlat:1, , drop = FALSE])
    mat[is.na(mat)] <- -9999
    mat 
    }
  nc <- ncdf4::nc_create(fn_out, defs)
  for (v in names(vars)) {
    a <- vars[[v]]
    b4 <- length(dim(a)) == 4
    for (m in seq_len(nm)) {
      for (z in seq_len(nz)) {
        if (b4) {
          for (k in seq_len(dim(a)[3])) ncdf4::ncvar_put(nc, defs[[v]], to_lonlat(a[, z, k, m]), start = c(1, 1, z, m, k), count = c(nlon, nlat, 1, 1, 1))
        } else {
          ncdf4::ncvar_put(nc, defs[[v]], to_lonlat(a[, z, m]), start = c(1, 1, z, m), count = c(nlon, nlat, 1, 1))
        }
      }
    }
  }
  ncdf4::ncatt_put(nc, 0, "Conventions", "CF-1.10")
  ncdf4::ncatt_put(nc, "depth", "positive", "down")
  ncdf4::ncatt_put(nc, "depth", "axis", "Z")
  if (!is.null(layer_depth_range)) {
    ncdf4::ncatt_put(nc, "depth", "bounds", paste(layer_depth_range, collapse = ", "))
  }
  ncdf4::nc_close(nc)
  invisible(st)
}

