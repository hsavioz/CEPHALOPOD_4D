#' =============================================================================
#' @name query_env
#' @description This function appends the query output with environmental values 
#' extracted from rasters at the sampling stations. It also updates the query object 
#' with cleaned data (removing duplicate stations, handling missing values) and 
#' filters samples based on a minimum sample size criterion.
#'
#' The function utilizes the terra library for raster extraction and spatial operations.
#' It ensures environmental data is correctly matched to the biological observations.
#' If necessary, the function retrieves environmental data from the nearest valid cell.
#'
#' @param FOLDER_NAME A character string indicating the folder containing the output.
#' @param SUBFOLDER_NAME A list of subfolders to parallelize the process on.
#'
#' @return A data frame (X) of environmental values at the sampling stations.
#' @return Updated data frames (Y and S) with duplicate stations removed.
#' @return The updated QUERY object saved to a QUERY.RData file.
#' @return An updated list of subfolders based on the minimum sample size criterion.
#'

query_env <- function(FOLDER_NAME = NULL, SUBFOLDER_NAME = NULL) {
  
  # --- 1. Initialize function
  set.seed(123)  # Set seed for reproducibility
  
  # --- 1.1. Start logging process
  sinkfile <- log_sink(FILE = file(paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/log.txt"), open = "a"),
                       START = TRUE)
  message(paste(Sys.time(), "******************** START : query_env ********************"))
  
  # --- 1.2. Load metadata and previous query
  load(paste0(project_wd, "/output/", FOLDER_NAME, "/CALL.RData"))
  load(paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/QUERY.RData"))
  
  # --- 1.3. Get environmental feature names
  CALL$ENV_DATA <- lapply(CALL$ENV_DATA, function(x) terra::rast(x)) # Unpack the rasters first
  if(CALL$MODEL_4D) {
    features_name <- CALL$ENV_VAR
  } else {
    features_name <- names(CALL$ENV_DATA[[1]])
  }
  
  # --- 1.4. keep the original observations
  QUERY[["OBS_ORIGINAL"]] <- data.frame(decimallongitude = as.numeric(QUERY$S$decimallongitude),
                                        decimallatitude = as.numeric(QUERY$S$decimallatitude),
                                        depth = suppressWarnings(as.numeric(QUERY$S$depth)),
                                        month = suppressWarnings(as.numeric(QUERY$S$month)),
                                        year = suppressWarnings(as.numeric(QUERY$S$year)),
                                        value = QUERY$Y$measurementvalue)

  # --- 2. Re-grid sample to raster resolution and filter invalid rows
  # Each sample is moved to the centre of the predictor cell that contains it
  res <- terra::res(CALL$ENV_DATA[[1]])[1]  # Resolution of raster
  sample <- QUERY$S %>%
    cbind(QUERY$Y) %>%
    mutate(profile = paste(decimallongitude, decimallatitude, year, month)) %>% # original profile, before binning
    dplyr::filter(!is.na(decimallatitude) & !is.na(decimallongitude) & !is.na(month)) # Remove rows with NA in lat, long, or month
  
  r0 <- CALL$ENV_DATA[[1]]
  cell <- terra::cellFromXY(r0, as.matrix(sample[, c("decimallongitude", "decimallatitude")]))
  sample <- sample[!is.na(cell), ] # outside the predictor extent
  xy <- terra::xyFromCell(r0, cell[!is.na(cell)])
  sample$decimallongitude <- xy[, 1]
  sample$decimallatitude <- xy[, 2]
  
  # --- 2.1. 4D: keep the samples inside the depth range of the vertical grid
  if (CALL$MODEL_4D) {
    n0 <- nrow(sample)
    sample <- sample %>% 
      mutate(depth = as.numeric(depth)) %>% 
      dplyr::filter(!is.na(depth) & depth >= min(CALL$DEPTH_LEVELS) & depth <= max(CALL$DEPTH_LEVELS))
    message(paste("Removed", n0 - nrow(sample), "of", n0, "samples outside the depth range of DEPTH_LEVELS."))
  }
  
  # --- 2.3. Early return if insufficient data
  if (nrow(sample) <= CALL$SAMPLE_SELECT$MIN_SAMPLE) {
    log_sink(FILE = sinkfile, START = FALSE)
    return(NULL)
  }
  
  # --- 3. Group by coordinates and month (and depth in 4D), aggregate duplicate samples
  keys <- c("decimallongitude", "decimallatitude", "month")
  if (CALL$MODEL_4D) keys <- c(keys, "depth")

  S <- sample %>%
    dplyr::select(-names(QUERY$Y)) %>%
    group_by(across(all_of(keys))) %>%
    reframe(across(!profile, ~ str_flatten(unique(.x), collapse = ";")),
            n_raw = dplyr::n(),
            n_profiles = dplyr::n_distinct(profile)) %>% 
    mutate(ID = row_number())  # Generate new row IDs
  
  # --- 4. Average biological measurement per group of identical coordinates, month (and depth in 4D)
  Y <- sample %>%
    dplyr::select(all_of(keys), names(QUERY$Y)) %>%
    group_by(across(all_of(keys))) %>%
    reframe(across(everything(), \(x) mean(x, na.rm = TRUE)), .groups = "drop") %>%
    dplyr::select(names(QUERY$Y))
  # --- 4.1. Spread of the measurements within each bin
  value_sd <- sample %>%
    group_by(across(all_of(keys))) %>%
    reframe(value_sd = sd(measurementvalue, na.rm = TRUE)) %>%
    dplyr::pull(value_sd)
  # --- 4.2. Keep the binned samples, before removals and thinning
  QUERY[["OBS_BINNED"]] <- data.frame(S[, intersect(c("ID", "decimallongitude", "decimallatitude", "depth", "month", "year", "n_raw", "n_profiles"), names(S))],
                                      value = Y$measurementvalue,
                                      value_sd = value_sd)
  
  # --- 5. Extract environmental data for the sampling stations
  if (CALL$MODEL_4D) {
    # --- 5.1. 4D: month by month, all layers at once, then linear interpolation to the sample depth
    X <- matrix(NA_real_, nrow = nrow(S), ncol = length(features_name), dimnames = list(NULL, features_name))
    
    for (m in sort(unique(as.numeric(S$month)))) {
      idx <- which(as.numeric(S$month) == m)
      features <- CALL$ENV_DATA[[m]]
      
      xy <- as.matrix(S[idx, c("decimallongitude", "decimallatitude")])
      X_m <- env_interp(env_extract(features, xy), S$depth[idx], features_name, CALL$ENV_VAR_3D, CALL$DEPTH_LEVELS)
      
      # --- 5.2. Land cell (shallowest level NA): nearest ocean cell within 500 km
      # A sample in an ocean cell below the predictor seafloor is not moved, it is removed below
      ref <- features[[env_layer_name(CALL$ENV_VAR_3D[1], CALL$DEPTH_LEVELS[1])]]
      for (i in which(!complete.cases(X_m))) {
        xy_i <- xy[i, , drop = FALSE]
        if (is.na(env_extract(ref, xy_i)[1, 1])) {
          r_dist <- terra::distance(ref, terra::vect(as.data.frame(xy_i), geom = c("decimallongitude", "decimallatitude"), crs = "+proj=longlat +datum=WGS84"))
          r_dist[is.na(terra::values(ref))] <- NA  # Exclude areas with NA values
          r_dist[r_dist > 500e3] <- NA
          if (any(!is.na(terra::values(r_dist)))) {
            nearest_idx <- where.min(r_dist)
            V_i <- as.matrix(terra::extract(features, nearest_idx[1, 2]))
            X_m[i, ] <- env_interp(V_i, S$depth[idx[i]], features_name, CALL$ENV_VAR_3D, CALL$DEPTH_LEVELS)
          }
        }
      }
      X[idx, ] <- X_m
    }
    
    # Land too far inland, or sample below the predictor seafloor
    to_remove <- which(!complete.cases(X))
    
  } else {
    # --- 5.3. 3D
    X <- matrix(NA, nrow = nrow(S), ncol = length(features_name))
    to_remove <- NULL
    
    for (j in seq_len(nrow(S))) {
      month <- as.numeric(S$month[j])
      features <- CALL$ENV_DATA[[month]]
      
      xy <- S[j, c("decimallongitude", "decimallatitude")] %>% as.data.frame()
      
      # Extract environmental data using terra::extract
      env_values <- terra::extract(features, xy)[-1]
      
      # If any NA values, find the nearest non-NA cell
      if (is.na(sum(env_values))) {
        r_dist <- terra::distance(features[[1]], 
                                  terra::vect(xy, geom = c("decimallongitude", "decimallatitude"), crs="+proj=longlat +datum=WGS84"))  # Distance to points
        non_na_mask <- !is.na(terra::values(features[[1]]))
        r_dist[!non_na_mask] <- NA  # Exclude areas with NA values
        r_dist[r_dist > 500e3] <- NA
        
        if (any(!is.na(terra::values(r_dist)))) {
          nearest_idx <- where.min(r_dist) # Find the nearest valid cell
          env_values <- terra::extract(features, nearest_idx[1,2]) # Extract from the first min cell ID
        } else {
          to_remove <- c(to_remove, j)  # Mark row for removal if too far inland
        }
      } # End if NA
      
      X[j, ] <- unlist(env_values)
    } # End j nrow(S) loop
  }
  
  X <- as.data.frame(X)
  colnames(X) <- features_name
  
  # --- 6. Remove rows without valid environmental data
  if (length(to_remove) > 0) {
    S <- S[-to_remove, ]
    Y <- Y[-to_remove, ]
    X <- X[-to_remove, ]
    message(paste("Removed", length(to_remove), "rows due to missing environmental data."))
  }
  
  # --- 6.1. 4D: sample depth as an explicit predictor
  if (CALL$MODEL_4D & isTRUE(CALL$DEPTH_AS_PREDICTOR)) X$depth <- as.numeric(S$depth)
  
  # --- 7. Environmental thinning
  # We keep one observation per environmental space bin
  # Recommended for large datasets only, alleviates bias in the environmental space
  QUERY[["THINNED_ID"]] <- integer(0) # S$ID of the samples removed by the thinning
  
  # --- 7.0. 4D: environmental thinning would average samples from different depths, it is not used
  if (CALL$MODEL_4D & !is.null(CALL$ENV_THINNING)) {
    message("ENV_THINNING is not used in 4D.")
    CALL$ENV_THINNING <- NULL
  }
  
  # --- 7.1. Testing if inputs are right
  input_test <- lapply(CALL$ENV_THINNING, function(x)(x %in% CALL$ENV_VAR))
  
  # --- 7.2. Perform the thinning
  if(length(grep(FALSE, input_test)) == 0 & !is.null(CALL$ENV_THINNING)){
    # --- 7.2.1. Build the environmental space
    env_space <- terra::values(features) %>% as.data.frame() %>% 
      dplyr::select(CALL$ENV_THINNING) %>% 
      apply(., 2, function(x){quantile(x, seq(0,1,0.01), na.rm = T)}) %>% 
      as.data.frame()
    
    # --- 7.2.2. Identify unique bins
    X_env_space_id <- X %>% 
      dplyr::select(CALL$ENV_THINNING) %>% 
      mutate_all(., function(x){
        bin = quantile(x, seq(0,1, length.out = CALL$ENV_THINNING_BINS), na.rm = T)
        cut(x, breaks = bin, include.lowest = T, labels = F)
      })
    
    # --- 7.2.3. Subset the occurrence per bin
    to_group <- X_env_space_id %>% 
      mutate(id = row_number()) %>% 
      dplyr::group_by_at(CALL$ENV_THINNING) %>% 
      mutate(group_id = cur_group_id()) %>% .$group_id
    
    # --- 7.2.4. Apply the thinning on the input data
    # Biological target and features value is averaged per bin
    # Location and metadata is drawn from the first sample as they have the same feature associated anyway
    if (length(to_group) > 0) {
      S_thinned <- cbind(S, to_group) %>% 
        group_by(to_group) %>% 
        slice_sample(n = 1) %>% 
        ungroup() %>% 
        dplyr::select(-to_group)
      QUERY[["THINNED_ID"]] <- setdiff(S$ID, S_thinned$ID)
      S <- S_thinned
      
      Y_thinned <- cbind(Y, to_group) %>% 
        group_by(to_group) %>% 
        summarize_all(median) %>% 
        ungroup() %>% 
        dplyr::select(-to_group)
      Y <- Y_thinned
      
      X_thinned <- cbind(X, to_group) %>% 
        group_by(to_group) %>% 
        summarize_all(median) %>% 
        ungroup() %>% 
        dplyr::select(-to_group)
      X <- X_thinned
      
      message(paste("Keeping only", nrow(S), "rows in unique environmental space bins."))
    }
  } else {
    message("ENVIRONMENTAL THINNING: could not perform the environmental thinning as the specified features are not part of the inputs \n")
  }
  
  # --- 7.3. Vertical bias correction (4D only)
  if (CALL$MODEL_4D) {
    
    # --- 7.3.1. Depth bin of each sample
    S$depth_bin <- depth_bin(S$depth, CALL$DEPTH_BIN_EDGES)
    message("DEPTH BINS: samples per bin before thinning: ",
            paste(names(table(S$depth_bin)), table(S$depth_bin), sep = ":", collapse = " "))
    QUERY[["DEPTH_PRE"]] <- as.numeric(S$depth) # grouped samples before the depth thinning
    
    # --- 7.3.2. Depth thinning (S, X, Y subset with the same rows)
    if (CALL$DEPTH_THINNING) {
      N <- CALL$DEPTH_THINNING_N
      if (is.null(N)) N <- depth_thin_default(S$depth_bin)
      keep <- depth_thin_keep(S$depth_bin, N)
      QUERY[["THINNED_ID"]] <- c(QUERY[["THINNED_ID"]], S$ID[-keep])
      S <- S[keep, ]
      X <- X[keep, , drop = FALSE]
      Y <- Y[keep, , drop = FALSE]
      message("DEPTH THINNING: cap of ", N, " per bin, kept ", length(keep), " samples. After thinning: ",
              paste(names(table(S$depth_bin)), table(S$depth_bin), sep = ":", collapse = " "))
    }
    
    # --- 7.3.3. Case weights (computed once, after the thinning)
    if (CALL$CASE_WEIGHTS) {
      S$weight <- depth_weights(S$depth_bin, CALL$CASE_WEIGHTS_MAX)
      message("CASE WEIGHTS: min ", signif(min(S$weight), 3), ", max ", signif(max(S$weight), 3), ", ratio ", signif(max(S$weight) / min(S$weight), 3))
    } else {
      S$weight <- 1
    }
  }
  
  # --- 8. Filter out rare species (only for proportion data)
  if (CALL$DATA_TYPE == "proportions") {
    target_filter <- apply(Y, 2, function(x) sum(!is.na(x)))
    valid_targets <- which(target_filter >= CALL$SAMPLE_SELECT$MIN_SAMPLE)
    
    sample_filter <- rowSums(!is.na(Y[, valid_targets]))
    valid_samples <- which(sample_filter > 0)
    
    Y <- Y[valid_samples, valid_targets]
    X <- X[valid_samples, ]
    S <- S[valid_samples, ]
    
    # Normalize proportions data
    Y <- t(apply(Y, 1, function(row) row / sum(row, na.rm = TRUE)))
    
    # Update species selection in CALL object
    CALL$SP_SELECT <- colnames(Y)
    CALL$ENV_DATA <- lapply(CALL$ENV_DATA, function(x) terra::wrap(x)) # Pack the rasters before saving
    
    save(CALL, file = paste0(project_wd, "/output/", FOLDER_NAME, "/CALL.RData"))
  }
  
  # --- 9. Save updated query data
  QUERY[["Y"]] <- Y
  QUERY[["S"]] <- S
  QUERY[["X"]] <- X
  
  if (nrow(Y) >= CALL$SAMPLE_SELECT$MIN_SAMPLE && (nrow(Y) / ncol(Y)) > 1) {
    QUERY[["eval"]][["SAMPLE_SIZE"]] <- TRUE
  } else {
    QUERY[["eval"]][["SAMPLE_SIZE"]] <- FALSE
  }
  
  save(QUERY, file = paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/QUERY.RData"))
  
  # --- 10. End logging and return
  log_sink(FILE = sinkfile, START = FALSE)
  
  if (QUERY[["eval"]][["SAMPLE_SIZE"]]) {
    return(SUBFOLDER_NAME)
  } else {
    message(paste("Insufficient sample size or bad row/column ratio for proportions data in", SUBFOLDER_NAME))
    return(NA)
  }
  
} # END FUNCTION

