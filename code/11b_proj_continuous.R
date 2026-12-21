#' =============================================================================
#' @name proj_continuous
#' @description computes spatial projections for the continuous data sub-pipeline
#' @param CALL the call object from the master pipeline
#' @param QUERY the query object from the master pipeline
#' @param MODEL the models object from the master pipeline
#' @return an updated model list object containing the projections objects
#' embedded in each model sub-list.

proj_continuous <- function(QUERY, MODEL, CALL){

  # --- 1. Initialize function
  # --- 1.1. Open base raster and values
  CALL$ENV_DATA <- lapply(CALL$ENV_DATA, function(x) terra::rast(x)) # Unpack the rasters first
  r0 <- CALL$ENV_DATA[[1]][[1]] # Base raster 

  # --- 1.2. Define the projections to compute
  # Only the algorithm that passed QC if the argument FAST equals TRUE
  loop_over <- if(CALL$FAST) MODEL$MODEL_LIST else CALL$HP$MODEL_LIST
  
  # --- 1.3. 4D settings
  case_weights <- isTRUE(CALL$CASE_WEIGHTS)
  if(CALL$MODEL_4D){
    vars <- setdiff(QUERY$SUBFOLDER_INFO$ENV_VAR, "depth") # depth is added as a constant column per level
    levels_z <- CALL$DEPTH_LEVELS
    obs_sd <- depth_obs_sd(QUERY$Y$measurementvalue, QUERY$S$depth_bin, levels_z, CALL$DEPTH_BIN_EDGES)
  }

  # --- 2. Define bootstraps
  # --- 2.1. Target transformation
  if(CALL$DATA_TYPE == "continuous" & !is.null(CALL$TARGET_TRANSFORMATION)){
    message("--- PROJ : Transforming the target variable according to the provided function")
    source(CALL$TARGET_TRANSFORMATION) # Load the transformation function
    tmp <- target_transformation(QUERY$Y$measurementvalue, REVERSE = FALSE) # Transformation
    Y <- data.frame(target_transformation(QUERY$Y$measurementvalue, REVERSE = FALSE)$out) # New target
    colnames(Y) <- "measurementvalue"
    QUERY[["target_transformation"]][["yj_obj"]] <- tmp$yj_obj # Save the transformation parameters
  } else {
    Y <- QUERY$Y
  }

  # --- 2.2. Re-assemble all query tables (4D: weights and depth bins for the stratified, weighted bootstrap)
  tmp <- cbind(Y, QUERY$X)
  if(CALL$MODEL_4D){
    tmp$weight <- QUERY$S$weight
    tmp$depth_bin_f <- factor(QUERY$S$depth_bin)
  }
  
  # --- 2.3. Run the bootstrap generation from tidy models
  if(CALL$MODEL_4D){
    boot_split <- bootstraps(tmp, times = CALL$N_BOOTSTRAP, strata = "depth_bin_f", pool = 0.001)
  } else {
    boot_split <- bootstraps(tmp, times = CALL$N_BOOTSTRAP)
  }
  rm(tmp, Y) # Intermediate cleanup
  gc()

  # --- 3. Start the loop over algorithms
  for(i in loop_over){
    # --- 3.1. Fit model on bootstrap
    # Weights as in the training: native in the workflow, or weighted redraw
    # fit_resamples() does not save models by default. Thus the control_resamples()
    boot_i <- weights_resamples(boot_split, i, case_weights)
    boot_fit <- MODEL[[i]][["final_wf"]] %>%
      fit_resamples(resamples = boot_i,
                    control = control_resamples(extract = function (x) x,
                                                verbose = FALSE)) %>%
      unnest(.extracts)

    # --- 4. Loop over month for predictions
    y_hat <- NULL
    if(CALL$MODEL_4D){
      # --- 4.1. 4D: array cell x depth x bootstrap x month, one month per core
      n_boot <- length(boot_fit$.extracts)
      n_cores <- if(i == "BRT") 1 else min(max(1, CALL$PROJ_CORES), length(CALL$ENV_DATA))
      
      y_month <- parallel::mclapply(seq_along(CALL$ENV_DATA), function(m){
        out <- env_predict_month(CALL$ENV_DATA[[m]], 
                                 levels_z, 
                                 vars, 
                                 CALL$ENV_VAR_3D,
                                 boot_fit$.extracts, 
                                 isTRUE(CALL$DEPTH_AS_PREDICTOR))
        y_m <- array(NA_real_, dim = c(terra::ncell(r0), length(levels_z), n_boot))
        for(b in seq_len(n_boot)){
          y_m[cbind(out$idx, b)] <- out$pred[, b]
        }
        message(paste(Sys.time(), "--- PROJ :", i, "- month", m, "done \t"))
        return(y_m)
      }, mc.cores = n_cores, mc.preschedule = FALSE)
      
      # --- 4.1.1. Stop if a month failed in its child process (error, or killed e.g. out of memory)
      failed <- which(sapply(y_month, function(x) inherits(x, "try-error") || is.null(x)))
      if(length(failed) > 0) stop("--- PROJ : ", i, " failed for month(s) ", paste(failed, collapse = ", "))
      
      # --- 4.1.2. Assemble the months, freeing memory
      y_hat <- array(NA_real_, dim = c(terra::ncell(r0), length(levels_z), n_boot, length(CALL$ENV_DATA)))
      for(m in seq_along(y_month)){
        y_hat[, , , m] <- y_month[[m]]
        y_month[m] <- list(NULL)
      }
      rm(y_month)
      
    } else {
      # --- 4.2 3D: loop over months for predictions
      for(m in seq_along(CALL$ENV_DATA)){
        
        # --- 4.2.1. Load the right features
        features <- terra::subset(CALL$ENV_DATA[[m]], QUERY$SUBFOLDER_INFO$ENV_VAR) %>% 
          terra::as.data.frame()
        
        # --- 4.2.2. Compute one prediction per bootstrap
        # As we extracted the model information in a supplementary column, we can
        # directly compute the bootstrap within the synthetic resample object.
        boot_proj <- boot_fit %>%
          mutate(proj = purrr::map(.extracts, function(x)(x = predict(x, features))))
        # --- 4.2.3. First transform the object into a cell x bootstrap matrix
        # /!\ Need to create a unique row identifier for pivot_wider to work...
        boot_proj <- boot_proj %>%
          dplyr::select(id, proj) %>%
          unnest(c(id, proj)) %>%
          as.data.frame() %>%
          group_by(id) %>%
          mutate(row = row_number()) %>%
          pivot_wider(names_from = id, values_from = .pred) %>%
          dplyr::select(-row)
        # --- 4.2.4. Assign the desired values to the non-NA cells in the base raster
        boot_proj <- apply(boot_proj, 2, function(x){
          r <- terra::values(r0) # Base raster values
          r[!is.na(r)] <- x
          x <- r
        })
        # --- 4.2.5. Concatenate with previous month
        y_hat <- abind(y_hat, boot_proj, along = 3)
        message(paste("--- PROJ :", i,"- month", m, "done \t"))
        rm(boot_proj, features)
        gc()
      } # for m month
    } # if MODEL_4d
    

    # --- 4.6. Reverse transformation
    if(CALL$DATA_TYPE == "continuous" & !is.null(CALL$TARGET_TRANSFORMATION)){
      message("--- PROJ : reverse transformation of the target")
      if(CALL$MODEL_4D){
        y_hat[] <- target_transformation(as.vector(y_hat), REVERSE = TRUE, PARAM = QUERY$target_transformation)
      } else {
        y_hat <- apply(y_hat, -1, function(x){
          x <- target_transformation(x, REVERSE = TRUE, PARAM = QUERY$target_transformation)
        })
      }
    } # end if transformation

    # --- 5. Cut spatial discontinuities
    if (!is.null(CALL$CUT)) {
      y_hat <- apply(y_hat, c(2, 3), function(x) {
        xy <- QUERY$S %>% dplyr::select(decimallongitude, decimallatitude) %>%
          .[QUERY$Y == 1, ] # Extract values
        x2 <- x
        x[x < (CALL$CUT * max(x, na.rm = TRUE))] <- 0 # Set threshold
        r_patch <- terra::patches(setValues(r0, x), zeroAsNA = TRUE) # Compute patches
        id_patch <- terra::extract(r_patch, xy)$patches %>% unique() %>% .[!is.na(.)] # Verify if each patch has observations
        
        if(length(id_patch) > 0) { # Make sure there is patches 
          r_patch[!(r_patch %in% id_patch)] <- 0 # Remove the ones that dont
          r_patch[r_patch > 0] <- 1 # scale
          x <- x2 * terra::values(r_patch)
        } else {
          x <- x2
          message(paste("--- CUT : could not been applied to this projection of", i, 
                        "because it has a maximum suitability index inferior to the cutting threshold \n"))
        }
        
        return(x)
      })
    } # if cut
    
    # --- 6. Compute the average bootstrap SD, normalized by the measurement values own SD
    if(CALL$MODEL_4D){
      if(n_boot == CALL$N_BOOTSTRAP){
        # --- 6.1. Mean and bootstrap SD of each cell, depth and month, vectorised over the bootstraps
        # Speed up NSD computation using vectorized operations
        # Rows of A: cell x depth x month, columns: bootstraps
        d_out <- dim(y_hat)[c(1, 2, 4)]
        A <- aperm(y_hat, c(1, 2, 4, 3))
        dim(A) <- c(prod(d_out), n_boot)
        mu <- rowMeans(A)
        s <- sqrt(rowSums((A - mu)^2) / (n_boot - 1))
        rm(A)
        dim(mu) <- d_out                                           # mean field [cell, depth, month]
        dim(s) <- d_out                                            # bootstrap SD [cell, depth, month]
        sd_boot <- apply(s, 2, mean, na.rm = TRUE)                 # mean bootstrap SD per level
        field_sd <- apply(mu, 2, sd, na.rm = TRUE)                 # spatial and seasonal SD per level
        NSD_LEVEL <- data.frame(depth = levels_z,
                                sd_boot = sd_boot,
                                obs_sd = obs_sd,
                                field_sd = field_sd,
                                nsd_obs = sd_boot / obs_sd,
                                nsd = sd_boot / field_sd)
        NSD <- mean(sd_boot, na.rm = TRUE) / sd(mu, na.rm = TRUE)  # whole field: the quality check
      } else {
        NSD <- NA
        message(paste("--- PROJ: Model", i, " discarded, bootstrap did not complete"))
      }
    } else if(dim(y_hat)[[2]] == CALL$N_BOOTSTRAP) {
      NSD <- apply(y_hat, c(1,3), function(x)(x = sd(x, na.rm = TRUE))) %>%
        mean(na.rm = TRUE)
      NSD <- NSD / sd(apply(y_hat, c(1, 3), mean), na.rm = TRUE)
      #NSD <- NSD / mean(y_hat, na.rm = TRUE) #NSD/sd(QUERY$Y$measurementvalue, na.rm = TRUE)
    } else {
      NSD <- NA
      message(paste("--- PROJ: Model", i, " discarded, bootstrap did not complete"))
    }

    # --- 7. Append the MODEL object
    # --- 7.1. Save the evaluation metric and projections
    if(CALL$MODEL_4D){
      attr(y_hat, "depth") <- levels_z
      MODEL[[i]][["eval"]][["NSD_LEVEL"]] <- NSD_LEVEL
    }
    MODEL[[i]][["proj"]][["y_hat"]] <- y_hat
    MODEL[[i]][["eval"]][["NSD"]] <- NSD

    # --- 7.2. Discard low quality models according to NSD
    # Fixed at 50% average across the projection
    if(MODEL[[i]][["eval"]][["NSD"]] > 0.5 | is.na(MODEL[[i]][["eval"]][["NSD"]])){
      MODEL$MODEL_LIST <- MODEL$MODEL_LIST[MODEL$MODEL_LIST != i]
      message(paste("--- EVAL : discarded", i, "due to NSD =", MODEL[[i]][["eval"]][["NSD"]], "> 0.5 \n"))
    }

    # --- 7.3. Discard if the PRE_VIP QC in the query is too low
    # In case of FAST = TRUE; the species was kept until here but we do not want
    # to compute an ensemble for it.
    if(QUERY$eval$PRE_VIP < 0.05){
      MODEL$MODEL_LIST <- MODEL$MODEL_LIST[MODEL$MODEL_LIST != i]
      message(paste("--- EVAL : discarded", i, "due to PRE_VIP =", QUERY$eval$PRE_VIP, "< 0.05 \n"))
    }

  } # for i model loop
  
  # --- 8. Build the ensemble QC with the final list of models
  # Models can have been discarded since 10b (NSD, PRE_VIP): every ensemble value is recomputed here
  if(CALL$ENSEMBLE == TRUE & (length(MODEL$MODEL_LIST) > 1)){
    
    ml <- MODEL$MODEL_LIST
    MODEL[["ENSEMBLE"]][["models"]] <- ml
    
    # --- 8.1. Ensemble performance and projection uncertainty
    MODEL[["ENSEMBLE"]][["eval"]][["R2"]] <- mean(sapply(ml, function(x) MODEL[[x]]$eval$R2))
    if(CALL$MODEL_4D){
      MODEL[["ENSEMBLE"]][["eval"]][["R2_BAL"]] <- mean(sapply(ml, function(x) MODEL[[x]]$eval$R2_BAL))
    }
    MODEL[["ENSEMBLE"]][["eval"]][["NSD"]] <- mean(sapply(ml, function(x) MODEL[[x]]$eval$NSD))
    
    # --- 8.2. Ensemble variable importance (same as 10b section 4)
    ens_imp <- do.call(rbind, lapply(ml, function(x) MODEL[[x]][["vip_raw"]]))
    MODEL[["ENSEMBLE"]][["vip"]] <- ens_imp %>%
      group_by(cv, permutation) %>%
      mutate(value = value / sum(value) * 100 * length(ml)) %>%
      ungroup() %>%
      dplyr::select(variable, value) %>%
      mutate(variable = fct_reorder(variable, value, .desc = TRUE))
    
    # --- 8.3. Ensemble cumulative VIP (same as 10b section 5.2)
    MODEL[["ENSEMBLE"]][["eval"]][["CUM_VIP"]] <- MODEL[["ENSEMBLE"]][["vip"]] %>%
      group_by(variable) %>%
      summarise(average = mean(value)) %>%
      dplyr::slice(1:3) %>%
      dplyr::select(average) %>%
      sum()
    
  } else {
    MODEL[["ENSEMBLE"]] <- NULL
  } # End ENSEMBLE QC

  return(MODEL)

} # END FUNCTION
