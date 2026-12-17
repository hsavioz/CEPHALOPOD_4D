#' =============================================================================
#' @name downstream
#' @description Save CEPHALOPOD outputs for downstream treatment.
#'
#' @param run_name Name of the CEPHALOPOD run.
#' =============================================================================


save_outputs <- function(run_name,
                         units = get0("target_unit", ifnotfound = ""),
                         dir_out_base = "/net/sea/work/hsavioz/phd/cephalopod/output") {
  
  # --- 0. Configuration
  dir_ceph <- file.path(project_wd, "output", run_name)
  dir_out <- file.path(dir_out_base, run_name)
  dir.create(dir_out, recursive=TRUE, showWarnings=FALSE)
  
  # --- 1. Load CALL
  call_file <- file.path(dir_ceph, "CALL.RData")
  load(call_file)
  is_4d <- isTRUE(CALL$MODEL_4D)
  
  if (!identical(CALL$DATA_TYPE, "continuous")) {
    stop("save_outputs() currently supports only DATA_TYPE = 'continuous'.")
  }
  
  # --- 2. Reconstruct the horizontal output grid
  # In the future 3-D implementation, this section can be replaced by an
  # explicit output-grid definition without changing the NetCDF writer.
  
  CALL$ENV_DATA <- lapply(CALL$ENV_DATA, function(x) terra::rast(x))
  r0 <- CALL$ENV_DATA[[1]][[1]]
  
  ext_r <- terra::ext(r0)
  res_r <- terra::res(r0)
  
  nlon <- terra::ncol(r0)
  nlat <- terra::nrow(r0)
  
  lon <- seq(
    ext_r$xmin + res_r[1] / 2,
    ext_r$xmax - res_r[1] / 2,
    length.out = nlon
  )
  
  lat <- seq(
    ext_r$ymin + res_r[2] / 2,
    ext_r$ymax - res_r[2] / 2,
    length.out = nlat
  )
  
  
  # --- 3. Coordinates common to the present CEPHALOPOD workflow
  month <- seq_len(length(CALL$ENV_DATA))
  bootstrap <- seq_len(CALL$N_BOOTSTRAP)
  
  
  # --- 4. Determine the 2-D depth interval
  if (!is.null(CALL$SAMPLE_SELECT$TARGET_MIN_DEPTH) && !is.null(CALL$SAMPLE_SELECT$TARGET_MAX_DEPTH)) {
    layer_depth_range <- c(CALL$SAMPLE_SELECT$TARGET_MIN_DEPTH, CALL$SAMPLE_SELECT$TARGET_MAX_DEPTH)
  } 
  else {
    stop("CALL$SAMPLE_SELECT$TARGET_MIN_DEPTH and TARGET_MAX_DEPTH are required for the 3-D downstream output.")
  }
  
  
  # --- 5. Loop over species
  for (sp in CALL$SP_SELECT) {
    
    message("============================================================")
    message("DOWNSTREAM: ", sp)
    message("============================================================")
    
    dir_sp_ceph <- file.path(dir_ceph, sp)
    dir_sp <- file.path(dir_out, sp)
    dir.create(dir_sp, recursive=TRUE, showWarnings=FALSE)
    
    
    # --- 5.1 Load MODEL
    model_file <- file.path(dir_sp_ceph, "MODEL.RData")
    load(model_file)
    
    # --- 5.2 Load QUERY
    query_file <- file.path(dir_sp_ceph, "QUERY.RData")
    load(query_file)
    
    
    # --- 6. Models to save
    models_to_save <- CALL$MODEL_LIST
    
    # MODEL_LIST can have been reduced during the QC steps. Only models that
    # actually survived QC should therefore be exported.
    models_to_save <- models_to_save[models_to_save %in% names(MODEL)]
    
    
    # --- 7. Save individual models
    for (model in models_to_save) {
      
      message("--- DOWNSTREAM: saving ", model)
      dir_md <- file.path(dir_sp, model)
      dir.create(dir_md, recursive=TRUE, showWarnings=FALSE)
      
      # --- 7.1 Projection
      yhat_proj <- MODEL[[model]]$proj$y_hat
      fn_projyhat <- file.path(dir_md, "proj_yhat.nc")
      
      if (!is_4d) {
        # CEPHALOPOD 3D format: [cell, bootstrap, month]
        write_projection_netcdf(
          array_in = yhat_proj,
          fn_out = fn_projyhat,
          lon = lon,
          lat = lat,
          month = month,
          bootstrap = bootstrap,
          layer_depth_range = layer_depth_range,
          varname = "proj_yhat",
          units = units,
          longname = paste("CEPHALOPOD", model, "3-D projection")
        )
        
      } else {
        # CEPHALOPOD 4-D format: [cell, depth, bootstrap, month]
        # The depth coordinate must be provided by the 4-D projection pipeline.
        depth <- attr(yhat_proj, "depth")
        if (is.null(depth)) depth <- CALL$DEPTH_LEVELS
        write_projection_netcdf(
          array_in = yhat_proj,
          fn_out = fn_projyhat,
          lon = lon,
          lat = lat,
          depth = depth,
          month = month,
          bootstrap = bootstrap,
          varname = "proj_yhat",
          units = units,
          longname = paste("CEPHALOPOD", model, "4-D projection")
        )
      }
      
      
      # --- 7.2 Variable importance
      vip <- as.data.frame(MODEL[[model]]$vip)
      if ("variable" %in% names(vip)) {
        vip$variable <- as.character(vip$variable)
      }
      fn_vip <- file.path(dir_md, "vip.feather")
      feather::write_feather(vip, fn_vip)
      
      
      # --- 7.3 Evaluation / residuals
      eval <- build_eval_table(MODEL=MODEL, QUERY=QUERY, CALL=CALL, model=model)
      fn_eval <- file.path(dir_md,"eval.feather")
      feather::write_feather(eval, fn_eval)
      
      # --- 7.4 4-D: metrics per depth bin, NSD per level, scalar metrics
      if (is_4d) {
        feather::write_feather(as.data.frame(eval_by_bin(eval$observed, eval$predicted, eval$depth_bin)), file.path(dir_md, "eval_by_bin.feather"))
        feather::write_feather(as.data.frame(MODEL[[model]]$eval$NSD_LEVEL), file.path(dir_md, "nsd_level.feather"))
        sc <- Filter(function(x) is.numeric(x) && length(x) == 1, MODEL[[model]]$eval)
        if (length(sc) > 0) feather::write_feather(as.data.frame(sc), file.path(dir_md, "metrics.feather"))
      }
    }
    
    
    # --- 8. Build and save ensemble
    if (isTRUE(CALL$ENSEMBLE) && length(models_to_save) > 1) {
      message("--- DOWNSTREAM: saving ENSEMBLE")
      dir_ens <- file.path(dir_sp, "ENSEMBLE")
      dir.create(dir_ens, recursive=TRUE, showWarnings=FALSE)
      
      # --- 8.1 Ensemble projection
      #
      # Every retained model uses the same bootstrap split object in
      # proj_continuous(), so we calculate the ensemble as the mean of the
      # model predictions for each bootstrap/month.
      
      yhat_list <- lapply(models_to_save, function(model) MODEL[[model]]$proj$y_hat)
      same_dim <- vapply(yhat_list, function(x) identical(dim(x), dim(yhat_list[[1]])), logical(1))
      
      if (!all(same_dim)) {
        stop("The retained model projections do not have identical dimensions; cannot construct the ensemble projection.")
      }
      
      yhat_ensemble <- Reduce(`+`, yhat_list) / length(yhat_list)
      if (is_4d) {
        depth_list <- lapply(yhat_list, attr, "depth")
        if (!all(vapply(depth_list, identical, logical(1), depth_list[[1]]))) stop("The retained models do not share the same depth levels.")
        attr(yhat_ensemble, "depth") <- depth_list[[1]]
      }
      fn_projyhat <- file.path(dir_ens, "proj_yhat.nc")
      
      if (isFALSE(CALL$MODEL_4D)) {
        
        write_projection_netcdf(
          array_in = yhat_ensemble,
          fn_out = fn_projyhat,
          lon = lon,
          lat = lat,
          month = month,
          bootstrap = bootstrap,
          layer_depth_range = layer_depth_range,
          varname = "proj_yhat",
          units = target_unit,
          longname = "CEPHALOPOD ensemble 2-D projection"
        )
        
      } else {
        
        if (is.null(attr(yhat_ensemble, "depth"))) {
          stop("The ensemble 4-D projection does not contain a depth coordinate.")
        }
        write_projection_netcdf(
          array_in = yhat_ensemble,
          fn_out = fn_projyhat,
          lon = lon,
          lat = lat,
          depth = attr(yhat_ensemble, "depth"),
          month = month,
          bootstrap = bootstrap,
          varname = "proj_yhat",
          units = units,
          longname = "CEPHALOPOD ensemble 4-D projection"
        )
      }
      
      
      # --- 8.2 Ensemble VIP
      vip_ensemble <- as.data.frame(MODEL$ENSEMBLE$vip)
      if ("variable" %in% names(vip_ensemble)) {
        vip_ensemble$variable <- as.character(vip_ensemble$variable)
      }
      feather::write_feather(vip_ensemble, file.path(dir_ens, "vip.feather"))
      
      
      # --- 8.3 Ensemble evaluation
      # The ensemble prediction at an observation is calculated as the mean
      # across the retained model predictions for the same CV fold and row.
      eval_ensemble <- build_ensemble_eval_table(MODEL=MODEL, QUERY=QUERY, CALL=CALL, models=models_to_save)
      feather::write_feather(eval_ensemble,file.path(dir_ens,"eval.feather"))
      if (is_4d) feather::write_feather(as.data.frame(eval_by_bin(eval_ensemble$observed, eval_ensemble$predicted, eval_ensemble$depth_bin)), file.path(dir_ens, "eval_by_bin.feather"))
    }
    
  }
  
  message("DOWNSTREAM: finished run ", run_name)
  invisible(NULL)
}



# =============================================================================
# Helpers
# =============================================================================

# Observation metadata from QUERY$S
.build_obs_metadata <- function(QUERY) {
  
  S <- as.data.frame(QUERY$S)
  
  to_num <- function(x, nm, allow_multi = FALSE) {
    if (is.factor(x)) x <- as.character(x)
    if (is.list(x))   x <- vapply(x, function(v) if (length(v)) as.character(v[1]) else NA_character_, "")
    out <- suppressWarnings(as.numeric(x))
    lost <- is.na(out) & !is.na(x)
    
    # 3-D workflow: depths of binned observations are stored as "d1;d2;..."
    # and are intentionally left as NA for now.
    if (allow_multi) lost <- lost & !grepl(";", x, fixed = TRUE)
    
    if (any(lost)) {
      warning(sum(lost), " non-missing '", nm, "' values became NA when ", "coerced to numeric (e.g. '", paste(utils::head(unique(x[lost]), 3), collapse = "', '"), "'). Check the column in QUERY$S.", call. = FALSE)
    }
    out
  }
  
  meta <- tibble::tibble(
    observation_id = seq_len(nrow(S)),
    longitude = to_num(S$decimallongitude, "decimallongitude"),
    latitude  = to_num(S$decimallatitude,  "decimallatitude"),
    depth     = if ("depth" %in% names(S)) to_num(S$depth, "depth", allow_multi = TRUE) else NA_real_,
    time      = if ("month" %in% names(S)) S$month else NA_real_
  )
  if ("depth_bin" %in% names(S)) {
    meta$depth_bin <- S$depth_bin
    meta$weight <- as.numeric(S$weight)
  }
  meta
}


# Predictions of every CV fold for one model, in long format
.collect_fold_predictions <- function(final_fit_list, n_obs, model = NA_character_) {
  
  dplyr::bind_rows(lapply(seq_along(final_fit_list), function(fold) {
    
    pred <- as.data.frame(tune::collect_predictions(final_fit_list[[fold]]))
    
    if (".row" %in% names(pred)) {
      row_id <- pred$.row
    } else {
      warning("No .row column in predictions for model '", model, "', fold ", fold, ": falling back to row order, which may not match QUERY$S.", call. = FALSE)
      row_id <- seq_len(nrow(pred))
    }
    
    # Make sure the row indices can actually refer to QUERY$S
    split_n <- tryCatch(nrow(final_fit_list[[fold]]$splits[[1]]$data),
                        error = function(e) NA_integer_)
    if (!is.na(split_n) && split_n != n_obs) {
      warning("Model '", model, "', fold ", fold, ": the data used for resampling has ", split_n, " rows but QUERY$S has ", n_obs, ". .row will not map onto QUERY$S correctly.", call. = FALSE)
    }
    if (any(row_id < 1 | row_id > n_obs, na.rm = TRUE)) {
      warning("Model '", model, "', fold ", fold, ": .row values outside ", "1..", n_obs, " (max = ", max(row_id), ").", call. = FALSE)
    }
    
    tibble::tibble(
      model          = model,
      observation_id = row_id,
      fold           = fold,
      observed       = pred$measurementvalue,
      predicted      = pred$.pred
    )
  }))
}


# Join metadata, back-transform target, compute residuals
.finalize_eval_table <- function(eval, obs, QUERY, CALL) {
  
  eval <- dplyr::left_join(eval, obs, by = "observation_id", relationship = "many-to-one")
  
  n_unmatched <- sum(is.na(eval$longitude) | is.na(eval$latitude))
  if (n_unmatched > 0) {
    warning(n_unmatched, " of ", nrow(eval), " evaluation rows have no matching observation in QUERY$S (observation_id / .row mismatch).", call. = FALSE)
  }
  
  if (!is.null(CALL$TARGET_TRANSFORMATION)) {
    source(CALL$TARGET_TRANSFORMATION)
    eval <- eval %>%
      dplyr::mutate(
        observed  = target_transformation(observed,  REVERSE = TRUE, PARAM = QUERY$target_transformation),
        predicted = target_transformation(predicted, REVERSE = TRUE, PARAM = QUERY$target_transformation)
      )
  }
  
  eval %>%
    dplyr::mutate(residual = observed - predicted) %>%
    dplyr::select(longitude, latitude, depth, time, observed, predicted, residual, fold, dplyr::any_of(c("depth_bin", "weight")))
}


# Evaluation table (single model)
build_eval_table <- function(MODEL, QUERY, CALL, model) {
  
  final_fit_list <- MODEL[[model]]$final_fit
  
  if (is.null(final_fit_list) || length(final_fit_list) == 0) {
    warning("No final_fit found for model ", model)
    return(NULL)
  }
  
  obs  <- .build_obs_metadata(QUERY)
  pred <- .collect_fold_predictions(final_fit_list, nrow(obs), model)
  
  .finalize_eval_table(pred, obs, QUERY, CALL)
}


# Ensemble evaluation table
build_ensemble_eval_table <- function(MODEL, QUERY, CALL, models) {
  
  if (length(models) == 0) return(NULL)
  
  obs <- .build_obs_metadata(QUERY)
  
  eval_models <- dplyr::bind_rows(lapply(models, function(model) {
    final_fit_list <- MODEL[[model]]$final_fit
    if (is.null(final_fit_list) || length(final_fit_list) == 0) return(NULL)
    .collect_fold_predictions(final_fit_list, nrow(obs), model)
  }))
  
  if (is.null(eval_models) || nrow(eval_models) == 0) return(NULL)
  
  # Average across models within each observation and CV fold. "observed" is
  # identical across models (shared QUERY$FOLDS), so carry it through.
  ensemble_pred <- eval_models %>%
    dplyr::group_by(observation_id, fold) %>%
    dplyr::summarise(observed  = dplyr::first(observed), predicted = mean(predicted, na.rm = TRUE), .groups   = "drop")
  
  .finalize_eval_table(ensemble_pred, obs, QUERY, CALL)
}