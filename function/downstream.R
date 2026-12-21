#' =============================================================================
#' @name downstream
#' @description Save CEPHALOPOD outputs for the downstream Python pipeline (cephalopy).
#'
#' Output layout:
#'   <dir_out_base>/<run_name>/
#'     run_meta.json                 CALL settings, git commit, format version
#'     <target>/
#'       target_meta.json            predictors kept, fitted and retained models
#'       obs_original.csv            original observations (4D), profile id, depth range flag
#'       obs_binned.csv              gridded + grouped observations (QUERY$OBS_BINNED), status, fold, block, weight, transformed value
#'       qc.csv                      QC values and traffic-light flags (qc_recommandations)
#'       mess.nc                     MESS (lon, lat, depth, month)
#'       <MODEL>/                    every fitted model, retained or not
#'         proj.nc                   mean, sd, nsd over bootstraps (+ bootstraps if save_bootstraps)
#'         eval.csv                  test and train predictions per fold
#'         vip.csv  
#'         best_hp.csv  
#'         tuning.csv  
#'         nsd_level.csv  
#'         vip_by_depth.csv
#'       ENSEMBLE/
#'         proj.nc  
#'         eval.csv  
#'         vip.csv
#'
#' @param run_name Name of the CEPHALOPOD run.
#' @param units Units of the target.
#' @param dir_out_base Parent directory of the downstream outputs.
#' @param save_bootstraps If TRUE, proj.nc also holds the projection of every bootstrap.
#' @param vip_depth If TRUE (4D only), compute the variable importance per depth stratum.
#' @param imp_strata Number of depth strata for vip_by_depth().
#' @param imp_b Number of permutations for vip_by_depth().
#' =============================================================================


save_outputs <- function(run_name,
                         units = get0("target_unit", ifnotfound = ""),
                         dir_out_base = "/net/sea/work/hsavioz/phd/cephalopod/output",
                         save_bootstraps = FALSE,
                         vip_depth = TRUE,
                         imp_strata = 3,
                         imp_b = 5){
  
  # --- 0. Configuration
  dir_ceph <- file.path(project_wd, "output", run_name)
  dir_out <- file.path(dir_out_base, run_name)
  dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
  
  # --- 1. Load CALL
  load(file.path(dir_ceph, "CALL.RData"))
  is_4d <- isTRUE(CALL$MODEL_4D)
  
  if (!identical(CALL$DATA_TYPE, "continuous")) {
    stop("save_outputs() currently supports only DATA_TYPE = 'continuous'.")
  }
  
  # --- 2. Horizontal output grid (cell centres, lon west -> east, lat south -> north)
  CALL$ENV_DATA <- lapply(CALL$ENV_DATA, function(x) terra::rast(x))
  r0 <- CALL$ENV_DATA[[1]][[1]]
  ext_r <- terra::ext(r0)
  res_r <- terra::res(r0)
  lon <- seq(ext_r$xmin + res_r[1] / 2, ext_r$xmax - res_r[1] / 2, length.out = terra::ncol(r0))
  lat <- seq(ext_r$ymin + res_r[2] / 2, ext_r$ymax - res_r[2] / 2, length.out = terra::nrow(r0))
  
  # --- 3. Vertical and time coordinates
  month <- seq_len(length(CALL$ENV_DATA))
  layer_depth_range <- NULL
  
  if (is_4d) {
    depth_out <- CALL$DEPTH_LEVELS
  } else {
    if (is.null(CALL$SAMPLE_SELECT$TARGET_MIN_DEPTH) || is.null(CALL$SAMPLE_SELECT$TARGET_MAX_DEPTH)) {
      stop("CALL$SAMPLE_SELECT$TARGET_MIN_DEPTH and TARGET_MAX_DEPTH are required for the 3-D downstream output.")
    }
    layer_depth_range <- c(CALL$SAMPLE_SELECT$TARGET_MIN_DEPTH, CALL$SAMPLE_SELECT$TARGET_MAX_DEPTH)
    depth_out <- mean(layer_depth_range)
  }
  
  # --- 4. Run metadata
  .write_run_meta(CALL, run_name, units, file.path(dir_out, "run_meta.json"))
  
  # --- 5. Loop over targets
  for (sp in CALL$SP_SELECT) {
    
    message("============================================================")
    message("DOWNSTREAM: ", sp)
    message("============================================================")
    
    dir_sp_ceph <- file.path(dir_ceph, sp)
    dir_sp <- file.path(dir_out, sp)
    dir.create(dir_sp, recursive = TRUE, showWarnings = FALSE)
    
    # --- 5.1. Load MODEL and QUERY
    load(file.path(dir_sp_ceph, "MODEL.RData"))
    load(file.path(dir_sp_ceph, "QUERY.RData"))
    
    # --- 5.2. Models: fitted (final_fit exists) and retained (passed QC, used in the ensemble)
    models_fit <- Filter(function(m) length(MODEL[[m]]$final_fit) > 0, intersect(CALL$HP$MODEL_LIST, names(MODEL)))
    models_to_save <- MODEL$MODEL_LIST[MODEL$MODEL_LIST %in% names(MODEL)]
    ens <- !is.null(MODEL$ENSEMBLE$models)
    if (ens && !identical(sort(MODEL$ENSEMBLE$models), sort(models_to_save))) {
      stop("MODEL$ENSEMBLE$models differs from MODEL$MODEL_LIST.")
    }
    
    # --- 6. Target-level files
    # --- 6.1. Observations
    obs <- build_obs_tables(QUERY = QUERY, CALL = CALL)
    .wcsv(obs$original, file.path(dir_sp, "obs_original.csv"))
    .wcsv(obs$binned, file.path(dir_sp, "obs_binned.csv"))
    
    # --- 6.2. QC (same function as the traffic lights of the standard maps)
    .wcsv(build_qc_table(QUERY = QUERY, 
                         MODEL = MODEL, 
                         CALL = CALL, 
                         models_retained = models_to_save), 
          file.path(dir_sp, "qc.csv"))
    
    # --- 6.3. Target metadata
    .wjson(list(target = sp,
                units = units,
                env_var_kept = QUERY$SUBFOLDER_INFO$ENV_VAR,
                models_fit = models_fit,
                models_retained = models_to_save,
                models_ensemble = if (ens) MODEL$ENSEMBLE$models else NULL),
           file.path(dir_sp, "target_meta.json"))
    
    # --- 6.4. MESS: layers in the order m1@z1, m1@z2, ... (4D) or one per month (3D)
    if (!is.null(QUERY$MESS)) {
      v <- terra::values(terra::rast(QUERY$MESS))
      nz <- length(depth_out)
      if (ncol(v) == nz * length(month)) {
        write_proj_netcdf(vars = list(mess = array(v, c(nrow(v), nz, length(month)))),
                          fn_out = file.path(dir_sp, "mess.nc"),
                          lon = lon,
                          lat = lat,
                          depth = depth_out,
                          month = month,
                          longname = "MESS",
                          layer_depth_range = layer_depth_range)
      } else {
        warning("MESS has ", ncol(v), " layers, expected ", nz * length(month), ": mess.nc not written.", call. = FALSE)
      }
      rm(v)
    }
    
    # --- 7. Model-level files
    proj_mean <- list()
    
    for (model in models_fit) {
      
      message("--- DOWNSTREAM: saving ", model)
      dir_md <- file.path(dir_sp, model)
      dir.create(dir_md, recursive = TRUE, showWarnings = FALSE)
      M <- MODEL[[model]]
      
      # --- 7.1. Projection: mean, SD and NSD over bootstraps (only if the model was projected)
      y <- M$proj$y_hat
      if (!is.null(y)) {
        if (is_4d && !is.null(attr(y, "depth")) && !isTRUE(all.equal(as.numeric(attr(y, "depth")), as.numeric(depth_out)))) {
          stop("Depth levels of the ", model, " projection differ from CALL$DEPTH_LEVELS.")
        }
        if (!is_4d) dim(y) <- c(dim(y)[1], 1, dim(y)[-1]) # [cell, boot, month] -> [cell, 1, boot, month]
        st <- write_proj_netcdf(vars = list(yhat = y),
                                fn_out = file.path(dir_md, "proj.nc"),
                                lon = lon,
                                lat = lat,
                                depth = depth_out,
                                month = month,
                                field_sd = if (is_4d) M$eval$NSD_LEVEL$field_sd else sd(apply(y, c(1, 4), mean, na.rm = TRUE), na.rm = TRUE),
                                save_bootstraps = save_bootstraps,
                                units = units,
                                longname = paste("CEPHALOPOD", model),
                                layer_depth_range = layer_depth_range)
        proj_mean[[model]] <- st$mean
        
        # Check: mean bootstrap SD per level must equal NSD_LEVEL$sd_boot (proj_nsd_level in 11b)
        if (is_4d) {
          sd_lev <- sapply(seq_along(depth_out), function(z) mean(st$sd[, z, ], na.rm = TRUE))
          if (!isTRUE(all.equal(sd_lev, M$eval$NSD_LEVEL$sd_boot))) warning(model, ": bootstrap SD per level differs from NSD_LEVEL$sd_boot.", call. = FALSE)
        }
        rm(y, st)
        gc()
      }
      
      # --- 7.2. Evaluation (test and train predictions), variable importance, hyper parameters
      .wcsv(build_eval_table(MODEL = MODEL, QUERY = QUERY, CALL = CALL, model = model), file.path(dir_md, "eval.csv"))
      .wcsv(M$vip, file.path(dir_md, "vip.csv"))
      .wcsv(M$best_fit, file.path(dir_md, "best_hp.csv"))
      .wcsv(M$tune_metrics, file.path(dir_md, "tuning.csv"))
      
      # --- 7.3. 4D: NSD per level, variable importance per depth stratum
      if (is_4d) {
        .wcsv(M$eval$NSD_LEVEL, file.path(dir_md, "nsd_level.csv"))
        if (vip_depth) {
          .wcsv(vip_by_depth(QUERY = QUERY, CALL = CALL, MODEL = MODEL, model = model, n_strata = imp_strata, B = imp_b), file.path(dir_md, "vip_by_depth.csv"))
        }
      }
    }
    
    # --- 8. Ensemble
    if (ens) {
      
      message("--- DOWNSTREAM: saving ENSEMBLE")
      dir_ens <- file.path(dir_sp, "ENSEMBLE")
      dir.create(dir_ens, recursive = TRUE, showWarnings = FALSE)
      
      # --- 8.1. Projection: mean over models per bootstrap (every model uses the same bootstrap splits),
      # then mean and SD over bootstraps; sd_models = SD between the model means
      yhat_list <- lapply(models_to_save, function(m) MODEL[[m]]$proj$y_hat)
      if (!all(vapply(yhat_list, function(x) identical(dim(x), dim(yhat_list[[1]])), logical(1)))) {
        stop("The retained model projections do not have identical dimensions; cannot construct the ensemble projection.")
      }
      y <- Reduce(`+`, yhat_list) / length(yhat_list)
      rm(yhat_list)
      if (!is_4d) dim(y) <- c(dim(y)[1], 1, dim(y)[-1])
      
      pm <- proj_mean[models_to_save]
      mu <- Reduce(`+`, pm) / length(pm)
      sd_models <- sqrt(Reduce(`+`, lapply(pm, function(x) (x - mu)^2)) / (length(pm) - 1))
      
      write_proj_netcdf(vars = list(yhat = y, sd_models = sd_models),
                        fn_out = file.path(dir_ens, "proj.nc"),
                        lon = lon,
                        lat = lat,
                        depth = depth_out,
                        month = month,
                        field_sd = if (is_4d) apply(mu, 2, sd, na.rm = TRUE) else sd(mu, na.rm = TRUE),
                        save_bootstraps = save_bootstraps,
                        units = units,
                        longname = "CEPHALOPOD ensemble",
                        layer_depth_range = layer_depth_range)
      rm(y, pm, mu, sd_models)
      gc()
      
      # --- 8.2. Variable importance and evaluation
      .wcsv(MODEL$ENSEMBLE$vip, file.path(dir_ens, "vip.csv"))
      .wcsv(build_ensemble_eval_table(MODEL = MODEL, QUERY = QUERY, CALL = CALL, models = models_to_save), file.path(dir_ens, "eval.csv"))
    }
  }
  
  message("DOWNSTREAM: finished run ", run_name)
  invisible(NULL)
}



# =============================================================================
# Writers
# =============================================================================

# CSV: no row names, NA as "NA", factors written as their labels
.wcsv <- function(x, fn) {
  if (!is.null(x)) {
    utils::write.csv(as.data.frame(x), fn, row.names = FALSE, na = "NA")
  }
}

.wjson <- function(x, fn) {
  jsonlite::write_json(x, fn, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null", na = "null")
}

# Run settings from CALL (rasters and HP objects left out)
.write_run_meta <- function(CALL, run_name, units, fn) {
  keep <- c("DATA_TYPE",
            "MODEL_4D",
            "DEPTH_LEVELS",
            "DEPTH_BIN_EDGES",
            "DEPTH_AS_PREDICTOR",
            "DEPTH_THINNING",
            "DEPTH_THINNING_N",
            "CASE_WEIGHTS",
            "CASE_WEIGHTS_MAX",
            "FOLD_METHOD",
            "NFOLD",
            "FOLD_BLOCK_DEG",
            "N_BOOTSTRAP",
            "ENV_PATH",
            "ENV_VAR",
            "ENV_VAR_3D",
            "ENV_COR",
            "RFE",
            "OUTLIER",
            "ENV_THINNING",
            "TARGET_TRANSFORMATION",
            "SAMPLE_SELECT",
            "MODEL_LIST",
            "FAST",
            "ENSEMBLE",
            "CUT",
            "SP_SELECT")
  git <- tryCatch(system(paste("git -C", project_wd, "rev-parse HEAD"), intern = TRUE), error = function(e) NA)
  meta <- c(list(format_version = 1,
                 run_name = run_name,
                 units = units,
                 created = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                 git_commit = git),
            CALL[intersect(keep, names(CALL))])
  .wjson(meta, fn)
}



# =============================================================================
# Observations
# =============================================================================

# Original and binned observations
# binned = QUERY$OBS_BINNED, the gridded and grouped samples of 04_query_env.R (step 4), before the removal
# of samples without predictor values, the thinning and the outlier removal. Row identity = S$ID.
# status: used (row of QUERY$S), outlier (06_query_check.R), thinned (04_query_env.R, depth or environmental
# thinning), no_env (no predictor value at the sample position, 04_query_env.R)
build_obs_tables <- function(QUERY, CALL) {
  
  S <- as.data.frame(QUERY$S)
  n <- nrow(S)
  
  # --- 1. Per row of QUERY$S: fold, spatial block, weight, transformed target
  # --- 1.1. Fold k = assessment rows of split k = k-th element of MODEL[[m]]$final_fit
  fold <- integer(n)
  splits <- QUERY$FOLDS$resample_split$splits
  for (k in seq_along(splits)) {
    fold[rsample::complement(splits[[k]])] <- k
  }
  
  # --- 1.2. Spatial block, same formula as fold_groups()
  if (CALL$FOLD_METHOD == "profile") {
    block <- paste(floor((as.numeric(S$decimallongitude) + 180) / CALL$FOLD_BLOCK_DEG[1]),
                   floor((as.numeric(S$decimallatitude) + 90) / CALL$FOLD_BLOCK_DEG[2]),
                   sep = "_")
  } else {
    block <- rep(NA_character_, n)
  }
  
  # --- 1.3. Transformed target, same call as 07_folds.R
  if (!is.null(CALL$TARGET_TRANSFORMATION)) {
    source(CALL$TARGET_TRANSFORMATION)
    value_trans <- as.numeric(target_transformation(x = QUERY$Y$measurementvalue, REVERSE = FALSE)$out)
  } else {
    value_trans <- QUERY$Y$measurementvalue
  }
  
  s_info <- data.frame(s_row = seq_len(n),
                       fold = fold,
                       block = block,
                       weight = if (is.null(S$weight)) 1 else as.numeric(S$weight),
                       value_trans = value_trans)
  
  # --- 1.4. Predictor values at the observations (QUERY$X), prefixed env_
  X <- as.data.frame(QUERY$X)
  names(X) <- paste0("env_", names(X))
  s_info <- cbind(s_info, X)
  
  # --- 2. Original observations: profile id (same position, year and month), depth range flag (4D)
  o <- QUERY$OBS_ORIGINAL
  if (!is.null(o)) {
    o$profile_id <- as.integer(factor(paste(o$decimallongitude, o$decimallatitude, o$year, o$month)))
    if (isTRUE(CALL$MODEL_4D)) {
      o$in_depth_range <- !is.na(o$depth) & o$depth >= min(CALL$DEPTH_LEVELS) & o$depth <= max(CALL$DEPTH_LEVELS)
    }
  }
  
  # --- 3. Binned observations (runs made before QUERY$OBS_BINNED existed: rows of QUERY$S only)
  b <- QUERY$OBS_BINNED
  if (is.null(b)) {
    warning("build_obs_tables: no QUERY$OBS_BINNED, obs_binned.csv only holds the rows of QUERY$S.", call. = FALSE)
    b <- cbind(S[, intersect(c("ID", "decimallongitude", "decimallatitude", "depth", "month", "year"), names(S))],
               value = QUERY$Y$measurementvalue)
  }
  if (isTRUE(CALL$MODEL_4D)) b$depth_bin <- depth_bin(as.numeric(b$depth), CALL$DEPTH_BIN_EDGES)
  
  # --- 4. Status
  b$status <- "no_env"
  b$status[b$ID %in% QUERY$THINNED_ID] <- "thinned"
  b$status[b$ID %in% QUERY$OUTLIER_ID] <- "outlier"
  i <- match(b$ID, S$ID) # row of QUERY$S for each binned row, NA if not used
  b$status[!is.na(i)] <- "used"
  
  # --- 5. Checks: every row of QUERY$S found once, same values
  if (sum(!is.na(i)) != n) {
    warning("build_obs_tables: ", sum(!is.na(i)), " binned rows matched to QUERY$S, which has ", n, " rows.", call. = FALSE)
  }
  if (!isTRUE(all.equal(as.numeric(b$value[!is.na(i)]), as.numeric(QUERY$Y$measurementvalue[i[!is.na(i)]])))) {
    warning("build_obs_tables: binned values differ from QUERY$Y.", call. = FALSE)
  }
  
  return(list(original = o, binned = cbind(b, s_info[i, ], row.names = NULL)))
}



# =============================================================================
# QC
# =============================================================================

# QC values (MODEL[[m]]$eval, QUERY$eval) and traffic-light flags
# recommendation from qc_recommandations()
build_qc_table <- function(QUERY, MODEL, CALL, models_retained) {
  
  rec <- qc_recommandations(QUERY = QUERY, MODEL = MODEL, DATA_TYPE = CALL$DATA_TYPE)
  if (!is.null(MODEL$ENSEMBLE)) {
    rec <- rbind(rec, qc_recommandations(QUERY = QUERY, MODEL = MODEL, DATA_TYPE = CALL$DATA_TYPE, ENSEMBLE = TRUE))
  }
  names(rec)[1:4] <- paste0("pass_", names(rec)[1:4])
  m <- rownames(rec)
  
  val <- function(x, k) {
    v <- MODEL[[x]]$eval[[k]]
    if (is.numeric(v) && length(v) == 1) v else NA_real_
  }
  
  return(data.frame(model = m,
                    retained = m %in% c(models_retained, "ENSEMBLE"),
                    pre_vip = QUERY$eval$PRE_VIP,
                    r2 = sapply(m, val, "R2"),
                    r2_bal = sapply(m, val, "R2_BAL"),
                    rmse_bal = sapply(m, val, "RMSE_BAL"),
                    cum_vip = sapply(m, val, "CUM_VIP"),
                    nsd = sapply(m, val, "NSD"),
                    rec,
                    row.names = NULL))
}



# =============================================================================
# Evaluation
# =============================================================================

# Observation metadata per row of QUERY$S
.build_obs_metadata <- function(QUERY) {
  
  S <- as.data.frame(QUERY$S)
  
  to_num <- function(x, nm, allow_multi = FALSE) {
    if (is.factor(x)) x <- as.character(x)
    if (is.list(x)) x <- vapply(x, function(v) if (length(v)) as.character(v[1]) else NA_character_, "")
    out <- suppressWarnings(as.numeric(x))
    lost <- is.na(out) & !is.na(x)
    
    # 3-D workflow: depths of grouped observations are stored as "d1;d2;..." and are left as NA
    if (allow_multi) lost <- lost & !grepl(";", x, fixed = TRUE)
    
    if (any(lost)) {
      warning(sum(lost), " non-missing '", nm, "' values became NA when coerced to numeric (e.g. '", paste(utils::head(unique(x[lost]), 3), collapse = "', '"), "'). Check the column in QUERY$S.", call. = FALSE)
    }
    out
  }
  
  meta <- tibble::tibble(s_row = seq_len(nrow(S)),
                         longitude = to_num(S$decimallongitude, "decimallongitude"),
                         latitude = to_num(S$decimallatitude, "decimallatitude"),
                         depth = if ("depth" %in% names(S)) to_num(S$depth, "depth", allow_multi = TRUE) else NA_real_,
                         month = if ("month" %in% names(S)) to_num(S$month, "month") else NA_real_,
                         observed = as.numeric(QUERY$Y$measurementvalue))
  if ("depth_bin" %in% names(S)) {
    meta$depth_bin <- S$depth_bin
    meta$weight <- as.numeric(S$weight)
  }
  meta
}


# Test predictions of every CV fold for one model (assessment rows, as in 10b_eval_continuous.R)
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
    split_n <- tryCatch(nrow(final_fit_list[[fold]]$splits[[1]]$data), error = function(e) NA_integer_)
    if (!is.na(split_n) && split_n != n_obs) {
      warning("Model '", model, "', fold ", fold, ": the data used for resampling has ", split_n, " rows but QUERY$S has ", n_obs, ". .row will not map onto QUERY$S correctly.", call. = FALSE)
    }
    if (any(row_id < 1 | row_id > n_obs, na.rm = TRUE)) {
      warning("Model '", model, "', fold ", fold, ": .row values outside 1..", n_obs, " (max = ", max(row_id), ").", call. = FALSE)
    }
    
    tibble::tibble(model = model,
                   s_row = row_id,
                   fold = fold,
                   set = "test",
                   observed_trans = pred$measurementvalue,
                   predicted_trans = pred$.pred)
  }))
}


# Train predictions of every CV fold for one model (analysis rows; unique() handles the
# weighted resample of RF, SVM and MLP, where rows are drawn with replacement)
.collect_train_predictions <- function(final_fit_list, model = NA_character_) {
  
  dplyr::bind_rows(lapply(seq_along(final_fit_list), function(fold) {
    
    s <- final_fit_list[[fold]]$splits[[1]]
    id <- sort(unique(s$in_id))
    wf <- tune::extract_workflow(final_fit_list[[fold]])
    
    tibble::tibble(model = model,
                   s_row = id,
                   fold = fold,
                   set = "train",
                   observed_trans = s$data$measurementvalue[id],
                   predicted_trans = predict(wf, s$data[id, ])$.pred)
  }))
}


# Join metadata, back-transform the predictions, compute residuals
# observed = QUERY$Y (exact, not back-transformed); *_trans = space of the training and of MODEL$eval
.finalize_eval_table <- function(eval, obs, QUERY, CALL) {
  
  eval <- dplyr::left_join(eval, obs, by = "s_row", relationship = "many-to-one")
  
  n_unmatched <- sum(is.na(eval$longitude) | is.na(eval$latitude))
  if (n_unmatched > 0) {
    warning(n_unmatched, " of ", nrow(eval), " evaluation rows have no matching observation in QUERY$S (s_row / .row mismatch).", call. = FALSE)
  }
  
  if (!is.null(CALL$TARGET_TRANSFORMATION)) {
    source(CALL$TARGET_TRANSFORMATION)
    eval$predicted <- target_transformation(eval$predicted_trans, REVERSE = TRUE, PARAM = QUERY$target_transformation)
  } else {
    eval$predicted <- eval$predicted_trans
  }
  
  eval %>%
    dplyr::mutate(residual = observed - predicted) %>%
    dplyr::select(model, set, fold, s_row, longitude, latitude, depth, month,
                  observed, predicted, residual, observed_trans, predicted_trans,
                  dplyr::any_of(c("depth_bin", "weight")))
}


# Evaluation table (single model), test and train rows
build_eval_table <- function(MODEL, QUERY, CALL, model) {
  
  final_fit_list <- MODEL[[model]]$final_fit
  
  if (is.null(final_fit_list) || length(final_fit_list) == 0) {
    warning("No final_fit found for model ", model)
    return(NULL)
  }
  
  obs <- .build_obs_metadata(QUERY)
  pred <- dplyr::bind_rows(.collect_fold_predictions(final_fit_list, nrow(obs), model),
                           .collect_train_predictions(final_fit_list, model))
  
  .finalize_eval_table(pred, obs, QUERY, CALL)
}


# Ensemble evaluation table: mean of the model predictions (transformed space) per row, fold and set
build_ensemble_eval_table <- function(MODEL, QUERY, CALL, models) {
  
  if (length(models) == 0) return(NULL)
  
  obs <- .build_obs_metadata(QUERY)
  
  eval_models <- dplyr::bind_rows(lapply(models, function(model) {
    final_fit_list <- MODEL[[model]]$final_fit
    if (is.null(final_fit_list) || length(final_fit_list) == 0) return(NULL)
    dplyr::bind_rows(.collect_fold_predictions(final_fit_list, nrow(obs), model),
                     .collect_train_predictions(final_fit_list, model))
  }))
  
  if (is.null(eval_models) || nrow(eval_models) == 0) return(NULL)
  
  # "observed_trans" is identical across models (shared QUERY$FOLDS), so carry it through
  ensemble_pred <- eval_models %>%
    dplyr::group_by(s_row, fold, set) %>%
    dplyr::summarise(observed_trans = dplyr::first(observed_trans),
                     predicted_trans = mean(predicted_trans, na.rm = TRUE),
                     .groups = "drop") %>%
    dplyr::mutate(model = "ENSEMBLE")
  
  .finalize_eval_table(ensemble_pred, obs, QUERY, CALL)
}


# Permutation importance per depth stratum on the test rows (from diag_depth.R)
# importance = RMSE increase (transformed space), not normalised: the % per fold is computed in Python
vip_by_depth <- function(QUERY, CALL, MODEL, model, n_strata = 3, B = 5, seed = 123) {
  
  set.seed(seed)
  vars <- QUERY$SUBFOLDER_INFO$ENV_VAR
  edges <- CALL$DEPTH_BIN_EDGES
  nb <- length(edges) - 1
  strata <- ceiling(n_strata * seq_len(nb) / nb)
  splits <- QUERY$FOLDS$resample_split$splits
  
  dplyr::bind_rows(lapply(seq_len(n_strata), function(g) {
    dplyr::bind_rows(lapply(seq_along(splits), function(k) {
      
      d <- splits[[k]]$data
      id <- rsample::complement(splits[[k]])
      id <- id[strata[d$depth_bin[id]] == g]
      if (length(id) < 30) return(NULL)
      
      ex <- explain_tidymodels(model = tune::extract_workflow(MODEL[[model]]$final_fit[[k]]),
                               data = d[id, vars, drop = FALSE],
                               y = d$measurementvalue[id],
                               verbose = FALSE)
      mp <- as.data.frame(model_parts(explainer = ex, loss_function = loss_root_mean_square, B = B))
      mp <- mp[mp$permutation != 0 & mp$variable != "_baseline_", ]
      full <- mean(mp$dropout_loss[mp$variable == "_full_model_"])
      mp <- mp[mp$variable != "_full_model_", ]
      v <- pmax(tapply(mp$dropout_loss, as.character(mp$variable), mean)[vars] - full, 0)
      
      data.frame(model = model,
                 stratum = g,
                 top = edges[min(which(strata == g))],
                 bottom = edges[max(which(strata == g)) + 1],
                 fold = k,
                 n = length(id),
                 variable = vars,
                 importance = as.numeric(v))
    }))
  }))
}