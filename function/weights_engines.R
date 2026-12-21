#' =============================================================================
#' Case weights for the model fitting (MODEL_4D = TRUE, CASE_WEIGHTS = TRUE)
#' GLM, GAM, MLP and BRT take the weights natively (workflows case weights).
#' RF (randomForest) and SVM (kernlab) do not: they are fitted on a resample of the
#' analysis set drawn with probability proportional to the weights.
#' =============================================================================

# --- 1. Algorithms whose parsnip engine accepts case weights
WEIGHTS_NATIVE <- c("GLM", "GAM", "BRT")

# --- 2. Add the case weights to a workflow (native algorithms only)
weights_wf <- function(WF, MODEL_NAME, CASE_WEIGHTS){
  
  if(isTRUE(CASE_WEIGHTS) && MODEL_NAME %in% WEIGHTS_NATIVE) WF <- workflows::add_case_weights(WF, weight)
  
  return(WF)
}

# --- 3. Re sampling set adapted to the algorithm
# The weight column becomes importance weights in every split. Non native algorithms get an
# analysis set drawn with replacement, with probability proportional to the weights. The
# assessment set is always the original one.
weights_resamples <- function(RSET, MODEL_NAME, CASE_WEIGHTS, SEED = 123){
  
  if(!isTRUE(CASE_WEIGHTS)) return(RSET)
  
  native <- MODEL_NAME %in% WEIGHTS_NATIVE
  set.seed(SEED)
  
  splits <- lapply(RSET$splits, function(s){
    d <- s$data
    w <- as.numeric(d$weight)
    in_id <- s$in_id
    if(!native) in_id <- sample(in_id, length(in_id), replace = TRUE, prob = w[in_id])
    d$weight <- hardhat::importance_weights(w)
    rsample::make_splits(list(analysis = in_id, assessment = setdiff(seq_len(nrow(d)), s$in_id)), data = d)
  })
  
  return(rsample::manual_rset(splits, RSET$id))
}

# --- 4. Weighting mode of an algorithm, for the log and the MODEL object
weights_mode <- function(MODEL_NAME, CASE_WEIGHTS){
  
  if(!isTRUE(CASE_WEIGHTS)) return("none")
  
  return(ifelse(MODEL_NAME %in% WEIGHTS_NATIVE, "native", "resample"))
}

# --- 5. Hyper parameter selection on the weighted RMSE (depth balanced)
# tune ignores the case weights in its metric, so we recompute it from the saved predictions
# RES: result of tune_grid (control_grid(save_pred = TRUE)); W: weight of each row of the data
weights_select_best <- function(RES, W, OUTCOME = "measurementvalue"){
  
  pr <- tune::collect_predictions(RES)
  pr$w <- as.numeric(W[pr$.row])
  pr$err2 <- (pr$.pred - pr[[OUTCOME]])^2
  
  # --- 5.1. Weighted RMSE per configuration and fold, then mean over folds
  per_fold <- pr %>% 
    dplyr::group_by(.config, id) %>% 
    dplyr::summarise(rmse = sqrt(weighted.mean(err2, w)), .groups = "drop")
  tab <- per_fold %>% 
    dplyr::group_by(.config) %>% 
    dplyr::summarise(mean = mean(rmse), std_err = sd(rmse) / sqrt(dplyr::n()), n = dplyr::n(), .groups = "drop") %>% 
    dplyr::arrange(mean) %>% 
    dplyr::mutate(.metric = "rmse_w")
  
  # --- 5.2. Hyper parameters of each configuration, added to the table (downstream diagnostics)
  params <- tune::collect_metrics(RES) %>% 
    dplyr::filter(.metric == "rmse") %>% 
    dplyr::select(-dplyr::any_of(c(".metric", ".estimator", "mean", "n", "std_err")))
  tab <- dplyr::left_join(tab, 
                          params, 
                          by = ".config")
  
  # --- 5.3. Parameters of the best configuration, in the format of select_best()
  best <- params %>% 
    dplyr::filter(.config == tab$.config[1])
  
  return(list(best = best, table = tab))
}
