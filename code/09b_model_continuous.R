#' =============================================================================
#' @name model_continuous
#' @description sub-pipeline corresponding to the model fitting procedure for
#' continuous data. Called via the model_wrapper.R function, thus no default
#' parameter values are defined.
#' 
#' @param CALL the call object from the master pipeline. 
#' @param QUERY the query object from the master pipeline.
#' 
#' @return returns a list object containing the best model, associated hyper
#' parameters and predicted values per re sampling folds

model_continuous <- function(CALL, QUERY){
  
  # --- 1. Initialize
  # --- 1.1. Store hyperparameter set in MODEL object
  MODEL <- CALL$HP
  
  # --- 1.2. Get model list
  model_name <- CALL$MODEL_LIST
  case_weights <- isTRUE(CALL$CASE_WEIGHTS)
  rm(CALL) # Remove CALL for memory use
  gc()
  
  # --- 2. Loop with all selected models
  for(i in seq_along(model_name)){
    
    message(paste(Sys.time(), "--- Start hyper parameter tuning for", model_name[i], "---"))
    
    # --- 2.1. Define the formula
    # General formula for most models; special handling for GAM
    if(model_name[i] != "GAM"){
      formula_vars <- QUERY$SUBFOLDER_INFO$ENV_VAR %>% paste(collapse = " + ")
    } else {
      # GAM requires spline terms
      formula_vars <- paste0("s(", QUERY$SUBFOLDER_INFO$ENV_VAR %>% paste(collapse = ", k = 3) + s("), ", k = 3)")
    }
    formula <- paste0("measurementvalue ~ ", formula_vars) %>% as.formula()
    
    # --- 2.2. Re sampling set: weights as importance weights (weighted redraw for non native algorithms)
    resamples <- weights_resamples(QUERY$FOLDS$resample_split, model_name[i], case_weights)
    
    # --- 2.2.1. Define workflow adapted to hyper parameter tuning
    # special handling for MLP: predictors centred and scaled in a recipe (nnet is not scale invariant)
    if(model_name[i] == "MLP"){
      rec_data <- resamples$splits[[1]]$data[, c("measurementvalue", QUERY$SUBFOLDER_INFO$ENV_VAR, if(case_weights) "weight")]
      model_rec <- recipe(measurementvalue ~ ., data = rec_data) %>% 
        step_normalize(all_numeric_predictors())
      model_wf <- workflow() %>% 
        add_recipe(model_rec) %>% 
        add_model(MODEL[[model_name[i]]][["model_spec"]])
    } else {
      model_wf <- workflow() %>% 
        add_variables(outcomes = "measurementvalue", predictors = QUERY$SUBFOLDER_INFO$ENV_VAR) %>% 
        add_model(MODEL[[model_name[i]]][["model_spec"]], formula = formula)
    }
    
    # --- 2.2.2. Case weights: native in the workflow
    model_wf <- weights_wf(model_wf, model_name[i], case_weights)
    MODEL[[model_name[i]]][["weights"]] <- weights_mode(model_name[i], case_weights)
    message("Case weights for ", model_name[i], ": ", MODEL[[model_name[i]]][["weights"]])
    
    # --- 2.3. Run the model for each fold x (hyper parameter grid rows)
    # Runs hyper parameter tuning if a grid is present in the HP (e.g. no GLM tune)
    if(!is.null(MODEL[[model_name[i]]][["model_grid"]])){
      model_res <- model_wf %>% 
        tune_grid(resamples = resamples,
                  grid = MODEL[[model_name[i]]][["model_grid"]],
                  metrics = yardstick::metric_set(rmse),
                  control = control_grid(verbose = TRUE, allow_par = FALSE, save_pred = case_weights))
    } else {
      model_res <- model_wf %>% 
        fit_resamples(resamples = resamples,
                      control = control_resamples(verbose = TRUE, allow_par = FALSE))
    }
    
    # --- 2.4. Select best hyper parameter set
    # Based on RMSE values per model run (rsq does not work with 0's)
    # With case weights: weighted (depth balanced) RMSE recomputed from the predictions
    if(case_weights && !is.null(MODEL[[model_name[i]]][["model_grid"]])){
      sel <- weights_select_best(model_res, as.numeric(resamples$splits[[1]]$data$weight))
      model_best <- sel$best
      MODEL[[model_name[i]]][["best_fit"]] <- sel$table[1,]
      MODEL[[model_name[i]]][["tune_metrics"]] <- sel$table
    } else {
      model_best <- model_res %>% select_best(metric = "rmse")
      # Retrieve the corresponding RMSE as well 
      MODEL[[model_name[i]]][["best_fit"]] <- model_res %>% show_best(metric = "rmse") %>% .[1,]
      MODEL[[model_name[i]]][["tune_metrics"]] <- tune::collect_metrics(model_res)
    }
    
    # --- 2.5. Define final workflow
    final_wf <- model_wf %>% finalize_workflow(model_best)
    
    # --- 2.6. Run the model on same cross validation splits
    # We have one fit per cross validation saved in a list, to be passed to further steps
    final_fit <- lapply(seq_along(QUERY$FOLDS$resample_folds), function(x){
      out <- final_wf %>% last_fit(resamples$splits[[x]])
      return(out)
    }) # loop over the same cross validation folds
    
    MODEL[[model_name[i]]][["final_wf"]] <- final_wf
    MODEL[[model_name[i]]][["final_fit"]] <- final_fit
    
    # --- 2.7. Display information
    message(paste(Sys.time(), "--- DONE ---"))
  }
  
  return(MODEL)
  
} # END FUNCTION



