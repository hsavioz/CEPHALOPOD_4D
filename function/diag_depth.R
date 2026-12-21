#' =============================================================================
#' @name depth_diagnostics
#' @description Depth diagnostics of the 4D pipeline, saved in 06_depth_diagnostics.pdf
#' (merged into the user summary after 05_standard_maps.pdf).
#' @param FOLDER_NAME name of the corresponding folder
#' @param SUBFOLDER_NAME sub folder (species) of the run
#' @param IMP_STRATA number of depth strata for the variable importance
#' @param IMP_B number of permutations of the variable importance
#' @return invisible named logical vector: page produced without error
#' =============================================================================


# =============================================================================
# Helpers
# =============================================================================

# --- 1. Counts per depth bin: original, grouped (before thinning), kept, weights
diag_depth_table <- function(QUERY, CALL) {
  
  edges <- CALL$DEPTH_BIN_EDGES
  nb <- length(edges) - 1
  
  # depths outside the bins are not counted (the bins clamp them to the first or last bin)
  cnt <- function(z) {
    if (is.null(z)) return(rep(NA_integer_, nb))
    z <- as.numeric(z)
    z <- z[!is.na(z) & z >= min(edges) & z <= max(edges)]
    tabulate(depth_bin(z, edges), nbins = nb)
  }
  
  w <- as.numeric(QUERY$S$weight)
  b <- factor(QUERY$S$depth_bin, levels = seq_len(nb))
  w_sum <- as.numeric(tapply(w, b, sum))
  w_sq <- as.numeric(tapply(w^2, b, sum))
  w_sum[is.na(w_sum)] <- 0
  w_sq[is.na(w_sq)] <- 0
  
  data.frame(depth_bin = seq_len(nb), top = edges[-(nb + 1)], bottom = edges[-1],
             n_raw = cnt(QUERY$OBS_ORIGINAL$depth), n_grouped = cnt(QUERY$DEPTH_PRE),
             n_kept = tabulate(QUERY$S$depth_bin, nbins = nb),
             w_sum = w_sum, n_eff = ifelse(w_sq > 0, w_sum^2 / w_sq, 0))
}

# --- 2. Linear interpolation in depth of per-level matrices [cell, month]
# ENS: list (one element per level) of matrices; returns one value per observation
diag_interp <- function(ENS, LEVELS, DEPTH, CELL, MONTH) {
  
  n <- length(DEPTH)
  out <- rep(NA_real_, n)
  ok <- !is.na(DEPTH) & DEPTH >= min(LEVELS) & DEPTH <= max(LEVELS) & !is.na(CELL)
  lo <- pmax(1, pmin(findInterval(DEPTH, LEVELS, rightmost.closed = TRUE), length(LEVELS) - 1))
  w <- (DEPTH - LEVELS[lo]) / (LEVELS[lo + 1] - LEVELS[lo])
  
  for (l in seq_len(length(LEVELS) - 1)) {
    id <- which(ok & lo == l)
    if (length(id) == 0) next
    v_lo <- ENS[[l]][cbind(CELL[id], MONTH[id])]
    v_hi <- ENS[[l + 1]][cbind(CELL[id], MONTH[id])]
    out[id] <- (1 - w[id]) * v_lo + w[id] * v_hi
  }
  
  return(out)
}

# --- 3. Zonal mean from a terra cell vector (row major, north -> south), returned south -> north
diag_zonal <- function(VALS, NLAT, NLON) {
  
  m <- matrix(VALS, nrow = NLAT, ncol = NLON, byrow = TRUE)
  z <- rowMeans(m, na.rm = TRUE)
  z[is.nan(z)] <- NA
  
  return(rev(z))
}

# --- 4. Ensemble mean and SD at one level, [cell, month]; the SD is taken over bootstraps x algorithms
diag_ens_level <- function(MODEL, MODELS, ZI) {
  
  y <- NULL
  for (m in MODELS) y <- abind(y, MODEL[[m]][["proj"]][["y_hat"]][, ZI, , ], along = 2)
  
  nm <- dim(y)[3]
  mu <- sdv <- matrix(NA_real_, nrow = dim(y)[1], ncol = nm)
  
  for (j in seq_len(nm)) {
    Yj <- y[, , j]
    mu[, j] <- rowMeans(Yj)
    sdv[, j] <- sqrt(rowSums((Yj - mu[, j])^2) / (ncol(Yj) - 1))
  }
  
  return(list(mean = mu, sd = sdv))
}


# =============================================================================
# Main function
# =============================================================================

depth_diagnostics <- function(FOLDER_NAME = NULL, SUBFOLDER_NAME = NULL, IMP_STRATA = 3, IMP_B = 5) {
  
  # --- 1. Initialize function
  set.seed(123)
  
  # --- 1.1. Start logs - append file
  sinkfile <- log_sink(FILE = file(paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/log.txt"), open = "a"), START = TRUE)
  message(paste(Sys.time(), "******************** START : depth_diagnostics ********************"))
  
  # --- 1.2. Parameter loading
  load(paste0(project_wd, "/output/", FOLDER_NAME, "/CALL.RData"))
  load(paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/QUERY.RData"))
  load(paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/MODEL.RData"))
  
  if (!isTRUE(CALL$MODEL_4D) | length(MODEL$MODEL_LIST) == 0) {
    message("No depth diagnostics: MODEL_4D is FALSE or no validated algorithm")
    log_sink(FILE = sinkfile, START = FALSE)
    return(invisible(NULL))
  }
  if (!exists("build_eval_table")) source(file.path(project_wd, "function", "downstream.R"))
  
  # --- 1.3. Shortcuts
  edges <- CALL$DEPTH_BIN_EDGES
  nb <- length(edges) - 1
  mid <- (edges[-1] + edges[-length(edges)]) / 2
  levels_z <- CALL$DEPTH_LEVELS
  ml <- MODEL$MODEL_LIST
  S <- QUERY$S
  yj <- QUERY$target_transformation$yj_obj
  obs <- QUERY$Y$measurementvalue
  cols_bin <- hcl.colors(nb, "viridis")
  cols_mod <- hcl.colors(max(length(ml) + 1, 3), "Dark 3")
  tab <- diag_depth_table(QUERY, CALL)
  
  # --- 1.4. PDF and page wrapper: an error in one page is logged and does not stop the others
  pdf(paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/06_depth_diagnostics.pdf"), width = 10, height = 7)
  status <- c()
  page <- function(label, expr) {
    ok <- tryCatch({ expr; TRUE }, error = function(e) {
      message("DEPTH DIAGNOSTICS: ", label, " failed: ", conditionMessage(e))
      FALSE
    })
    if (!ok) { par(mfrow = c(1, 1)); plot.new(); text(0.5, 0.5, paste("Page not available:", label)) }
    status[label] <<- ok
  }
  
  # bars on the depth axis, drawn with the bin edges
  bar_depth <- function(v, main, xlab, col) {
    plot(NA, xlim = c(0, max(v, 1, na.rm = TRUE) * 1.05), ylim = c(max(edges), min(edges)), xlab = xlab, ylab = "Depth (m)", main = main, cex.main = 0.9)
    rect(0, edges[-length(edges)], ifelse(is.na(v), 0, v), edges[-1], col = col, border = "white")
    abline(h = levels_z, lty = 3, col = "grey50")
  }
  
  
  # --- 2. Evaluation tables in physical units (retained algorithms and ensemble)
  ev_list <- tryCatch({
    ev <- lapply(ml, function(m) build_eval_table(MODEL = MODEL, QUERY = QUERY, CALL = CALL, model = m))
    names(ev) <- ml
    if (length(ml) > 1) ev[["ENSEMBLE"]] <- build_ensemble_eval_table(MODEL = MODEL, QUERY = QUERY, CALL = CALL, models = ml)
    ev
  }, error = function(e) { message("DEPTH DIAGNOSTICS: evaluation tables failed: ", conditionMessage(e)); list() })
  
  
  # --- 3. Configuration (15)
  page("configuration", {
    par(mfrow = c(1, 1), mar = c(1, 1, 3, 1))
    plot.new()
    title("Depth configuration and sample counts")
    
    trained <- CALL$HP$MODEL_LIST
    reason <- sapply(setdiff(trained, ml), function(m) {
      ev <- MODEL[[m]]$eval
      r <- c(if (!is.null(ev$R2_BAL) && !is.na(ev$R2_BAL) && ev$R2_BAL < 0.25) "R2_BAL < 0.25",
             if (is.null(ev$NSD) || is.na(ev$NSD) || ev$NSD > 0.5) "NSD > 0.5 or missing")
      paste0(m, " (", ifelse(length(r) == 0, "other quality check", paste(r, collapse = ", ")), ")")
    })
    w <- as.numeric(S$weight)
    lines <- c(
      paste("Depth levels (", length(levels_z), "):", paste(levels_z, collapse = ", ")),
      paste("Depth bin edges:", paste(round(edges), collapse = ", ")),
      paste("Depth as predictor:", CALL$DEPTH_AS_PREDICTOR, "| depth thinning:", CALL$DEPTH_THINNING, "| cap per bin:", ifelse(is.null(CALL$DEPTH_THINNING_N), "median bin count", CALL$DEPTH_THINNING_N)),
      paste("Case weights:", CALL$CASE_WEIGHTS, "| max ratio:", ifelse(is.null(CALL$CASE_WEIGHTS_MAX), "none", CALL$CASE_WEIGHTS_MAX),
            "| weight min/max:", signif(min(w), 3), "/", signif(max(w), 3), "| Kish effective n:", round(sum(w)^2 / sum(w^2)), "of", length(w)),
      paste("Folds:", CALL$FOLD_METHOD, "| number:", CALL$NFOLD, "| block size (deg):", paste(CALL$FOLD_BLOCK_DEG, collapse = " x ")),
      paste("Bootstraps:", CALL$N_BOOTSTRAP, "| predictors:", paste(QUERY$SUBFOLDER_INFO$ENV_VAR, collapse = ", ")),
      paste("Target transformation lambda:", ifelse(is.null(yj), "none", signif(yj$lambda, 4)), "| share of negative values:", round(100 * mean(obs < 0, na.rm = TRUE), 1), "%"),
      paste("Algorithms trained:", paste(trained, collapse = ", ")),
      paste("Algorithms retained:", paste(ml, collapse = ", ")),
      paste("Algorithms discarded:", ifelse(length(reason) == 0, "none", paste(reason, collapse = "; "))),
      "",
      "Samples per depth bin (original observations, grouped samples before thinning, kept samples, sum of weights, effective n):")
    text(0, 0.95 - 0.03 * seq_along(lines), lines, adj = 0, cex = 0.6)
    
    tb <- tab
    tb$w_sum <- round(tb$w_sum, 1); tb$n_eff <- round(tb$n_eff, 1)
    tx <- capture.output(print(tb, row.names = FALSE))
    text(0, 0.95 - 0.03 * length(lines) - 0.022 * seq_along(tx), tx, adj = 0, cex = 0.5, family = "mono")
  })
  
  
  # --- 4. Depth histograms (1)
  page("depth histograms", {
    par(mfrow = c(1, 4), mar = c(4, 4, 4, 1))
    bar_depth(tab$n_raw, paste0("Original observations\n(n = ", sum(tab$n_raw, na.rm = TRUE), ")"), "Count", "grey70")
    bar_depth(tab$n_grouped, paste0("Grouped samples,\nbefore thinning (n = ", sum(tab$n_grouped, na.rm = TRUE), ")"), "Count", "steelblue3")
    bar_depth(tab$n_kept, paste0("Kept: seen by the algorithms\n(n = ", sum(tab$n_kept), ")"), "Count", "steelblue4")
    bar_depth(tab$w_sum, "Case weights (sum per bin)", "Sum of weights", "darkorange2")
  })
  
  
  # --- 5. Target histograms (2)
  page("target histograms", {
    par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
    raw <- QUERY$OBS_ORIGINAL$value
    raw <- raw[!is.na(raw)]
    tr <- function(x) if (is.null(yj)) x else predict(yj, newdata = x)
    
    h2 <- function(x, br, main, col, xlab) hist(x, breaks = br, freq = FALSE, main = main, xlab = xlab, col = col, border = "white", cex.main = 0.9)
    br1 <- pretty(range(c(raw, obs), na.rm = TRUE), 30)
    h2(raw, br1, paste0("Original (n = ", length(raw), ")"), "grey70", "Target")
    h2(obs, br1, paste0("Kept (n = ", length(obs), ")"), "steelblue4", "Target")
    
    bp <- factor(S$depth_bin, levels = rev(seq_len(nb)))
    boxplot(obs ~ bp, horizontal = TRUE, names = round(rev(mid)), las = 1, xlab = "Target", ylab = "Depth bin centre (m)", main = "Kept, by depth bin", cex.main = 0.9, col = "grey85")
    abline(v = 0, lty = 3)
    
    raw_t <- tr(raw); obs_t <- tr(obs)
    br2 <- pretty(range(c(raw_t, obs_t), na.rm = TRUE), 30)
    h2(raw_t, br2, "Original, transformed", "grey70", "Transformed target")
    h2(obs_t, br2, "Kept, transformed", "steelblue4", "Transformed target")
    qqnorm(obs_t, pch = 20, cex = 0.5, main = "Kept, transformed: normal QQ plot", cex.main = 0.9)
    qqline(obs_t, col = "red")
  })
  
  
  # --- 6. Performance by depth bin (5)
  page("performance by depth", {
    bb <- lapply(ev_list, function(e) eval_by_bin(e$observed, e$predicted, e$depth_bin))
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    prof <- function(col, main, xlab, v0 = NULL) {
      rg <- range(unlist(lapply(bb, function(b) b[[col]])), na.rm = TRUE)
      plot(NA, xlim = rg, ylim = c(max(edges), min(edges)), xlab = xlab, ylab = "Depth (m)", main = main, cex.main = 0.9)
      if (!is.null(v0)) abline(v = v0, lty = 3)
      for (k in seq_along(bb)) lines(bb[[k]][[col]], mid[bb[[k]]$depth_bin], type = "b", pch = 20, col = cols_mod[k])
    }
    prof("r2", "R2 per depth bin (CV, physical units)", "R2")
    prof("rmse", "RMSE per depth bin", "RMSE")
    prof("bias", "Bias per depth bin (predicted - observed)", "Bias", 0)
    bar_depth(tab$n_kept, "Samples per bin", "Count", "grey70")
    legend("bottomright", legend = names(bb), col = cols_mod[seq_along(bb)], lty = 1, pch = 20, cex = 0.7, bg = "white")
  })
  
  
  # --- 7. Observed vs predicted and residual vs depth (6)
  np <- length(ev_list)
  page("observed vs predicted", {
    par(mfrow = c(ceiling(np / 3), min(np, 3)), mar = c(4, 4, 3, 1))
    for (k in seq_len(np)) {
      e <- ev_list[[k]]
      plot(e$observed, e$predicted, pch = 20, cex = 0.5, col = adjustcolor(cols_bin[e$depth_bin], 0.5), xlab = "Observed", ylab = "Predicted", main = names(ev_list)[k], cex.main = 0.9)
      abline(0, 1)
      if (k == 1) legend("topleft", legend = paste(c("shallow", "deep"), "bins"), pch = 20, col = cols_bin[c(1, nb)], cex = 0.7, bg = "white")
    }
  })
  page("residual vs depth", {
    par(mfrow = c(ceiling(np / 3), min(np, 3)), mar = c(4, 4, 3, 1))
    for (k in seq_len(np)) {
      e <- ev_list[[k]]
      plot(e$residual, e$depth, ylim = c(max(edges), min(edges)), pch = 20, cex = 0.5, col = adjustcolor("grey30", 0.4), xlab = "Residual (observed - predicted)", ylab = "Depth (m)", main = names(ev_list)[k], cex.main = 0.9)
      abline(v = 0, lty = 3)
      med <- tapply(e$residual, factor(e$depth_bin, levels = seq_len(nb)), median)
      lines(med, mid, type = "b", pch = 19, col = "red")
    }
  })
  
  
  # --- 8. Variable importance by depth stratum (8)
  page("importance by depth", {
    par(mfrow = c(ceiling(length(ml) / 3), min(length(ml), 3)), mar = c(7, 4, 3, 1))
    vars <- QUERY$SUBFOLDER_INFO$ENV_VAR
    splits <- QUERY[["FOLDS"]][["resample_split"]][["splits"]]
    strata <- ceiling(IMP_STRATA * seq_len(nb) / nb)
    lab <- sapply(seq_len(IMP_STRATA), function(g) paste0(round(edges[min(which(strata == g))]), "-", round(edges[max(which(strata == g)) + 1]), " m"))
    cols_s <- hcl.colors(IMP_STRATA, "Blues 3")
    
    for (i in ml) {
      imp <- sapply(seq_len(IMP_STRATA), function(g) {
        per_fold <- lapply(seq_along(splits), function(x) {
          d <- splits[[x]]$data
          id <- rsample::complement(splits[[x]])
          id <- id[strata[d$depth_bin[id]] == g]
          if (length(id) < 30) return(NULL)
          m <- tune::extract_workflow(MODEL[[i]][["final_fit"]][[x]])
          ex <- explain_tidymodels(model = m, data = d[id, ] %>% dplyr::select(all_of(vars)), y = d$measurementvalue[id], verbose = FALSE)
          mp <- model_parts(explainer = ex, loss_function = loss_root_mean_square, B = IMP_B)
          mp <- mp[mp$permutation != 0 & mp$variable != "_baseline_", ]
          full <- mean(mp$dropout_loss[mp$variable == "_full_model_"])
          mp <- mp[mp$variable != "_full_model_", ]
          v <- tapply(mp$dropout_loss, as.character(mp$variable), mean) - full
          v <- pmax(v[vars], 0)
          if (sum(v, na.rm = TRUE) > 0) v <- v / sum(v, na.rm = TRUE) * 100
          v
        })
        pf <- do.call(cbind, per_fold)
        if (is.null(pf)) rep(NA_real_, length(vars)) else rowMeans(pf, na.rm = TRUE)
      })
      rownames(imp) <- vars
      imp <- imp[order(-rowMeans(imp, na.rm = TRUE)), , drop = FALSE]
      barplot(t(imp), beside = TRUE, las = 2, col = cols_s, border = NA, cex.names = 0.7, ylab = "Importance (%)", main = i, cex.main = 0.9)
      if (i == ml[1]) legend("topright", legend = lab, fill = cols_s, cex = 0.7, bg = "white")
    }
  })
  
  
  # --- 9-10. Ensemble per level, vertical profile (9) and sections (10)
  r0 <- terra::rast(CALL$ENV_DATA[[1]])[[1]]
  nlat <- terra::nrow(r0); nlon <- terra::ncol(r0)
  ens <- tryCatch(lapply(seq_along(levels_z), function(zi) diag_ens_level(MODEL, ml, zi)),
                  error = function(e) { message("DEPTH DIAGNOSTICS: ensemble per level failed: ", conditionMessage(e)); NULL })
  ens_mean <- lapply(ens, function(e) e$mean)
  
  page("vertical profile", {
    par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
    cell <- terra::cellFromXY(r0, cbind(as.numeric(S$decimallongitude), as.numeric(S$decimallatitude)))
    p_obs <- diag_interp(ens_mean, levels_z, as.numeric(S$depth), cell, as.numeric(S$month))
    
    # domain: area-weighted mean over cells (annual mean) and 10-90 % range of the cells
    wc <- cos(terra::yFromCell(r0, seq_len(terra::ncell(r0))) * pi / 180)
    dom <- t(sapply(ens_mean, function(mu) {
      v <- rowMeans(mu, na.rm = TRUE); ok <- !is.nan(v)
      c(mean = sum(v[ok] * wc[ok]) / sum(wc[ok]), quantile(v[ok], c(0.1, 0.9)))
    }))
    
    rg <- range(c(obs, p_obs, dom), na.rm = TRUE)
    plot(NA, xlim = rg, ylim = c(max(edges), min(edges)), xlab = "Target", ylab = "Depth (m)", main = "Vertical profile", cex.main = 0.9)
    polygon(c(dom[, 2], rev(dom[, 3])), c(levels_z, rev(levels_z)), col = adjustcolor("grey70", 0.5), border = NA)
    lines(dom[, 1], levels_z, lwd = 2, col = "grey30")
    ok <- !is.na(p_obs)
    for (src in list(list(v = obs, col = "black", off = -0.01, pch = 19), list(v = p_obs, col = "red", off = 0.01, pch = 17))) {
      qq <- t(sapply(seq_len(nb), function(b) { x <- src$v[S$depth_bin == b]; if (sum(!is.na(x)) < 3) c(NA, NA, NA) else quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE) }))
      segments(qq[, 1], mid + src$off * diff(range(edges)), qq[, 3], mid + src$off * diff(range(edges)), col = src$col)
      points(qq[, 2], mid + src$off * diff(range(edges)), pch = src$pch, col = src$col, cex = 0.8)
    }
    legend("bottomright", legend = c("Observations (median, IQR)", "Projection at observations", "Domain mean (area weighted), 10-90 %"), col = c("black", "red", "grey30"), pch = c(19, 17, NA), lty = c(1, 1, 1), cex = 0.6, bg = "white")
    
    plot(obs[ok], p_obs[ok], pch = 20, cex = 0.5, col = adjustcolor(cols_bin[S$depth_bin[ok]], 0.5), xlab = "Observed", ylab = "Projected (ensemble, interpolated)", main = "Projection at the observations", cex.main = 0.9)
    abline(0, 1)
  })
  
  page("sections", {
    par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
    lat_s <- rev(terra::yFromRow(r0, seq_len(nlat)))
    z_mean <- sapply(ens, function(e) diag_zonal(rowMeans(e$mean, na.rm = TRUE), nlat, nlon))
    z_sd <- sapply(ens, function(e) diag_zonal(rowMeans(e$sd, na.rm = TRUE), nlat, nlon))
    sc <- quantile(abs(z_mean), 0.98, na.rm = TRUE)
    z_mean[z_mean > sc] <- sc; z_mean[z_mean < -sc] <- -sc
    image(lat_s, levels_z, z_mean, ylim = c(max(levels_z), 0), col = diverging_pal(100), zlim = c(-sc, sc), xlab = "Latitude", ylab = "Depth (m)", main = paste0("Zonal mean, ensemble (scale +-", signif(sc, 2), ")"), cex.main = 0.9)
    image(lat_s, levels_z, z_sd, ylim = c(max(levels_z), 0), col = inferno_pal(100), xlab = "Latitude", ylab = "Depth (m)", main = paste0("Zonal mean of the ensemble SD (max ", signif(max(z_sd, na.rm = TRUE), 2), ")"), cex.main = 0.9)
  })
  
  
  # --- 11. Wrap up
  dev.off()
  if (any(!status)) message("DEPTH DIAGNOSTICS: pages with an error: ", paste(names(status)[!status], collapse = ", "))
  log_sink(FILE = sinkfile, START = FALSE)
  
  return(invisible(status))
}