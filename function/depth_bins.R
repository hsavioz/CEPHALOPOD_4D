# Helpers for the vertical bias correction (depth bins, thinning, case weights)

# --- 1. Assign each depth to a depth bin (1..n bins); edges include both ends
depth_bin <- function(DEPTH, EDGES) {
  bin <- findInterval(DEPTH, EDGES, rightmost.closed = TRUE, all.inside = TRUE)
  return(bin)
}

# --- 2. Rows to keep when each bin is capped at N observations (random, whole rows)
depth_thin_keep <- function(BIN, N) {
  keep <- unlist(lapply(split(seq_along(BIN), BIN), function(i) {
    if (length(i) > N) sort(sample(i, N)) else i
  }))
  return(sort(unname(keep)))
}

# --- 3. Default cap: median count of the non-empty bins
depth_thin_default <- function(BIN) {
  N <- ceiling(median(as.numeric(table(BIN))))
  return(N)
}

# --- 4. Case weights: 1 / n per bin, mean 1, optional max/min ratio cap
depth_weights <- function(BIN, WMAX = NULL) {
  n <- table(BIN)
  w <- 1 / as.numeric(n[as.character(BIN)])
  if (!is.null(WMAX)) w <- pmin(w, min(w) * WMAX)
  w <- w / mean(w)
  return(w)
}

# --- 5. Outliers per depth bin: two-sided z-score, zeros kept, small bins skipped
outlier_by_bin <- function(Y, BIN, N = 2.5, MIN_N = 10) {
  y <- if (is.data.frame(Y)) Y[, 1] else Y
  out <- unlist(lapply(split(seq_along(y), BIN), function(i) {
    if (length(i) < MIN_N) return(NULL)
    z <- (y[i] - mean(y[i])) / sd(y[i])
    i[which(abs(z) > N)]
  }))
  
  return(sort(unname(out)))
}

# --- 6. Weighted squared correlation (depth-balanced R2)
r2_weighted <- function(Y, Y_HAT, W) {
  
  w <- W / sum(W)
  y0 <- Y - sum(w * Y)
  h0 <- Y_HAT - sum(w * Y_HAT)
  
  return(sum(w * y0 * h0)^2 / (sum(w * y0^2) * sum(w * h0^2)))
}

# --- 7. Metrics per depth bin (one row per bin); r2 is NA for small or constant bins
eval_by_bin <- function(Y, Y_HAT, BIN, MIN_N = 10) {
  
  d <- data.frame(y = Y, y_hat = Y_HAT, bin = BIN)
  
  out <- lapply(split(d, d$bin), function(x) {
    ok <- nrow(x) >= MIN_N && sd(x$y) > 0 && sd(x$y_hat) > 0
    data.frame(depth_bin = x$bin[1], n = nrow(x),
               rmse = sqrt(mean((x$y_hat - x$y)^2)),
               bias = mean(x$y_hat - x$y),
               r2 = if (ok) cor(x$y, x$y_hat)^2 else NA_real_)
  })
  
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  
  return(out)
}

# --- 8. Observed SD of the target in the depth bin of each level (fallback: overall SD)
depth_obs_sd <- function(Y, BIN, LEVELS, EDGES, MIN_N = 10) {
  
  b <- depth_bin(LEVELS, EDGES)
  s <- sapply(b, function(i) if (sum(BIN == i) >= MIN_N) sd(Y[BIN == i]) else sd(Y))
  
  return(s)
}

# --- 9. Mean bootstrap SD of one level; A = array cell x boot x month
proj_nsd_level <- function(A) {
  
  return(mean(apply(A, c(1, 3), sd, na.rm = TRUE), na.rm = TRUE))
}

