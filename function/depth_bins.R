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