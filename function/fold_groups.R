#' Spatial block folds balanced on sample count and depth bins
#' @return list(fold = fold index per sample, block = block id per sample, counts = fold x bin counts)

fold_groups <- function(LON, LAT, BIN = NULL, NFOLD = 3, BLOCK_DEG = c(5, 5)) {
  
  # --- 1. Block of each sample
  block <- paste(floor((LON + 180) / BLOCK_DEG[1]), floor((LAT + 90) / BLOCK_DEG[2]), sep = "_")
  if (is.null(BIN)) BIN <- rep(1, length(LON))
  if (length(unique(block)) < NFOLD) stop("FOLD_METHOD profile: fewer blocks than folds, reduce FOLD_BLOCK_DEG or NFOLD")
  
  # --- 2. Count matrix: blocks x (depth bins + total), largest blocks first
  B <- unclass(table(block, factor(BIN)))
  B <- cbind(B, total = rowSums(B))
  B <- B[order(-B[, "total"], rownames(B)), , drop = FALSE]
  target <- colSums(B) / NFOLD
  target[target == 0] <- 1
  
  # --- 3. Greedy assignment: each block goes to the fold that gives the smallest relative squared counts
  F <- matrix(0, NFOLD, ncol(B))
  fold_of_block <- setNames(integer(nrow(B)), rownames(B))
  for (i in seq_len(nrow(B))) {
    cost <- apply(F, 1, function(r) sum(((r + B[i, ]) / target)^2))
    f <- which.min(cost)
    F[f, ] <- F[f, ] + B[i, ]
    fold_of_block[i] <- f
  }
  colnames(F) <- colnames(B)
  
  return(list(fold = unname(fold_of_block[block]), block = block, counts = F))
}