# Section 4.1 adaptation. Dependence groups contain positions. Fit groups contain indicators.
simulation_input <- function(params) {
  data <- new.env()
  load(params$alignment, envir = data)
  msa <- as.matrix(data$PF00502)
  if (params$positions > ncol(msa)) stop("PF00502 has only ", ncol(msa), " positions")
  msa <- msa[, seq_len(params$positions), drop = FALSE]
  rare <- apply(msa, 2, function(column) {
    counts <- tabulate(column + 1L, nbins = 21L)
    counts[column + 1L] / length(column) < params$trim
  })
  eligible <- which(rowSums(rare) == 0L)
  if (length(eligible) < params$sequences) {
    stop("Only ", length(eligible), " rows survived trimming. Reduce the sequence or position count.")
  }
  rows <- sort(eligible[sample.int(length(eligible), params$sequences)])
  subset <- msa[rows, , drop = FALSE]
  categories <- apply(subset, 2, function(column) length(unique(column)))
  if (any(categories < 3L)) {
    stop("Each sampled position needs at least three categories for the package tests")
  }
  indicator_min_count <- apply(subset, 2, function(column) min(table(column)))
  pre <- prepare(list(msa = subset))
  stopifnot(all(is.finite(pre$data1hot)), all(pre$Gsz == categories - 1L))
  groups <- split(seq_len(params$positions), rep(seq_len(params$positions / params$group_size),
                                                 each = params$group_size))
  indices <- t(combn(seq_len(params$positions), 2L))
  membership <- rep(seq_along(groups), each = params$group_size)
  pairs <- data.frame(i = indices[, 1], j = indices[, 2])
  pairs$within_group <- membership[pairs$i] == membership[pairs$j]
  stopifnot(sum(pairs$within_group) == length(groups) * choose(params$group_size, 2))
  list(pre = pre, groups = groups, pairs = pairs, rows = rows, eligible_rows = eligible,
       positions = data.frame(position = seq_along(categories), dependence_group = membership,
                              encoded_columns = pre$Gsz, min_category_count = indicator_min_count))
}

simulation_scores <- function(a, b) {
  scores <- raw_scores(a, b)
  # Same Gumbel upper tail as TestLS, with stable subtraction near zero.
  scores["gumbel_p_SUP"] <- -expm1(-exp(-scores[["T_SUP"]] / 2) / sqrt(8 * pi))
  stopifnot(all(is.finite(scores)), all(scores[4:6] >= 0 & scores[4:6] <= 1))
  scores
}

simulation_replication <- function(input, seed, validate) {
  start <- proc.time()[["elapsed"]]
  set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
  pre <- input$pre
  n <- nrow(pre$data1hot)
  # Encoding and scaling commute with row permutation because each column keeps its counts.
  permutations <- lapply(input$groups, function(group) sample.int(n))
  stopifnot(all(vapply(permutations, function(p) identical(sort(p), seq_len(n)), logical(1))))
  for (g in seq_along(input$groups)) {
    columns <- pre$group %in% input$groups[[g]]
    p <- permutations[[g]]
    pre$data1hot[, columns] <- input$pre$data1hot[p, columns, drop = FALSE]
    stopifnot(identical(pre$data1hot[order(p), columns, drop = FALSE],
                        input$pre$data1hot[, columns, drop = FALSE]))
  }
  gram <- crossprod(pre$data1hot)
  rest <- lapply(seq_along(pre$Gsz), function(i) gram_fit(pre, gram, i))
  directions <- function(i, j, reuse) {
    if (reuse) {
      stopifnot(!j %in% rest[[i]]$active)
      return(rest[[i]]$res)
    }
    gram_fit(pre, gram, i, j)$res
  }
  pairs <- input$pairs
  pairs$reuse_i <- mapply(function(i, j) j %in% rest[[i]]$safe, pairs$i, pairs$j)
  pairs$reuse_j <- mapply(function(i, j) i %in% rest[[j]]$safe, pairs$i, pairs$j)
  tested <- lapply(seq_len(nrow(pairs)), function(k) {
    pair <- pairs[k, ]
    simulation_scores(directions(pair$i, pair$j, pair$reuse_i),
                      directions(pair$j, pair$i, pair$reuse_j))
  })
  pairs <- cbind(pairs, as.data.frame(do.call(rbind, tested)))
  elapsed <- proc.time()[["elapsed"]] - start

  checks <- NULL
  if (validate) {
    validation_start <- proc.time()[["elapsed"]]
    # First pair in each class and reuse pattern, selected independently of test scores.
    chosen <- which(!duplicated(pairs[c("within_group", "reuse_i", "reuse_j")]))
    checks <- do.call(rbind, lapply(chosen, function(k) {
      pair <- pairs[k, ]
      a <- directions(pair$i, pair$j, pair$reuse_i)
      b <- directions(pair$j, pair$i, pair$reuse_j)
      direct_a <- fit_position(pre, pair$i, pair$j)$res
      direct_b <- fit_position(pre, pair$j, pair$i)$res
      observed <- unlist(pair[names(tested[[k]])])
      direct <- simulation_scores(direct_a, direct_b)
      ordinary <- ordinary_scores(a, b)
      delta <- data.frame(i = pair$i, j = pair$j, within_group = pair$within_group,
                          reuse_i = pair$reuse_i, reuse_j = pair$reuse_j,
                          residual_max_abs_delta = max(abs(a - direct_a), abs(b - direct_b)),
                          statistic_max_rel_delta = max(abs(observed[1:3] - direct[1:3]) /
                                                          pmax(1, abs(direct[1:3]))),
                          p_max_abs_delta = max(abs(observed[4:6] - direct[4:6])),
                          statistic_formula_max_rel_delta = max(abs(observed[1:3] - ordinary) /
                                                                  pmax(1, abs(ordinary))))
      stopifnot(all(unlist(delta[6:9]) < 1e-7))
      cbind(delta, weighted_p_CATParc = observed[["weighted_p_CATParc"]],
            ordinary_p_CATParc = pchisq(observed[["T_CATParc"]],
                                        pre$Gsz[pair$i] * pre$Gsz[pair$j], lower.tail = FALSE))
    }))
    validation_elapsed <- proc.time()[["elapsed"]] - validation_start
  } else {
    validation_elapsed <- 0
  }
  list(seed = seed, pairs = pairs, permutations = permutations, elapsed = elapsed,
       validation_elapsed = validation_elapsed, checks = checks)
}
