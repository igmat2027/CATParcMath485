args <- commandArgs(TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/simulation_figures.R OUTPUT_DIRECTORY")
out <- args[1]
params <- readRDS(file.path(out, "parameters.rds"))
reps <- readRDS(file.path(out, "results.rds"))
stopifnot(length(reps) == params$replications)

methods <- c("CATParc", "L2", "SUP")
p_columns <- c("weighted_p_CATParc", "weighted_p_L2", "gumbel_p_SUP")
alpha <- params$alpha
area <- function(curve) sum(diff(curve$fpr) * (head(curve$tpr, -1) + tail(curve$tpr, -1)) / 2)

evaluate <- function(method, column) {
  probabilities <- lapply(reps, function(rep) rep$pairs[[column]])
  # Shared thresholds capture every empirical ROC step. Inf includes p = 1.
  cutoffs <- sort(unique(c(0, alpha, unlist(probabilities), Inf)))
  curves <- Map(function(rep, p, index) {
    within <- rep$pairs$within_group
    null <- sort(p[!within])
    alternative <- sort(p[within])
    stopifnot(length(null) > 0L, length(alternative) > 0L, all(is.finite(p)))
    # With left.open = TRUE, findInterval counts p strictly below each cutoff.
    curve <- data.frame(fpr = findInterval(cutoffs, null, left.open = TRUE) / length(null),
                        tpr = findInterval(cutoffs, alternative, left.open = TRUE) / length(alternative))
    auc <- area(curve)
    rank_auc <- (sum(rank(-p)[within]) - length(alternative) * (length(alternative) + 1) / 2) /
      (length(null) * length(alternative))
    alpha_row <- match(alpha, cutoffs)
    stopifnot(abs(auc - rank_auc) < 1e-10,
              curve$fpr[alpha_row] == mean(null < alpha),
              curve$tpr[alpha_row] == mean(alternative < alpha))
    list(curve = curve,
         metrics = data.frame(replication = index, method = method, seed = rep$seed,
                              null_pairs = length(null), nominal_alternative_pairs = length(alternative),
                              auc = auc, type_i_error = curve$fpr[alpha_row],
                              power = curve$tpr[alpha_row], runtime_seconds = rep$elapsed,
                              validation_seconds = rep$validation_elapsed,
                              reused_directions = sum(rep$pairs$reuse_i) + sum(rep$pairs$reuse_j),
                              warnings = length(rep$warnings)))
  }, reps, probabilities, seq_along(reps))
  median_rate <- function(name) {
    rates <- vapply(curves, function(rep) rep$curve[[name]], numeric(length(cutoffs)))
    apply(rates, 1, median)
  }
  list(roc = data.frame(method = method, p_cutoff = cutoffs,
                        fpr = median_rate("fpr"), tpr = median_rate("tpr")),
       metrics = do.call(rbind, lapply(curves, function(rep) rep$metrics)))
}
results <- Map(evaluate, methods, p_columns)
per_rep <- do.call(rbind, lapply(results, function(result) result$metrics))
roc <- do.call(rbind, lapply(results, function(result) result$roc))
summary <- do.call(rbind, lapply(results, function(result) {
  d <- result$metrics
  quantities <- d[c("auc", "type_i_error", "power", "runtime_seconds")]
  stats <- c(mean = mean, median = median, sd = sd)
  columns <- unlist(lapply(quantities, function(x) vapply(stats, function(f) f(x), numeric(1))))
  cbind(data.frame(method = d$method[1], replications = nrow(d), alpha = alpha,
                   median_roc_auc = area(result$roc)), as.data.frame(as.list(columns)))
}))
write.csv(per_rep, file.path(out, "per_replication.csv"), row.names = FALSE)
write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
write.csv(roc, file.path(out, "roc.csv"), row.names = FALSE)

subtitle <- sprintf("%s replications  |  %s sequences  |  %d positions in blocks of %d",
                    params$replications, format(params$sequences, big.mark = ","),
                    params$positions, params$group_size)
colors <- c("#006A95", "#BF5700", "#435E42")
symbols <- c(16, 17, 15)
nominal_color <- "#A24351"
draw_roc <- function() {
  par(mar = c(5.5, 4.7, 4, 1.1), las = 1)
  plot(0, 0, type = "n", xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i",
       xlab = "Median false positive rate", ylab = "Median true positive rate",
       main = "PF00502 block-permutation simulation")
  mtext(subtitle, line = .7, cex = .88)
  abline(0, 1, col = "grey75", lty = 3)
  abline(v = alpha, col = nominal_color, lty = 2)
  for (i in seq_along(results)) {
    curve <- results[[i]]$roc
    lines(curve$fpr, curve$tpr, col = colors[i], lwd = 2.4, lty = i)
    point <- curve[curve$p_cutoff == alpha, ]
    points(point$fpr, point$tpr, pch = symbols[i], col = colors[i], cex = 1.15, xpd = NA)
  }
  legend("bottomright", legend = sprintf("%s   %.4f", methods, summary$median_roc_auc),
         title = "Method   Median ROC AUC", col = colors, lwd = 2.4, lty = seq_along(methods),
         bty = "n", inset = .035)
  mtext(sprintf("Markers show median rates at p < %.2f. Red line shows %.0f%% FPR.", alpha, alpha * 100),
        side = 1, line = 4.45, cex = .8)
}

draw_rates <- function() {
  par(mfrow = c(1, 2), oma = c(1.65, 0, 3.6, 0), mar = c(2.65, 4.5, 2.1, 1.1), las = 1)
  for (metric in c("type_i_error", "power")) {
    size <- metric == "type_i_error"
    values <- lapply(results, function(result) 100 * result$metrics[[metric]])
    quartiles <- vapply(values, quantile, numeric(3), probs = c(.25, .50, .75))
    upper <- if (size) max(10, 1.15 * max(quartiles)) else 105
    plot(seq_along(methods), quartiles[2, ], type = "n", xaxt = "n", xlim = c(.75, 3.25),
         ylim = c(0, upper),
         xlab = "", ylab = if (size) "Null pairs rejected (%)" else "Within-block pairs rejected (%)",
         main = if (size) "Empirical Type I error" else "Empirical power")
    axis(1, at = seq_along(methods), labels = methods)
    if (size) abline(h = 100 * alpha, col = nominal_color, lty = 2)
    segments(seq_along(methods), quartiles[1, ], seq_along(methods), quartiles[3, ],
             col = colors, lwd = 2.6)
    points(seq_along(methods), quartiles[2, ], pch = symbols, col = colors, cex = 1.25)
  }
  mtext(sprintf("PF00502 block permutations at nominal %.0f%%", 100 * alpha), outer = TRUE,
        side = 3, line = 1.9, cex = 1.2, font = 2)
  mtext(subtitle, outer = TRUE, side = 3, line = .45, cex = .86)
  mtext("Points show medians and bars span the middle 50% of replications.",
        outer = TRUE, side = 1, line = .35, cex = .82)
}

export <- function(name, draw, width, height) {
  pdf(file.path(out, paste0(name, ".pdf")), width = width, height = height)
  draw()
  dev.off()
  png(file.path(out, paste0(name, ".png")), width = width, height = height, units = "in", res = 360)
  draw()
  invisible(dev.off())
}
export("roc", draw_roc, 7.0, 5.9)
export("rates", draw_rates, 8.6, 4.75)
print(summary, row.names = FALSE)
