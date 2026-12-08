#!/usr/bin/env Rscript
library(CATParc)
options(warn = 1)

run_smoke <- function() {
  data(SixProteinFamilies)
  elapsed <- function() unname(proc.time()[["elapsed"]])
  start <- elapsed()

  # README preprocessing and pairwise model inputs.
  pre <- OneHot_Protein(PF00502)
  x_all <- pre$data1hot
  Gsz <- pre$Gsz
  allend <- cumsum(Gsz)
  allstart <- c(1, (allend + 1)[-length(Gsz)])
  y1 <- as.matrix(x_all[, allstart[1]:allend[1]])
  y2 <- as.matrix(x_all[, allstart[2]:allend[2]])
  x <- x_all[, -c(allstart[1]:allend[1], allstart[2]:allend[2])]
  xGsz <- Gsz[-c(1, 2)]
  preprocessing <- elapsed() - start

  penalty <- function(y) {
    0.07 * (sqrt(xGsz * ncol(y) / nrow(x)) +
              sqrt(2 * log(length(xGsz)) / nrow(x)))
  }
  check_fit <- function(fit, y) {
    stopifnot(identical(dim(fit$Beta), c(ncol(x), ncol(y))),
              identical(dim(fit$res), dim(y)),
              all(is.finite(fit$Beta)), all(is.finite(fit$res)),
              isTRUE(all.equal(fit$res, y - x %*% fit$Beta)))
  }
  stopifnot(length(Gsz) == ncol(PF00502), sum(Gsz) == ncol(x_all),
            nrow(x_all) == nrow(PF00502), all(Gsz > 0),
            all(is.finite(x_all)), max(abs(colMeans(x_all))) < 1e-10,
            max(abs(colSums(x_all^2) / (nrow(x_all) - 1) - 1)) < 1e-10)

  fit_start <- elapsed()
  mod1 <- ModFit(y1, x, xGsz, lam1 = 0, lamG = penalty(y1))
  fit1 <- elapsed() - fit_start
  fit_start <- elapsed()
  mod2 <- ModFit(y2, x, xGsz, lam1 = 0, lamG = penalty(y2))
  fit2 <- elapsed() - fit_start
  check_fit(mod1, y1)
  check_fit(mod2, y2)

  test_start <- elapsed()
  cca <- TestCCA(mod1$res, mod2$res)
  # One TestLS call returns both README results.
  ls <- TestLS(mod1$res, mod2$res)
  testing <- elapsed() - test_start
  runtime <- elapsed() - start

  results <- data.frame(
    method = c("CATParc", "L2", "SUP"),
    statistic = c(cca$tstats, ls$tstats_chisq, ls$tstats_sup),
    p_value = c(cca$pval, ls$pval_chisq, ls$pval_sup)
  )
  stopifnot(all(is.finite(results$statistic)), all(is.finite(results$p_value)),
            all(results$p_value >= 0 & results$p_value <= 1))
  timing <- data.frame(
    phase = c("preprocess_and_slice", "fit_position_1", "fit_position_2", "tests", "total"),
    seconds = c(preprocessing, fit1, fit2, testing, runtime)
  )
  fits <- data.frame(
    position = c(1, 2),
    response_columns = c(ncol(y1), ncol(y2)),
    coefficient_rows = ncol(x),
    nonzero_coefficients = c(sum(mod1$Beta != 0), sum(mod2$Beta != 0)),
    residual_rms = c(sqrt(mean(mod1$res^2)), sqrt(mean(mod2$res^2)))
  )
  cat("MSA:", dim(PF00502), "\nEncoded:", dim(x_all),
      "\nGroups:", length(Gsz), " range:", range(Gsz),
      "\nPredictors:", dim(x), " groups:", length(xGsz), "\n")
  print(fits, row.names = FALSE)
  print(results, row.names = FALSE, digits = 12)
  print(timing, row.names = FALSE)
  print(sessionInfo())

  out <- "outputs/smoke"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(results, file.path(out, "results.csv"), row.names = FALSE)
  write.csv(timing, file.path(out, "timing.csv"), row.names = FALSE)
  write.csv(fits, file.path(out, "fits.csv"), row.names = FALSE)
  write.csv(data.frame(position = seq_along(Gsz), size = Gsz),
            file.path(out, "groups.csv"), row.names = FALSE)
  saveRDS(list(parameters = list(family = "PF00502", positions = c(1L, 2L),
                                 A = 2, C = 0.07, lam1 = 0, seed = NULL),
               penalties = list(penalty(y1), penalty(y2)), fits = list(mod1, mod2),
               cca = cca, ls = ls, session = sessionInfo()),
          file.path(out, "intermediates.rds"))
}

run_smoke()
