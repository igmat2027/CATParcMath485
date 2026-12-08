source("experiments/contact.R")
source("experiments/simulation.R")

args <- commandArgs(TRUE)
profiles <- list(pilot = c(seed = 485L, sequences = 1000L, positions = 15L, group_size = 5L,
                          replications = 12L, workers = 1L),
                 larger = c(seed = 485L, sequences = 1200L, positions = 25L, group_size = 5L,
                           replications = 50L, workers = 2L))
if (!length(args) || !args[1] %in% names(profiles)) {
  stop("Usage: Rscript scripts/simulation.R {pilot|larger} [--seed=N] [--sequences=N] ",
       "[--positions=N] [--group-size=N] [--replications=N] [--workers=N] [--output=PATH]")
}
params <- as.list(profiles[[args[1]]])
out <- file.path("outputs/simulation", args[1])
for (arg in args[-1]) {
  key <- sub("^--([^=]+)=.*$", "\\1", arg)
  value <- sub("^--[^=]+=", "", arg)
  key <- gsub("-", "_", key, fixed = TRUE)
  if (key == "output" && nzchar(value)) {
    out <- value
  } else if (key %in% names(params) && grepl("^[0-9]+$", value)) {
    params[[key]] <- suppressWarnings(as.integer(value))
  } else {
    stop("Invalid option ", arg)
  }
}
stopifnot(all(is.finite(unlist(params))), params$seed >= 0L, params$sequences >= 3L,
          params$group_size >= 2L, params$positions >= 2 * params$group_size,
          params$positions %% params$group_size == 0L, params$replications >= 1L,
          params$workers >= 1L)
params$profile <- args[1]
params$alignment <- "data/SixProteinFamilies.rda"
params$trim <- 0.01
params$alpha <- 0.05
params$A <- 2
params$C <- 0.07
params$lam1 <- 0
params$source_md5 <- tools::md5sum(c(params$alignment, "scripts/simulation.R",
                                    "experiments/simulation.R", "experiments/contact.R",
                                    "experiments/contact_native/gram.c"))
params$R <- R.version.string
params$blas <- extSoftVersion()[["BLAS"]]
params$openmp_threads <- Sys.getenv("OMP_NUM_THREADS", unset = "system default")
params$packages <- vapply(c("CATParc", "MSGLasso", "pracma", "coop"),
                          function(package) as.character(packageVersion(package)), "")

cache <- file.path(out, "checkpoints")
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
start <- proc.time()[["elapsed"]]
logline <- function(...) {
  line <- paste(format(Sys.time()), sprintf("[%0.2fs]", proc.time()[["elapsed"]] - start), ...)
  cat(line, "\n")
  cat(line, "\n", file = file.path(out, "run.log"), append = TRUE)
}
run <- function() {
  meta <- file.path(out, "parameters.rds")
  if (file.exists(meta) && !identical(readRDS(meta), params)) {
    stop("Checkpoint settings or sources changed. Use --output with a fresh directory.")
  }
  atomic_rds(params, meta)
  writeLines(capture.output(dput(params)), file.path(out, "parameters.txt"))
  set.seed(params$seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
  input <- simulation_input(params)
  seeds <- sample.int(.Machine$integer.max, params$replications)
  atomic_rds(list(rows = input$rows, eligible_rows = input$eligible_rows,
                  groups = input$groups, replication_seeds = seeds), file.path(out, "design.rds"))
  write.csv(input$positions, file.path(out, "positions.csv"), row.names = FALSE)
  logline(sprintf("%d eligible rows, %d sampled, %d positions (%d indicators), %d null and %d nominal alternative pairs",
                  length(input$eligible_rows), length(input$rows), params$positions,
                  sum(input$pre$Gsz), sum(!input$pairs$within_group), sum(input$pairs$within_group)),
          sprintf("| %d replication(s), %d worker(s)", params$replications, params$workers))

  checkpoint <- function(r) file.path(cache, sprintf("rep_%04d.rds", r))
  fit <- function(r) {
    warnings <- character()
    result <- withCallingHandlers(simulation_replication(input, seeds[r], validate = r == 1L),
                                  warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    result$warnings <- warnings
    atomic_rds(result, checkpoint(r))
    for (message in unique(warnings)) {
      logline("rep", r, "warning", sum(warnings == message), "time(s):", message)
    }
    logline("rep", r, sprintf("fit and test %.3fs, validation %.3fs, reused %d/%d directions",
                             result$elapsed, result$validation_elapsed,
                             sum(result$pairs$reuse_i) + sum(result$pairs$reuse_j),
                             2L * nrow(result$pairs)))
    TRUE
  }
  indices <- seq_len(params$replications)
  pending <- indices[!file.exists(checkpoint(indices))]
  if (length(pending)) {
    invisible(start_gram(input$pre))
    # Validate before scheduling the remaining replications. With forked workers,
    # keep coop's OpenMP pool out of the parent process.
    if (1L %in% pending) {
      if (params$workers > 1L) {
        validation <- parallel::mcparallel(fit(1L), mc.set.seed = FALSE)
        status <- parallel::mccollect(validation)[[1L]]
        if (!isTRUE(status)) stop("Validation replication failed: ", status)
      } else {
        fit(1L)
      }
      pending <- pending[pending != 1L]
    }
    parallel::mclapply(pending, fit, mc.cores = params$workers,
                      mc.preschedule = FALSE, mc.set.seed = FALSE)
    if (!all(file.exists(checkpoint(indices)))) stop("Replication failed. See run.log and console.")
  }
  result <- lapply(checkpoint(indices), readRDS)
  checks <- result[[1L]]$checks
  write.csv(checks, file.path(out, "validation.csv"), row.names = FALSE)
  logline(sprintf("Validated %d pairs against direct fits. Maximum residual difference %.3g, relative statistic difference %.3g, absolute p-value difference %.3g",
                  nrow(checks), max(checks$residual_max_abs_delta), max(checks$statistic_max_rel_delta),
                  max(checks$p_max_abs_delta)))
  atomic_rds(result, file.path(out, "results.rds"))
  logline("Complete", length(result), "replications.",
          sum(lengths(lapply(result, function(rep) rep$warnings))), "test warnings.")
}
withCallingHandlers(run(), warning = function(w) logline("warning", conditionMessage(w)))
