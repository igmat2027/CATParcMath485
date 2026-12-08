source("experiments/contact.R")
dir.create("outputs/contact", recursive = TRUE, showWarnings = FALSE)
for (f in commandArgs(TRUE)) {
  a <- load_family(f)
  prep <- system.time(pre <- prepare(a))[["elapsed"]]
  # Target an observed group size nearest the median, then a smaller group.
  sizes <- pre$Gsz
  positions <- unique(sapply(c(.5, .2), function(q) which.min(abs(sizes - quantile(sizes, q)))))
  rows <- list()
  for (i in positions) {
    tm <- system.time(fit <- fit_position(pre, i))[["elapsed"]]
    rows[[length(rows)+1L]] <- data.frame(family=f, i=i, size=sizes[i],
      preprocess_s=prep, fit_s=tm, active=length(fit$active), predictors=length(sizes)-1)
    print(tail(rows, 1))
    write.csv(do.call(rbind, rows), sprintf("outputs/contact/benchmark_%s.csv", f), row.names=FALSE)
  }
}
