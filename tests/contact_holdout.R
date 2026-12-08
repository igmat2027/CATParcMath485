# Independently choose pairs by index, without looking at labels or scores.
source("experiments/contact.R")
family <- commandArgs(TRUE)[1]
a <- load_family(family)
pre <- prepare(a)
set.seed(485)
ix <- sample.int(nrow(a$pairs), 5)
d <- a$pairs[ix,c("i","j")]
direct <- lapply(seq_len(nrow(d)),function(k) {
  i <- d$i[k]
  j <- d$j[k]
  r <- fit_position(pre,i,j)$res
  s <- fit_position(pre,j,i)$res
  raw_scores(r,s)[1:3]
})
d <- cbind(d,do.call(rbind,direct))
out <- file.path("outputs/contact",family,"full")
write.csv(d,file.path(out,"holdout_direct.csv"),row.names=FALSE)
pair_file <- file.path(out,"pairs.csv")
if (file.exists(pair_file)) {
  scores <- c("T_CATParc","T_L2","T_SUP")
  saved <- read.csv(pair_file)
  key <- function(x) paste(x$i,x$j)
  aligned <- saved[match(key(d),key(saved)),scores]
  error <- abs(as.matrix(aligned)-as.matrix(d[scores]))/pmax(1,abs(as.matrix(d[scores])))
  stopifnot(all(error < 1e-7))
  print(apply(error,2,max))
}
