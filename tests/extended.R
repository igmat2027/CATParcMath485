# Read-only data and score audit, including the archived 50 replicates.
source("experiments/contact.R")
inventory <- read.csv("outputs/contact/inventory.csv")
windows <- read.csv("configs/windows.csv")
for (f in inventory$family) {
  a <- load_family(f)
  stopifnot(ncol(a$msa)==inventory$evaluated_positions[inventory$family==f],
            sum(a$pairs$contact)==inventory$contacts[inventory$family==f])
  saved <- file.path("outputs/contact",f,"full","positions.csv")
  if(file.exists(saved)) stopifnot(all(read.csv(saved)$packaged_i==a$mapping))
  message(f," mapped ",length(a$mapping)," positions, ",sum(rowMeans(a$msa==0)<=.01)," ESM rows")
  for(row in which(windows$family==f)) {
    cfg <- windows[row,]
    x <- a$raw[,cfg$start-1L+seq_len(cfg$width)]
    rare <- apply(x,2,function(z) tabulate(z+1L,21)[z+1L]/length(z)<cfg$trim)
    y <- x[rowSums(rare)==0,]
    stopifnot(nrow(y)==cfg$retained,all(apply(y,2,function(z) length(unique(z)))>=3L))
  }
}
for (profile in c("pilot","larger")) {
  root <- file.path("outputs/simulation",profile)
  design <- readRDS(file.path(root,"design.rds"))
  saved <- readRDS(file.path(root,"results.rds"))
  for(r in seq_along(saved)) {
    set.seed(design$replication_seeds[r],kind="Mersenne-Twister",sample.kind="Rejection")
    for(p in saved[[r]]$permutations) stopifnot(identical(sample.int(length(design$rows)),p))
  }
  message(profile," verified ",length(saved)," archived permutation sets")
}
