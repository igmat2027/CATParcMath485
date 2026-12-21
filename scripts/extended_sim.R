source("experiments/contact.R")
source("experiments/simulation.R")
args <- commandArgs(TRUE)
family <- args[1]
profile <- args[2]
out <- args[3]
smoke <- args[4]=="smoke"
set.seed(as.integer(args[5]), kind="Mersenne-Twister", sample.kind="Rejection")
nrep <- as.integer(args[6])
legacy <- profile %in% c("pilot","larger")
alignment <- "data/SixProteinFamilies.rda"
env <- new.env()
load(alignment, envir=env)
raw <- as.matrix(get(family, env))
if (legacy) {
  path <- file.path("outputs/simulation",profile)
  saved <- function(name) readRDS(file.path(path,paste0(name,".rds")))
  design <- saved("design")
  original <- saved("results")
  params <- saved("parameters")
  stopifnot(family=="PF00502", tools::md5sum(alignment)==params$source_md5[[alignment]],
            length(original)==params$replications)
  cols <- seq_len(params$positions)
  rows <- design$rows
  groups <- design$groups
  seeds <- design$replication_seeds
  nrep <- if(smoke) 1L else length(original)
} else {
  windows <- read.csv("configs/windows.csv")
  cfg <- windows[windows$family==family & grepl(profile,windows$cases),]
  stopifnot(nrow(cfg)==1L)
  cols <- cfg$start+seq_len(cfg$width)-1L
  rare <- apply(raw[,cols],2,function(x) tabulate(x+1,21)[x+1]/length(x)<cfg$trim)
  rows <- which(rowSums(rare)==0)
  h <- if(profile %in% c("5","7")) 5L else 10L
  stopifnot(length(rows)==cfg$retained, length(cols)%%h==0,
            all(apply(raw[rows,cols],2,function(x) length(unique(x)))>=3))
  if(smoke) cols <- head(cols,2*h)
  groups <- split(seq_along(cols),ceiling(seq_along(cols)/h))
  seeds <- sample.int(.Machine$integer.max,nrep)
  if(smoke) nrep <- 1L
}
msa <- raw[rows,cols,drop=FALSE]
block <- rep(seq_along(groups),lengths(groups))
ij <- t(combn(seq_along(cols),2))
pairs <- data.frame(i=ij[,1],j=ij[,2],within_group=block[ij[,1]]==block[ij[,2]])
atomic_rds(list(rows=rows,columns=cols,groups=groups,seeds=seeds),file.path(out,"design.rds"))
write.csv(data.frame(i=seq_along(cols),packaged_i=cols,block),file.path(out,"positions.csv"),row.names=FALSE)
if (!legacy && !all(file.exists(file.path(out,sprintf("rep_%04d.rds",seq_len(nrep)))))) {
  input <- list(pre=prepare(list(msa=msa)),groups=groups,pairs=pairs)
  invisible(start_gram(input$pre))
}
alphabet <- strsplit("-ACDEFGHIKLMNPQRSTVWY","")[[1]]
for (r in seq_len(nrep)) {
  prefix <- file.path(out,sprintf("rep_%04d",r))
  cache <- paste0(prefix,".rds")
  if(legacy) {
    result <- original[[r]]
  } else {
    if(!file.exists(cache)) atomic_rds(simulation_replication(input,seeds[r],smoke),cache)
    result <- readRDS(cache)
  }
  p <- result$pairs
  stopifnot(result$seed==seeds[r], all(p$i==pairs$i), all(p$j==pairs$j),
            identical(p$within_group,pairs$within_group), nrow(p)==nrow(pairs))
  simulated <- msa
  set.seed(seeds[r])
  for(g in seq_along(groups)) {
    perm <- result$permutations[[g]]
    stopifnot(identical(perm,sample.int(nrow(msa))))
    simulated[,groups[[g]]] <- msa[perm,groups[[g]],drop=FALSE]
  }
  if(all(file.exists(paste0(prefix,c(".ready",".txt",".csv"))))) next
  writeLines(apply(simulated,1,function(z) paste0(alphabet[z+1],collapse="")),paste0(prefix,".txt"))
  write.csv(cbind(p,seed=seeds[r],seconds=result$elapsed),paste0(prefix,".csv"),row.names=FALSE)
  stopifnot(file.create(paste0(prefix,".ready")))
  message("Prepared ",prefix)
}
