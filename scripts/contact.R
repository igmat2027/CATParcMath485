library(CATParc)
source("experiments/contact.R")
args <- commandArgs(TRUE)
stopifnot(length(args)==2, args[2] %in% c("small","full"))
family <- match.arg(args[1], sub(".txt$", "", list.files("data","^PF.*txt$")))
mode <- args[2]
out <- file.path("outputs/contact",family,mode)
cache <- file.path(out,"checkpoints")
dir.create(cache, recursive=TRUE, showWarnings=FALSE)
started <- proc.time()[["elapsed"]]
logline <- function(...) {
  line <- paste(format(Sys.time()), sprintf("[%0.1fs]",proc.time()[["elapsed"]]-started), ...)
  cat(line, "\n")
  cat(line, "\n", file=file.path(out,"run.log"), append=TRUE)
}
options(warn=1)
run <- function() {
  inputs <- c(sprintf("data/%s.txt",family), sprintf("data/distance_%s.csv", family),
              "experiments/contact.R","scripts/contact.R","experiments/contact_native/gram.c")
  params <- list(family=family,mode=mode,A=2,C=.07,lam1=0,threshold=4.5,seed=NULL,
                 input_md5=tools::md5sum(inputs),commit=system2("git",c("rev-parse","HEAD"),stdout=TRUE),
                 R=R.version.string,packages=sapply(c("CATParc","MSGLasso","coop","pracma"),
                   function(p) as.character(packageVersion(p))))
  meta <- file.path(out,"parameters.rds")
  if (file.exists(meta) && !identical(readRDS(meta),params)) stop("Checkpoint parameters changed: use a fresh output directory")
  atomic_rds(params,meta)
  a <- load_family(family)
  pre <- prepare(a)
  gram <- start_gram(pre)
  m <- length(pre$Gsz)
  write.csv(data.frame(i=seq_len(m), packaged_i=a$mapping, group_size=pre$Gsz),
            file.path(out,"positions.csv"),row.names=FALSE)
  pairs <- a$pairs
  rest <- vector("list",m)
  get_rest <- function(i) {
    file <- file.path(cache,sprintf("fit_%03d.rds",i))
    if (!file.exists(file)) {
      atomic_rds(gram_fit(pre,gram,i),file)
      logline("fit",i)
    }
    readRDS(file)
  }
  if (mode=="small") {
    rest[[1]] <- get_rest(1)
    # Exercise a nonzero block and a zero block, with both outcome classes.
    anchor <- pairs[pairs$i==1,]
    js <- unique(c(2L, 7L, head(rest[[1]]$active,1), head(rest[[1]]$safe,1),
                   tail(rest[[1]]$safe,1), ceiling(m/2)))
    pairs <- rbind(anchor[anchor$j %in% js,],
                   pairs[pairs$i==m-1L & pairs$j==m,])

  }
  for (i in unique(c(pairs$i,pairs$j))) if (is.null(rest[[i]])) rest[[i]] <- get_rest(i)
  score_row <- function(i) {
    batch <- pairs[pairs$i==i,]
    file <- file.path(cache,sprintf("row_%03d.rds",i))
    if (!file.exists(file)) {
      rows_i <- lapply(batch$j,function(j) {
        reuse_i <- j %in% rest[[i]]$safe
        reuse_j <- i %in% rest[[j]]$safe
        r <- if (reuse_i) rest[[i]]$res else gram_fit(pre,gram,i,j)$res
        s <- if (reuse_j) rest[[j]]$res else gram_fit(pre,gram,j,i)$res
        t <- ordinary_scores(r,s)
        stopifnot(all(is.finite(t)))
        info <- data.frame(j=j, reuse_i=reuse_i, reuse_j=reuse_j,t(t),check.names=FALSE)
        if (mode=="small") {
          direct_r <- fit_position(pre,i,j)$res
          direct_s <- fit_position(pre,j,i)$res
          ref <- raw_scores(direct_r,direct_s)
          same <- raw_scores(r,s)
          info$max_abs_residual_delta <- max(abs(r-direct_r),abs(s-direct_s))
          info$relative_stat_delta <- max(abs(t-ref[1:3])/pmax(1,abs(ref[1:3])))
          info$formula_delta <- max(abs(t-same[1:3])/pmax(1,abs(same[1:3])))
          info <- cbind(info,as.data.frame(as.list(ref)))
          names(info)[(ncol(info)-5):ncol(info)] <- paste0("direct_",names(ref))
          stopifnot(info$formula_delta < 1e-8,info$relative_stat_delta < 1e-7,
                    info$max_abs_residual_delta < 1e-7)
        }
        info
      })
      result <- merge(batch,do.call(rbind,rows_i),by="j",sort=FALSE)
      atomic_rds(result,file)
      logline("scored position",i,"pairs",nrow(result))
    }
    readRDS(file)
  }
  workers <- as.integer(Sys.getenv("CONTACT_WORKERS","1"))
  stopifnot(is.finite(workers),workers>=1)
  rows <- parallel::mclapply(unique(pairs$i), score_row,mc.cores=workers,mc.preschedule=FALSE)
  if (any(!vapply(rows,is.data.frame,logical(1)))) stop("A row failed. See run log and rerun.")

  results <- do.call(rbind,rows)
  stopifnot(nrow(results)==nrow(pairs), !anyDuplicated(results[c("i","j")]))
  if (mode=="small") stopifnot(any(results$reuse_i | results$reuse_j),
                               any(!results$reuse_i | !results$reuse_j))
  results$df <- pre$Gsz[results$i]*pre$Gsz[results$j]
  for (method in c("CATParc","L2")) {
    stat <- results[[paste0("T_",method)]]
    results[[paste0("score_",method)]] <- (stat-results$df)/sqrt(2*results$df)
    results[[paste0("log_p_",method)]] <- pchisq(stat,results$df,lower.tail=FALSE,log.p=TRUE)
  }
  results$score_SUP <- results$T_SUP
  results$p_SUP <- -expm1(-exp(-results$T_SUP/2)/sqrt(8*pi))
  write.csv(results,file.path(out,"pairs.csv"),row.names=FALSE)
  logline("complete",nrow(results),"pairs")
}
withCallingHandlers(run(),warning=function(w) logline("warning",conditionMessage(w)))
