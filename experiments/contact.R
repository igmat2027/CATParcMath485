# Section 5.1. All indices downstream of load_family are 1-based TXT positions.
load_family <- function(family) {
  env <- new.env()
  data("SixProteinFamilies", package = "CATParc", envir = env)
  raw <- as.matrix(get(family, env, inherits = FALSE))
  lines <- readLines(sprintf("data/%s.txt", family), warn = FALSE)
  width <- nchar(lines[1])
  stopifnot(all(nchar(lines) == width), length(lines) == nrow(raw))
  alphabet <- strsplit("-ACDEFGHIKLMNPQRSTVWY", "")[[1]]
  letters <- matrix(unlist(strsplit(lines, "", fixed = TRUE)), nrow(raw), byrow = TRUE)
  codes <- matrix(match(letters, alphabet) - 1L, nrow(raw))
  stopifnot(!anyNA(codes))
  # Require a unique order-preserving embedding of the entire TXT alignment.
  embed <- function(reverse) {
    cols <- seq_len(ncol(raw))
    targets <- seq_len(width)
    if (reverse) { cols <- rev(cols); targets <- rev(targets) }
    mapped <- integer(width)
    at <- 1L
    for (k in targets) {
      while (at <= length(cols) && !all(raw[, cols[at]] == codes[, k])) at <- at + 1L
      if (at > length(cols)) stop("TXT sequence mapping failed for ", family)
      mapped[k] <- cols[at]
      at <- at + 1L
    }
    mapped
  }
  mapping <- embed(FALSE)
  stopifnot(identical(mapping, embed(TRUE)))
  d <- read.csv(sprintf("data/distance_%s.csv", family), header = FALSE,
                col.names = c("i", "j", "distance"))
  d$i <- d$i + 1L
  d$j <- d$j + 1L
  stopifnot(all(d$i >= 1 & d$i < d$j & d$j <= width), !anyDuplicated(d[1:2]),
            all(is.finite(d$distance) & d$distance >= 0), nrow(d) == choose(width, 2))
  d$contact <- d$distance <= 4.5
  list(raw = raw, msa = codes, mapping = mapping, pairs = d)
}

prepare <- function(input) {
  pre <- CATParc::OneHot_Protein(input$msa)
  pre$group <- rep(seq_along(pre$Gsz), pre$Gsz)
  pre
}

fit_position <- function(pre, i, omit = integer()) {
  groups <- seq_along(pre$Gsz)
  keep <- setdiff(groups, c(i, omit))
  sizes <- pre$Gsz[keep]
  n <- nrow(pre$data1hot)
  penalty <- 0.07 * (sqrt(sizes * pre$Gsz[i] / n) + sqrt(2 * log(length(groups) - 2) / n))
  y <- pre$data1hot[, pre$group == i, drop = FALSE]
  x <- pre$data1hot[, pre$group %in% keep, drop = FALSE]
  fit <- CATParc::ModFit(y, x, sizes, 0, penalty)
  active <- keep[tapply(rowSums(fit$Beta != 0) > 0, rep(seq_along(keep), sizes), any)]
  list(res = fit$res, active = active)
}

raw_scores <- function(a, b) {
  cca <- CATParc::TestCCA(a, b)
  ls <- CATParc::TestLS(a, b)
  c(T_CATParc = cca$tstats, T_L2 = ls$tstats_chisq, T_SUP = ls$tstats_sup,
    weighted_p_CATParc = cca$pval, weighted_p_L2 = ls$pval_chisq, gumbel_p_SUP = ls$pval_sup)
}

# Section 5.1 omits the fourth-moment eigenproblems used only for weighted p-values.
# Match TestCCA's centering, covariance repair, SVD and cap.
ordinary_scores <- function(a, b) {
  n <- nrow(a)
  p <- ncol(a)
  q <- ncol(b)
  centered <- scale(cbind(a, b), center = TRUE, scale = FALSE)
  S <- cov(centered)
  repair <- function(M) {
    eig <- eigen(M, symmetric = TRUE)
    tiny <- abs(eig$values) < 1e-8
    if (any(tiny)) {
      eig$values[tiny] <- sqrt(log(max(p,q)) / n)
      M <- sweep(eig$vectors, 2, eig$values, "*") %*% t(eig$vectors)
    }
    M
  }
  left <- seq_len(p)
  right <- p + seq_len(q)
  inv <- pracma::sqrtm(repair(S[left,left,drop=FALSE]))$Binv
  cross <- S[left,right,drop=FALSE]
  block <- inv %*% cross %*% solve(repair(S[right,right,drop=FALSE])) %*% t(cross) %*% inv
  squared <- svd(block, nu=0, nv=0)$d[seq_len(min(p,q))]
  cca <- -n * sum(log1p(-pmin(squared, 0.99)))

  # Each product column in TestLS has mean w and sample variance v.
  w <- crossprod(a,b) / n
  v <- (crossprod(a^2,b^2) - n*w^2) / (n-1)
  if (any(v <= 0)) stop("Undefined self-normalized pair statistic")
  sq <- n*w^2/v
  c(T_CATParc=cca, T_L2=sum(sq), T_SUP=max(sq)-4*log(max(p,q))+log(log(max(p,q))))
}

atomic_rds <- function(object, path) {
  tmp <- tempfile(tmpdir = dirname(path))
  saveRDS(object, tmp, compress = FALSE)
  stopifnot(file.rename(tmp,path))
}

start_gram <- function(pre) {
  src <- "experiments/contact_native/gram.c"
  local_src <- file.path(tempdir(),"gram.c")
  stopifnot(file.copy(src,local_src,overwrite=TRUE))
  old <- setwd(tempdir())
  on.exit(setwd(old))
  stopifnot(system2(file.path(R.home("bin"),"R"),c("CMD","SHLIB","gram.c"))==0L)
  dyn.load(file.path(tempdir(),"gram.so"))
  crossprod(pre$data1hot)
}

gram_fit <- function(pre, gram, i, omit=integer()) {
  groups <- seq_along(pre$Gsz)
  keep <- setdiff(groups,c(i,omit))
  cols <- which(pre$group %in% keep)
  target <- which(pre$group==i)
  sizes <- pre$Gsz[keep]
  n <- nrow(pre$data1hot)
  q <- length(target)
  pen <- .07*(sqrt(sizes*q/n) + sqrt(2*log(length(groups)-2)/n))
  ans <- .C("contact_gram",gram,ncol(gram),cols-1L,length(cols),target-1L,q,n,
            as.integer(sizes),length(keep),pen,B=double(length(cols)*q),
            touched=integer(length(keep)),iterations=integer(1),PACKAGE="gram")
  B <- matrix(ans$B,ncol=q)
  nz <- rowSums(B!=0)>0
  res <- pre$data1hot[,target,drop=FALSE]
  if (any(nz)) res <- res - pre$data1hot[,cols[nz],drop=FALSE] %*% B[nz,,drop=FALSE]
  # Removing a group before the sentinel shifts its location in the reduced model.
  safe <- !as.logical(ans$touched) & (length(cols)<1000L | (cumsum(sizes)-sizes)>=1000L)
  list(res=res, safe=keep[safe], active=keep[tapply(nz,rep(seq_along(keep),sizes),any)])
}
