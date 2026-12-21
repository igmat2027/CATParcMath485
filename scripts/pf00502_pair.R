# Yang et al., Sections 2.3 and 5.2. Run at repository root.
source("experiments/contact.R")
out <- "outputs/final/section52"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
export <- function(x, name, rows=FALSE)
  write.csv(x, file.path(out, paste0(name, ".csv")), row.names=rows, na="")
base <- "outputs/contact/PF00502/full"
params <- readRDS(file.path(base,"parameters.rds"))
stopifnot(identical(tools::md5sum(names(params$input_md5)),params$input_md5),
          params$family=="PF00502",params$threshold==4.5,params$C==.07,
          params$A==2,params$lam1==0)
d <- load_family("PF00502")
p <- read.csv(file.path(base,"pairs.csv"))
check <- merge(d$pairs,p,by=c("i","j"),sort=FALSE)
stopifnot(nrow(p)==nrow(d$pairs),nrow(check)==nrow(p),!anyDuplicated(p[c("i","j")]),
          all(check$distance.x==check$distance.y),all(check$contact.x==check$contact.y),
          all(d$mapping==seq_len(ncol(d$msa))),all(is.finite(p$score_CATParc)))
# Require at least the sequence separation of the paper's example, 30 - 23.
eligible <- subset(p, contact & j-i>=7)
eligible <- eligible[order(-eligible$score_CATParc,eligible$i,eligible$j),]
export(eligible,"eligible_contacts")
pair <- eligible[1,]
i <- pair$i
j <- pair$j
aa <- strsplit("ACDEFGHIKLMNPQRSTVWY","")[[1]]
groups <- c("AG","CIMLV","DENQ","FWY","H","KR","P","ST")
stopifnot(identical(sort(strsplit(paste0(groups,collapse=""),"")[[1]]),aa))
pre <- prepare(d)
cached <- function(k) readRDS(file.path(base,"checkpoints",sprintf("fit_%03d.rds",k)))
fi <- cached(i)
fj <- cached(j)
stopifnot(pair$reuse_i==(j %in% fi$safe),pair$reuse_j==(i %in% fj$safe))
# Stored full-regression residuals can include the other site. Refit only
# directions that fail the original solver's conservative reuse criterion.
cache <- file.path(out,"pair_residuals.rds")
key <- list(pair=pair,inputs=params$input_md5,packages=params$packages)
if (file.exists(cache)) {
  res <- readRDS(cache)
  stopifnot(identical(res$key,key))
} else {
  if (!pair$reuse_i || !pair$reuse_j) gram <- start_gram(pre)
  res <- list(key=key,
              a=if(pair$reuse_i) fi$res else gram_fit(pre,gram,i,j)$res,
              b=if(pair$reuse_j) fj$res else gram_fit(pre,gram,j,i)$res)
}
label <- function(k, x) {
  codes <- sort(unique(d$msa[,k]))[-1]
  expected <- scale(outer(d$msa[,k],codes,"==")*1)
  stopifnot(ncol(x)==length(codes),nrow(x)==nrow(d$msa),all(is.finite(x)),
            max(abs(pre$data1hot[,pre$group==k]-expected))<1e-10)
  colnames(x) <- aa[codes]
  x
}
a <- label(i,res$a)
b <- label(j,res$b)
scores <- ordinary_scores(a,b)
original <- unlist(pair[names(scores)],use.names=FALSE)
delta <- max(abs(scores-original)/pmax(1,abs(original)))
stopifnot(delta<1e-7,ncol(a)*ncol(b)==pair$df)
if (!file.exists(cache)) atomic_rds(res,cache)
cross <- crossprod(a,b)
rho <- cross/sqrt(outer(colSums(a^2),colSums(b^2)))
z <- cross/sqrt(crossprod(a^2,b^2))
stopifnot(all(is.finite(rho)),all(is.finite(z)))
for (u in seq_len(ncol(a))) for (v in seq_len(ncol(b))) {
  xy <- a[,u]*b[,v]
  stopifnot(abs(sum(xy)/sqrt(sum(xy^2))-z[u,v])<1e-9,
            abs(cor(a[,u],b[,v])-rho[u,v])<1e-9)
}
export(z,"self_normalized",TRUE)
export(rho,"rho",TRUE)
tab <- expand.grid(aa_i=colnames(a),aa_j=colnames(b),stringsAsFactors=FALSE)
tab$rho <- as.vector(rho)
tab$z <- as.vector(z)
tab$p <- 2*pnorm(-abs(tab$z))
tab$BH <- p.adjust(tab$p,"BH")
tab$n_i <- as.vector(table(factor(aa[match(d$msa[,i],1:20)],levels=aa))[tab$aa_i])
tab$n_j <- as.vector(table(factor(aa[match(d$msa[,j],1:20)],levels=aa))[tab$aa_j])
tab$n_both <- mapply(function(x,y) sum(d$msa[,i]==match(x,aa) & d$msa[,j]==match(y,aa)),
                     tab$aa_i,tab$aa_j)
tab <- tab[order(-abs(tab$z),tab$aa_i,tab$aa_j),]
tab$rank_abs_rho <- rank(-abs(tab$rho),ties.method="min")
export(tab,"associations")
links <- expand.grid(left=groups,right=groups,stringsAsFactors=FALSE)
members <- function(g) strsplit(g,"")[[1]]
links$norm <- mapply(function(l,r) {
  block <- z[rownames(z) %in% members(l),colnames(z) %in% members(r),drop=FALSE]
  if (!length(block)) return(NA_real_)
  s <- svd(block,nu=0,nv=0)$d[1]
  stopifnot(abs(norm(block,"2")-s)<1e-10)
  s
},links$left,links$right)
links <- links[order(-links$norm,links$left,links$right),]
links$display <- is.finite(links$norm) & seq_len(nrow(links))<=23
export(links,"groups")
audit <- data.frame(i,j,distance=pair$distance,score=pair$score_CATParc,
                    candidates=nrow(eligible),sequences=nrow(d$msa),
                    reuse_i=pair$reuse_i,reuse_j=pair$reuse_j,max_relative_error=delta,
                    tests=nrow(tab),nominal=sum(tab$p<.05),BH=sum(tab$BH<.05),
                    R=R.version.string)
export(audit,"audit")
print(audit)
print(head(tab,12))
print(head(links))
