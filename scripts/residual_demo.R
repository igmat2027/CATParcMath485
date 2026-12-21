# Section 2.3 formula validation using the checked-in PF00502 smoke fits only.
args <- commandArgs(TRUE)
out <- if(length(args)) args[1] else "outputs/extended/smoke/residuals"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
fit <- readRDS("outputs/smoke/intermediates.rds")
stopifnot(fit$parameters$family=="PF00502",all(fit$parameters$positions==1:2))
load("data/SixProteinFamilies.rda")
msa <- as.matrix(PF00502)
aa <- strsplit("ACDEFGHIKLMNPQRSTVWY","")[[1]]
groups <- c("AG","CIMLV","DENQ","FWY","H","KR","P","ST")
group <- function(x) groups[grepl(x,groups,fixed=TRUE)]
residual <- function(i) {
  # Package removes first observed category after removing empty indicators.
  codes <- sort(unique(msa[,i]))[-1]
  r <- fit$fits[[i]]$res
  stopifnot(length(codes)==ncol(r),nrow(r)==nrow(msa),all(is.finite(r)))
  colnames(r) <- aa[codes]
  r
}
a <- residual(1)
b <- residual(2)
cross <- crossprod(a,b)
rho <- cross/sqrt(outer(colSums(a^2),colSums(b^2)))
z <- cross/sqrt(crossprod(a^2,b^2))
z[!is.finite(z) | !is.finite(rho)] <- NA
rho[!is.finite(rho)] <- NA
# Independent scalar and package checks. TestLS uses centered sample variance.
for(i in seq_len(ncol(a))) for(j in seq_len(ncol(b))) {
  v <- a[,i]*b[,j]
  stopifnot(abs(sum(v)/sqrt(sum(v^2))-z[i,j])<1e-10,
            abs(cor(a[,i],b[,j])-rho[i,j])<1e-10,
            abs(sqrt(length(v))*mean(v)/sd(v)-fit$ls$cov_selfnorm[i,j])<1e-9)
}
full <- function(values) {
  x <- matrix(NA_real_,20,20,dimnames=list(aa,aa))
  x[rownames(values),colnames(values)] <- values
  x
}
tab <- expand.grid(aa1=aa,aa2=aa,stringsAsFactors=FALSE)
tab$rho <- as.vector(full(rho))
tab$z <- as.vector(full(z))
tab$p <- 2*pnorm(-abs(tab$z))
valid <- is.finite(tab$p)
tab$BH <- NA_real_
tab$BH[valid] <- p.adjust(tab$p[valid],method="BH")
tab$sign <- sign(tab$rho)
write.csv(tab,file.path(out,"amino.csv"),row.names=FALSE)
ranked <- tab[valid,]
write.csv(ranked[order(-abs(ranked$rho)),],file.path(out,"ranked.csv"),row.names=FALSE)
links <- expand.grid(left=groups,right=groups,stringsAsFactors=FALSE)
links$norm <- mapply(function(l,r) {
  block <- z[vapply(rownames(z),group,"")==l,vapply(colnames(z),group,"")==r,drop=FALSE]
  if(length(block) && all(is.finite(block))) norm(block,"2") else NA_real_
},links$left,links$right)
links <- links[order(-links$norm),]
write.csv(links,file.path(out,"groups.csv"),row.names=FALSE)
pdf(file.path(out,"heatmap.pdf"),width=7,height=6)
par(mar=c(4,4,3,5))
limit <- max(abs(z),na.rm=TRUE)
pal <- colorRampPalette(c("#2166ac","white","#b2182b"))(101)
image(seq_len(ncol(z)),seq_len(nrow(z)),t(z),axes=FALSE,col=pal,zlim=c(-limit,limit),
      xlab="Position 2",ylab="Position 1",main="PF00502 fixture · signed statistic")
axis(1,seq_len(ncol(z)),colnames(z))
axis(2,seq_len(nrow(z)),rownames(z),las=1)
for(i in seq_len(nrow(z))) for(j in seq_len(ncol(z)))
  text(j,i,round(z[i,j],1),col=if(abs(z[i,j])>limit*.6) "white" else "black")
dev.off()
# Allocate ribbon heights in spectral norm units at each end.
links <- head(subset(links,is.finite(norm) & norm>0),23)
gap <- sum(links$norm)*.03
bounds <- function(side) {
  sizes <- vapply(groups,function(g) sum(links$norm[side==g]),0.)
  cumsum(sizes+gap)-sizes
}
left <- bounds(links$left)
right <- bounds(links$right)
colors <- setNames(hcl.colors(8,"Dark 3"),groups)
pdf(file.path(out,"sankey.pdf"),width=7,height=6)
plot.new()
plot.window(c(-.18,1.18),c(0,sum(links$norm)+9*gap))
title("PF00502 fixture · group spectral norms")
text(c(0,1),0,c("Position 1","Position 2"))
for(side in c("left","right")) for(g in groups) {
  x <- as.integer(side=="right")
  y <- if(x) right[g] else left[g]
  h <- sum(links$norm[links[[side]]==g])
  if(h>0) {
    rect(x-.01,y,x+.01,y+h,col=colors[g],border=NA)
    text(x,y+h/2,g,pos=if(x) 4 else 2)
  }
}
x <- seq(0,1,length.out=101)
for(k in seq_len(nrow(links))) {
  l <- links$left[k]
  r <- links$right[k]
  h <- links$norm[k]
  y <- left[l]+(right[r]-left[l])*x^2*(3-2*x)
  polygon(c(x,rev(x)),c(y,rev(y)+h),col=adjustcolor(colors[l],.55),border=NA)
  left[l] <- left[l]+h
  right[r] <- right[r]+h
}
dev.off()
message(sum(valid)," tested combinations, ",nrow(links)," displayed links")
