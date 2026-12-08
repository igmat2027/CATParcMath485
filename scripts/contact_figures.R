args <- commandArgs(TRUE)
stopifnot(length(args) == 2, args[2] %in% c("small","full"))
out <- file.path("outputs/contact",args[1],args[2])
d <- read.csv(file.path(out,"pairs.csv"))
stopifnot(all(c(TRUE,FALSE) %in% d$contact))
paper <- data.frame(family=c("PF01037","PF01430","PF13560","PF00502","PF02115","PF02823"),
                    CATParc=c(.827,.834,.912,.859,.800,.799),
                    L2=c(.650,.634,.780,.597,.589,.642),
                    SUP=c(.693,.683,.756,.597,.621,.683))
methods <- names(paper)[-1]
roc <- function(score) {
  stopifnot(all(is.finite(score)))
  o <- order(score,decreasing=TRUE)
  ends <- !duplicated(score[o],fromLast=TRUE)
  data.frame(fpr=c(0,cumsum(!d$contact[o])[ends]/sum(!d$contact)),
             tpr=c(0,cumsum(d$contact[o])[ends]/sum(d$contact)))
}
area <- function(z) sum(diff(z$fpr)*(head(z$tpr,-1)+tail(z$tpr,-1))/2)
curves <- lapply(methods,function(m) roc(d[[paste0("score_",m)]]))
auc <- vapply(curves,area,0.0)
original <- as.numeric(unlist(paper[paper$family==args[1],methods],use.names=FALSE))
summary <- data.frame(family=args[1],configuration=args[2],pairs=nrow(d),
                      positives=sum(d$contact),method=methods,auc=auc,paper_auc=original,
                      full_minus_paper=if(args[2]=="full") auc-original else NA_real_)
# Prespecified sensitivity to ranking by the ordinary chi-square upper tail.
summary$tail_rank_auc <- c(sapply(methods[1:2], function(m) area(roc(-d[[paste0("log_p_",m)]]))),auc[3])
write.csv(summary,file.path(out,"auc.csv"),row.names=FALSE)
write.csv(do.call(rbind,Map(function(z,m) transform(z,method=m),curves,methods)),
          file.path(out,"roc.csv"),row.names=FALSE)
draw <- function() {
  par(mar=c(4.5,4.6,3.7,1.1))
  plot(0,0,type="n",xlim=c(0,1),ylim=c(0,1),xaxs="i",yaxs="i",las=1,
       xlab="False positive rate",ylab="True positive rate",
       main=paste(args[1],if(args[2]=="small") "validation pairs" else "contact prediction"))
  mtext(sprintf("%s pairs  |  %s structural contacts",format(nrow(d),big.mark=","),sum(d$contact)),line=.5)
  abline(0,1,col="grey70",lty=3)
  colors <- c("#006A95","#BF5700","#435E42")
  for(k in seq_along(methods)) lines(curves[[k]],col=colors[k],lwd=2.5,lty=k)
  legend("bottomright",legend=sprintf("%s   %.3f",methods,auc),title="Method   AUC",
         col=colors,lty=1:3,lwd=2.5,bty="n")
}
pdf(file.path(out,"roc.pdf"),width=6,height=5.5)
draw()
dev.off()
png(file.path(out,"roc.png"),width=6,height=5.5,units="in",res=320)
draw()
dev.off()
print(summary)
