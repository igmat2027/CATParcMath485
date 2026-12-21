# Confirm the unique order-preserving TXT-to-packaged mapping, using every sequence.
env <- new.env()
load("data/SixProteinFamilies.rda", envir=env)
alphabet <- strsplit("-ACDEFGHIKLMNPQRSTVWY","")[[1]]
for(f in commandArgs(TRUE)) {
  raw <- as.matrix(get(f,env))
  p <- read.csv(file.path("outputs/contact",f,"full/positions.csv"))
  txt <- readLines(paste0("data/",f,".txt"),warn=FALSE)
  stopifnot(length(txt)==nrow(raw), all(nchar(txt)==nrow(p)), identical(p$i,seq_len(nrow(p))))
  encoded <- matrix(match(unlist(strsplit(txt,"",fixed=TRUE)),alphabet)-1L,nrow(raw),byrow=TRUE)
  stopifnot(!anyNA(encoded), all(encoded==raw[,p$packaged_i]))
  for (step in c(1L,-1L)) {
    at <- if(step==1L) 1L else ncol(raw)
    for (i in if(step==1L) p$i else rev(p$i)) {
      while(!all(raw[,at]==encoded[,i])) at <- at+step
      stopifnot(at==p$packaged_i[i])
      at <- at+step
    }
  }
  cat(f, nrow(raw),ncol(raw),nrow(p),"unique mapping verified\n")
}
