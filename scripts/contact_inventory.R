source("experiments/contact.R")
families <- sub(".txt$", "", list.files("data", "^PF.*txt$"))
features <- function(msa) sum(apply(msa, 2, function(z) length(unique(z))-1))
inventory <- lapply(families, function(f) {
  a <- load_family(f)
  data.frame(family=f, sequences=nrow(a$raw), packaged_positions=ncol(a$raw),
    packaged_features=features(a$raw), packaged_pairs=choose(ncol(a$raw),2),
    evaluated_positions=ncol(a$msa), features=features(a$msa), pairs=nrow(a$pairs),
    contacts=sum(a$pairs$contact), omitted=paste(setdiff(seq_len(ncol(a$raw)),a$mapping),collapse=" "))
})
dir.create("outputs/contact",recursive=TRUE,showWarnings=FALSE)
write.csv(do.call(rbind,inventory),"outputs/contact/inventory.csv",row.names=FALSE)
