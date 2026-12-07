suppressMessages({library(data.table)})
dl <- "dl"; out <- "out"
bp <- rbindlist(lapply(c("binary","multistate","numeric"), function(k) fread(file.path(dl, paste0("bugphyzz_",k,".csv")), skip=1, colClasses=list(character="NCBI_ID"))), fill=TRUE)
saveRDS(bp, file.path(out,"bp.rds"))
gmt <- unlist(lapply(list.files(dl, "^bsdb_.*gmt$", full.names=TRUE), function(f) { l <- readLines(f); l <- l[!startsWith(l,"#")]; unlist(lapply(strsplit(l,"\t"), `[`, -(1:2))) }))
bs <- unique(gmt); saveRDS(bs, file.path(out,"bsdb_ids.rds"))
m <- rbind(fread(file.path(out,"bac120_meta.tsv"), colClasses="character")[, dom:="bac"], fread(file.path(out,"ar53_meta.tsv"), colClasses="character")[, dom:="arc"])
saveRDS(m, file.path(out,"gtdb_meta.rds"))
## the LTP tree and tip table bundled in taxPPro 1.0.2 (removed in 1.1.0)
stopifnot(packageVersion("taxPPro") == "1.0.2"); l <- taxPPro::ltp(); saveRDS(l, file.path(out,"ltp.rds"))
ids <- unique(c(bp$NCBI_ID, bs, m$ncbi_taxid, m$ncbi_species_taxid, l$tip_data$taxid, l$tip_data$species_taxid, l$tip_data$genus_taxid))
ids <- ids[!is.na(ids) & grepl("^[0-9]+$", ids)]
writeLines(ids, file.path(out,"all_ids.txt")); cat(length(ids), "ids; bugphyzz rows", nrow(bp), "; bsdb taxa", length(bs), "\n")
print(bp[, .N, by=.(Evidence)])
