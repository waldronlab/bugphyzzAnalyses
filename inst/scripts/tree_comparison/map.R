suppressMessages({library(data.table); library(ape)})
out <- "out"
tx <- fread(file.path(out,"taxa.tsv"), colClasses="character")
sp_of <- setNames(tx$species, tx$taxid); ge_of <- setNames(tx$genus, tx$taxid); rk_of <- setNames(tx$rank, tx$taxid)
m <- readRDS(file.path(out,"gtdb_meta.rds"))
m[, sp := sp_of[ncbi_taxid]]; m[is.na(sp) | sp=="", sp := sp_of[ncbi_species_taxid]]
m <- m[!is.na(sp) & sp != ""]
cnt <- m[, .(n=.N, type=any(ncbi_type_material_designation!="na")), by=.(sp, rep=gtdb_genome_representative, dom)]
setorder(cnt, sp, -type, -n)
best <- cnt[, .SD[1], by=sp]                # each NCBI species -> its main cluster
# one species per tip: the species with most genomes among those whose main cluster it is
setorder(best, rep, -type, -n); tipmap <- best[, .SD[1], by=rep]
cat("GTDB: NCBI species with a cluster", nrow(best), "; clusters labelled", nrow(tipmap), "; bac", sum(tipmap$dom=="bac"), "\n")
bt <- read.tree(gzfile("dl/bac120.tree.gz")); cat("bac120 tips", Ntip(bt), "\n")
cat("labelled reps in tree", sum(tipmap$rep %in% bt$tip.label), "\n")
l <- readRDS(file.path(out,"ltp.rds")); td <- as.data.table(l$tip_data)
td[, sp := sp_of[as.character(taxid)]]; td[is.na(sp)|sp=="", sp := as.character(species_taxid)]
td <- td[!grepl("^g__", tip_label)]
ltpmap <- td[!is.na(sp) & sp!="", .SD[1], by=sp]
cat("LTP: tips", nrow(td), "; NCBI species", nrow(ltpmap), "\n")
saveRDS(list(best=best, tipmap=tipmap, ltpmap=ltpmap, gtdb_genera=unique(ge_of[best$sp]), ltp_genera=unique(ge_of[ltpmap$sp])), file.path(out,"maps.rds"))
# coverage
bp <- readRDS(file.path(out,"bp.rds")); cur <- bp[Evidence!="asr"]
cur[, rk := rk_of[NCBI_ID]]; cur[, sp := sp_of[NCBI_ID]]; cur[, ge := ge_of[NCBI_ID]]
gs <- best$sp; ls <- ltpmap$sp; gg <- unique(ge_of[gs]); lg <- unique(ge_of[ls])
cs <- unique(cur[rk %in% c("species","strain","subspecies") & !is.na(sp) & sp!="", sp])
cg <- unique(cur[rk=="genus", NCBI_ID])
cat(sprintf("Curated species %d: on LTP %d, on GTDB %d, both %d\n", length(cs), sum(cs %in% ls), sum(cs %in% gs), sum(cs %in% ls & cs %in% gs)))
cat(sprintf("Curated genera %d: on LTP %d, on GTDB %d\n", length(cg), sum(cg %in% lg), sum(cg %in% gg)))
bs <- readRDS(file.path(out,"bsdb_ids.rds")); brk <- rk_of[bs]
bsp <- unique(bs[brk %in% "species"]); bge <- unique(bs[brk %in% "genus"])
cat(sprintf("BugSigDB species %d: on LTP %d, on GTDB %d; genera %d: on LTP %d, on GTDB %d; ranks: %s\n", length(bsp), sum(bsp %in% ls), sum(bsp %in% gs), length(bge), sum(bge %in% lg), sum(bge %in% gg), paste(names(table(brk)), table(brk), collapse=", ")))
nm <- setNames(tx$name, tx$taxid)
cat("BugSigDB species on GTDB only, examples:", head(nm[setdiff(bsp[bsp %in% gs], ls)], 15), sep="\n  ")
cat("BugSigDB species on neither, examples:", head(nm[setdiff(bsp, c(gs, ls))], 10), sep="\n  ")
# per attribute curated species coverage
pa <- cur[!is.na(sp) & sp!="" & rk %in% c("species","strain","subspecies"), .(n=uniqueN(sp), ltp=uniqueN(sp[sp %in% ls]), gtdb=uniqueN(sp[sp %in% gs])), by=Attribute][order(-n)]
print(pa, nrows=50)
