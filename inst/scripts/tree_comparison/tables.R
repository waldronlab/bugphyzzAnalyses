## Result tables for README.md, from the files in out/. Usage: Rscript tables.R <results_dir>
suppressMessages(library(data.table))
res_dir <- commandArgs(TRUE)[1]
tx <- fread("out/taxa.tsv", colClasses = "character")
rk_of <- setNames(tx$rank, tx$taxid); sp_of <- setNames(tx$species, tx$taxid)
ge_of <- setNames(tx$genus, tx$taxid); nm_of <- setNames(tx$name, tx$taxid)
maps <- readRDS("out/maps.rds")
ls <- maps$ltpmap$sp; gs <- maps$best$sp
lg <- unique(ge_of[ls]); gg <- unique(ge_of[gs])
ls_cv <- maps$ltpmap[kingdom_taxid == "2", sp]; gs_cv <- maps$tipmap[dom == "bac", sp]

## Coverage: NCBI taxa that each tree can place
cur <- readRDS("out/bp.rds")[Evidence != "asr"]
cur[, `:=`(rk = rk_of[NCBI_ID], sp = sp_of[NCBI_ID])]
cs <- unique(cur[rk %in% c("species", "strain", "subspecies") & !is.na(sp) & sp != "", sp])
cg <- unique(cur[rk == "genus", NCBI_ID])
bs <- readRDS("out/bsdb_ids.rds")
bsp <- unique(bs[rk_of[bs] %in% "species"]); bge <- unique(bs[rk_of[bs] %in% "genus"])
odd <- " sp[.]| bacterium|CAG:|oral taxon"
row <- function(what, x, l, g) data.table(what, n = length(x), ltp = sum(x %in% l), gtdb = sum(x %in% g))
## "On the tree" means assigned to a tip, bacteria and archaea: an NCBI species gets the state of
## the tip (GTDB cluster) holding most of its genomes, and several species can share a tip. The
## cross-validation uses fewer: bacterial tips only, one species per tip (cross_validation.tsv).
suppressMessages(library(ape))
lt <- readRDS("out/ltp.rds")$tree; gt <- read.tree(gzfile("dl/bac120.tree.gz"))
coverage <- rbind(
    data.table(what = "NCBI species on the tree", n = NA, ltp = length(ls), gtdb = length(gs)),
    data.table(what = "tree tips with an NCBI species", n = NA, ltp = nrow(maps$ltpmap), gtdb = nrow(maps$tipmap)),
    data.table(what = "bacterial tips in the cross-validation", n = NA,
               ltp = nrow(maps$ltpmap[kingdom_taxid == "2"]), gtdb = nrow(maps$tipmap[dom == "bac"])),
    data.table(what = "median branch length (LTP: whole tree; GTDB: bacterial tree)", n = NA,
               ltp = round(median(lt$edge.length), 4), gtdb = round(median(gt$edge.length), 4)),
    row("curated species", cs, ls, gs),
    row("curated genera", cg, lg, gg),
    row("BugSigDB species", bsp, ls, gs),
    row("BugSigDB genera", bge, lg, gg),
    ## the same counts on the cross-validation's tips only: bacteria, one NCBI species per tip
    row("curated species, one per bacterial tip", cs, ls_cv, gs_cv),
    row("BugSigDB species, one per bacterial tip", bsp, ls_cv, gs_cv),
    data.table(what = "BugSigDB species on GTDB only, named sp./bacterium/CAG:/oral taxon",
               n = length(setdiff(bsp[bsp %in% gs], ls)), ltp = NA,
               gtdb = sum(grepl(odd, nm_of[setdiff(bsp[bsp %in% gs], ls)])))
)
fwrite(coverage, file.path(res_dir, "coverage.tsv"), sep = "\t")

## Curated species per attribute on each tree (all attributes, both domains)
per_attr <- cur[rk %in% c("species", "strain", "subspecies") & !is.na(sp) & sp != "",
    .(curated_species = uniqueN(sp), ltp = uniqueN(sp[sp %in% ls]), gtdb = uniqueN(sp[sp %in% gs])),
    by = .(attribute = Attribute)][order(-curated_species)]
fwrite(per_attr, file.path(res_dir, "curated_species_per_attribute.tsv"), sep = "\t")

## Paired cross-validation on the species held by both trees
r <- readRDS("out/cv.rds")
num <- c("growth temperature", "optimal ph")
kappa <- function(p, t) { s <- union(p, t); cm <- table(factor(p, s), factor(t, s)) / length(p)
    pe <- sum(rowSums(cm) * colSums(cm)); (sum(diag(cm)) - pe) / (1 - pe) }
r2 <- function(p, t) cor(as.numeric(p), as.numeric(t), use = "complete.obs")^2
score <- function(p, t, a) if (a %in% num) r2(p, t) else kappa(p, t)
w <- dcast(r, attr + fold + sp + truth ~ tree, value.var = "pred")
paired <- w[, .(metric = if (.BY$attr %in% num) "r2" else "kappa", n_heldout = .N,
    ltp = score(ltp, truth, .BY$attr), gtdb = score(gtdb, truth, .BY$attr)), by = attr]
folds <- w[, .(d = score(gtdb, truth, .BY$attr) - score(ltp, truth, .BY$attr)), by = .(attr, fold)][
    , .(fold_diff_min = min(d), fold_diff_max = max(d)), by = attr]
paired <- merge(paired, folds, by = "attr")
dm <- dcast(readRDS("out/nsti_scores.rds"), attr ~ tree, value.var = c("distance_matched", "n_targets", "ratio"))
paired <- merge(paired, dm, by = "attr")
setnames(paired, "attr", "attribute")
num_cols <- names(paired)[vapply(paired, is.double, TRUE)]
paired[, (num_cols) := lapply(.SD, round, 3), .SDcols = num_cols]
fwrite(paired, file.path(res_dir, "cross_validation.tsv"), sep = "\t")
## Accuracy by distance to the nearest curated training tip, each tree on its own held-out
## distances, in the bins of ADR 0006. Equal scores within a bin mean the trees differ in
## accuracy on their imputations only through how far those are from curated taxa.
h <- readRDS("out/heldout_nsti.rds")
h[, bin := cut(nsti, c(-Inf, 0.02, 0.05, 0.1, 0.2, Inf), labels = c("<0.02", "0.02-0.05", "0.05-0.1", "0.1-0.2", ">0.2"))]
by_dist <- h[, {
    is_num <- .BY$attr %in% num
    p <- if (is_num) as.numeric(pred) else pred; t <- if (is_num) as.numeric(truth) else truth
    .(metric = if (is_num) "r2" else "kappa", n = .N,
      score = if (.N >= 30) score(p, t, .BY$attr) else NA_real_,
      accuracy_or_mae = if (is_num) mean(abs(p - t)) else mean(p == t))
}, by = .(attribute = attr, tree, bin)]
by_dist <- dcast(by_dist, attribute + metric + bin ~ tree, value.var = c("n", "score", "accuracy_or_mae"))
num_cols <- names(by_dist)[vapply(by_dist, is.double, TRUE)]
by_dist[, (num_cols) := lapply(.SD, round, 3), .SDcols = num_cols]
setorder(by_dist, attribute, bin)
fwrite(by_dist, file.path(res_dir, "cross_validation_by_distance.tsv"), sep = "\t")
print(coverage); print(paired); print(by_dist, nrows = 100)
