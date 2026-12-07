## Shared by cv.R and nsti.R: the two trees with NCBI species taxids as tip labels, and the
## curated species-level annotations. Run from the work directory (see run.sh).
suppressMessages({library(data.table); library(ape); library(phytools); library(castor)})
## Paired 5-fold cross-validation of ASR on LTP (2023, bundled in taxPPro) and GTDB bac120.
## Bacteria only. Curated species-level annotations from the bugphyzz export (Evidence != "asr");
## strain rows count for their species when the species has no row of its own; genus rows unused.
## Held-out set: curated species present on both trees, same folds on both. Training: every other
## curated species mapped to that tree.
## Discrete: phytools fitMk ER, pi = "equal", ancr marginal (as export_bugphyzz.R).
## Numeric: castor hsp_squared_change_parsimony weighted (as export_bugphyzz.R).
## Tips with no data are pruned; this does not change the Mk or Brownian likelihoods.
out <- "out"
tx <- fread(file.path(out, "taxa.tsv"), colClasses = "character")
sp_of <- setNames(tx$species, tx$taxid); rk_of <- setNames(tx$rank, tx$taxid); ge_of <- setNames(tx$genus, tx$taxid)
maps <- readRDS(file.path(out, "maps.rds"))
## trees with tip labels = NCBI species taxid
floor_bl <- function(t) { t$edge.length[t$edge.length <= 0] <- 1e-6; t$node.label <- NULL; t }
l <- readRDS(file.path(out, "ltp.rds"))
lm <- maps$ltpmap[kingdom_taxid == "2"]
lt <- keep.tip(l$tree, lm$tip_label); lt$tip.label <- lm$sp[match(lt$tip.label, lm$tip_label)]; lt <- floor_bl(lt)
gm <- maps$tipmap[dom == "bac"]
bt <- read.tree(gzfile("dl/bac120.tree.gz"))
gt <- keep.tip(bt, gm$rep); gt$tip.label <- gm$sp[match(gt$tip.label, gm$rep)]; gt <- floor_bl(gt)
trees <- list(ltp = lt, gtdb = gt)
cat("tips: ltp", Ntip(lt), "gtdb", Ntip(gt), "\n")

bp <- readRDS(file.path(out, "bp.rds"))[Evidence != "asr"]
bp[, rk := rk_of[NCBI_ID]]; bp[, sp := sp_of[NCBI_ID]]
bp <- bp[rk %in% c("species", "strain", "subspecies") & !is.na(sp) & sp != ""]
bp[, own := rk == "species"]
bp <- bp[, if (any(own)) .SD[own == TRUE] else .SD, by = .(sp, Attribute)]

discrete <- c("gram stain", "aerophilicity", "spore formation", "motility", "shape", "biosafety level")
numeric <- c("growth temperature", "optimal ph")

