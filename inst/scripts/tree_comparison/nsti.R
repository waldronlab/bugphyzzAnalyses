## Distance-matched scores (ADR 0006 style) per tree: held-out species weighted so their distance to the
## nearest curated training tip matches that of the tree's imputation targets (tips with no curated value).
## Bins: quintiles of the target distribution, per tree (units differ between trees).
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "setup.R"))
r <- readRDS("out/cv.rds")
kappa_w <- function(p, t, w) { s <- union(p, t); cm <- tapply(w, list(factor(p, s), factor(t, s)), sum); cm[is.na(cm)] <- 0
    cm <- cm / sum(cm); pe <- sum(rowSums(cm) * colSums(cm)); (sum(diag(cm)) - pe) / (1 - pe) }
nearest_d <- function(t, from, to) { tt <- match(to, t$tip.label); f <- match(from, t$tip.label)
    nt <- find_nearest_tips(t, target_tips = tt, check_input = FALSE); nt$nearest_distance_per_tip[f] }
out_rows <- list(); held_rows <- list()
for (a in unique(r$attr)) for (tn in names(trees)) {
    t <- trees[[tn]]; d <- bp[Attribute == a]; on <- intersect(unique(d$sp), t$tip.label)
    rr <- r[attr == a & tree == tn]; rr[, nsti := NA_real_]
    for (k in 1:5) { i <- rr$fold == k; rr$nsti[i] <- nearest_d(t, rr$sp[i], setdiff(on, rr$sp[i])) }
    targets <- setdiff(t$tip.label, on); tn_d <- nearest_d(t, targets, on)
    br <- unique(quantile(tn_d, c(0, .2, .4, .6, .8, 1))); br[1] <- -Inf; br[length(br)] <- Inf
    tb <- table(cut(tn_d, br)) / length(tn_d); hb <- table(cut(rr$nsti, br)) / nrow(rr)
    w <- as.numeric((tb / hb)[as.integer(cut(rr$nsti, br))]); w[!is.finite(w)] <- 0
    held_rows[[length(held_rows) + 1]] <- rr[, .(attr, tree, fold, sp, truth, pred, nsti)]
    if (a %in% numeric) { y <- as.numeric(rr$truth); p <- as.numeric(rr$pred)
        sc <- summary(lm(y ~ p, weights = w))$r.squared; sc0 <- cor(y, p)^2; met <- "r2"
    } else { sc <- kappa_w(rr$pred, rr$truth, w); sc0 <- kappa_w(rr$pred, rr$truth, rep(1, nrow(rr))); met <- "kappa" }
    out_rows[[length(out_rows) + 1]] <- data.table(attr = a, tree = tn, metric = met, n_targets = length(targets),
        nsti_med_held = median(rr$nsti), nsti_med_targets = median(tn_d), ratio = median(tn_d) / median(rr$nsti),
        unweighted = sc0, distance_matched = sc)
}
res <- rbindlist(out_rows); print(res, digits = 3); saveRDS(res, "out/nsti_scores.rds")
saveRDS(rbindlist(held_rows), "out/heldout_nsti.rds")
