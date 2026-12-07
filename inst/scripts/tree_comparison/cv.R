## Paired 5-fold cross-validation; see setup.R. Writes out/cv.rds.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "setup.R"))

run_attr <- function(a) {
    d <- bp[Attribute == a]
    on <- lapply(trees, function(t) intersect(unique(d$sp), t$tip.label))
    common <- intersect(on$ltp, on$gtdb)
    set.seed(1)   # here, not in setup.R: mclapply children reseed
    folds <- setNames(sample(rep_len(1:5, length(common))), common)
    is_num <- a %in% numeric
    if (is_num) {
        v <- d[, .(val = mean(as.numeric(Attribute_value), na.rm = TRUE)), by = sp][is.finite(val)]
        vals <- setNames(v$val, v$sp)
    } else {
        d[, Score := as.numeric(Score)]
        w <- dcast(d, sp ~ Attribute_value, value.var = "Score", fun.aggregate = max, fill = 0)
        mat <- as.matrix(w[, -1]); rownames(mat) <- w$sp
        mat <- mat[, colSums(mat > 0) >= 5, drop = FALSE]
        mat <- mat[rowSums(mat) > 0, , drop = FALSE]; mat <- mat / rowSums(mat)
        truth <- setNames(colnames(mat)[max.col(mat, "first")], rownames(mat))
    }
    res <- list()
    for (tn in names(trees)) {
        t <- trees[[tn]]
        pool <- on[[tn]]
        for (k in 1:5) {
            held <- names(folds)[folds == k]
            train <- setdiff(pool, held)
            if (is_num) {
                train <- intersect(train, names(vals)); held_k <- intersect(held, names(vals))
                tk <- keep.tip(t, c(train, held_k))
                x <- setNames(rep(NA_real_, Ntip(tk)), tk$tip.label); x[train] <- vals[train]
                h <- hsp_squared_change_parsimony(tk, x, weighted = TRUE, check_input = TRUE)
                pred <- setNames(h$states[seq_len(Ntip(tk))], tk$tip.label)[held_k]
                res[[length(res) + 1]] <- data.table(attr = a, tree = tn, fold = k, sp = held_k,
                    truth = as.character(vals[held_k]), pred = as.character(pred))
            } else {
                train <- intersect(train, rownames(mat)); held_k <- intersect(held, rownames(mat))
                tk <- keep.tip(t, c(train, held_k))
                x <- matrix(1 / ncol(mat), Ntip(tk), ncol(mat), dimnames = list(tk$tip.label, colnames(mat)))
                x[train, ] <- mat[train, ]
                fit <- fitMk(tk, x, model = "ER", pi = "equal")
                ace <- ancr(fit, tips = TRUE)$ace[seq_len(Ntip(tk)), , drop = FALSE]
                rownames(ace) <- tk$tip.label
                p <- ace[held_k, , drop = FALSE]
                res[[length(res) + 1]] <- data.table(attr = a, tree = tn, fold = k, sp = held_k,
                    truth = truth[held_k], pred = colnames(p)[max.col(p, "first")], pmax = apply(p, 1, max))
            }
            cat(a, tn, "fold", k, "n_train", length(train), "n_held", length(held_k), format(Sys.time()), "\n")
        }
    }
    rbindlist(res, fill = TRUE)
}
attrs <- c(discrete, numeric)
r <- parallel::mclapply(attrs, function(a) tryCatch(run_attr(a), error = function(e) { message(a, ": ", conditionMessage(e)); NULL }),
    mc.cores = length(attrs))
saveRDS(rbindlist(r, fill = TRUE), file.path(out, "cv.rds"))
