# Endothelial and mural pseudobulk differential expression.
# The columns are anonymous biological units. Disease effects are log2 fold changes
# for periodontitis relative to controls. Chemistry compares v3 with v2.
suppressPackageStartupMessages({ library(edgeR); library(limma) })
stopifnot(requireNamespace("statmod", quietly=TRUE))
for (n in c("edgeR", "limma", "statmod", "locfit")) {
    cat(n, as.character(packageVersion(n)), "\n")
}
dir.create("fits", showWarnings=FALSE)
get_design <- function(tag) read.csv(file.path("inputs", paste0(tag, "_design.csv")))
counts <- function(tag, d) {
    x <- as.matrix(read.csv(file.path("inputs", paste0(tag, "_counts.csv.gz")),
                            row.names=1, check.names=FALSE, na.strings=""))
    stopifnot(!anyDuplicated(d$unit), identical(colnames(x), d$unit),
              !anyDuplicated(rownames(x)), all(nzchar(rownames(x))),
              all(is.finite(x)), all(x >= 0), all(round(x) == x), all(colSums(x) > 0))
    x
}
emit <- function(tab, tag) {
    stopifnot(!anyNA(tab), all(nzchar(tab$gene)))
    cat(tag, nrow(tab), "genes or gene-by-definition rows\n")
    write.csv(tab, file.path("fits", paste0(tag, ".csv")), row.names=FALSE)
}
normalize <- function(x, design, keep=filterByExpr(DGEList(x), design=design)) {
    stopifnot(nrow(design) == ncol(x), qr(design)$rank == ncol(design))
    y <- DGEList(x)
    calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
}
fit <- function(y, design) eBayes(lmFit(voom(y, design, plot=FALSE), design), robust=TRUE)
condition <- function(d) {
    stopifnot(all(d$n_Endothelial >= 20), setequal(d$condition, c("control","periodontitis")))
    as.integer(d$condition=="periodontitis")
}

# The same expression filter is used for the two discovery models.
d <- get_design("discovery")
x <- counts("discovery", d)
d$cond <- condition(d)
d$chemistry <- factor(d$chemistry, levels=c("v2","v3"))
D0 <- model.matrix(~ cond, d)
D1 <- model.matrix(~ chemistry + cond, d)
keep <- filterByExpr(DGEList(x), design=D0)
a <- fit(normalize(x, D0, keep), D0)
b <- fit(normalize(x, D1, keep), D1)
emit(data.frame(gene=rownames(a),
                logFC_condition_only=a$coefficients[,"cond"], p_condition_only=a$p.value[,"cond"],
                logFC_condition_adjusted=b$coefficients[,"cond"], p_condition_adjusted=b$p.value[,"cond"],
                logFC_chemistry=b$coefficients[,"chemistryv3"], p_chemistry=b$p.value[,"chemistryv3"]),
     "disease")

# Filter separately within each independent-cohort sensitivity set.
d <- get_design("replication")
x <- counts("replication", d)
d$cond <- condition(d)
for (tag in c("external", "external_no_smokers")) {
    z <- if (tag == "external") d else subset(d, smoker_group==0)
    groups <- table(z$cohort, z$cond)
    z <- z[z$cohort %in% rownames(groups)[rowSums(groups>0)==2],]
    D <- model.matrix(~ cohort + cond, z)
    m <- fit(normalize(x[, z$unit], D), D)
    emit(data.frame(gene=rownames(m), logFC_independent=m$coefficients[,"cond"],
                    p_independent=m$p.value[,"cond"]), tag)
}

# The block nests chemistry in cohort. Unknown chemistry is a single
# within-cohort level, never a shared level across cohorts.
metadata <- get_design("mural")
result <- list()
for (tag in c("Mural", "Mural_gate", "Mural_EC0")) {
    d <- subset(metadata, group==tag)
    x <- counts(tag, d)
    stopifnot(all(d$n >= 20), all(d$case %in% 0:1))
    d$block <- interaction(d$series, d$chem, drop=TRUE, lex.order=TRUE)
    D <- model.matrix(~ block + case, d)
    y <- normalize(x, D)
    a <- topTable(fit(y, D), coef="case", number=Inf, sort.by="none", confint=TRUE)
    q <- glmQLFit(estimateDisp(y, D, robust=TRUE), D, robust=TRUE)
    b <- topTags(glmQLFTest(q, coef=ncol(D)), n=Inf, sort.by="none")$table
    stopifnot(identical(rownames(a), rownames(b)))
    result[[tag]] <- data.frame(group=tag, gene=rownames(a), voom_logFC=a$logFC,
                                lower=a$CI.L, upper=a$CI.R, voom_p=a$P.Value,
                                QL_logFC=b$logFC, QL_p=b$PValue)
}
emit(do.call(rbind, result), "pseudobulk")
