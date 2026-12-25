#!/usr/bin/env Rscript
# Refit DecontX one sequencing library at a time, then sum counts by sample.
suppressPackageStartupMessages({
  library(Matrix)
  library(decontX)
})
genes <- c("CALCRL", "RAMP1", "RAMP2", "RAMP3")

tally <- function(y, keep, sample, scope, model) {
  b <- y[, keep, drop = FALSE] >= 1
  c0 <- b[1, ]
  data.frame(unit_key = sample, scope = scope, model = model, cells = ncol(b),
             RAMP1 = sum(b[2, ]), pair1 = sum(c0 & b[2, ]),
             pair2 = sum(c0 & b[3, ]), pair3 = sum(c0 & b[4, ]),
             triple = sum(c0 & b[3, ] & b[4, ]))
}

fit_library <- function(path) {
  d <- readRDS(path)
  m <- d$counts
  info <- d$cells
  id <- d$unit_key
  stopifnot(is.character(id), length(id) == 1L, grepl("^(U[0-9]{3}|X0[1-3])$", id),
            inherits(m, "dgCMatrix"), is.data.frame(info),
            !is.null(colnames(m)), !anyDuplicated(colnames(m)),
            identical(colnames(m), rownames(info)), all(genes %in% rownames(m)),
            !anyDuplicated(rownames(m)), !anyNA(m@x), all(is.finite(m@x)),
            all(m@x >= 0), all(m@x == round(m@x)), all(colSums(m) > 0),
            is.character(info$cell_class), !anyNA(info$cell_class),
            all(nzchar(info$cell_class)), is.logical(info$paired), !anyNA(info$paired))
  ec <- info$cell_class == "Endothelial"
  mural <- info$cell_class == "Mural"
  extra <- startsWith(id, "X")
  masks <- list(paired_ec = ec & info$paired, paired_mural = mural & info$paired)
  if (!extra) masks$endothelial <- ec
  masks <- Filter(any, masks)
  if (!length(masks)) stop("No eligible cells in library ", basename(path))
  summarize <- function(y, model) {
    do.call(rbind, lapply(names(masks), function(k)
      tally(y, masks[[k]], id, k, model)))
  }
  raw <- as.matrix(m[genes, , drop = FALSE])
  result <- summarize(raw, "raw")
  models <- if (extra) "separate" else c("separate", "grouped")
  for (mode in models) {
    labels <- info$cell_class
    if (mode == "grouped") labels[ec | mural] <- "Vascular"
    z <- match(labels, sort(unique(labels), method = "radix"))
    stopifnot(length(unique(z)) >= 2L)
    fit <- decontX::decontX(m, z = z, seed = 12345, embedding = FALSE,
                            estimateDelta = TRUE, delta = c(10, 10),
                            convergence = 0.001, maxIter = 500, verbose = FALSE)
    est <- fit$estimates[[1L]]
    if (length(est$iteration) != 1L || est$iteration >= 500L ||
        !is.finite(tail(est$logLikelihood, 1L))) stop("Check convergence for ", id)
    stopifnot(identical(dimnames(m), dimnames(fit$decontXcounts)),
              all(is.finite(fit$contamination)), all(fit$contamination >= 0),
              all(fit$contamination <= 1))
    y <- as.matrix(fit$decontXcounts[genes, , drop = FALSE])
    stopifnot(all(is.finite(y)), all(y >= 0), all(y <= raw + 1e-7))
    result <- rbind(result, summarize(round(y), mode))
    message(id, " ", mode, " converged in ", est$iteration, " iterations")
    rm(fit, est)
  }
  result
}

combine <- function(fits, output) {
  if (file.exists(output)) stop("Choose a new output file")
  x <- do.call(rbind, fits)
  out <- aggregate(. ~ unit_key + scope + model, data = x, FUN = sum)
  out <- out[order(out$unit_key, out$scope, out$model), ]
  write.csv(out, output, row.names = FALSE, quote = FALSE)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript refit.R library_directory new_tallies.csv")
  paths <- list.files(args[1L], pattern = "[.]rds$", full.names = TRUE)
  if (length(paths) != 69L) stop("Expected 66 primary and three pulpitis libraries")
  if (as.character(packageVersion("decontX")) != "1.12.1")
    warning("The reference estimates used decontX 1.12.1")
  combine(lapply(paths, fit_library), args[2L])
}

