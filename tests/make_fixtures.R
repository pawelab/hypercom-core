# Inputs and outputs of R HyperCom's grid kernels (score_blocks_cpp, score_lambda_cpp, screen_blocks_cpp, screen_lambda_cpp) for the
# core's test driver: the driver runs the same inputs through the core and checks every output bit for bit. The kernels' outputs do
# not depend on threads, teams or passes, so one R run per case checks every driver build (test knobs too).
#
#   Rscript tests/make_fixtures.R <out_dir> <threads> [cases]
#   cases: comma-separated of synth, small, bundled, big (default synth,bundled,big; small only when named)
# Needs HyperCom 0.3.2 exactly (the cases in git were made with it). Each case is a directory of raw little-endian arrays (.f64
# doubles, .i32 ints, .u8 bytes) and meta.txt (one "name value" per line).
#   synth   277 cells in samples 1, 3, 4 (2 empty), dense random blocks with ties, zeros and NaN; exact scoring and screening (in git)
#   small   250 cells of alexanian2021 in two samples through HyperCom with 16 interactions (woodbury), the first 8 pairs + the
#           network; exact, memory mode, screening of both, and the woodbury factors (in git, < 1 MB)
#   bundled alexanian2021 through HyperCom (woodbury), 8 pairs + the network; exact, memory mode, screening of both; the woodbury
#           factors (H's slots, rs, delta, Z, r) and the cells' nodes, from which the core remakes the blocks and the tiles
#   big     2,400 cells resampled from alexanian2021 in samples of 1,600 and 800 (a grid above the 24 MB cache budget); as bundled
library(Matrix)
library(HyperCom)

stopifnot(utils::packageVersion("HyperCom") == "0.3.2")
invisible(Sys.setlocale("LC_COLLATE", "C"))
args <- commandArgs(trailingOnly=TRUE)
out.dir <- args[1]
threads <- as.integer(args[2])
cases <- if(length(args) >= 3) strsplit(args[3], ",")[[1]] else c("synth", "bundled", "big")

#' Write an array as raw little-endian values
#'
#' `write_raw` writes doubles (.f64), integers (.i32) or raw bytes (.u8) to a file named by the array
#' @param x A numeric, integer or raw vector or matrix
#' @param dir A string naming the case directory
#' @param name A string naming the array
#' @noRd
write_raw <- function(x, dir, name){
  if(is.raw(x)){
    writeBin(as.vector(x), file.path(dir, paste0(name, ".u8")))
  } else if(is.integer(x)){
    writeBin(as.vector(x), file.path(dir, paste0(name, ".i32")), size=4, endian="little")
  } else {
    writeBin(as.double(x), file.path(dir, paste0(name, ".f64")), size=8, endian="little")
  }
}

#' Write a grid case
#'
#' `write_case` writes the kernel inputs and the R outputs of one case
#'
#' This function takes the case's grid inputs, exact blocks and memory-mode tiles, runs R's kernels on them and writes inputs,
#' outputs and meta.txt.
#' @param name A string naming the case
#' @param A A cells x ligand-genes matrix
#' @param B A receptor-genes x cells matrix
#' @param sample An integer vector of sample ids, one per cell
#' @param lig An integer vector of the 0-based column of A per grid, -1 for the network grid
#' @param rec An integer vector of the 0-based row of B per grid, -1 for the network grid
#' @param blocks A numeric vector of the within-sample blocks
#' @param lambda A hypercom_lambda, or NULL
#' @param infl A hypercom_influence (its factors are written), or NULL
#' @param cell An integer vector of each cell's 0-based node, or NULL
#' @noRd
write_case <- function(name, A, B, sample, lig, rec, blocks, lambda=NULL, infl=NULL, cell=NULL){
  dir <- file.path(out.dir, name)
  dir.create(dir, recursive=TRUE, showWarnings=FALSE)
  meta <- c(n=nrow(A), A_cols=ncol(A), B_rows=nrow(B), G=length(lig), blocks=length(blocks))
  write_raw(A, dir, "A")
  write_raw(B, dir, "B")
  write_raw(as.integer(sample), dir, "sample")
  write_raw(as.integer(lig), dir, "lig")
  write_raw(as.integer(rec), dir, "rec")
  write_raw(blocks, dir, "blocks")

  sr <- HyperCom:::score_blocks_cpp(blocks, A, B, sample, lig, rec, threads)
  write_raw(sr$sender, dir, "exact.sender")
  write_raw(sr$receiver, dir, "exact.receiver")
  scr <- lig >= 0
  meta["G_screen"] <- sum(scr)
  sb <- HyperCom:::screen_blocks_cpp(blocks, A, B, sample, lig[scr], rec[scr], threads, 0)
  for(w in names(sb)){
    write_raw(sb[[w]], dir, paste0("screen.", w))
  }

  if(!is.null(lambda)){
    meta["bytes"] <- length(lambda$bytes)
    meta["p"] <- lambda$p
    write_raw(lambda$bytes, dir, "lambda.bytes")
    write_raw(lambda$base, dir, "lambda.base")
    write_raw(lambda$toff, dir, "lambda.toff")
    write_raw(lambda$D, dir, "lambda.D")
    sl <- HyperCom:::score_lambda_cpp(lambda$bytes, lambda$base, lambda$toff, lambda$D, A, B, sample, lig, rec, threads, lambda$p, 1L)
    write_raw(sl$sender, dir, "lambda.sender")
    write_raw(sl$receiver, dir, "lambda.receiver")
    sm <- HyperCom:::screen_lambda_cpp(lambda$bytes, lambda$base, lambda$toff, lambda$D, A, B, sample, lig[scr], rec[scr], threads, 0,
                                       FALSE, lambda$p)
    for(w in names(sm)){
      write_raw(sm[[w]], dir, paste0("screen_lambda.", w))
    }
  }
  if(!is.null(infl)){
    meta["nodes"] <- nrow(infl$H)
    meta["edges"] <- ncol(infl$H)
    write_raw(infl$H@p, dir, "H.p")
    write_raw(infl$H@i, dir, "H.i")
    write_raw(infl$H@x, dir, "H.x")
    write_raw(infl$rs, dir, "rs")
    write_raw(infl$delta, dir, "delta")
    write_raw(infl$Z, dir, "Z")
    write_raw(infl$r, dir, "r")
    write_raw(as.integer(cell), dir, "cell")
  }
  writeLines(paste(names(meta), format(meta, scientific=FALSE, trim=TRUE)), file.path(dir, "meta.txt"))
  message(name, ": ", meta[["n"]], " cells, ", meta[["G"]], " grids, ", meta[["blocks"]], " block entries")
}

#' Write a case from a HyperCom run
#'
#' `write_pipeline_case` runs HyperCom on counts and metadata and writes the grids of the first pairs and the network
#' @param name A string naming the case
#' @param counts A gene x cell count matrix
#' @param metadata A data frame with a sample column, cells as row names
#' @param pairs An integer number of ligand-receptor pairs
#' @param lrdb A ligand-receptor database
#' @noRd
write_pipeline_case <- function(name, counts, metadata, pairs=8, lrdb=cellchat.mm.lrdb){
  res <- HyperCom(lrdb, counts, metadata, sample="sample", threads=threads, prioritize=FALSE, verbose=FALSE, outdir=NULL)
  stopifnot(inherits(res$infMat, "hypercom_influence"))
  lrs <- res$lrs[seq_len(pairs), ]
  ligands <- c(lrs$ligand, NA)
  receptors <- c(lrs$r1, NA)
  g <- HyperCom:::grid_cells(rownames(res$infMat), res$metadata)
  lambda <- HyperCom:::lambda_blocks(res$infMat, g, threads)
  gi <- HyperCom:::grid_inputs(res$infMat, res$metadata, ligands, receptors, threads, lambda)
  blocks <- HyperCom:::grid_blocks(res$infMat, gi$g, threads)
  write_case(name, gi$A, gi$B, gi$g$sample, gi$lc, gi$rc, blocks, lambda, res$infMat, gi$g$idx)
}

if("synth" %in% cases){
  set.seed(11)
  sizes <- c(150, 90, 37)
  sample <- sample(rep(c(1L, 3L, 4L), sizes))
  n <- length(sample)
  blocks <- signif(stats::rexp(sum(sizes^2)), 2)
  blocks[sample(length(blocks), 400)] <- 0
  blocks[sample(length(blocks), 50)] <- NaN
  A <- matrix(signif(stats::rexp(n * 4), 3), n, 4)
  A[sample(length(A), 20)] <- 0
  B <- matrix(signif(stats::rexp(3 * n), 3), 3, n)
  lig <- c(0L, 1L, 2L, 3L, 0L, -1L, 3L)
  rec <- c(0L, 1L, 2L, 0L, 2L, -1L, 1L)
  write_case("synth", A, B, sample, lig, rec, blocks)
}

if("small" %in% cases){
  set.seed(3)
  counts <- alexanian2021.counts
  X <- counts[, sort(sample(ncol(counts), 250))]
  metadata <- data.frame(sample=rep(c("s1", "s2"), c(150, 100)), row.names=colnames(X))
  lrs <- generate_lrs_table(filter_counts(X, cellchat.mm.lrdb, outfile=NULL), cellchat.mm.lrdb, outfile=NULL)
  lrdb <- cellchat.mm.lrdb[cellchat.mm.lrdb$interaction %in% lrs$interaction[seq_len(16)], ]
  write_pipeline_case("small", X, metadata, lrdb=lrdb)
}

if("bundled" %in% cases){
  write_pipeline_case("bundled", alexanian2021.counts, alexanian2021.metadata)
}

if("big" %in% cases){
  set.seed(7)
  counts <- alexanian2021.counts
  pick <- sample(ncol(counts), 2400, replace=TRUE)
  X <- counts[, pick]
  X@x <- as.numeric(stats::rbinom(length(X@x), size=as.integer(X@x), prob=0.8))
  X <- Matrix::drop0(X)
  colnames(X) <- sprintf("C%06d", seq_len(ncol(X)))
  metadata <- data.frame(sample=rep(c("s1", "s2"), c(1600, 800)), row.names=colnames(X))
  write_pipeline_case("big", X, metadata)
}
