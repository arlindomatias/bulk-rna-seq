suppressPackageStartupMessages({library(DESeq2); library(SummarizedExperiment); library(readxl)})
R <- "."
sexg <- c("Xist","Tsix","Ddx3y","Eif2s3y","Kdm5d","Uty")
prof <- function(name, path) {
  cat("\n\n########", name, "\n")
  o <- readRDS(file.path(R, path))
  cnt <- if (is(o, "DESeqDataSet")) counts(o) else assay(o)
  cat("class", class(o)[1], " dim", dim(cnt), " storage", storage.mode(cnt), "\n")
  cat("integer-valued:", all(cnt == round(cnt)), " NA:", anyNA(cnt), " neg:", any(cnt < 0), "\n")
  print(colData(o)[, intersect(c("group","batch","label"), names(colData(o))), drop=FALSE])
  ls <- colSums(cnt); cat("library sizes:\n"); print(round(ls))
  cat("detected genes (>0):\n"); print(colSums(cnt > 0))
  cat("all-zero rows:", sum(rowSums(cnt) == 0), "\n")
  rd <- as.data.frame(mcols(o)); if (!"SYMBOL" %in% names(rd)) rd <- as.data.frame(rowData(o))
  sym <- rd$SYMBOL
  cat("SYMBOL NA/empty:", sum(is.na(sym) | sym == ""), " dup symbols:", sum(duplicated(sym[!is.na(sym)])), "\n")
  gid <- if (!is.null(rd$gene_id)) rd$gene_id else rownames(o)
  cat("dup gene_id:", sum(duplicated(gid)), " version suffix:", sum(grepl("^ENS.*\\.[0-9]+$", gid)), "\n")
  cat("gene_id prefixes:\n"); print(table(substr(gid, 1, 7))[order(-table(substr(gid,1,7)))][1:5])
  ex <- grep("^([0-9]+-(Mar|Sep|Dec|Oct|Feb|Apr|Jan|Nov)|(Mar|Sep|Dec|Oct)-[0-9]+|[0-9]{4,5}(\\.0)?|[0-9]+/[0-9]+/[0-9]+|[0-9.]+E\\+[0-9]+)$", sym, value = TRUE)
  cat("Excel-like symbols:", length(ex), head(ex, 20), "\n")
  # sex genes (cpm)
  cpm <- t(t(cnt) / ls * 1e6)
  i <- match(sexg, sym); i <- i[!is.na(i)]
  if (length(i)) { cat("sex genes CPM:\n"); m <- cpm[i,,drop=FALSE]; rownames(m) <- sym[i]; print(round(m, 2)) }
  # correlation / PCA on log2 cpm of expressed genes
  keep <- rowSums(cnt >= 10) >= min(table(colData(o)$group))
  lc <- log2(cpm[keep, ] + 1)
  cc <- cor(lc); diag(cc) <- NA
  cat("mean corr to others:\n"); print(round(colMeans(cc, na.rm=TRUE), 4))
  pc <- prcomp(t(lc)); ve <- round(100*pc$sdev^2/sum(pc$sdev^2),1)
  cat("PCA var%:", head(ve, 4), "\n"); print(round(pc$x[,1:2], 1))
  # mito fraction
  mt <- grepl("^mt-", sym, ignore.case = TRUE)
  cat("mito share %:\n"); print(round(100*colSums(cnt[mt,,drop=FALSE])/ls, 2))
  for (cut in c(1, 10)) cat("genes with >=", cut, " in >=k:", sum(rowSums(cnt >= cut) >= min(table(colData(o)$group))), "\n")
  invisible(o)
}
args <- commandArgs(TRUE)
for (a in args) { p <- strsplit(a, "=")[[1]]; prof(p[1], p[2]) }
