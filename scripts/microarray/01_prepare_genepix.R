# ============================================================
# SCRIPT 01: GenePix .gpr files + GEO SOFT -> raw RGList, array sheet and probe annotation
# - Downloads the GEO raw tar into $DATA/<input.raw_subdir> and the SOFT file into data/ when missing.
# - GEO may publish one slide as two GSMs (one per duplicate spot) that point to the same .gpr: only the
#   `input.keep_suffix` file is read, and the script checks that both files are identical.
# - Probe annotation: the .gpr ID equals the platform Description; RefSeq (GB_LIST) -> Entrez/symbol with
#   the OrgDb, falling back to an exact gene-name match for probes without a mappable RefSeq.
# - The authors' normalized log-ratios (GEO VALUE) are saved for a comparison in step 02.
# ============================================================
source(file.path(snakemake@scriptdir, "00_common.R"))
suppressPackageStartupMessages({
  library(limma)
  library(stringr)
  library(AnnotationDbi)
})
out  <- snakemake@output
icfg <- cfg$input
acfg <- cfg$arrays
suppressPackageStartupMessages(library(cfg$enrichment$orgdb, character.only = TRUE))
orgdb <- get(cfg$enrichment$orgdb)

### 1. Inputs (download only when missing) -----------------------------------
raw_dir <- data_dir(icfg$raw_subdir)
if (!dir.exists(raw_dir) || !length(list.files(raw_dir, "\\.gpr(\\.gz)?$"))) {
  dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
  tar_file <- file.path(dirname(raw_dir), basename(icfg$raw_tar_url))
  message("Downloading ", icfg$raw_tar_url)
  download.file(icfg$raw_tar_url, tar_file, mode = "wb")
  untar(tar_file, exdir = raw_dir)
}
if (!file.exists(icfg$series_soft)) {
  message("Downloading ", icfg$series_soft_url)
  download.file(icfg$series_soft_url, icfg$series_soft, mode = "wb")
}

### 2. Parse the SOFT file: samples, platform table, sample VALUE tables -----
soft <- readLines(gzfile(icfg$series_soft), warn = FALSE)
message("SOFT lines: ", length(soft))

read_block <- function(begin, end) {
  b <- which(soft == begin); e <- which(soft == end)
  stopifnot(length(b) == length(e))
  lapply(seq_along(b), function(i) soft[(b[i] + 1):(e[i] - 1)])
}
as_table <- function(lines) {
  read_tsv(I(paste(lines, collapse = "\n")), col_types = cols(.default = "c"), na = c("", "null", "NA"),
           quote = "", progress = FALSE)
}

# Platform table
platform <- as_table(read_block("!platform_table_begin", "!platform_table_end")[[1]])
message("Platform probes: ", nrow(platform))

# Sample attributes (one record per ^SAMPLE)
starts <- grep("^\\^SAMPLE = ", soft)
ends   <- c(starts[-1] - 1, length(soft))
attr_of <- function(lines, key) {
  v <- sub(paste0("^!Sample_", key, " = "), "", grep(paste0("^!Sample_", key, " = "), lines, value = TRUE))
  if (length(v)) paste(v, collapse = "; ") else NA_character_
}
samples_geo <- bind_rows(lapply(seq_along(starts), function(i) {
  l <- soft[starts[i]:ends[i]]
  tibble(gsm = sub("^\\^SAMPLE = ", "", l[1]),
         title = attr_of(l, "title"),
         source_ch1 = attr_of(l, "source_name_ch1"),
         label_ch1 = attr_of(l, "label_ch1"),
         source_ch2 = attr_of(l, "source_name_ch2"),
         label_ch2 = attr_of(l, "label_ch2"),
         strain = sub(".*strain: ([^;]+).*", "\\1", attr_of(l, "characteristics_ch1")),
         file = basename(attr_of(l, "supplementary_file")))
}))

# Sample VALUE tables (authors' LOWESS-normalized log2 Cy5/Cy3, BRB-ArrayTools)
value_blocks <- read_block("!sample_table_begin", "!sample_table_end")
stopifnot(length(value_blocks) == nrow(samples_geo))
geo_values <- lapply(value_blocks, function(b) {
  t <- as_table(b)
  setNames(suppressWarnings(as.numeric(t$VALUE)), t$ID_REF)
})
names(geo_values) <- samples_geo$gsm

### 3. Arrays: one slide per file pair ---------------------------------------
files <- list.files(raw_dir, pattern = icfg$slide_pattern)
parts <- str_match(files, icfg$slide_pattern)
slides <- tibble(file = files, gsm = parts[, 2], slide = parts[, 3], suffix = parts[, 4])
stopifnot(all(slides$file %in% samples_geo$file))

pairs <- slides |>
  group_by(slide) |>
  # partner_* first: summarise() replaces `file`/`gsm` by their summary as soon as they are assigned
  summarise(partner_gsm = paste(gsm[suffix != icfg$keep_suffix], collapse = ";"),
            partner_file = paste(file[suffix != icfg$keep_suffix], collapse = ";"),
            sample_id = gsm[suffix == icfg$keep_suffix],
            file = file[suffix == icfg$keep_suffix],
            .groups = "drop")

same_content <- function(a, b) {
  if (!nzchar(b)) return(NA)
  identical(readLines(gzfile(file.path(raw_dir, a)), warn = FALSE),
            readLines(gzfile(file.path(raw_dir, b)), warn = FALSE))
}
pairs$partner_identical <- mapply(same_content, pairs$file, pairs$partner_file)
message("Slides: ", nrow(pairs), " | partner file identical: ", sum(pairs$partner_identical, na.rm = TRUE))

# Group from the GEO title (first matching pattern)
pats <- unlist(cfg$groups$patterns)
group_of <- function(title) {
  hit <- names(pats)[vapply(pats, function(p) grepl(p, title), logical(1))]
  if (length(hit)) hit[1] else NA_character_
}
arrays <- pairs |>
  left_join(samples_geo |> dplyr::select(gsm, title, source_ch1, label_ch1, source_ch2, label_ch2, strain),
            by = c("sample_id" = "gsm")) |>
  mutate(group = vapply(title, group_of, character(1)),
         replicate = as.integer(str_match(title, "Biological Replicate ([0-9]+)")[, 2]),
         excluded = sample_id %in% unlist(cfg$exclude_samples)) |>
  arrange(factor(group, levels = group_levels), replicate) |>
  mutate(label = paste0(group, "_", replicate))
if (any(is.na(arrays$group))) stop("No group pattern matched: ", paste(arrays$title[is.na(arrays$group)], collapse = " | "))
if (!all(arrays$label_ch1 == "Cy5")) warning("Not every sample channel is Cy5: check arrays.sample_channel")
write_tsv(arrays, out$arrays)
print(as.data.frame(count(arrays, group)))

arrays <- filter(arrays, !excluded)

### 4. Read the GenePix files ------------------------------------------------
flag_cut <- acfg$flag_cutoff %||% -50
RG <- read.maimages(arrays$file, path = raw_dir, source = "genepix.median",
                    wt.fun = function(x) as.numeric(x$Flags > flag_cut),
                    other.columns = c("Flags"), verbose = FALSE)
colnames(RG) <- arrays$sample_id
RG$printer <- getLayout(RG$genes)
message("Spots per array: ", nrow(RG), " | print-tip blocks: ",
        RG$printer$ngrid.r * RG$printer$ngrid.c, " (", RG$printer$nspot.r, " x ", RG$printer$nspot.c, ")")
message("Spots with weight 0 (flag <= ", flag_cut, "): ",
        paste(sprintf("%s=%d", arrays$label, colSums(RG$weights == 0)), collapse = ", "))

### 5. Probe annotation --------------------------------------------------------
ctrl_re <- paste(unlist(acfg$control_patterns), collapse = "|")
genes <- RG$genes
genes$spot <- seq_len(nrow(genes))
genes$control <- grepl(ctrl_re, genes$ID)
genes$empty <- grepl(acfg$empty_pattern, genes$ID)

plat <- platform |>
  transmute(platform_id = ID, Description, ID_Operon = `ID-Operon`,
            refseq = sub("\\..*$", "", str_trim(str_split_fixed(coalesce(GB_LIST, ""), ",", 2)[, 1])),
            gene_name = str_trim(sub("^[^_]+_", "", Description)))
plat$refseq[plat$refseq == ""] <- NA

# RefSeq -> Entrez (unique mappings only)
rs <- suppressMessages(AnnotationDbi::select(orgdb, keys = unique(na.omit(plat$refseq)), keytype = "REFSEQ",
                                             columns = "ENTREZID"))
rs <- rs[!is.na(rs$ENTREZID), ]
rs <- rs[!rs$REFSEQ %in% rs$REFSEQ[duplicated(rs$REFSEQ)], ]
plat$ENTREZID <- rs$ENTREZID[match(plat$refseq, rs$REFSEQ)]
plat$annotation_source <- ifelse(is.na(plat$ENTREZID), NA, "refseq")

# Fallback: exact (case-insensitive) match of the probe gene name to the OrgDb GENENAME, unique only
gn <- suppressMessages(AnnotationDbi::select(orgdb, keys = keys(orgdb, "ENTREZID"), keytype = "ENTREZID",
                                             columns = "GENENAME"))
gn$key <- tolower(gn$GENENAME)
gn <- gn[!gn$key %in% gn$key[duplicated(gn$key)], ]
need <- is.na(plat$ENTREZID) & !is.na(plat$gene_name)
hit <- match(tolower(plat$gene_name[need]), gn$key)
plat$ENTREZID[need] <- gn$ENTREZID[hit]
plat$annotation_source[need][!is.na(hit)] <- "gene_name"
plat$SYMBOL <- suppressMessages(mapIds(orgdb, keys = ifelse(is.na(plat$ENTREZID), "0", plat$ENTREZID),
                                       keytype = "ENTREZID", column = "SYMBOL", multiVals = "first"))
plat$SYMBOL[is.na(plat$ENTREZID)] <- NA
message("Platform probes with Entrez ID: ", sum(!is.na(plat$ENTREZID)), " of ", nrow(plat),
        " (RefSeq ", sum(plat$annotation_source == "refseq", na.rm = TRUE),
        ", gene name ", sum(plat$annotation_source == "gene_name", na.rm = TRUE), ")")

# The .gpr ID is the platform Description ("001A01_Calcium binding protein A11 (calgizzarin)")
genes <- genes |> left_join(plat, by = c("ID" = "Description"))
message("Gene spots matched to the platform: ", sum(!is.na(genes$platform_id) & !genes$control), " of ",
        sum(!genes$control))
RG$genes <- genes
write_csv(genes, out$annotation)

### 6. Save --------------------------------------------------------------------
coldata <- arrays |> dplyr::select(sample_id, label, group, replicate, slide, title, partner_gsm)
write_csv(coldata, out$coldata)
RG$targets <- as.data.frame(coldata)
saveRDS(RG, out$rg)

# GEO VALUE of the kept arrays and of their partners (spot 1 and spot 2), probe x GSM
gsm_cols <- c(arrays$sample_id, unlist(strsplit(arrays$partner_gsm, ";")))
ids <- names(geo_values[[1]])
gv <- data.frame(platform_id = ids, sapply(gsm_cols, function(g) unname(geo_values[[g]][ids])),
                 check.names = FALSE)
write_csv(gv, out$geo_values)
message("Done")
