# tables_from_md.R  Writes every table of the manuscript, as the paper shows it, to assets/tables/*.tsv (Lican
# 2026-10-24: assets/tables holds every main and supplementary table, tab-separated).
# The md is the source of what the paper shows: the pipe table(s) under each "**Table X.**" caption are exported
# (markdown markup stripped: ~sub~, *italics*, **bold**; the "†" marks kept). A caption followed by two pipe tables
# (Table S4: model choice, then estimates) gives two files. Table S6 is in the md since v2.10 (written from
# tables_sampling_genes.R output); Table S5 is a grid table (grouped headers), exported with flattened names.
# The renderers' raw tables (save_tab(): fig_abc.R, table_seq_qc.R, tables_sampling_genes.R) live in
# assets/tables/source/ and are the data the md tables were built from.
# Input:  manuscript/Resubmission/text documents/OT_resubmission_<OT_MD_VERSION>.md (default v2.7)
# Output: manuscript/Resubmission/assets/tables/{Table1..3, TableS1..S6}_*.tsv
#   Rscript manuscript/Resubmission/assets/scripts/tables_from_md.R

md <- file.path("manuscript/Resubmission/text documents", paste0("OT_resubmission_", Sys.getenv("OT_MD_VERSION", "v2.11"), ".md"))
td <- "manuscript/Resubmission/assets/tables"
ln <- readLines(md, encoding = "UTF-8", warn = FALSE)
# cells keep their figure/table citations as numbers: the rows are read from the crossref.py output (same lines)
num_md <- tempfile(fileext = ".md")
stopifnot(system2(Sys.getenv("PYTHON", "python"), c("manuscript/Resubmission/crossref.py", shQuote(md), num_md), stdout = FALSE) == 0)
ln_num <- readLines(num_md, encoding = "UTF-8", warn = FALSE); stopifnot(length(ln_num) == length(ln))
# Captions are found by crossref key (v2.8: **{#tbl:key}.**), so the export does not depend on the numbers.
out <- list(regions = "Table1_diversity_regions", demes = "Table2_diversity_demes", peaks = "Table3_branch_peaks",
            sampling = "TableS1_sampling", seqqc = "TableS2_sequencing_QC", snpsets = "TableS3_SNP_datasets",
            abc = c("TableS4_ABC_modelchoice", "TableS4_ABC_estimates"), robust = "TableS5_peak_robustness",
            genes = "TableS6_peak_window_genes")
# Grid tables (v2.10: Table S5 has grouped column headers) are exported with flattened column names
grid_head <- list(robust = c("Peak", "Chr", "Full structure, xi = 1 (used)", "Full structure, xi = 1.5", "Full structure, xi = 2",
                             "Accessory: pop = countries", "Accessory: Italy homogeneous", "Accessory: N. America homogeneous"))
read_grid <- function(rows, head) {
  body <- rows[seq(grep("^\\+=", rows) + 1, length(rows))]; body <- body[startsWith(body, "|")]
  m <- do.call(rbind, lapply(body, function(r) clean(strsplit(sub("^\\|", "", sub("\\|\\s*$", "", r)), "|", fixed = TRUE)[[1]])))
  d <- as.data.frame(m); names(d) <- head; d }
clean <- function(x) { x <- gsub("~([^~]*)~", "\\1", x); x <- gsub("\\*\\*?([^*]+)\\*\\*?", "\\1", x); trimws(x) }
read_pipe <- function(rows) {
  rows <- rows[!grepl("^\\|[-:| ]+\\|\\s*$", rows)]   # the |---| line
  cells <- lapply(rows, function(r) clean(strsplit(sub("^\\|", "", sub("\\|\\s*$", "", r)), "|", fixed = TRUE)[[1]]))
  m <- do.call(rbind, cells); d <- as.data.frame(m[-1, , drop = FALSE]); names(d) <- m[1, ]; d }
for (tb in names(out)) {
  cap <- grep(paste0("^\\*\\*\\{#tbl:", tb, "\\}\\.\\*\\*"), ln)
  stopifnot(length(cap) == 1)
  # the block of this caption ends at the next table caption or figure
  nxt <- grep("^\\*\\*\\{#(tbl|fig):|^!\\[", ln); end <- min(c(nxt[nxt > cap], length(ln) + 1)) - 1
  blk <- ln[(cap + 1):end]
  if (tb == "robust") {   # group row (Full structure / Accessory) folded into the column names
    i <- which(startsWith(blk, "|")); d <- read_pipe(ln_num[cap + i]); d <- d[!grepl("structure", d[[3]]), ]; names(d) <- grid_head$robust
    f <- file.path(td, paste0(out[[tb]][1], ".tsv")); write.table(d, f, sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
    message(tb, ": ", nrow(d), " rows -> ", f); next }
  if (any(startsWith(blk, "+="))) {   # grid table
    g <- which(startsWith(blk, "+") | startsWith(blk, "|")); d <- read_grid(ln_num[cap + g], grid_head[[tb]])
    f <- file.path(td, paste0(out[[tb]][1], ".tsv")); write.table(d, f, sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
    message(tb, ": ", nrow(d), " rows (grid) -> ", f); next }
  isp <- startsWith(blk, "|")
  runs <- split(which(isp), cumsum(c(1, diff(which(isp)) != 1)))
  stopifnot(length(runs) >= length(out[[tb]]))   # tables beyond the expected ones (none so far) are ignored
  for (k in seq_along(out[[tb]])) {
    d <- read_pipe(ln_num[cap + runs[[k]]]); f <- file.path(td, paste0(out[[tb]][k], ".tsv"))
    write.table(d, f, sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
    message(tb, ": ", nrow(d), " rows -> ", f)
  }
}
message("tables_from_md.R completed successfully")
