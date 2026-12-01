# seq_qc.R  Sequencing / genotyping quality-control summary
# Revision item G1.3 (Molecular Ecology): Reviewer 1 asked for the data metrics
# the manuscript never reported -- per-sample read depth and its variation, how
# much of the genome the RAD loci cover, and how many loci were excluded by the
# filters. Everything needed is already in the Stacks logs; this module parses
# them into the supplementary table rather than re-running anything.
#
# Inputs:  00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/gstacks.log , 00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/gstacks.log.distribs
#          populations_output/<set>/populations.log{,.distribs}
# Outputs: 01_samples/seq_qc/files/per_sample.csv
#          01_samples/seq_qc/files/dataset_summary.csv
#          01_samples/seq_qc/files/seq_qc.rds

source("project_tools/config.R")

gstacks_log     <- file.path("00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks", "gstacks.log")
gstacks_distrib <- file.path("00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks", "gstacks.log.distribs")
for (f in c(gstacks_log, gstacks_distrib)) {
  if (!file.exists(f)) stop("Missing input: ", f)
}

# `00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/gstacks.log.distribs` is a sequence of named blocks:
#   BEGIN <name> / <tab-separated header> / rows... / END <name>
# Pull one block out by name and return it as a data.frame.
read_distrib_block <- function(path, block) {
  ln <- readLines(path, warn = FALSE)
  i0 <- grep(paste0("^BEGIN ", block, "\\s*$"), ln)
  i1 <- grep(paste0("^END ", block, "\\s*$"), ln)
  if (!length(i0) || !length(i1)) return(NULL)
  body <- ln[(i0[1] + 1):(i1[1] - 1)]
  body <- body[nzchar(trimws(body)) & !grepl("^#", body)]
  if (length(body) < 2) return(NULL)
  df <- utils::read.table(text = paste(body, collapse = "\n"), sep = "\t",
                          header = TRUE, comment.char = "", check.names = TRUE,
                          stringsAsFactors = FALSE)
  df
}

# --- per-sample blocks --------------------------------------------------------

bam_stats <- read_distrib_block(gstacks_distrib, "bam_stats_per_sample")
eff_cov   <- read_distrib_block(gstacks_distrib, "effective_coverages_per_sample")
phasing   <- read_distrib_block(gstacks_distrib, "phasing_rates_per_sample")

if (is.null(bam_stats) && is.null(eff_cov)) {
  stop("Could not parse any per-sample block from ", gstacks_distrib,
       "\nExpected BEGIN/END blocks named bam_stats_per_sample / effective_coverages_per_sample.")
}

per_sample <- Reduce(
  function(a, b) if (is.null(a)) b else if (is.null(b)) a else
    dplyr::full_join(a, b, by = "sample"),
  list(bam_stats, eff_cov, phasing))

# Attach the population labels so the table can be reported per population.
per_sample <- per_sample %>%
  dplyr::left_join(points_subr %>% dplyr::select(sample = id, Name, Country, Continent),
                   by = "sample")

out_ps <- file.path(dir_seq_qc, "per_sample.csv")
write.csv(per_sample, out_ps, row.names = FALSE)
message("Saved: ", out_ps, " (", nrow(per_sample), " samples, ",
        ncol(per_sample), " columns)")

# --- headline numbers from 00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/gstacks.log ---------------------------------------

gl <- readLines(gstacks_log, warn = FALSE)
grab_num <- function(pattern, lines, group = 1) {
  hit <- grep(pattern, lines, value = TRUE)
  if (!length(hit)) return(NA_real_)
  as.numeric(sub(pattern, paste0("\\", group), hit[1]))
}

# `mean_cov_ns` is the coverage weighted by the number of sites -- the figure
# worth reporting, since it is what actually backs each genotype call.
cov_col <- intersect(c("mean_cov_ns", "mean_cov"), names(per_sample))
cov_vals <- if (length(cov_col)) suppressWarnings(as.numeric(per_sample[[cov_col[1]]])) else NA_real_

# --- per-dataset filtering summary from each populations.log -----------------

# Stacks runs: canonical ones + the superseded ones kept in 02_populations/zz_legacy.
# (Was list.dirs("populations_output"), a pre-reorg path that silently returned 0 runs
# and wrote an empty table -- fixed 2026-10-14.) Labels keep the pre-reorg dataset names
# so TableS_dataset_filtering stays identical; a run not in the map uses its own tag.
pop_root <- "00_shared_preProcessingAndAnalysis/02_populations"
pop_dirs <- c(list.dirs(pop_root, recursive = FALSE),
              list.dirs(file.path(pop_root, "zz_legacy"), recursive = FALSE))
pop_dirs <- pop_dirs[grepl("^populations_", basename(pop_dirs))]
ds_label <- c(populations_mac15_R95_all192 = "mac15_R95", populations_mac1_R95_all192 = "mac1_R95",
              populations_mac1_R95_aus38 = "mac1_R95_Australia", populations_mac1_R95_usa103 = "mac1_R95_USA",
              populations_mac6_R95_all192 = "mac6_R95", populations_maf1_R100_all192 = "maf01_R1",
              populations_maf1_R95_all192 = "maf01_R95", populations_maf5_R95_all192 = "maf05_R95",
              populations_maf5_R95_usa103 = "maf5_R95_USA")
dataset_rows <- lapply(pop_dirs, function(d) {
  plog <- file.path(d, "populations.log")
  if (!file.exists(plog)) return(NULL)
  pl <- readLines(plog, warn = FALSE)

  rm_line   <- grep("Removed .* loci that did not pass sample/population constraints", pl, value = TRUE)
  kept_line <- grep("^Kept .* loci, composed of", pl, value = TRUE)
  if (!length(kept_line)) return(NULL)

  data.frame(
    dataset       = if (basename(d) %in% names(ds_label)) ds_label[[basename(d)]] else sub("^populations_", "", basename(d)),
    loci_removed  = if (length(rm_line))
      as.numeric(sub(".*Removed ([0-9]+) loci.*", "\\1", rm_line[1])) else NA_real_,
    loci_total    = if (length(rm_line))
      as.numeric(sub(".*from ([0-9]+) loci.*", "\\1", rm_line[1])) else NA_real_,
    loci_kept     = as.numeric(sub("^Kept ([0-9]+) loci.*", "\\1", kept_line[1])),
    sites_total   = as.numeric(sub(".*composed of ([0-9]+) sites.*", "\\1", kept_line[1])),
    sites_filtered= as.numeric(sub(".*; ([0-9]+) of those sites were filtered.*", "\\1", kept_line[1])),
    variant_sites = as.numeric(sub(".*, ([0-9]+) variant sites remained.*", "\\1", kept_line[1])),
    stringsAsFactors = FALSE)
})
dataset_summary <- dplyr::bind_rows(dataset_rows)

if (nrow(dataset_summary)) {
  dataset_summary$pct_loci_kept <- 100 * dataset_summary$loci_kept / dataset_summary$loci_total
  dataset_summary <- dataset_summary %>% dplyr::arrange(dataset)
}

out_ds <- file.path(dir_seq_qc, "dataset_summary.csv")
write.csv(dataset_summary, out_ds, row.names = FALSE)
message("Saved: ", out_ds, " (", nrow(dataset_summary), " Stacks datasets)")

# --- consolidated object + console report ------------------------------------

qc <- list(
  per_sample      = per_sample,
  dataset_summary = dataset_summary,
  n_samples       = nrow(per_sample),
  coverage_mean   = if (all(is.na(cov_vals))) NA_real_ else mean(cov_vals, na.rm = TRUE),
  coverage_sd     = if (all(is.na(cov_vals))) NA_real_ else sd(cov_vals, na.rm = TRUE),
  coverage_min    = if (all(is.na(cov_vals))) NA_real_ else min(cov_vals, na.rm = TRUE),
  coverage_max    = if (all(is.na(cov_vals))) NA_real_ else max(cov_vals, na.rm = TRUE),
  records_read    = grab_num("^Read ([0-9,]+) BAM records.*", gsub(",", "", gl)),
  gstacks_log     = gl
)

out_rds <- file.path(dir_seq_qc, "seq_qc.rds")
saveRDS(qc, out_rds)
message("Saved: ", out_rds)

message(sprintf("Samples: %d | effective coverage: mean %.1fx, sd %.1f, range %.1f-%.1fx",
                qc$n_samples, qc$coverage_mean, qc$coverage_sd,
                qc$coverage_min, qc$coverage_max))
if (nrow(dataset_summary)) print(dataset_summary)

message("seq_qc.R completed successfully")
