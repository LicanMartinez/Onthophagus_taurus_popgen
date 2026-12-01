# table_seq_qc.R  Supplementary table: sequencing / alignment / coverage QC.
#            Revision item G1.3 -- the reviewer objected that the submission
#            reported no read counts, coverage, or filtering statistics, so the
#            reader could not judge data quality. Two tables: per-population
#            sequencing summary, and the locus/site filtering per dataset.
# Inputs (pipeline outputs, read-only; no recomputation):
#   03c_seq_qc/per_sample.csv       (one row per sample, from the Stacks logs)
#   03c_seq_qc/dataset_summary.csv  (loci/sites kept per populations run)
# Outputs:
#   manuscript/Resubmission/assets/tables/TableS_seq_qc_by_population.csv
#   manuscript/Resubmission/assets/tables/TableS_dataset_filtering.csv
# Run from the repo root Onthophagus/ (working dir):
#   Rscript manuscript/Resubmission/assets/scripts/table_seq_qc.R

source("manuscript/Resubmission/assets/scripts/_assets_config.R")

per_in <- file.path(dir_seq_qc, "per_sample.csv")
ds_in  <- file.path(dir_seq_qc, "dataset_summary.csv")
for (f in c(per_in, ds_in)) if (!file.exists(f)) stop("Missing input: ", f,
  "\nRun first: Rscript 01_samples/seq_qc/scripts/seq_qc.R")

per <- read.csv(per_in, stringsAsFactors = FALSE)
ds  <- read.csv(ds_in,  stringsAsFactors = FALSE)

# --- per-population sequencing summary ---------------------------------------
# Coverage is reported as mean_cov_ns -- the SITE-WEIGHTED mean, which is what
# module seq_qc.R designates as "the figure to quote" and the number carried
# in admin_docs/PLAN.md (82.4x overall). mean_cov (the unweighted per-locus mean,
# 63.2x overall) is kept alongside it so the two are never confused: quoting one
# in the text and tabulating the other is exactly the kind of mismatch this table
# exists to prevent. The range matters as much as the mean, because the
# reviewer's concern is whether low-coverage samples drive population
# differences.
rng <- function(x) sprintf("%.1f-%.1f", min(x), max(x))

qc_pop <-
  per %>%
  dplyr::mutate(Population = ifelse(Country == "USA", "North America", Country)) %>%
  dplyr::group_by(Population) %>%
  dplyr::summarise(
    N               = dplyr::n(),
    `Raw records (M)`      = round(mean(records) / 1e6, 2),
    `Primary kept (%)`     = round(100 * mean(kept_frac), 1),
    `Mean coverage (site-weighted)` = round(mean(mean_cov_ns), 1),
    `Coverage SD`                   = round(stats::sd(mean_cov_ns), 1),
    `Coverage range`                = rng(round(mean_cov_ns, 1)),
    `Mean coverage (per locus)`     = round(mean(mean_cov), 1),
    `Loci per sample`      = round(mean(n_loci)),
    `Genotypes per sample` = round(mean(n_gts)),
    `Misphasing rate`      = round(mean(misphasing_rate), 3),
    .groups = "drop") %>%
  dplyr::mutate(Population = factor(Population, levels = pop_levels)) %>%
  dplyr::arrange(Population)

# whole-dataset row, so the text can quote one overall coverage figure
qc_all <- data.frame(
  Population = "All samples", N = nrow(per),
  `Raw records (M)`      = round(mean(per$records) / 1e6, 2),
  `Primary kept (%)`     = round(100 * mean(per$kept_frac), 1),
  `Mean coverage (site-weighted)` = round(mean(per$mean_cov_ns), 1),
  `Coverage SD`                   = round(stats::sd(per$mean_cov_ns), 1),
  `Coverage range`                = rng(round(per$mean_cov_ns, 1)),
  `Mean coverage (per locus)`     = round(mean(per$mean_cov), 1),
  `Loci per sample`      = round(mean(per$n_loci)),
  `Genotypes per sample` = round(mean(per$n_gts)),
  `Misphasing rate`      = round(mean(per$misphasing_rate), 3),
  check.names = FALSE)

qc_tab <- dplyr::bind_rows(qc_pop %>% dplyr::mutate(Population = as.character(Population)), qc_all)

# --- filtering per dataset ----------------------------------------------------
ds_tab <-
  ds %>%
  dplyr::transmute(Dataset = dataset,
                   `Loci total` = loci_total, `Loci kept` = loci_kept,
                   `Loci kept (%)` = round(pct_loci_kept, 2),
                   `Sites retained` = sites_filtered,
                   `Variant sites` = variant_sites) %>%
  dplyr::arrange(Dataset)

save_tab(out_dir = dir_seq_qc, qc_tab, "TableS2_sequencing_QC")
save_tab(out_dir = dir_seq_qc, ds_tab, "TableS3_SNP_datasets")
print(as.data.frame(qc_tab)); cat("\n"); print(as.data.frame(ds_tab))

message("table_seq_qc.R completed successfully")
