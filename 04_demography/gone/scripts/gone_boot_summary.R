# gone_boot_summary.R  Per-generation quantiles of the GONE bootstrap over individuals.
#
# Bootstrap: scripts/ccad/gone_boot.slurm (3 cM/Mb, noX, individuals resampled with
# replacement, 100 replicates per range). Sampling error over individuals only: the
# recombination-rate uncertainty is not included.
#
# Inputs:  04_demography/gone/files/boot<OT_GONE_TAG>/Output_Ne_<POP>_b<NNN>   (fetched from Serafin)
# Outputs: 04_demography/gone/files/boot<OT_GONE_TAG>/gone_boot_quantiles.csv
#          (pop, generation, q05, q50, q95, n_boot)
#
#   Rscript 04_demography/gone/scripts/gone_boot_summary.R

source("project_tools/config.R")

dir_boot <- sub("calib", "boot", dir_gone_calib)
read_ne <- function(f) {
  ln <- readLines(f, warn = FALSE); ln <- ln[grepl("^[0-9]+\\s", ln)]
  read.table(text = paste(ln, collapse = "\n"), col.names = c("generation", "Ne"))
}
fs <- list.files(dir_boot, "^Output_Ne_.*_b[0-9]+$", full.names = TRUE)
stopifnot(length(fs) > 0)
d <- do.call(rbind, lapply(fs, function(f) {
  x <- read_ne(f); x$pop <- sub("^Output_Ne_(.*)_b[0-9]+$", "\\1", basename(f)); x }))
q <- aggregate(Ne ~ pop + generation, d, function(v)
  c(q05 = unname(quantile(v, 0.05)), q50 = median(v), q95 = unname(quantile(v, 0.95)), n_boot = length(v)))
q <- cbind(q[c("pop", "generation")], as.data.frame(q$Ne))
write.csv(q, file.path(dir_boot, "gone_boot_quantiles.csv"), row.names = FALSE)
print(table(d$pop[d$generation == 1]))
