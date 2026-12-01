# c2_usa_contrasts.R  Extra USA contrasts on demes9 (exploratory, not canonical): USA vs Italy and USA vs each
# Australian deme (East, West, Canberra) and vs West + Canberra. BayPass full runs with the canonical Omega fixed and
# POD runs under the same contrasts (job transcriptomics/rnaseq_variants/scripts/ccad/bp_rna_usait.slurm, rad/).
# Same per-SNP statistics as baypass_results.R (C2, chi2 -log10 p, POD 99/99.9 % flags, POD empirical p), chr5 under
# the autosomal Omega and its PODs (canonical view), X under its own. Appended to the canonical columns.
# Inputs:  pop_contrasts/files/{snps.tsv, baypass_snps.tsv.gz} ; pop_contrasts/files/usa_contrasts/{contrasts_names.txt, out/}
# Output:  pop_contrasts/files/usa_contrasts/baypass_snps_usa.tsv.gz  (read by c2_peaks.R with OT_C2_BP)
# Run from the repo root: Rscript 05_selection/scans/baypass/shared_scripts/c2_usa_contrasts.R

suppressPackageStartupMessages(library(data.table))
D <- "05_selection/scans/baypass/pop_contrasts/files"; U <- file.path(D, "usa_contrasts")
ctr <- readLines(file.path(U, "contrasts_names.txt")); lp_col <- "log10(1/pval)"
rd <- function(p) { c2 <- fread(file.path(U, "out", paste0(p, "_summary_contrast.out")))
  w <- dcast(c2, MRK ~ CONTRAST, value.var = list("C2", lp_col))
  setnames(w, c("MRK", paste0("C2_", ctr), paste0("lp_", ctr))); w }
emp_p <- function(x, null) { null <- sort(null[!is.na(null)]); M <- length(null)
  (1 + M - findInterval(x, null, left.open = TRUE)) / (M + 1) }
pod <- list(auto = rd("pod_auto"), X = rd("pod_X"))
s <- fread(file.path(D, "snps.tsv"))
runs <- rbind(data.table(comp = "auto", chunk = sort(unique(s[comp == "auto"]$chunk)))[, run := paste0("full_auto_c", chunk)],
              data.table(comp = "chr5", chunk = 1, run = "full_chr5_omauto"), data.table(comp = "X", chunk = 1, run = "full_X"))
obs <- rbindlist(lapply(seq_len(nrow(runs)), function(i) { r <- runs[i]
  v <- rd(r$run); ss <- s[comp == r$comp & (comp != "auto" | chunk == r$chunk)]
  ss <- ss[match(v$MRK, ss$idx), .(CHROM, POS, comp)]; om <- if (r$comp == "X") "X" else "auto"   # chr5: auto PODs
  for (k in ctr) { x <- v[[paste0("C2_", k)]]; nl <- pod[[om]][[paste0("C2_", k)]]; q <- quantile(nl, c(0.99, 0.999), na.rm = TRUE)
    set(ss, j = paste0("C2_", k), value = x); set(ss, j = paste0("lp_", k), value = v[[paste0("lp_", k)]])
    set(ss, j = paste0("pod999_C2_", k), value = x > q[2]); set(ss, j = paste0("pod99_C2_", k), value = x > q[1])
    set(ss, j = paste0("pemp_C2_", k), value = emp_p(x, nl)) }
  ss }))
bp <- fread(file.path(D, "baypass_snps.tsv.gz"))[!(comp == "chr5" & omega == "chr5")]
out <- merge(bp, obs, by = c("CHROM", "POS", "comp"), all.x = TRUE, sort = FALSE)
message(sprintf("%d SNPs, %d without the new contrasts", nrow(out), sum(is.na(out[[paste0("C2_", ctr[1])]]))))
for (k in ctr) message(sprintf("%-14s SNPs > POD 99.9 %%: %d (excess %.1fx)", k, sum(out[[paste0("pod999_C2_", k)]], na.rm = TRUE),
                               mean(out[[paste0("pod999_C2_", k)]], na.rm = TRUE) / 0.001))
fwrite(out, file.path(U, "baypass_snps_usa.tsv.gz"), sep = "\t")
message("c2_usa_contrasts.R completed successfully")
