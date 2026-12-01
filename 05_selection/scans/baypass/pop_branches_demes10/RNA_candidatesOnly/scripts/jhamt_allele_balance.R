# jhamt_allele_balance.R  Per-library genotypes and allele balance (ALT reads / total) at the protein-changing RNA SNPs of
# the candidates (files/candidate_protein_variants.tsv: JHAMT Ser188Arg, KICSTOR Ile379Val), plus the expression of the
# two chr7 JHAMT paralogs (jg11129, jg11131) per library from STAR ReadsPerGene (unique reads only).
# A paralog collapse onto one copy would give "heterozygotes" in nearly every library, with the same ALT fraction
# (~ the expression share of the other copy) instead of a Hardy-Weinberg mix of 0/0, 0/1 and 1/1.
# Inputs:  RNA_candidatesOnly/files/candidate_protein_variants.tsv ; rnaseq_variants/files/{rnaseq_snps.tsv.gz, readspergene/}
# Outputs: RNA_candidatesOnly/files/jhamt/allele_balance.tsv ; results/allele_balance.png ; files/jhamt/chr7_jhamt_expression.tsv
# Run from the repo root: Rscript 05_selection/scans/baypass/pop_branches_demes10/RNA_candidatesOnly/scripts/jhamt_allele_balance.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
O <- "05_selection/scans/baypass/pop_branches_demes10/RNA_candidatesOnly"; V <- "05_selection/transcriptomics/rnaseq_variants/files"
dir.create(file.path(O, "files/jhamt"), showWarnings = FALSE)
pv <- fread(file.path(O, "files/candidate_protein_variants.tsv"))
key <- paste(pv$chr, pv$pos, sep = "\t")
con <- gzfile(file.path(V, "rnaseq_snps.tsv.gz"), "r"); hd <- strsplit(readLines(con, 1), "\t")[[1]]; hit <- character(0)
repeat { l <- readLines(con, 50000); if (!length(l)) break
  k <- sub("^([^\t]+\t[^\t]+)\t.*$", "\\1", substr(l, 1, 40)); hit <- c(hit, l[k %in% key]) }
close(con)
ab <- rbindlist(lapply(strsplit(hit, "\t", fixed = TRUE), function(v) {
  g <- v[7:length(v)]; ad <- strsplit(sub("^[^:]*:", "", g), ",")
  data.table(chr = v[1], pos = as.integer(v[2]), lib = hd[7:length(v)], gt = sub(":.*", "", g),
             ref_n = as.integer(sapply(ad, `[`, 1)), alt_n = as.integer(sapply(ad, `[`, 2))) }))
ab <- merge(ab, unique(pv[, .(chr, pos, gene, lit_name, row)]), by = c("chr", "pos"))   # a SNP can sit in two windows (A6, A6b)
ab[, `:=`(pop = substr(lib, 1, 2), sex = sub(".*_([FM])[0-9]+$", "\\1", lib), dp = ref_n + alt_n, af = alt_n / (ref_n + alt_n))]
fwrite(ab, file.path(O, "files/jhamt/allele_balance.tsv"), sep = "\t")
print(ab[dp > 0, .(n = .N, hom_ref = sum(gt == "0/0"), het = sum(gt == "0/1"), hom_alt = sum(gt == "1/1"), med_dp = median(dp),
                   het_af = round(median(af[gt == "0/1"]), 2)), by = .(row, pop)])
g <- ggplot(ab[dp > 0], aes(pop, af)) + geom_jitter(aes(size = dp, colour = gt), width = 0.2, height = 0, alpha = 0.7) +
  facet_wrap(~ paste(gene, lit_name, row), ncol = 1) + scale_size_area(max_size = 4, name = "reads") +
  labs(x = NULL, y = "ALT reads / total (per library)", title = "Allele balance at the protein-changing candidate RNA SNPs") +
  theme_bw(10)
ggsave(file.path(O, "results/allele_balance.png"), g, width = 6, height = 6, dpi = 200, bg = "white")

# expression of the two chr7 JHAMT models (ReadsPerGene: gene id, unstranded, strand1, strand2)
rf <- list.files(file.path(V, "readspergene"), full.names = TRUE)
if (length(rf)) {
  ex <- rbindlist(lapply(rf, function(f) { x <- fread(f, header = FALSE, skip = 4)
    x[grepl("^jg1112[0-9]|^jg1113[0-9]", V1), .(lib = sub("\\..*$|_ReadsPerGene.*$", "", basename(f)), gene = V1, unstranded = V2)] }))
  fwrite(ex, file.path(O, "files/jhamt/chr7_jhamt_expression.tsv"), sep = "\t")
  print(dcast(ex[gene %in% c("jg11129", "jg11131", "jg11129.t1", "jg11131.t1")][, pop := substr(lib, 1, 2)], pop ~ gene, value.var = "unstranded", fun.aggregate = median))
}
message("jhamt_allele_balance.R completed successfully")
