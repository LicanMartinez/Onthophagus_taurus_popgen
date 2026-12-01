# rnaseq_variants.R  SNPs in transcripts from the Pespeni & Moczek 2021 RNAseq (NC, WA, IT; 72 samples),
# as an INDEPENDENT sample of the three populations behind the RAD scan (USA_east, Australia_West, Italy).
# Two questions:
#   1. Does differentiation along the genome in this dataset reproduce the RAD structure (Fst per gene and
#      per window; RAD vs RNA on shared SNPs and per gene; BayPass C2 input written here, run on CCAD)?
#   2. Under the 9 curated D14 peaks, which transcribed SNPs differ between Australia and North America (or
#      each invader and Italy), what do they do (snpEff), and do heterozygotes show allelic imbalance (cis)?
# Genotypes: bcftools on STAR BAMs (scripts/ccad/call_var.sbatch). A genotype counts if its depth (sum AD)
# >= OT_RV_DP (8); a SNP is kept if QUAL >= 30 and >= 50 % of each population is genotyped. Every sample
# of a population is pooled (the genotype does not depend on stage). chr8 = X (males hemizygous): left out
# of the scans, used only as a genotyping check (male heterozygosity should be ~0).
# Hudson Fst (Bhatia et al. 2013), ratio of averages per gene / window. Delta p = WA - NC etc.
# CAVEATS: RNA genotypes miss non-expressed genes and promoters, and allele-specific expression biases
# heterozygote calls; the Pespeni & Moczek individuals may be related within a population.
# Env:     OT_RV_DP (8), OT_RV_WIN (100000), OT_RV_DP_ASE (20)
# Inputs:  rnaseq_variants/files/rnaseq_snps.tsv.gz (CHROM POS REF ALT QUAL ANN, GT:AD per sample; from CCAD)
#          05_selection/scans/baypass/pop_contrasts/files/{snps.tsv, geno_*.txt, baypass_snps.tsv.gz}
#          05_selection/scans/baypass/pop_contrasts/{c2only_zooms_gene_key.tsv, files/c2only/c2_peak_curation.tsv}
# Outputs: rnaseq_variants/files/rna_snps_freq.tsv.gz     SNP: freqs, n, Fst per pair, effect, gene
#          rnaseq_variants/files/rna_genes_fst.tsv         gene: n SNPs, Fst per pair + genome percentile
#          rnaseq_variants/files/rna_windows_fst.tsv       window Fst per pair
#          rnaseq_variants/files/rad_vs_rna_snps.tsv       shared SNPs: RAD freqs (Italy, Aus_West, USA_east) vs RNA
#          rnaseq_variants/files/peak_genes_snps.tsv       every SNP in the 9 peaks' genes (effect, delta p, Fst)
#          rnaseq_variants/files/peak_genes_summary.tsv    gene x pair: Fst, percentile, n |dp| >= 0.5 / 0.8, missense
#          rnaseq_variants/files/peak_genes_ase.tsv        allelic imbalance in heterozygotes, peak genes
#          scans/baypass/pop_contrasts_rnaseq_snps/files/{geno_rna.txt, snps_rna.tsv, contrasts.txt, pops.txt}
#          rnaseq_variants/results/rna_fst_genome.png, rad_vs_rna.png, peaks_snps.png
# Run from the repo root: Rscript 05_selection/transcriptomics/rnaseq_variants/scripts/rnaseq_variants.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
dp_min <- as.integer(Sys.getenv("OT_RV_DP", "8")); win <- as.numeric(Sys.getenv("OT_RV_WIN", "1e5"))
dp_ase <- as.integer(Sys.getenv("OT_RV_DP_ASE", "20"))
D <- "05_selection/transcriptomics/rnaseq_variants"; D_f <- file.path(D, "files"); D_r <- file.path(D, "results")
D_bp <- "05_selection/scans/baypass/pop_contrasts_rnaseq_snps/files"   # BayPass on these SNPs lives with the scans
dir.create(D_bp, showWarnings = FALSE, recursive = TRUE); dir.create(D_r, showWarnings = FALSE)
BP <- "05_selection/scans/baypass/pop_contrasts"
pop_cols <- c(NC = "#008B00", WA = "#9A32CD", IT = "#C9A200")
pairs <- list(WA_NC = c("WA", "NC"), WA_IT = c("WA", "IT"), NC_IT = c("NC", "IT"))

# --- genotypes ---------------------------------------------------------------------------------------
x <- fread(file.path(D_f, "rnaseq_snps.tsv.gz"))
smp <- setdiff(names(x), c("CHROM", "POS", "REF", "ALT", "QUAL", "ANN"))
names(x)[match(smp, names(x))] <- smp <- sub("\\.bam$", "", basename(smp))
pop <- sub("_.*", "", smp); sex <- substr(sapply(strsplit(smp, "_"), `[`, 3), 1, 1)
message(sprintf("%d SNPs x %d samples (%s)", nrow(x), length(smp), paste(names(table(pop)), table(pop), collapse = ", ")))
x <- x[QUAL >= 30]
gtad <- as.matrix(x[, ..smp])
gt <- sub(":.*", "", gtad); ad <- sub(".*:", "", gtad)
ref_ad <- suppressWarnings(matrix(as.integer(sub(",.*", "", ad)), nrow(ad)))
alt_ad <- suppressWarnings(matrix(as.integer(sub(".*,", "", ad)), nrow(ad)))
dp <- ref_ad + alt_ad
g <- matrix(NA_integer_, nrow(gt), ncol(gt))                       # ALT allele dosage
g[gt %in% c("0/0", "0|0")] <- 0L; g[gt %in% c("0/1", "0|1", "1|0")] <- 1L; g[gt %in% c("1/1", "1|1")] <- 2L
g[is.na(dp) | dp < dp_min] <- NA
rm(gtad, ad)

# chr8 check: heterozygosity of males vs females (X hemizygous in males)
x8 <- x$CHROM == "chr8"
if (any(x8)) {
  h <- function(s) mean(g[x8, s] == 1, na.rm = TRUE)
  message(sprintf("chr8 heterozygosity: males %.4f, females %.4f (autosomes: %.4f)",
                  h(sex == "M"), h(sex == "F"), mean(g[!x8, ] == 1, na.rm = TRUE)))
}

# per-population allele counts and the missingness filter
ac <- sapply(names(pop_cols), function(p) rowSums(g[, pop == p, drop = FALSE], na.rm = TRUE))
nn <- sapply(names(pop_cols), function(p) 2L * rowSums(!is.na(g[, pop == p, drop = FALSE])))
keep <- !x8 & apply(nn / (2 * as.vector(table(pop)[names(pop_cols)])), 1, min) >= 0.5 &
        rowSums(ac) > 0 & rowSums(ac) < rowSums(nn)
message(sprintf("SNPs kept (autosomes, QUAL >= 30, >= 50 %% genotyped per pop, polymorphic): %d", sum(keep)))
s <- data.table(x[keep, .(CHROM, POS, REF, ALT, QUAL, ANN)], ac[keep, ], nn[keep, ])
setnames(s, c(names(s)[1:6], paste0("ac_", names(pop_cols)), paste0("n_", names(pop_cols))))
for (p in names(pop_cols)) s[[paste0("p_", p)]] <- s[[paste0("ac_", p)]] / s[[paste0("n_", p)]]
ann <- tstrsplit(s$ANN, "|", fixed = TRUE)
s[, `:=`(effect = ann[[2]], impact = ann[[3]], gene = sub("^(gene[:-])?(jg\\d+).*", "\\2", ann[[5]]), hgvs_p = ann[[11]])]
s[, ANN := NULL]
hud <- function(p1, p2, n1, n2) list(num = (p1 - p2)^2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1),
                                     den = p1 * (1 - p2) + p2 * (1 - p1))
for (k in names(pairs)) {
  a <- pairs[[k]][1]; b <- pairs[[k]][2]
  h <- hud(s[[paste0("p_", a)]], s[[paste0("p_", b)]], s[[paste0("n_", a)]], s[[paste0("n_", b)]])
  s[[paste0("num_", k)]] <- h$num; s[[paste0("den_", k)]] <- h$den
  s[[paste0("fst_", k)]] <- h$num / h$den; s[[paste0("dp_", k)]] <- s[[paste0("p_", a)]] - s[[paste0("p_", b)]]
}
fwrite(s[, !grepl("^(num|den)_", names(s)), with = FALSE], file.path(D_f, "rna_snps_freq.tsv.gz"), sep = "\t")

# --- per gene and per window -------------------------------------------------------------------------
agg <- function(d, by) d[, c(list(n_snps = .N),
  setNames(lapply(names(pairs), function(k) sum(get(paste0("num_", k))) / sum(get(paste0("den_", k)))), paste0("fst_", names(pairs))),
  setNames(lapply(names(pairs), function(k) max(abs(get(paste0("dp_", k))))), paste0("maxdp_", names(pairs)))), by = by]
gn <- agg(s[!is.na(gene) & gene != ""], c("gene", "CHROM"))
gn[, POS := s[, .(POS = median(POS)), by = gene][match(gn$gene, gene), POS]]
for (k in names(pairs)) gn[n_snps >= 3, (paste0("pct_", k)) := frank(get(paste0("fst_", k))) / .N]
fwrite(gn, file.path(D_f, "rna_genes_fst.tsv"), sep = "\t")
s[, wstart := (POS %/% win) * win]
wn <- agg(s, c("CHROM", "wstart"))
fwrite(wn, file.path(D_f, "rna_windows_fst.tsv"), sep = "\t")
message(sprintf("genes with SNPs: %d (>= 3 SNPs: %d); genome-wide Fst WA-NC %.3f, WA-IT %.3f, NC-IT %.3f", nrow(gn),
                sum(gn$n_snps >= 3), sum(s$num_WA_NC) / sum(s$den_WA_NC), sum(s$num_WA_IT) / sum(s$den_WA_IT),
                sum(s$num_NC_IT) / sum(s$den_NC_IT)))

# --- RAD: allele counts of Italy, Australia_West, USA_east at shared positions; C2 per gene -------------
rs <- fread(file.path(BP, "files/snps.tsv"))
rs[, file := fifelse(comp == "auto", sprintf("geno_auto_c%d.txt", chunk), sprintf("geno_%s_c1.txt", comp))]
rs <- rs[paste(CHROM, POS) %in% paste(s$CHROM, s$POS)]
rad <- rbindlist(lapply(split(rs, rs$file), function(d) {
  m <- as.matrix(fread(file.path(BP, "files", d$file[1]), header = FALSE))[d$idx, , drop = FALSE]
  data.table(CHROM = d$CHROM, POS = d$POS, rad_IT = m[, 5] / (m[, 5] + m[, 6]),
             rad_AusW = m[, 7] / (m[, 7] + m[, 8]), rad_USAe = m[, 15] / (m[, 15] + m[, 16]))
}))
rv <- merge(rad, s[, .(CHROM, POS, gene, effect, p_IT, p_WA, p_NC, fst_WA_NC, dp_WA_NC, dp_WA_IT)], by = c("CHROM", "POS"))
# RAD counts are oriented on Stacks' first allele, RNA on ALT: flip RAD where it anticorrelates over the 3 pops
mr <- rv[, (rad_IT + rad_AusW + rad_USAe) / 3]; mn <- rv[, (p_IT + p_WA + p_NC) / 3]
fl <- rv[, (rad_IT - mr) * (p_IT - mn) + (rad_AusW - mr) * (p_WA - mn) + (rad_USAe - mr) * (p_NC - mn) < 0]
rv[fl, `:=`(rad_IT = 1 - rad_IT, rad_AusW = 1 - rad_AusW, rad_USAe = 1 - rad_USAe)]
fwrite(rv, file.path(D_f, "rad_vs_rna_snps.tsv"), sep = "\t")
message(sprintf("SNPs shared with RAD: %d; cor(dp WA-NC RNA, dp AusW-USAe RAD) = %.2f; cor(dp WA-IT, AusW-IT) = %.2f",
                nrow(rv), cor(rv$dp_WA_NC, rv$rad_AusW - rv$rad_USAe, use = "complete"),
                cor(rv$dp_WA_IT, rv$rad_AusW - rv$rad_IT, use = "complete")))
bs <- fread(file.path(BP, "files/baypass_snps.tsv.gz"), select = c("CHROM", "POS", "C2_aus_vs_italy", "C2_usa_vs_aus"))
gr <- unique(s[!is.na(gene) & gene != "", .(gene, CHROM, POS)])[, .(start = min(POS), end = max(POS)), by = .(gene, CHROM)]
setkey(gr, CHROM, start, end); bs[, `:=`(start = POS, end = POS)]
ov <- foverlaps(bs, gr, nomatch = 0L)[, .(rad_n = .N, rad_c2_usa_vs_aus = mean(C2_usa_vs_aus),
                                           rad_c2_aus_vs_italy = mean(C2_aus_vs_italy)), by = gene]
gn2 <- merge(gn, ov, by = "gene")
message(sprintf("genes with RNA SNPs and RAD SNPs: %d; Spearman RNA Fst WA-NC vs RAD C2 usa_vs_aus = %.2f; WA-IT vs aus_vs_italy = %.2f",
                nrow(gn2), cor(gn2$fst_WA_NC, gn2$rad_c2_usa_vs_aus, method = "spearman", use = "complete"),
                cor(gn2$fst_WA_IT, gn2$rad_c2_aus_vs_italy, method = "spearman", use = "complete")))

# --- BayPass input on the RNA SNPs (pops IT, WA, NC; run on CCAD like the RAD scan) ----------------------
fwrite(s[, .(CHROM, POS)], file.path(D_bp, "snps_rna.tsv"), sep = "\t")
fwrite(s[, .(ac_IT, n_IT - ac_IT, ac_WA, n_WA - ac_WA, ac_NC, n_NC - ac_NC)], file.path(D_bp, "geno_rna.txt"),
       sep = " ", col.names = FALSE)
writeLines(c("-1 1 0", "0 -1 1"), file.path(D_bp, "contrasts.txt"))   # WA vs IT (Aus source), NC vs WA (NA source)
writeLines(c("IT", "WA", "NC"), file.path(D_bp, "pops.txt"))

# --- the 9 curated peaks ----------------------------------------------------------------------------
gk <- fread(file.path(BP, "c2only_zooms_gene_key.tsv")); gk[, gene := sub("\\.t\\d+$", "", gene_id)]
pk <- fread(file.path(BP, "files/c2only/c2_peak_curation.tsv"))
ps <- merge(gk[, .(peak, lineage, key, gene, name, literature_pick)], s, by = "gene")
fwrite(ps[, !grepl("^(num|den)_", names(ps)), with = FALSE][order(peak, POS)], file.path(D_f, "peak_genes_snps.tsv"), sep = "\t")
sm <- rbindlist(lapply(names(pairs), function(k) ps[, .(pair = k, n_snps = .N,
  fst = sum(get(paste0("num_", k))) / sum(get(paste0("den_", k))),
  n_dp50 = sum(abs(get(paste0("dp_", k))) >= 0.5), n_dp80 = sum(abs(get(paste0("dp_", k))) >= 0.8),
  missense_dp50 = paste(unique(hgvs_p[abs(get(paste0("dp_", k))) >= 0.5 & grepl("missense|stop|frameshift|splice", effect)]), collapse = ",")),
  by = .(peak, lineage, key, gene, name, literature_pick)]))
sm <- merge(sm, melt(gn[, c("gene", paste0("pct_", names(pairs))), with = FALSE], id.vars = "gene",
                     variable.name = "pair", value.name = "genome_pct")[, pair := sub("pct_", "", pair)],
            by = c("gene", "pair"), all.x = TRUE)
sm[, source_pair := (grepl("North", lineage) & pair == "WA_NC") | (lineage == "Australia" & pair == "WA_IT")]
fwrite(sm[order(peak, gene, pair)], file.path(D_f, "peak_genes_summary.tsv"), sep = "\t")
message(sprintf("peak genes with RNA SNPs: %d of %d; in source pair at genome pct >= 0.95: %s", uniqueN(ps$gene),
                uniqueN(gk$gene), paste(sm[source_pair & genome_pct >= 0.95, paste(peak, gene, round(fst, 2))], collapse = "; ")))

# allelic imbalance: heterozygotes with depth >= dp_ase at SNPs of the peak genes; binomial per site x sample,
# then pooled per gene x sample (sum of ALT and REF reads)
i <- which(keep)[match(paste(ps$CHROM, ps$POS), paste(s$CHROM, s$POS))]
ase <- rbindlist(lapply(seq_along(i), function(j) {
  r <- i[j]; h <- which(g[r, ] == 1 & dp[r, ] >= dp_ase); if (!length(h)) return(NULL)
  data.table(gene = ps$gene[j], peak = ps$peak[j], CHROM = ps$CHROM[j], POS = ps$POS[j], dp_WA_NC = ps$dp_WA_NC[j],
             sample = smp[h], pop = pop[h], ref = ref_ad[r, h], alt = alt_ad[r, h])
}))
if (nrow(ase)) {
  ase[, p_site := mapply(function(a, n) binom.test(a, n)$p.value, alt, ref + alt)]
  ag <- ase[, .(n_sites = .N, alt = sum(alt), ref = sum(ref)), by = .(peak, gene, sample, pop)]
  ag[, `:=`(alt_frac = alt / (alt + ref), p = mapply(function(a, n) binom.test(a, n)$p.value, alt, ref + alt))]
  ag[, padj := p.adjust(p, "BH")]
  fwrite(ag[order(peak, gene, pop, sample)], file.path(D_f, "peak_genes_ase.tsv"), sep = "\t")
  message(sprintf("ASE: %d gene x sample tests, %d with padj < 0.05 (%d genes)", nrow(ag), sum(ag$padj < 0.05),
                  uniqueN(ag$gene[ag$padj < 0.05])))
}

# --- figures ----------------------------------------------------------------------------------------
chrs <- sort(unique(wn$CHROM)); wn[, CHROM := factor(CHROM, chrs)]
wl <- melt(wn[n_snps >= 10], id.vars = c("CHROM", "wstart", "n_snps"), measure.vars = paste0("fst_", names(pairs)),
           variable.name = "pair", value.name = "fst")
pkr <- pk[, .(CHROM = factor(chr, chrs), xmin = under_start / 1e6, xmax = under_end / 1e6, peak, lineage)]
p <- ggplot(wl, aes(wstart / 1e6, fst)) + theme_classic(base_size = 7) +
  geom_rect(data = pkr, aes(xmin = xmin - 0.3, xmax = xmax + 0.3, ymin = -Inf, ymax = Inf, fill = lineage),
            inherit.aes = FALSE, alpha = 0.35) +
  geom_point(size = 0.3, colour = "grey30") + facet_grid(pair ~ CHROM, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c(Australia = pop_cols[["WA"]], "North America" = pop_cols[["NC"]])) +
  labs(x = "Position (Mb)", y = sprintf("Hudson Fst (%g kb windows, >= 10 SNPs)", win / 1e3), fill = "D14 peak",
       title = "RNAseq SNPs (Pespeni & Moczek 2021): differentiation along the genome") +
  theme(legend.position = "top", panel.spacing.x = unit(0.5, "mm"))
ggsave(file.path(D_r, "rna_fst_genome.png"), p, width = 10, height = 5, dpi = 200, bg = "white")

rl <- rbind(rv[, .(cmp = "Australia - North America", rna = dp_WA_NC, rad = rad_AusW - rad_USAe)],
            rv[, .(cmp = "Australia - Italy", rna = dp_WA_IT, rad = rad_AusW - rad_IT)])
p <- ggplot(rl, aes(rad, rna)) + theme_classic(base_size = 8) + geom_abline(linetype = 2, colour = "grey60") +
  geom_point(size = 0.6, alpha = 0.4) + facet_wrap(~ cmp) +
  labs(x = "delta p, RAD (Australia_West, USA_east, Italy demes)", y = "delta p, RNAseq (WA, NC, IT)",
       title = sprintf("SNPs genotyped in both datasets (n = %d)", nrow(rv)))
ggsave(file.path(D_r, "rad_vs_rna.png"), p, width = 7, height = 3.6, dpi = 200, bg = "white")

pl <- melt(ps, id.vars = c("peak", "POS", "impact"), measure.vars = c("dp_WA_NC", "dp_WA_IT"), variable.name = "pair",
           value.name = "dp")
pl[, impact := factor(impact, c("HIGH", "MODERATE", "LOW", "MODIFIER"))]
p <- ggplot(pl, aes(POS / 1e6, dp, colour = impact)) + theme_classic(base_size = 7) +
  geom_hline(yintercept = 0, colour = "grey70") + geom_point(size = 1) +
  facet_grid(pair ~ peak, scales = "free_x") +
  scale_colour_manual(values = c(HIGH = "#B2182B", MODERATE = "#EF8A62", LOW = "#67A9CF", MODIFIER = "grey60")) +
  labs(x = "Position (Mb)", y = "delta p (RNAseq)", colour = "snpEff impact",
       title = "Transcribed SNPs in the genes under the 9 curated C2 peaks") + theme(legend.position = "top")
ggsave(file.path(D_r, "peaks_snps.png"), p, width = 12, height = 4.5, dpi = 200, bg = "white")
message("rnaseq_variants.R completed successfully")
