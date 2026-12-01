# branch_peak_tables.R  Tables of the country-level ZCA peaks (A1.., N1..; branch_ids.R) for the manuscript.
#   Supplementary: every gene model overlapping each peak window (curated window or core; extra windows such as A4b),
#     annotated or not: gene, coordinates, distance to the window, descriptions, literature family, whether it holds a
#     RAD SNP above the genomic 99.9 % of the country's ZCA, and its RNA-seq ZCA support (rna_zca.R; focal WA / NC).
#   Main (draft, to be trimmed by hand): one row per peak: window, support tier, local score, number of top SNPs, genes
#     with a literature family, and genes with RNA-seq SNPs at p < 0.001.
# Inputs:  files/c2only/{c2_peaks, c2_peak_curation, zoom_extra}.tsv ; files/{baypass_snps_zca.tsv.gz, rna_zca_peak_genes.tsv} ;
#          scans/shared_files/genes/genes.tsv ; go.rds ; candidates_curation literature_gene_list.tsv
# Outputs: files/branch_peaks_table_main.tsv ; files/branch_peaks_table_supp.tsv
# Run from the repo root: Rscript 05_selection/scans/baypass/pop_branches_demes10/scripts/branch_peak_tables.R

suppressPackageStartupMessages(library(data.table))
B <- "05_selection/scans/baypass/pop_branches_demes10/files"; F <- file.path(B, "c2only")
pk <- fread(file.path(F, "c2_peaks.tsv"), colClasses = c(chr = "character"))[lineage %in% c("zca_aus", "zca_usa") & criterion == "local score"]
cu <- fread(file.path(F, "c2_peak_curation.tsv"), encoding = "UTF-8")
w <- pk[, .(lineage, auto = peak, pid = cu$peak[match(peak, cu$auto_id)], chr, start = cu$under_start[match(peak, cu$auto_id)],
            end = cu$under_end[match(peak, cu$auto_id)], tier = fifelse(sig99, "99 %", "95 %"), local_score = round(local_score, 2))]
ze <- file.path(F, "zoom_extra.tsv")
if (file.exists(ze)) { x <- fread(ze, colClasses = c(chr = "character"), encoding = "UTF-8")
  w <- rbind(w, x[, .(lineage, auto = NA_character_, pid = peak, chr, start, end, tier = sub(" %", " %", tier), local_score = NA_real_)]) }
w[, country := fifelse(lineage == "zca_aus", "Australia", "North America")]

genes <- fread("05_selection/scans/shared_files/genes/genes.tsv", colClasses = c(chr = "character"))
bh <- readRDS("00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds")$best_hits
genes[, `:=`(desc = bh$OT2_description[match(id, bh$id)], alt = bh$ecdy_description[match(id, bh$id)])]
lit <- fread("05_selection/candidates_curation/files/literature_gene_list.tsv")
te <- "transpos|Transpos|^putative nuclease|Harbinger|reverse transcriptase|Pol polyprotein|gag|integrase|RNA-directed DNA polymerase"
genes[, fam := sapply(paste(desc, alt), function(x) { if (grepl(te, x)) return("")
  paste(lit$family[vapply(lit$match_regex, function(r) grepl(r, x, ignore.case = TRUE, perl = TRUE), logical(1))], collapse = "; ") })]
bp <- fread(file.path(B, "baypass_snps_zca.tsv.gz"), select = c("CHROM", "POS", "pod999_C2_zca_aus", "pod999_C2_zca_usa"))
rna <- fread(file.path(B, "rna_zca_peak_genes.tsv"))

sup <- rbindlist(lapply(seq_len(nrow(w)), function(i) { p <- w[i]
  g <- genes[chr == p$chr & end >= p$start & start <= p$end]; if (!nrow(g)) return(NULL)
  top <- bp[CHROM == p$chr & POS >= p$start & POS <= p$end & get(paste0("pod999_C2_", p$lineage)) %in% TRUE]$POS
  r <- rna[gene %in% g$id & peak %in% c(p$auto, cu$auto_id[match(sub("b$", "", p$pid), cu$peak)])]
  g[, .(id = p$pid, country = p$country, chr, window = sprintf("%.3f-%.3f", p$start / 1e6, p$end / 1e6), gene = id, start, end,
        description = fifelse(is.na(desc), "", desc), ecdysozoa_hit = fifelse(is.na(alt), "", alt), literature_family = fam,
        n_top_rad_snps = sapply(seq_len(.N), function(j) sum(top >= start[j] & top <= end[j])),
        rna_snps = r$n_rna_snps[match(id, r$gene)], rna_snps_p001 = r$n_strong[match(id, r$gene)], rna_min_p = signif(r$min_p_focal[match(id, r$gene)], 3))] }))
fwrite(sup, file.path(B, "branch_peaks_table_supp.tsv"), sep = "\t")

ord <- w[order(country, as.integer(gsub("\\D", "", pid)), pid)]$pid
main <- w[, .(id = pid, country, region = sprintf("%s:%.2f-%.2f Mb", chr, start / 1e6, end / 1e6), tier, local_score)]
main[, `:=`(n_genes = sapply(id, function(i) uniqueN(sup[id == i]$gene)),
            n_top_rad_snps = sapply(id, function(i) { p <- w[pid == i]; nrow(bp[CHROM == p$chr & POS >= p$start & POS <= p$end & get(paste0("pod999_C2_", p$lineage)) %in% TRUE]) }),
            literature_genes = sapply(id, function(i) { s <- unique(sup[id == i & literature_family != "", .(gene, description)])
              paste(sprintf("%s (%s)", sub(" isoform X\\d+$", "", s$description), sub("\\.t\\d+$", "", s$gene)), collapse = "; ") }),
            rna_supported_genes = sapply(id, function(i) { s <- unique(sup[id == i & rna_snps_p001 > 0, .(gene, description)])
              paste(sprintf("%s%s", sub("\\.t\\d+$", "", s$gene), fifelse(s$description == "", "", paste0(" (", sub(" isoform X\\d+$", "", s$description), ")"))), collapse = "; ") }))]
main <- main[match(ord, id)]
fwrite(main, file.path(B, "branch_peaks_table_main.tsv"), sep = "\t")
print(main[, .(id, region, tier, local_score, n_genes, n_top_rad_snps, literature_genes = substr(literature_genes, 1, 70))])
message(sprintf("supplementary: %d gene models in %d windows", nrow(sup), nrow(w)))
message("branch_peak_tables.R completed successfully")
