# rad_snps_in_candidates.R  RAD SNPs (our own ddRAD calls) that fall inside the RAD ZCA literature-family candidate genes,
# with their position in the gene model (CDS / exon-UTR / intron), ALT allele frequency in each of the demes10 demes, and the ZCA
# statistics of the focal invader (aus for A* peaks, usa for N* peaks). Independent of the RNA-seq SNPs; a RAD SNP that is also
# an RNA SNP (same position) gets the RNA REF/ALT, effect and IT/NC/WA frequencies alongside, for a cross-check.
# Gene windows: gene body only ("in_gene") plus +-5 kb flanks ("flank"), from genes.tsv.
# chr8 (X): females from all_sites_ac.tsv (diploid) plus haploid males from x_hap_ac.tsv, summed.
# Inputs:  ../files/{branch_peaks_table_main.tsv, baypass_snps_zca.tsv.gz} ; genes.tsv ; Otau3.gtf ;
#          allele_counts_demes9b/<deme>/{all_sites_ac,x_hap_ac}.tsv (CHROM POS AC AN; AC = ALT) ; populations_mac1_R95_all192/populations.snps.vcf (REF/ALT) ;
#          RNA_candidatesOnly/files/candidate_snps.tsv
# Outputs: RNA_candidatesOnly/files/rad_candidate_snps.tsv
# Run from the repo root: Rscript 05_selection/scans/baypass/pop_branches_demes10/RNA_candidatesOnly/scripts/rad_snps_in_candidates.R

suppressPackageStartupMessages(library(data.table))
B <- "05_selection/scans/baypass/pop_branches_demes10"; O <- file.path(B, "RNA_candidatesOnly"); flank <- 5000
AC <- "00_shared_preProcessingAndAnalysis/03_furtherProcessing/allele_counts_demes9b"   # holds every demes10 deme (Italy_A / Italy_B and the 3 + 3 invasive demes)
demes <- c("Spain", "France", "Italy_A", "Italy_B", "Australia_West", "Australia_East", "Australia_Canberra", "USA_Florida", "USA_east", "USA_midWest")

pk <- fread(file.path(B, "files/branch_peaks_table_main.tsv"), encoding = "UTF-8")[literature_genes != ""]
cand <- pk[, { x <- strsplit(literature_genes, "; ", fixed = TRUE)[[1]]
  .(gene = paste0(sub(".*\\((jg[0-9]+)\\)$", "\\1", x), ".t1"), lit_name = sub(" \\(jg[0-9]+\\)$", "", x)) }, by = id]
setnames(cand, "id", "peak"); cand[, focal := fifelse(startsWith(peak, "A"), "aus", "usa")]
genes <- fread("05_selection/scans/shared_files/genes/genes.tsv", colClasses = c(chr = "character", id = "character"))
cand <- merge(cand, genes[, .(gene = id, chr, gstart = start, gend = end)], by = "gene", sort = FALSE)

# --- RAD sites (allele counts per deme) ---------------------------------------------------------------------------------
rd <- function(f) if (file.exists(f)) fread(f, col.names = c("chr", "pos", "AC", "AN")) else data.table(chr = character(), pos = integer(), AC = integer(), AN = integer())
ac <- rbindlist(lapply(demes, function(d) {
  x <- rbind(rd(file.path(AC, d, "all_sites_ac.tsv")), rd(file.path(AC, d, "x_hap_ac.tsv")))
  x[, .(AC = sum(AC), AN = sum(AN)), by = .(chr, pos)][, deme := d] }))
hits <- rbindlist(lapply(seq_len(nrow(cand)), function(i) { q <- cand[i]
  s <- unique(ac[chr == q$chr & pos >= q$gstart - flank & pos <= q$gend + flank, .(chr, pos)]); if (!nrow(s)) return(NULL)
  s[, `:=`(peak = q$peak, gene = q$gene, lit_name = q$lit_name, focal = q$focal,
           where = fifelse(pos >= q$gstart & pos <= q$gend, "in_gene", "flank"))] }))
message(nrow(hits[where == "in_gene"]), " RAD SNPs inside ", uniqueN(hits[where == "in_gene"]$gene), " of ", nrow(cand), " candidate genes; ",
        nrow(hits[where == "flank"]), " in +-", flank / 1000, " kb flanks")

# --- position in the gene model --------------------------------------------------------------------------------------
gl <- readLines("00_shared_preProcessingAndAnalysis/01_data/genome_annotation/Otau3.gtf")
gl <- gl[!startsWith(gl, "#") & grepl("\t(exon|CDS)\t", gl) & grepl(paste(cand$gene, collapse = "|"), gl)]
gtf <- fread(text = gl, sep = "\t", header = FALSE, quote = "", col.names = c("chr", "src", "type", "start", "end", "score", "strand", "frame", "attr"))
gtf[, tx := sub('.*transcript_id "([^"]+)".*', "\\1", attr)]
hits[, region := mapply(function(g, c, p, w) { if (w == "flank") return("flank"); m <- gtf[tx == g & chr == c & start <= p & end >= p]
  if (any(m$type == "CDS")) "CDS" else if (nrow(m)) "exon (UTR)" else "intron" }, gene, chr, pos, where)]

# --- REF/ALT from the RAD VCF (first five columns only) ----------------------------------------------------------------
vcf <- fread(cmd = "grep -v '^##' 00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_all192/populations.snps.vcf | cut -f1,2,4,5",
             col.names = c("chr", "pos", "rad_ref", "rad_alt"))
hits <- merge(hits, vcf, by = c("chr", "pos"), all.x = TRUE)

# --- per-deme ALT frequency ------------------------------------------------------------------------------------------
w <- dcast(ac[unique(hits[, .(chr, pos)]), on = .(chr, pos), nomatch = 0L][, .(chr, pos, deme, f = round(AC / AN, 3), n = AN)],
           chr + pos ~ deme, value.var = c("f", "n"))
hits <- merge(hits, unique(w), by = c("chr", "pos"), all.x = TRUE)
setcolorder(hits, c(setdiff(names(hits), c(paste0("f_", demes), paste0("n_", demes))), paste0("f_", demes), paste0("n_", demes)))

# --- ZCA statistics of the focal invader -----------------------------------------------------------------------------
z <- fread(file.path(B, "files/baypass_snps_zca.tsv.gz"), select = c("CHROM", "POS", "C2_aus_vs_italy", "pemp_C2_aus_vs_italy",
  "C2_usa_vs_aus", "pemp_C2_usa_vs_aus", "C2_zca_aus", "podnull_p_zca_aus", "C2_zca_usa", "podnull_p_zca_usa"))
hits <- merge(hits, z, by.x = c("chr", "pos"), by.y = c("CHROM", "POS"), all.x = TRUE)
hits[, `:=`(C2_src = fifelse(focal == "aus", C2_aus_vs_italy, C2_usa_vs_aus), pemp_C2_src = fifelse(focal == "aus", pemp_C2_aus_vs_italy, pemp_C2_usa_vs_aus),
            C2_zca = fifelse(focal == "aus", C2_zca_aus, C2_zca_usa), p_zca = fifelse(focal == "aus", podnull_p_zca_aus, podnull_p_zca_usa))]
hits[, c("C2_aus_vs_italy", "pemp_C2_aus_vs_italy", "C2_usa_vs_aus", "pemp_C2_usa_vs_aus", "C2_zca_aus", "podnull_p_zca_aus", "C2_zca_usa", "podnull_p_zca_usa") := NULL]

# --- overlap with the RNA-seq SNPs -----------------------------------------------------------------------------------
rna <- unique(fread(file.path(O, "files/candidate_snps.tsv"))[, .(chr, pos, rna_ref = ref, rna_alt = alt, rna_class = class, rna_hgvs_p = hgvs_p, p_IT, p_NC, p_WA)])
hits <- merge(hits, rna, by = c("chr", "pos"), all.x = TRUE)
setorder(hits, peak, gene, pos)
fwrite(hits, file.path(O, "files/rad_candidate_snps.tsv"), sep = "\t")
print(hits[where == "in_gene", .(peak, gene, lit_name, chr, pos, region, rad_ref, rad_alt, f_Italy_A, f_Italy_B, f_Australia_West, f_USA_Florida, p_zca, rna = !is.na(rna_alt))])
print(cand[, .(peak, gene, lit_name, kb = round((gend - gstart) / 1000, 1), n_in = hits[where == "in_gene"][, .N, by = gene][match(cand$gene, gene), N])])
