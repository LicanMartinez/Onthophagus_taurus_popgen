# import_snps.R  Import Stacks `populations` VCFs into snpR (heavy boundary)
# Inputs:  populations_output/{maf05_R95,maf01_R95,mac1_R95_USA,mac1_R95_Australia}/
#              populations.snps.vcf
#          config: import_snps() (attaches points_subr metadata + fixes CHROM)
# Outputs: 00_shared_preProcessingAndAnalysis/03_furtherProcessing/snpR_objects/snps_maf05.rds  (PCA, neutral)
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/snpR_objects/snps_maf01.rds  (summary stats, selection)
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/snpR_objects/snps_usa.rds    (intra-continental USA)
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/snpR_objects/snps_aus.rds    (intra-continental Australia)
# (External Stacks step: see 00_shared_preProcessingAndAnalysis/02_populations/scripts/populations.sh)

source("project_tools/config.R")

vcfs <- c(
  maf05 = file.path(dir_pop_maf05, "populations.snps.vcf"),
  maf01 = file.path(dir_pop_maf01, "populations.snps.vcf"),
  usa   = file.path(dir_pop_usa,   "populations.snps.vcf"),
  aus   = file.path(dir_pop_aus,   "populations.snps.vcf")
)
missing <- vcfs[!file.exists(vcfs)]
if (length(missing) > 0) {
  stop("Missing input VCF(s):\n  ", paste(missing, collapse = "\n  "),
       "\nRun first: bash 00_shared_preProcessingAndAnalysis/02_populations/scripts/populations.sh")
}

for (nm in names(vcfs)) {
  message("Importing ", nm, ": ", vcfs[[nm]])
  obj <- import_snps(vcfs[[nm]])
  out <- file.path(dir_snpr, paste0("snps_", nm, ".rds"))
  saveRDS(obj, out)
  message("Saved: ", out, "  (", nrow(obj@snp.meta), " SNPs, ",
          nrow(obj@sample.meta), " samples)")
}

message("import_snps.R completed successfully")
