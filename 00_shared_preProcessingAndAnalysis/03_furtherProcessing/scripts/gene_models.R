# gene_models.R  Gene models + BLAST best-hits + GO-term annotation join
# Inputs:  data/Otau3.gtf (Davidson & Moczek 2024 models)
#          data/Otau_best_hits.txt
#          00_shared_preProcessingAndAnalysis/01_data/genome_annotation/GO_terms/idmapping_2024_08_14.tsv
#          00_shared_preProcessingAndAnalysis/01_data/natural_selected_regions/selected_regions_branchs.txt
# Outputs: data/uniref_uniques.txt  (side-effect: UniRef ids for GO download)
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/gene_models/go.rds
#            (models, models_GOs, best_hits, go_annotations, custom_annotations)

source("project_tools/config.R")

for (f in c(path_gtf, path_best_hits, path_go_idmapping, path_selected_regions)) {
  if (!file.exists(f)) stop("Missing input: ", f)
}

selected_regions <- read.table(path_selected_regions, header = TRUE, sep = "\t")

# gene models annotated by Davidson & Moczek 2024
models <-
  rtracklayer::import(path_gtf) %>%
  as.data.frame() %>%
  dplyr::filter(type == "transcript") %>%
  dplyr::select(chr = seqnames, start, end, id = transcript_id)

# Best_hits to RefSeq Ecdysozoan protein DB / NCBI O. taurus v.2 models
best_hits <-
  read.table(path_best_hits, fill = TRUE, sep = "\t", header = TRUE) %>%
  dplyr::filter(!is.na(ecdy_ID), ecdy_pident >= 0.7) %>%
  dplyr::select(id = Otau_ID, Pident = OT2_pident, uniref = ecdy_ID,
                ecdy_description, OT2_description)

best_hits %>%
  dplyr::select(uniref) %>%
  unique() %>%
  write.table(row.names = FALSE, col.names = FALSE, quote = FALSE, file = path_uniref_uniques)
message("Saved: ", path_uniref_uniques)

# UniRef -> GO terms (UniProt id-mapping export)
GO_terms <-
  read.table(path_go_idmapping, sep = "\t", fill = TRUE, header = TRUE) %>%
  dplyr::select(uniref = From, uniref_name = Protein.names,
                GO_BioProcess = `Gene.Ontology..biological.process.`,
                GO_CellComp = `Gene.Ontology..cellular.component.`,
                GO_MolFunc = `Gene.Ontology..molecular.function.`,
                GO_ids = Gene.Ontology.IDs) %>%
  unique()

models_GOs <-
  models %>%
  dplyr::left_join(best_hits) %>%
  dplyr::left_join(GO_terms) %>%
  dplyr::filter(nchar(GO_ids) != max(nchar(GO_ids), na.rm = TRUE))

go_annotations <-
  models_GOs %>%
  dplyr::select(id, GO_ids) %>%
  dplyr::mutate(GO_ids = strsplit(GO_ids, ";\\s*")) %>%
  tidyr::unnest(GO_ids) %>%
  dplyr::filter(GO_ids != "")

custom_annotations <- data.frame(gene = go_annotations$id, go_id = go_annotations$GO_ids)

out <- file.path(dir_gene_models, "go.rds")
saveRDS(list(models = models, models_GOs = models_GOs, best_hits = best_hits,
             go_annotations = go_annotations, custom_annotations = custom_annotations), out)
message("Saved: ", out)
message("gene_models.R completed successfully")
