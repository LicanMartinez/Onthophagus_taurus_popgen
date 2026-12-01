# literature_gene_list.R  Literature list of gene families relevant to the O. taurus invasions (D13, kept for D14).
# One row per family: the regex matched against the gene-model annotation (OT2 / ecdysozoan best hit), the trait or
# ecological challenge the literature ties it to (any insect evidence counts), and the source (Zotero key, or
# [CITE: ...] placeholder resolved in notes/refs_to_add.md). Written before inspecting the D14 genes; it flags genes
# for interpretation and never selects peaks.
# Read by: scans/baypass/shared_scripts/{c2_peaks.R, c2_panel.R}, scripts/d14_peak_genes.R
# Outputs: files/literature_gene_list.tsv
# Run from the repo root: Rscript 05_selection/candidates_curation/scripts/literature_gene_list.R

suppressPackageStartupMessages(library(dplyr))
L <- tribble(
 ~family, ~match_regex, ~trait, ~source,
 # --- Onthophagus / horned-beetle literature (wiki + Zotero) ---
 "JH acid O-methyltransferase (JHAMT)", "juvenile hormone acid O-methyltransferase", "horn threshold; JH synthesis; ovarian maturation", "davidsonGenomeEvolutionDivergence2024;emlenHormonalControlMale2001;[CITE: Shinoda & Itoyama 2003]",
 "JH esterase / carboxylesterase", "esterase B1|juvenile hormone esterase", "JH degradation (family expanded in onthophagines)", "davidsonGenomeEvolutionDivergence2024;kamitaJuvenileHormoneEsterase2010",
 "doublesex", "doublesex", "sex- and nutrition-dependent horn growth", "kijimotoDiversificationDoublesexFunction2012;casasaDevelopmentalRegulationEvolution2017",
 "insulin signalling (InR, Foxo)", "insulin receptor|forkhead box protein O|\\bFoxo", "nutrition-sensitive horn growth", "casasaInsulinSignallingsRole2018",
 "Hedgehog pathway (hh, smo, ptc)", "hedgehog|smoothened|protein patched", "horn threshold pathway", "casasaDevelopmentalRegulationEvolution2017",
 "serotonin (TPH, 5-HTR)", "tryptophan 5-hydroxylase|5-hydroxytryptamine receptor", "horn threshold pathway", "casasaDevelopmentalRegulationEvolution2017",
 "TOR pathway (TORC1 regulators: GATOR2, KICSTOR)", "GATOR complex|KICSTOR|target of rapamycin|\\bRaptor", "nutrient-dependent growth; TOR orthogroup gains in O. taurus", "davidsonGenomeEvolutionDivergence2024",
 "homeobox / Hox genes", "homeobox|\\bHox", "development/patterning (horns, legs); positive selection on homeobox genes in dung beetles", "davidsonGenomeEvolutionDivergence2024;moczekDifferentialRecruitmentLimb2009",
 "groucho (developmental co-repressor)", "groucho", "development/patterning (Hairy/Engrailed/Notch targets)", "[CITE: Paroush et al. 1994]",
 "lipase", "lipase", "lipid metabolism / digestion (lipase family expanded in onthophagines)", "davidsonGenomeEvolutionDivergence2024;[CITE: Terra & Ferreira 1994]",
 "odorant receptors", "odorant receptor", "olfaction / dung finding (OR family expanded in onthophagines)", "davidsonGenomeEvolutionDivergence2024",
 "chitin biosynthesis / chitin-binding", "chitin|peritrophin|chondroitin proteoglycan 2|mucin-2", "cuticle, peritrophic matrix; chitin biosynthesis DE between invasive ranges", "pespeniSignalsSelectionBottlenecks2021;[CITE: Hegedus et al. 2009]",
 "trehalose transporter", "trehalose transporter", "carbohydrate transport (expanded in onthophagines)", "davidsonGenomeEvolutionDivergence2024",
 # --- general insect literature (online) ---
 "digestive serine proteases (trypsin, chymotrypsin)", "trypsin|chymotrypsin", "dung feeding / protein digestion", "[CITE: Terra & Ferreira 1994]",
 "digestive cysteine proteases (cathepsin L)", "cathepsin L", "protein digestion in beetles", "[CITE: Terra & Ferreira 1994]",
 "aminopeptidase N", "aminopeptidase N", "midgut digestion", "[CITE: Terra & Ferreira 1994]",
 "clock genes (timeless, period, clock, CK2)", "timeless|\\bperiod\\b|circadian locomoter|casein kinase II subunit alpha", "seasonal timing / diapause", "[CITE: Saunders 2020];[CITE: Lin et al. 2002]",
 "acyl-CoA desaturases", "desaturase", "cold tolerance / seasonal membrane remodelling", "[CITE: Min et al. 2017]",
 "heat-shock proteins (Hsp70/90, sHSP, Grp94)", "heat shock protein|endoplasmin|hsp70|hsc70", "thermal stress and diapause", "kingInsectHeatShock2015",
 "vasa (germline)", "\\bvasa\\b", "germline / ovary development", "[CITE: Hay et al. 1988]",
 "scribble / lap4 (polarity-growth)", "protein lap4|scribble", "imaginal disc growth control", "[CITE: Bilder et al. 2000]"
)
write.table(L, "05_selection/candidates_curation/files/literature_gene_list.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
message(nrow(L), " literature families; literature_gene_list.R completed successfully")
