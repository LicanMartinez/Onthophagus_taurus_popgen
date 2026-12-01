# abc_design.R  Build the inputs for the 4 nested demographic rounds
# Revision items G2.3 (DIYABC-RF model choice) / G2.4 (fastsimcoal2 parameter
# estimation), Molecular Ecology resubmission. See admin_docs/PLAN.md WP3.
#
# WHAT THIS MODULE DOES
#   1. Cuts the full 192-individual DIYABC SNP file into one per-stage subset,
#      relabelling populations to the 1..k integer codes each stage's header
#      expects, and dropping loci that are monomorphic (or below MAF) *within*
#      that subset -- DIYABC would otherwise simulate loci that carry no
#      information and the summary statistics would be diluted.
#   2. Writes design.json: the priors, the per-stage population map, sample
#      sizes and locus counts.
#   3. Calls 06_simulations/abc/scripts/abc_build.py to materialise the round-1 headers plus
#      the fastsimcoal2 .tpl/.est pairs. Rounds 2-4 are built ON THE CLUSTER by
#      the same Python module, because each is conditioned on the winner of the
#      previous round (see 06_simulations/abc/scripts/ccad/abc_diyabc.sh).
#
# Inputs:  00_shared_preProcessingAndAnalysis/02_populations/populations_maf1_R100_all192/populations.snps.DIYABC.snp
#          config: points_subr (KML metapopulations), params$abc_*
# Outputs: 06_simulations/abc/files/snp/<stage>.snp
#          06_simulations/abc/files/design.json
#          06_simulations/abc/files/R1/{header.txt,headerRF.txt,stage_meta.json}
#          06_simulations/abc/files/fsc2/R1_s*.{tpl,est}
#          06_simulations/abc/files/abc_stages.csv   (manifest)

source("project_tools/config.R")

in_snp <- file.path(dir_pop_maf01_R1, "populations.snps.DIYABC.snp")
if (!file.exists(in_snp))
  stop("Missing input: ", in_snp,
       "\nRun first: the Stacks `populations` export documented in ",
       "00_shared_preProcessingAndAnalysis/02_populations/scripts/populations.sh")

dir_snp <- file.path(dir_abc, "snp")
dir.create(dir_snp, recursive = TRUE, showWarnings = FALSE)

# --- Read the DIYABC SNP matrix ---------------------------------------------
# Line 1 = free-text title carrying <MAF=..> <NM=..>; line 2 = IND/SEX/POP plus
# one "A" (autosomal) per locus; lines 3+ = one individual each, genotypes
# coded 0/1/2 as allele counts.
raw   <- readLines(in_snp)
title <- raw[1]
hdr   <- strsplit(raw[2], "\t")[[1]]
tab   <- do.call(rbind, strsplit(raw[-(1:2)], "\t"))
ids   <- tab[, 1]
geno  <- matrix(as.integer(tab[, -(1:3)]), nrow = nrow(tab))
rownames(geno) <- ids
message("Read ", nrow(geno), " individuals x ", ncol(geno), " loci from ", in_snp)

stopifnot(nrow(geno) == 192, !anyNA(geno))

# --- Population labellings ---------------------------------------------------
# Country level (rounds 1-3) and KML metapopulation level (round 4). The
# metapopulation assignment is the one config already builds from the polygons,
# with the two hand-patched sites (Florida, Canberra) that have no polygon.
country <- setNames(points_subr$Country[match(ids, points_subr$id)], ids)
metapop <- setNames(points_subr$Name[match(ids, points_subr$id)],    ids)
if (anyNA(country) || anyNA(metapop))
  stop("Samples with no metapopulation assignment: ",
       paste(ids[is.na(country) | is.na(metapop)], collapse = ", "))

# --- Stage definitions -------------------------------------------------------
# `groups` is an ORDERED named list: name of the DIYABC population index i ->
# the label(s) in `country`/`metapop` that make it up. Ghost populations are
# not listed here: they exist only in the header, never in the data.
#
# ROUND 1b IS RETIRED (2026-08-20). It asked which Ne history the native range
# followed, and job 406631 answered with an out-of-bag error of 0.49 -- the
# forest could not tell its four scenarios apart at all, so the "winner" carried
# no information. That is not a prior problem and no reparameterisation fixes
# it: model CHOICE is the wrong instrument for a continuous question about how
# Ne changed. fastsimcoal2 (module 22) estimates it as a parameter instead.
# `build_R1b` is kept in abc_build.py as the record of what was tried; it is
# simply never invoked, and R2 now conditions directly on R1's winner (which is
# what NEEDS_WINNER already said it did).
stages <- list(
  R1 = list(level = "country", label = "native-range topology",
             groups = list(Spain = "Spain", France = "France", Italy = "Italy")),
  R2  = list(level = "country", label = "source of the Australian invasion",
             groups = list(Spain = "Spain", France = "France", Italy = "Italy",
                           Australia = "Australia")),
  R3  = list(level = "country", label = "source of the North American invasion",
             groups = list(Spain = "Spain", France = "France", Italy = "Italy",
                           Australia = "Australia", USA = "USA")),
  # R4w/R4e/R4c replace the retired R4a (2026-09-07, see notes_wp3_abc_state.md
  # section 6.6.6): one sub-round per Australian deme, asking where THAT
  # deme's founders came from (Italy / Spain / ghost / mixtures / translocation
  # from one of the other two demes), rather than R4a's old question of
  # relationships PURELY among the three demes with no external source. All
  # three share the identical population set and order -- Italy=1 Spain=2
  # West=3 East=4 Canberra=5 -- so build_R4 in abc_build.py can hardcode those
  # indices regardless of which deme a given sub-round is about.
  R4w = list(level = "metapop", label = "source of Australia_West",
             groups = list(Italy = c("Italy_North", "Italy_South"),
                           Spain = "Spain",
                           Australia_West = "Australia_West",
                           Australia_East = "Australia_East",
                           Australia_Canberra = "Australia_Canberra")),
  R4e = list(level = "metapop", label = "source of Australia_East",
             groups = list(Italy = c("Italy_North", "Italy_South"),
                           Spain = "Spain",
                           Australia_West = "Australia_West",
                           Australia_East = "Australia_East",
                           Australia_Canberra = "Australia_Canberra")),
  R4c = list(level = "metapop", label = "source of Australia_Canberra",
             groups = list(Italy = c("Italy_North", "Italy_South"),
                           Spain = "Spain",
                           Australia_West = "Australia_West",
                           Australia_East = "Australia_East",
                           Australia_Canberra = "Australia_Canberra")),
  # R4j (2026-09-14) -- SUPERSEDIDA POR R4.1 (2026-09-15), se conserva como
  # registro y porque su tabla de referencia (320.036 registros, job 298999)
  # sigue siendo util para leer las sub-rondas condicionales. Fue el primer
  # modelo CONJUNTO de las tres demes: R4w/R4e/R4c contestaron por UNA deme
  # congelando las otras dos como "fundadas desde Italia", supuesto que las
  # otras dos sub-rondas falsifican. Orden de `groups` => Italia=1 West=2
  # East=3 Canberra=4. OJO: el comentario anterior describia un diseno v1
  # enraizado en un ghost hermano de Italia que se cancelo (job 298975) y nunca
  # corrio; lo que corrio son 16 topologias con raiz en Italia, sin ghost.
  # Su problema: sacar a Espana dejo a Italia sin ninguna estructura y el
  # ganador falla la compuerta de adecuacion al 29,7%, con HWm_1/HWv_1 (la
  # diversidad de Italia) entre los fallos. Ver R4.1 abajo.
  R4j = list(level = "metapop", label = "joint topology of the three Australian demes",
             groups = list(Italy = c("Italy_North", "Italy_South"),
                           Australia_West = "Australia_West",
                           Australia_East = "Australia_East",
                           Australia_Canberra = "Australia_Canberra")),
  # R4.1 (2026-09-15): la R4 canonica. Mismas 16 topologias que R4j -- el
  # espacio COMPLETO de arboles con raiz en Italia sobre las tres demes, por
  # Cayley -- pero sobre el set de poblaciones de R4w/R4e/R4c, o sea con Espana
  # de vuelta EN LOS DATOS. Espana no vuelve al menu: la fuente externa la
  # resolvio R2 (Italia sola, posterior 0,876, ghost votado 0,000) y aca entra
  # solo como hoja que se fusiona en Italia en `tm`, identica en las 16, sin
  # ningun contraste asociado. Es la unica configuracion donde la diversidad de
  # Italia ajusta (en R4w, HWm_1 p=0,44 y HWv_1 p=0,25, contra p=0,012 y
  # p=0,0000 en R4j); se verifico que ningun prior sobre Ne puede arreglarlo
  # (ver build_R41 en abc_build.py). Orden de `groups` => Italia=1 Espana=2
  # West=3 East=4 Canberra=5, identico a R4w/R4e/R4c, asi que `R4.1.snp` sale
  # igual a `R4w.snp`.
  #
  # R4.2 y R4.3 NO son stages: sin fuentes externas en el menu, cada sub-ronda
  # por deme es un subconjunto de estas 16 topologias, y se obtiene corriendo
  # `abcranger --groups` sobre esta misma tabla (ver abc_groups_R4.sh). Una
  # sola simulacion, leida varias veces.
  `R4.1` = list(level = "metapop", label = "joint Australian topology (canonical)",
             groups = list(Italy = c("Italy_North", "Italy_South"),
                           Spain = "Spain",
                           Australia_West = "Australia_West",
                           Australia_East = "Australia_East",
                           Australia_Canberra = "Australia_Canberra")),
  R4b = list(level = "metapop", label = "introductions within North America",
             groups = list(Italy = c("Italy_North", "Italy_South"),
                           USA_Florida = "USA_Florida",
                           USA_east = "USA_east",
                           USA_midWest = "USA_midWest")),
  # R5 asks what happened INSIDE North America, given R3's answer that it
  # descends from Australia: one introduction or two, and if one, at which end
  # did it land. The source is Australia AGGREGATED -- the same population R3
  # actually resolved. Asking "which Australian deme" (the old R5a) is
  # deliberately deferred: R4.1 left the within-Australia direction
  # unidentifiable (section 6.6.8), so that question would inherit an
  # unresolved background. Note this is `level = "metapop"` but rebuilds the
  # country-level Australia from its three demes, so population 1 here is
  # byte-identical in membership to R2/R3's Australia (38 individuals).
  R5  = list(level = "metapop", label = "internal structure of the North American invasion",
             groups = list(Australia = c("Australia_West", "Australia_East",
                                         "Australia_Canberra"),
                           USA_Florida = "USA_Florida",
                           USA_east = "USA_east",
                           USA_midWest = "USA_midWest"))
)

# --- Write one .snp per stage ------------------------------------------------
write_stage_snp <- function(stage_name, st) {
  lab  <- if (st$level == "country") country else metapop
  keep <- lapply(st$groups, function(g) which(lab %in% g))
  n_i  <- vapply(keep, length, 1L)
  if (any(n_i == 0)) stop("Stage ", stage_name, ": empty population(s): ",
                          paste(names(n_i)[n_i == 0], collapse = ", "))
  idx  <- unlist(keep, use.names = FALSE)
  pop  <- rep(seq_along(keep), n_i)

  g <- geno[idx, , drop = FALSE]
  # DIYABC drops a locus that carries no information in the analysed subset.
  # Apply the same MAF rule the full dataset was exported under, so the locus
  # count in the header is the count DIYABC will actually accept.
  p    <- colSums(g) / (2 * nrow(g))
  maf  <- pmin(p, 1 - p)
  poly <- which(maf >= params$abc_maf)
  g    <- g[, poly, drop = FALSE]

  out <- file.path(dir_snp, paste0(stage_name, ".snp"))
  con <- file(out, "wb")   # "wb" => LF endings; DIYABC chokes on CRLF
  writeLines(c(
    sprintf("%s <MAF=%s> <NM=1NF> ; %s", stage_name, params$abc_maf,
            paste(sprintf("%d: %s", seq_along(st$groups), names(st$groups)),
                  collapse = "; ")),
    paste(c("IND", "SEX", "POP", rep("A", ncol(g))), collapse = "\t"),
    paste(rownames(g), 9, pop,
          apply(g, 1, paste, collapse = "\t"), sep = "\t")
  ), con = con)
  close(con)

  message(sprintf("  %-4s %2d pops, %3d individuals (%s), %d loci -> %s",
                  stage_name, length(keep), nrow(g),
                  paste(n_i, collapse = "/"), ncol(g), basename(out)))
  list(snp_basename   = basename(out),
       level          = st$level,
       label          = st$label,
       populations    = names(st$groups),
       n_sampled      = length(keep),
       sample_sizes   = as.integer(n_i),
       # fsc2 counts GENE copies, DIYABC counts individuals
       sample_sizes_genes = as.integer(2 * n_i),
       n_loci         = ncol(g))
}

message("Writing per-stage SNP subsets:")
stage_meta <- lapply(names(stages), function(s) write_stage_snp(s, stages[[s]]))
names(stage_meta) <- names(stages)

# --- design.json -------------------------------------------------------------
design <- list(
  project    = "Onthophagus taurus - WP3 (G2.3/G2.4)",
  built      = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  mu         = params$sp2_mu,
  gen_time   = params$sp2_gen,
  maf        = params$abc_maf,
  priors     = params$abc_priors,
  stages     = stage_meta
)
json_out <- file.path(dir_abc, "design.json")
writeLines(jsonlite::toJSON(design, auto_unbox = TRUE, pretty = TRUE), json_out)
message("Saved: ", json_out)

# --- Manifest (light, versioned) --------------------------------------------
man <- do.call(rbind, lapply(names(stage_meta), function(s) {
  m <- stage_meta[[s]]
  data.frame(stage = s, question = m$label, level = m$level,
             populations = paste(m$populations, collapse = "/"),
             n_pops = m$n_sampled,
             n_individuals = sum(m$sample_sizes),
             sample_sizes = paste(m$sample_sizes, collapse = "/"),
             n_loci = m$n_loci, stringsAsFactors = FALSE)
}))
man_out <- file.path(dir_abc, "abc_stages.csv")
write.csv(man, man_out, row.names = FALSE)
message("Saved: ", man_out)

# --- Materialise round 1 (the only round not conditioned on a winner) --------
py <- Sys.which("python3"); if (!nzchar(py)) py <- Sys.which("python")
if (!nzchar(py)) {
  warning("python3 not on PATH: R1 header not built locally. ",
          "06_simulations/abc/scripts/ccad/abc_diyabc.sh will build it on the cluster.")
} else {
  st <- system2(py, c(shQuote("06_simulations/abc/scripts/abc_build.py"),
                      "--design", shQuote(json_out),
                      "--stage",  "R1",
                      "--outdir", shQuote(dir_abc)))
  if (st != 0) stop("abc_build.py failed for stage R1 (status ", st, ")")
}

saveRDS(design, file.path(dir_abc, "abc_design.rds"))
message("Saved: ", file.path(dir_abc, "abc_design.rds"))
message("abc_design.R completed successfully")
