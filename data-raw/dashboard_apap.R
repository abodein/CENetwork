# Dashboard v2 : cas d'étude acétaminophène (APAP) sur liver_1.8.
#
# Les trois méthodes (ORA, GSEA, diffusion) partent de la MÊME signature :
# Open TG-GATEs Human PHH, dose High, 24 h. ORA et seeds de diffusion : |log2FC| >= 1
# et FDR < 0.05. GSEA : liste classée complète (log2FC). Univers de termes commun :
# les termes GO et Reactome du réseau liver_1.8 (espace hépatotox curé), BH recalculé
# sur cet univers, comme dans final_benchmark/benchmark.R.
#
# Lancer depuis la racine du package :  Rscript data-raw/dashboard_apap.R

suppressMessages({
  pkgload::load_all(quiet = TRUE)
  library(dplyr)
  library(org.Hs.eg.db)
})

TOXICODB <- "/Users/antoine/Documents/Projects/LO_MOTIF_LIVER/toxicoDB_all_df_human.rda"
CMP <- "Acetaminophen"; DRUGBANK <- "DB00316"
LFC <- 1; FDR <- 0.05; N_PERMUT <- 100L; SEED <- 123L
OUT <- "results/dashboard_acetaminophen_1.8"

load("data/liver_1.8_network.rda")
load("data/liver_1.8_rwr_closest_dfr.rda")
load("data/se_to_severity.rda")
load(TOXICODB)                                        # -> toxicoDB_all_df

hh <- toxicoDB_all_df %>%
  filter(dataset_name == "Open TG-GATEs Human", cell_line == "Hepatocyte",
         dose == "High", time == 24) %>%
  dplyr::select(compound_name, gene_name, fold_change, fdr)   # fold_change EST un log2FC

universe_sym <- unique(na.omit(hh$gene_name))
sym2ent <- function(sym) suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db, keys = sym, keytype = "SYMBOL", columns = "ENTREZID")) %>%
  tidyr::drop_na(ENTREZID)
universe_ent <- unique(sym2ent(universe_sym)$ENTREZID)

cmp <- hh %>% filter(compound_name == CMP)
sig <- cmp %>% filter(abs(fold_change) >= LFC, fdr < FDR) %>% pull(gene_name) %>% unique()
ranked <- cmp %>% group_by(gene_name) %>%
  summarise(score = median(fold_change), .groups = "drop") %>%
  filter(!is.na(gene_name), is.finite(score)) %>% arrange(desc(score)) %>% tibble::deframe()
ranked_ent <- tibble::tibble(SYMBOL = names(ranked), score = ranked) %>%
  inner_join(sym2ent(names(ranked)), by = "SYMBOL") %>%
  group_by(ENTREZID) %>% summarise(score = median(score), .groups = "drop") %>%
  arrange(desc(score)) %>% tibble::deframe()

# Univers de termes = nœuds GO / pathway du réseau
va <- igraph::as_data_frame(liver_1.8_network, what = "vertices")
bg <- list(GO = va$name[va$type == "GO"], Reactome = va$name[va$type == "pathway"])

tidy <- function(r, method, ontology, score_col) {
  d <- as.data.frame(r)
  d <- d[d$ID %in% bg[[ontology]], , drop = FALSE]
  tibble::tibble(method = method, ontology = ontology, ID = d$ID,
                 Description = d$Description, pvalue = d$pvalue,
                 padj = p.adjust(d$pvalue, "BH"), score = d[[score_col]],
                 genes = if ("core_enrichment" %in% names(d)) d$core_enrichment else d$geneID)
}

message("ORA / GSEA...")
ora_go <- clusterProfiler::enrichGO(sig, universe = universe_sym, keyType = "SYMBOL",
  OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "none", pvalueCutoff = 1, qvalueCutoff = 1)
ora_re <- clusterProfiler::setReadable(ReactomePA::enrichPathway(
  unique(sym2ent(sig)$ENTREZID), universe = universe_ent, pAdjustMethod = "none",
  pvalueCutoff = 1, qvalueCutoff = 1), org.Hs.eg.db, "ENTREZID")
set.seed(SEED)
gsea_go <- clusterProfiler::gseGO(ranked, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
  ont = "BP", pvalueCutoff = 1, verbose = FALSE, seed = TRUE)
set.seed(SEED)
gsea_re <- clusterProfiler::setReadable(ReactomePA::gsePathway(ranked_ent,
  pvalueCutoff = 1, pAdjustMethod = "none", verbose = FALSE, seed = TRUE), org.Hs.eg.db, "ENTREZID")

# Fold enrichment recalculé à l'identique pour GO et Reactome (colonnes absentes selon les versions)
fe <-function(r) { d <- as.data.frame(r); g <- as.numeric(sub("/.*", "", d$GeneRatio)) /
  as.numeric(sub(".*/", "", d$GeneRatio)); b <- as.numeric(sub("/.*", "", d$BgRatio)) /
  as.numeric(sub(".*/", "", d$BgRatio)); r@result$FoldEnrichment <- g / b; r }

enrichment <- bind_rows(
  tidy(fe(ora_go), "ORA", "GO", "FoldEnrichment"),
  tidy(fe(ora_re), "ORA", "Reactome", "FoldEnrichment"),
  tidy(gsea_go, "GSEA", "GO", "NES"),
  tidy(gsea_re, "GSEA", "Reactome", "NES"))

message("Diffusion...")
sig_ens <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = sig,
  keytype = "SYMBOL", columns = "ENSEMBL"))$ENSEMBL
seeds <- intersect(sig_ens, liver_1.8_rwr_closest_dfr$SeedNode[liver_1.8_rwr_closest_dfr$type.seed == "gene"])

res_diffusion <- get_route(liver_1.8_network, liver_1.8_rwr_closest_dfr, seeds,
  target_type = c("drug/compound", "pathway", "GO", "side_effect"),
  mandatory_nodes = DRUGBANK, do_permutation = TRUE, n_permut = N_PERMUT, seed_permut = SEED)
dif <- compute_diffusion_enrichment(res_diffusion, target_types = c("GO", "pathway"),
                                    min_visit_count = 1L, padj_method = "BH")
enrichment <- bind_rows(enrichment, tibble::tibble(
  method = "Diffusion", ontology = ifelse(dif$type == "GO", "GO", "Reactome"),
  ID = dif$term, Description = dif$label, pvalue = dif$pvalue, padj = dif$padj,
  score = dif$z_score, genes = NA_character_))

res_report <- report(res_diffusion, complete_network = liver_1.8_network)

message(sprintf("%d gènes DE, %d seeds réseau ; termes padj<0.05 : %s", length(sig), length(seeds),
  paste(capture.output(print(table(enrichment$method[enrichment$padj < 0.05]))), collapse = " ")))

dir.create("results", showWarnings = FALSE)
saveRDS(list(res_report = res_report, res_diffusion = res_diffusion, enrichment = enrichment,
             signature = cmp, params = list(compound = CMP, drugbank = DRUGBANK, dose = "High",
             time = "24 h", lfc = LFC, fdr = FDR, n_permut = N_PERMUT, seed = SEED,
             network = "liver_1.8")), paste0(OUT, "_inputs.rds"))

produce_dashboard(res_diffusion, res_report, enrichment, cmp, liver_1.8_network, se_to_severity,
  params = list(compound = CMP, drugbank = DRUGBANK, dose = "High", time = "24 h", lfc = LFC,
                fdr = FDR, n_permut = N_PERMUT, seed = SEED, network = "liver_1.8"),
  output_filepath = paste0(OUT, ".html"))
