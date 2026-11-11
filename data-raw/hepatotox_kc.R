# Pathways Reactome -> Key Characteristics des hépatotoxiques (Rusyn et al. 2021),
# mapping publié de Tsai et al. 2025 (Toxicol Sci, doi:10.1093/toxsci/kfaf036).
# Source : Liver_network_correction_papier_2/network_1.8/hepatotox_pathways.tsv
# (produit par network_1.8/10_kc_pathway_set.R).
f <- "/Users/antoine/Documents/Projects/Liver_network_correction_papier_2/network_1.8/hepatotox_pathways.tsv"
x <- read.delim(f, stringsAsFactors = FALSE)
hepatotox_kc <- tidyr::separate_rows(x[, c("pathway_id", "pathway_name", "kc")], kc, sep = ";")
hepatotox_kc <- unique(as.data.frame(hepatotox_kc))
save(hepatotox_kc, file = "data/hepatotox_kc.rda", compress = "xz")
