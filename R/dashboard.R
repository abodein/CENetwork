#' Interactive hypothesis dashboard (single HTML file)
#'
#' Writes a self-contained, offline HTML dashboard that puts three enrichment
#' lenses side by side for one compound signature: network diffusion
#' (\code{get_route()} + permutations), ORA and GSEA. Views are linked: a term
#' selected in the table is focused in the network, a Key Characteristic of
#' hepatotoxicants filters the term table, and any node can be traced back to
#' the closest signature seeds.
#'
#' @param res_diffusion \code{get_route.res} with permutations (\code{do_permutation = TRUE}).
#' @param res_report list returned by \code{report()}.
#' @param enrichment data.frame with one row per tested term and columns
#'   \code{method} ("ORA", "GSEA", "Diffusion"), \code{ontology} ("GO", "Reactome"),
#'   \code{ID}, \code{Description}, \code{padj}, \code{score} (fold enrichment,
#'   NES or z-score) and \code{genes} ("/"-separated symbols, may be NA).
#' @param signature data.frame of the compound signature with columns
#'   \code{gene_name} (SYMBOL), \code{fold_change} (log2) and \code{fdr}.
#' @param complete_network igraph used for the diffusion (for background counts).
#' @param se_to_severity data.frame mapping side effects to severity (\code{se}, \code{max_severity}).
#' @param params named list printed in the "Methods" view (compound, dose, ...).
#' @param output_filepath path of the HTML file to write.
#' @param padj_cut significance threshold for all methods. Default 0.05.
#'
#' @return Invisibly, the output path.
#' @export
produce_dashboard <- function(res_diffusion, res_report, enrichment, signature,
                              complete_network, se_to_severity, params,
                              output_filepath, padj_cut = 0.05) {
    stopifnot(is(res_diffusion, "get_route.res"), is(complete_network, "igraph"))
    stopifnot(all(c("method", "ontology", "ID", "Description", "padj", "score", "genes") %in% names(enrichment)))
    stopifnot(all(c("gene_name", "fold_change", "fdr") %in% names(signature)))

    hepatotox_kc <- NULL
    utils::data("hepatotox_kc", package = "hepatoflow", envir = environment())

    g  <- res_diffusion$network
    va <- igraph::as_data_frame(g, what = "vertices")
    flag <- function(col) if (col %in% names(va)) va[[col]] %in% TRUE else rep(FALSE, nrow(va))
    visits <- res_report$visite_autoraute
    btw <- igraph::betweenness(g)   # the dashboard divides it by degree (bridge score)
    nodes <- data.frame(
        id     = va$name,
        label  = ifelse(is.na(va$display_name) | va$display_name == "", va$name, va$display_name),
        type   = va$type,
        seed   = va$input_diffusion %in% TRUE,
        visits = visits$nb.visite[match(va$name, visits$name)],
        z      = unname(res_diffusion$z_scores[va$name]),
        btw    = round(unname(btw[va$name])),
        tox2014   = flag("gene_hepatox_Toxicology2014") | flag("protein_hepatox_Toxicology2014"),
        tox2020   = flag("gene_hepatox_ToxicologyInVitro2020") | flag("protein_hepatox_ToxicologyInVitro2020"),
        toxcustom = flag("custom_hepatox_custom_romain") | flag("protein_hepatox_custom_romain"),
        tf = flag("TF"), dili = va$vDILIConcern, link = va$link,
        stringsAsFactors = FALSE)
    edges <- igraph::as_data_frame(g, what = "edges")[, c("from", "to")]

    # Terms: one row per term significant in >= 1 method, all methods side by side
    e   <- enrichment[!is.na(enrichment$padj), ]
    ids <- unique(e$ID[e$padj < padj_cut])
    pick <- function(m, col) { s <- e[e$method == m, ]; s[[col]][match(ids, s$ID)] }
    terms <- data.frame(
        id = ids,
        name = vapply(ids, function(i) { d <- e$Description[e$ID == i & !is.na(e$Description)]; if (length(d)) d[1] else i }, ""),
        ontology = e$ontology[match(ids, e$ID)],
        ora_padj = pick("ORA", "padj"),  ora_score = pick("ORA", "score"),  ora_genes = pick("ORA", "genes"),
        gsea_padj = pick("GSEA", "padj"), gsea_score = pick("GSEA", "score"), gsea_genes = pick("GSEA", "genes"),
        dif_padj = pick("Diffusion", "padj"), dif_score = pick("Diffusion", "score"),
        in_network = ids %in% va$name,
        stringsAsFactors = FALSE)
    terms$kc <- lapply(terms$id, function(i) I(hepatotox_kc$kc[hepatotox_kc$pathway_id == i]))  # I(): stays a JSON array

    # Signature genes, flagged with the curated hepatotox lists of the network
    full_va <- igraph::as_data_frame(complete_network, what = "vertices")
    gene_va <- full_va[full_va$type == "gene", ]
    de <- signature[!is.na(signature$gene_name) & !is.na(signature$fdr), c("gene_name", "fold_change", "fdr")]
    de <- de[order(de$fdr), ]
    de <- de[!duplicated(de$gene_name), ]                 # one row per gene (best probe)
    gi <- match(de$gene_name, gene_va$SYMBOL)
    genes <- data.frame(
        symbol = de$gene_name, lfc = round(de$fold_change, 3), fdr = signif(de$fdr, 3),
        de = abs(de$fold_change) >= params$lfc & de$fdr < params$fdr,
        in_network = !is.na(gi),
        seed = gene_va$name[gi] %in% va$name[nodes$seed],
        tox2014 = gene_va$gene_hepatox_Toxicology2014[gi] %in% TRUE,
        tox2020 = gene_va$gene_hepatox_ToxicologyInVitro2020[gi] %in% TRUE,
        toxcustom = gene_va$custom_hepatox_custom_romain[gi] %in% TRUE,
        stringsAsFactors = FALSE)

    # Drugs reached by the diffusion, their targets and side effects
    drugs <- res_report$drugs
    se <- res_report$drugs.side_effect
    se$severity <- se_to_severity$max_severity[match(se$side_effect, se_to_severity$se)]
    dist <- res_report$drug.dist.signature
    drugs$closest_seed <- vapply(drugs$name, function(d) {
        s <- dist[dist$drug_name == d, ]; if (!nrow(s)) return(NA_character_)
        paste(unique(s$input_display_name[s$distance == min(s$distance)]), collapse = ", ") }, "")
    drugs$distance <- vapply(drugs$name, function(d) suppressWarnings(min(dist$distance[dist$drug_name == d])), 0)
    drugs$n_seeds <- vapply(drugs$name, function(d) length(unique(dist$input_name[dist$drug_name == d])), 0)
    drugs$targets <- vapply(drugs$name, function(d)
        paste(unique(res_report$drugs.targets$target_display_name[res_report$drugs.targets$drug_name == d]), collapse = ", "), "")
    drugs$side_effects <- vapply(drugs$name, function(d) sum(se$drug_id == d), 0)

    all_drugs <- full_va[full_va$type == "drug/compound", ]

    # Network proximity: every drug of the network scored against the signature,
    # not just the ones the diffusion reached.
    prox <- network_proximity(complete_network, va$name[va$input_diffusion %in% TRUE])
    prox$name <- all_drugs$display_name[match(prox$drug, all_drugs$name)]
    prox$dili <- all_drugs$vDILIConcern[match(prox$drug, all_drugs$name)]
    prox$reached <- prox$drug %in% drugs$name
    prox <- prox[, c("drug", "name", "dili", "n_targets", "score", "z", "p", "reached")]
    prox$score <- round(prox$score, 2); prox$z <- round(prox$z, 2)
    drugs$prox_z <- prox$z[match(drugs$name, prox$drug)]

    # PPI modules: does the diffusion reach the toxic modules more than chance?
    # Set-level test; the per-module test of report() has no power here (37
    # molecules over 305 modules, nothing survives FDR).
    module_ppi_M1_20231211 <- NULL   # declared for R CMD check; data() fills it
    utils::data("module_ppi_M1_20231211", package = "hepatoflow", envir = environment())
    tm <- toxic_modules(complete_network, module_ppi_M1_20231211)
    tox <- attr(tm, "toxic")
    mo <- module_overrepresentation(res_diffusion, toxic_modules = tox,
                                    modules = module_ppi_M1_20231211)
    uni <- va$UNIPROT[va$type == "protein"]
    modules <- data.frame(
        id = tox, size = tm$n[match(tox, tm$module)],
        touched = tox %in% mo$toxic_touched, stringsAsFactors = FALSE)
    modules$proteins <- lapply(tox, function(m) {
        p <- intersect(module_ppi_M1_20231211$molecule[module_ppi_M1_20231211$module == m], uni)
        I(unname(nodes$id[match(p, va$UNIPROT)])) })
    modules <- modules[order(-modules$touched, -lengths(modules$proteins)), ]
    module_test <- list(n_modules = mo$n_modules, n_toxic = mo$n_toxic,
                        n_touched = mo$n_touched, n_toxic_touched = mo$n_toxic_touched,
                        expected = round(mo$expected, 2), odds_ratio = round(mo$odds_ratio, 2),
                        p = mo$p_value, n_prot = attr(tm, "n_prot"))

    # Exploratory DILI signal: are DILI-labelled drugs over-represented among reached drugs?
    dili <- lapply(c("vMost-DILI-Concern", "vLess-DILI-Concern", "Ambiguous DILI-concern", "vNo-DILI-Concern"), function(cl) {
        k <- sum(drugs$vDILIConcern %in% cl); n <- nrow(drugs)
        K <- sum(all_drugs$vDILIConcern %in% cl); N <- nrow(all_drugs)
        p <- stats::fisher.test(matrix(c(k, n - k, K - k, N - K - n + k), 2), alternative = "greater")$p.value
        list(class = cl, k = k, n = n, K = K, N = N, p = p) })

    # Meta-score radar: within-layer over-representation of hepatotoxicity categories
    radar <- res_report$radar_plots_data$interest
    radar <- data.frame(name = radar$name, k = radar$ki_length, n = radar$ni_length,
                        K = radar$Ki_length, N = radar$Ni_length,
                        p = radar$p.value, padj = radar$padj, stringsAsFactors = FALSE)

    data <- list(
        radar = radar,
        params = params, padj_cut = padj_cut,
        counts = list(de = sum(genes$de),seeds = sum(nodes$seed & nodes$type == "gene"),
                      nodes = nrow(nodes), edges = nrow(edges)),
        nodes = nodes, edges = edges, terms = terms, genes = genes,
        drugs = drugs, side_effects = se, dili = dili, prox = prox,
        modules = modules, module_test = module_test,
        kc = sort(unique(hepatotox_kc$kc)),
        kc_background = as.list(table(hepatotox_kc$kc[hepatotox_kc$pathway_id %in% full_va$name])))

    tpl  <- paste(readLines(system.file("templates", "dashboard_v2.html", package = "hepatoflow"), warn = FALSE), collapse = "\n")
    vis  <- system.file("htmlwidgets", "lib", "vis", package = "visNetwork")
    json <- jsonlite::toJSON(data, dataframe = "rows", na = "null", auto_unbox = TRUE, digits = I(4))
    # gsub() would interpret backslashes in the payload: substitute with fixed strings
    sub_fixed <- function(x, token, value) { i <- regexpr(token, x, fixed = TRUE)
        paste0(substr(x, 1, i - 1), value, substr(x, i + nchar(token), nchar(x))) }
    html <- sub_fixed(tpl, "/*__VIS_CSS__*/", paste(readLines(file.path(vis, "vis-network.min.css"), warn = FALSE), collapse = "\n"))
    html <- sub_fixed(html, "/*__VIS_JS__*/", paste(readLines(file.path(vis, "vis-network.min.js"), warn = FALSE), collapse = "\n"))
    html <- sub_fixed(html, "/*__DATA__*/", gsub("</", "<\\/", json, fixed = TRUE))
    html <- sub_fixed(html, "__TITLE__", params$compound)
    writeLines(html, output_filepath, useBytes = TRUE)
    message("Dashboard written to: ", output_filepath)
    invisible(output_filepath)
}
