#' Network proximity between drug targets and a signature
#'
#' Scores every drug of the network by how close its protein targets sit to the
#' signature seeds, in the spirit of Guney et al. (2016), and calibrates that
#' score against a null of random target sets matched on layer and degree.
#'
#' Guney's statistic is the mean shortest-path distance from the targets to the
#' closest seed. That does not transfer to this network: it is small-world
#' enough that 76\% of all drug targets sit at exactly two steps from a seed, so
#' the distance takes three values and discriminates nothing. This function
#' therefore measures closeness with the random-walk-with-restart score, which
#' is continuous, and keeps Guney's calibration step, which is what removes the
#' hub bias of the walk.
#'
#' The null matches both the degree and the layer of each target. Degree alone
#' is not enough in a heterogeneous network: drawing random nodes from every
#' layer puts the null in the periphery (GO terms, side effects), and then every
#' drug looks closer than chance.
#'
#' @param network igraph of the whole network. Only its largest connected
#'   component is used.
#' @param seeds character vector of seed node names (the signature).
#' @param restart restart probability of the walk. Default 0.7, as in \code{get_route()}.
#' @param n_permut size of the null per drug. Default 1000.
#' @param seed_permut RNG seed. Default 1.
#' @param moderate if TRUE (default), the z-score divides by the null standard
#'   deviation floored at its median over all drugs, the way limma moderates a
#'   small-sample variance. A drug with two targets in a narrow degree bin gives
#'   a null with almost no variance; the raw z then runs into the hundreds on no
#'   evidence, and those artefacts, not the biology, take the top of the ranking.
#'
#' @return data.frame, one row per drug with at least one target in the
#'   component: \code{drug}, \code{n_targets}, \code{score} (mean log10 RWR score
#'   of the targets), \code{mu}, \code{sd} (null), \code{z} and \code{p}
#'   (empirical, one-sided). Sort by \code{z}: high means closer to the
#'   signature than matched random targets.
#'
#' @references Guney E, Menche J, Vidal M, Barabási AL (2016) Network-based
#'   in silico drug efficacy screening. Nat Commun 7:10331.
#'
#' @export
network_proximity <- function(network, seeds, restart = 0.7, n_permut = 1000L,
                              seed_permut = 1L, moderate = TRUE) {
    stopifnot(is(network, "igraph"))
    cp <- igraph::components(network)
    g <- igraph::induced_subgraph(network, which(cp$membership == which.max(cp$csize)))
    nm <- igraph::V(g)$name
    seeds <- intersect(seeds, nm)
    if (!length(seeds)) stop("No seed in the largest connected component.")

    # RWR from the seed set, by power iteration. The dense analytical solution of
    # RWR_build_complete() would be a 28k x 28k matrix here.
    A <- igraph::as_adjacency_matrix(g, sparse = TRUE)
    cs <- Matrix::colSums(A); cs[cs == 0] <- 1
    W <- A %*% Matrix::Diagonal(x = 1 / cs)
    e <- stats::setNames(numeric(length(nm)), nm); e[seeds] <- 1 / length(seeds)
    p <- e
    for (i in seq_len(500L)) {
        q <- (1 - restart) * as.numeric(W %*% p) + restart * e
        delta <- sum(abs(q - p)); p <- q
        if (delta < 1e-13) break
    }
    p <- stats::setNames(p, nm)
    stopifnot(abs(sum(p) - 1) < 1e-6)       # column-stochastic W conserves the mass
    lp <- log10(p + 1e-18)

    # Targets: the protein end of every drug-protein edge
    ed <- igraph::as_data_frame(g, what = "edges")
    ty <- stats::setNames(igraph::V(g)$type, nm)
    keep <- (ty[ed$from] == "drug/compound" & ty[ed$to] == "protein") |
            (ty[ed$to] == "drug/compound" & ty[ed$from] == "protein")
    ed <- unique(ed[keep, c("from", "to")])
    dr <- ifelse(ty[ed$from] == "drug/compound", ed$from, ed$to)
    tg <- ifelse(ty[ed$from] == "drug/compound", ed$to, ed$from)
    tl <- split(tg, dr)

    # Degree bins inside the target layer, >= 100 nodes each
    prot <- nm[ty == "protein"]
    dp <- igraph::degree(g)[prot]
    o <- order(dp); bin <- stats::setNames(integer(length(dp)), names(dp)); b <- 1L; k <- 0L
    for (i in seq_along(o)) {
        bin[o[i]] <- b; k <- k + 1L
        if (k >= 100L && (i == length(o) || dp[o[i + 1L]] != dp[o[i]])) { b <- b + 1L; k <- 0L }
    }
    if (k > 0L && k < 100L) bin[bin == b] <- b - 1L
    pool <- split(names(bin), bin)

    set.seed(seed_permut)
    out <- do.call(rbind, lapply(tl, function(t) {
        s <- mean(lp[t])
        null <- colMeans(matrix(lp[vapply(bin[t], function(b)
            sample(pool[[as.character(b)]], n_permut, TRUE), character(n_permut))], n_permut))
        data.frame(score = s, mu = mean(null), sd = stats::sd(null),
                   p = (sum(null >= s) + 1) / (n_permut + 1))
    }))
    out <- data.frame(drug = names(tl), n_targets = lengths(tl), out,
                      row.names = NULL, stringsAsFactors = FALSE)
    out <- out[is.finite(out$sd) & out$sd > 0, ]
    out$z <- (out$score - out$mu) /
        (if (moderate) pmax(out$sd, stats::median(out$sd)) else out$sd)
    out[order(-out$z), c("drug", "n_targets", "score", "mu", "sd", "z", "p")]
}
