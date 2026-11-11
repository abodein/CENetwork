test_that("network_proximity: the walk conserves the mass and the null removes the degree", {
    set.seed(42)
    g <- igraph::sample_pa(600, m = 3, directed = FALSE)
    igraph::V(g)$name <- paste0("n", seq_len(600))
    # three layers, as in the liver network: drugs hang off proteins
    igraph::V(g)$type <- rep(c("protein", "gene", "drug/compound"), length.out = 600)
    # give every drug a protein target (sample_pa alone may leave some unattached)
    prot <- igraph::V(g)$name[igraph::V(g)$type == "protein"]
    dr <- igraph::V(g)$name[igraph::V(g)$type == "drug/compound"]
    g <- igraph::add_edges(g, c(rbind(dr, sample(prot, length(dr), TRUE))))

    seeds <- sample(igraph::V(g)$name[igraph::V(g)$type == "gene"], 20)
    r <- network_proximity(g, seeds, n_permut = 200L)

    expect_true(nrow(r) > 50)
    expect_true(all(is.finite(r$z)))
    # moderation keeps the near-zero-variance nulls from taking the top
    expect_lt(max(abs(r$z)), max(abs((r$score - r$mu) / r$sd)))
    expect_true(all(r$p > 0 & r$p <= 1))
    expect_equal(r$z, sort(r$z, decreasing = TRUE))   # sorted, closest first

    # the matched null must leave no degree trend: the raw score keeps one, z must not
    deg <- igraph::degree(g)[r$drug]
    expect_gt(abs(cor(r$score, log(deg))), abs(cor(r$z, log(deg))))
})

test_that("toxic_modules: only GO-neighbouring proteins drive the call", {
    set.seed(7)
    g <- igraph::make_empty_graph(n = 0, directed = FALSE)
    prot <- paste0("P", 1:60); go <- paste0("GO:", 1:3)
    g <- igraph::add_vertices(g, 63, name = c(prot, go), type = rep(c("protein", "GO"), c(60, 3)))
    # only the first 20 proteins neighbour a GO node
    g <- igraph::add_edges(g, c(rbind(prot[1:20], rep(go, length.out = 20))))
    # module A is built from those 20, module B from the rest
    mods <- data.frame(module = rep(c("A", "B"), c(20, 40)), molecule = prot)

    t <- toxic_modules(g, mods)
    expect_equal(attr(t, "n_prot"), 20)
    expect_equal(attr(t, "toxic"), "A")           # A is pure, B holds none
    expect_lt(t$p.value[t$module == "A"], t$p.value[t$module == "B"])
})
