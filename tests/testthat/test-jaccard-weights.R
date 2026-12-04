test_that("weighted neighbor pairs have normalized Jaccard coefficients", {
  neighbors <- rbind(c(2, 3, 4), c(1, 5, 6), c(1, 2, 4),
                     c(1, 3, 5), c(1, 2, 6), c(2, 4, 5))
  weighted <- jaccard_coeff(neighbors, TRUE)
  unweighted <- jaccard_coeff(neighbors, FALSE)

  # The three targets of cell 1 have raw coefficients 0, 1/2 and 1/5.
  # The largest coefficient in the graph is 1/2.
  expect_equal(weighted[1:3, 3], c(0, 1, 0.4))
  expect_equal(weighted[, 1], rep(seq_len(nrow(neighbors)), each = ncol(neighbors)))
  expect_equal(weighted[, 2], as.vector(t(neighbors)))
  expect_equal(unweighted[, 1:2], weighted[, 1:2])
  expect_equal(unweighted[, 3], rep(1, length(neighbors)))
})

test_that("Louvain handles a graph with only zero-overlap pairs", {
  xy <- rbind(c(0, 0), c(1, 0), c(0, 1.1), c(1, 1.1))
  rownames(xy) <- paste0("cell", seq_len(nrow(xy)))
  counts <- matrix(seq_len(8), nrow = 2,
                   dimnames = list(c("g1", "g2"), rownames(xy)))
  genes <- data.frame(gene_short_name = rownames(counts), row.names = rownames(counts))
  cds <- new_cell_data_set(counts, gene_metadata = genes)
  SingleCellExperiment::reducedDim(cds, "UMAP") <- xy

  # Adjacent vertices of this rectangle have disjoint two-neighbor sets.
  fit <- cluster_cells(cds, cluster_method = "louvain", weight = TRUE, k = 2,
                       nn_control = list(method = "nn2"))
  graph <- fit@clusters[["UMAP"]]$cluster_result$g
  expect_equal(igraph::edge_attr(graph, "weight"), rep(0, 8))
  expect_setequal(igraph::vertex_attr(graph, "name"), rownames(xy))
  expect_setequal(names(clusters(fit)), rownames(xy))
})
