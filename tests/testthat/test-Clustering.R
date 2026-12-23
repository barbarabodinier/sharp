test_that("The dimensions of outputs are consistent for Clustering().", {
  skip_on_cran()
  set.seed(1)
  simul <- SimulateClustering(
    n = c(30, 30, 30),
    nu_xc = 1,
    ev_xc = 0.5,
  )
  stab <- Clustering(
    xdata = simul$data,
    K = 100,
    verbose = FALSE
  )
  expect_equal(class(stab), "clustering")
  expect_equal(nrow(stab$coprop), ncol(stab$coprop))
  expect_equal(nrow(simul$data), ncol(stab$coprop))
  expect_equal(nrow(stab$Lambda), nrow(stab$nc))
  expect_equal(nrow(stab$Lambda), dim(stab$coprop)[3])
  expect_equal(nrow(stab$Lambda), nrow(stab$Sc))
})

test_that("Combine() works for column clustering (row = FALSE).", {
  skip_on_cran()
  set.seed(1)
  simul <- SimulateClustering(
    n = c(20, 20, 20),
    pk = 10,
    nu_xc = 1,
    ev_xc = 0.5
  )
  stab1 <- Clustering(
    xdata = simul$data,
    K = 10,
    seed = 1,
    row = FALSE,
    verbose = FALSE
  )
  stab2 <- Clustering(
    xdata = simul$data,
    K = 10,
    seed = 2,
    row = FALSE,
    verbose = FALSE
  )
  stab <- Combine(stab1, stab2)

  expect_s3_class(stab, "clustering")
  expect_equal(dim(stab$coprop), c(ncol(simul$data), ncol(simul$data), nrow(stab$nc)))
  expect_equal(stab$params$K, 20)
  expect_false(stab$methods$row)
  expect_length(Clusters(stab), ncol(simul$data))

  # Consensus score for row = FALSE uses total K and upper triangle
  argmax_id <- ArgmaxId(stab)[1]
  theta <- CoMembership(groups = Clusters(stab, argmax_id = argmax_id))
  expected_sc <- ConsensusScore(
    prop = (stab$coprop[, , argmax_id])[upper.tri(stab$coprop[, , argmax_id])],
    K = stab$params$K,
    theta = theta[upper.tri(theta)]
  )
  expect_equal(stab$Sc[argmax_id, 1], expected_sc)

  # Square matrix (n == pk) must also use K rather than sampled_pairs
  set.seed(2)
  simul_sq <- SimulateClustering(
    n = c(10, 10),
    pk = 20,
    nu_xc = 1,
    ev_xc = 0.5
  )
  sq1 <- Clustering(xdata = simul_sq$data, K = 10, seed = 1, row = FALSE, verbose = FALSE)
  sq2 <- Clustering(xdata = simul_sq$data, K = 10, seed = 2, row = FALSE, verbose = FALSE)
  sq_comb <- Combine(sq1, sq2)
  sq_id <- ArgmaxId(sq_comb)[1]
  sq_theta <- CoMembership(groups = Clusters(sq_comb, argmax_id = sq_id))
  expect_equal(
    sq_comb$Sc[sq_id, 1],
    ConsensusScore(
      prop = (sq_comb$coprop[, , sq_id])[upper.tri(sq_comb$coprop[, , sq_id])],
      K = sq_comb$params$K,
      theta = sq_theta[upper.tri(sq_theta)]
    )
  )

  # Incompatible row settings cannot be combined
  stab_row <- Clustering(xdata = simul$data, K = 50, seed = 3, row = TRUE, verbose = FALSE)
  expect_error(Combine(stab1, stab_row), "different methods")
})

test_that("Clustering() works in parallel on columns (row = FALSE).", {
  skip_on_cran()
  skip_if_not(
    nzchar(system.file("Meta", "package.rds", package = "sharp")),
    message = "sharp package must be installed for future::multisession workers"
  )
  set.seed(1)
  simul <- SimulateClustering(
    n = c(20, 20, 20),
    pk = 10,
    nu_xc = 1,
    ev_xc = 0.5
  )
  stab <- Clustering(
    xdata = simul$data,
    K = 20,
    n_cores = 2,
    row = FALSE,
    verbose = FALSE
  )
  expect_s3_class(stab, "clustering")
  expect_equal(dim(stab$coprop), c(ncol(simul$data), ncol(simul$data), nrow(stab$nc)))
  expect_length(Clusters(stab), ncol(simul$data))
})
