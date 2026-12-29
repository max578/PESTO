# test-pestpp-binary-files.R -- the reader against files that pestpp-glm,
# pestpp-ies and pestpp-swp 5.2.16 wrote. The model behind them is linear:
#   h1 = 2 k1 + 3 k2,  h2 = k1 + k2,  h3 = 5 k3,  h4 = k1 - k3

.fixture <- function(name) test_path("fixtures", name)
.jacobian <- rbind(c(2, 3, 0), c(1, 1, 0), c(0, 0, 5), c(1, 0, -1))

test_that("a Jacobian with short names is read", {
  jco <- read_ensemble(.fixture("glm_short_names.jco"), format = "binary")
  expect_named(jco, c("real_name", "k1", "k2", "k3"))
  expect_identical(jco$real_name, paste0("h", 1:4))
  expect_equal(unname(as.matrix(jco[, -1])), .jacobian, tolerance = 1e-6)
})

test_that("a Jacobian with long names is read", {
  jco <- read_ensemble(.fixture("glm_long_names.jco"), format = "binary")
  expect_named(jco, c("real_name", paste0("conductivity_layer_", 1:3)))
  expect_identical(jco$real_name, paste0("head_at_observation_well_", 1:4))
  expect_equal(unname(as.matrix(jco[, -1])), .jacobian, tolerance = 1e-6)
})

test_that("a binary ensemble equals the CSV of the same run", {
  for (kind in c("par", "obs")) {
    bin <- read_ensemble(.fixture(sprintf("ies.1.%s.jcb", kind)), "binary")
    csv <- read_ensemble(.fixture(sprintf("ies.1.%s.csv", kind)))
    expect_named(bin, names(csv))
    # pestpp-ies orders the rows of the two files differently.
    bin <- bin[match(csv$real_name, bin$real_name)]
    expect_equal(as.data.frame(bin), as.data.frame(csv), tolerance = 1e-5,
                 ignore_attr = TRUE)
  }
})

test_that("the dense layout of pestpp-swp is read", {
  out <- read_ensemble(.fixture("sweep_dense.bin"), format = "binary")
  par <- rbind(c(5, 1, 0), c(4, 2, 1), c(3, 3, 2))
  expect_identical(out$real_name, c("a", "bb", "ccc"))
  expect_equal(unname(as.matrix(out[, -1])), par %*% t(.jacobian))
})

test_that("a damaged or foreign file is an error", {
  damaged <- function(name, keep) {
    raw <- readBin(.fixture(name), "raw", 1e5)
    path <- tempfile()
    writeBin(raw[seq_len(length(raw) - keep)], path)
    path
  }
  for (f in c("glm_short_names.jco", "ies.1.par.jcb", "sweep_dense.bin")) {
    expect_error(read_ensemble(damaged(f, 3L), "binary"),
                 "not a PEST\\+\\+ binary matrix")
  }
  expect_error(read_ensemble(.fixture("ies.1.par.csv"), "binary"),
               "not a PEST\\+\\+ binary matrix")
})

test_that("plot_identifiability() labels a real Jacobian with its own names", {
  p <- plot_identifiability(jco_file = .fixture("glm_short_names.jco"))
  expect_setequal(levels(p$data$parameter), c("k1", "k2", "k3"))
})
