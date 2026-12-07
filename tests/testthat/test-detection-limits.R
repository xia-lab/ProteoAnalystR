# Detection limits from a generic table (LLOD/ULOD columns) and two-sided censored imputation.
R_DIR <- normalizePath(file.path(testthat::test_path(), "..", "..", "R"), mustWork = FALSE)

.src <- function(...) {
  e <- new.env(parent = globalenv())
  for (f in c(...)) sys.source(file.path(R_DIR, f), envir = e)
  e
}

test_that("LLOD/ULOD columns leave the sample columns and values beyond them are pinned", {
  e <- .src("misc_utils.R", "data_readtable_utils.R")
  dat <- data.frame(`#NAME` = c("#CLASS", "P1", "P2"), LLOD = c("", "2", "5"), S1 = c("A", "1", "9"),
                    S2 = c("B", "3", "200"), ULOD = c("", "", "100"), check.names = FALSE)
  lim <- e$.splitDetectionLimits(dat)
  expect_identical(colnames(lim$dat), c("#NAME", "S1", "S2"))
  expect_equal(unname(lim$lod), cbind(c(2, 5), c(Inf, 100)))

  mat <- e$.to.numeric.mat(lim$dat)
  lod <- lim$lod; rownames(lod) <- rownames(mat)
  out <- e$.clampToLimits(mat, lod)
  expect_equal(out["P1", ], c(S1 = 2, S2 = 3))      # 1 < LLOD 2 -> 2
  expect_equal(out["P2", ], c(S1 = 9, S2 = 100))    # 200 > ULOD 100 -> 100
  expect_null(e$.splitDetectionLimits(dat[, c("#NAME", "S1", "S2")])$lod)
})

test_that("censored cells are imputed beyond their limit, near the true censored mean", {
  e <- .src("data_impute.R")
  set.seed(1)
  n <- 40; grp <- rep(c("A", "B"), each = n / 2)
  mu <- rbind(p1 = 10 + (grp == "B"), p2 = rep(12, n))
  truth <- mu + matrix(rnorm(2 * n), 2)
  colnames(truth) <- paste0("s", 1:n)
  L <- 9.5; U <- 12.8
  low <- truth <= L; high <- truth >= U
  mat <- pmin(pmax(truth, L), U)              # what the reader leaves after normalization
  lim <- mat
  mat[low] <- NA                              # ImputeMissingVar hides below-LLOD cells from the detection filter

  res <- e$.imputeCensoredTobit(mat, lim, low, high, grp)
  imp <- res$mat
  expect_equal(res$n.fallback, 0L)
  expect_true(all(imp[low] < L) && all(imp[high] > U))
  expect_equal(imp[!low & !high], truth[!low & !high])
  # against the true conditional means beyond each limit (sd 1)
  e.low <- mu - dnorm(L - mu) / pnorm(L - mu)
  e.high <- mu + dnorm(U - mu) / pnorm(mu - U)
  expect_lt(abs(mean(imp[low] - e.low[low])), 0.3)
  expect_lt(abs(mean(imp[high] - e.high[high])), 0.3)
})

test_that("too few values inside the limits falls back to LLOD/sqrt(2) and the ULOD", {
  e <- .src("data_impute.R")
  mat <- rbind(p = c(NA, NA, 8, 8, 6))
  lim <- rbind(p = c(5, 5, 8, 8, 6))
  low <- rbind(p = c(TRUE, TRUE, FALSE, FALSE, FALSE))
  high <- rbind(p = c(FALSE, FALSE, TRUE, TRUE, FALSE))
  res <- e$.imputeCensoredTobit(mat, lim, low, high)
  expect_equal(res$n.fallback, 1L)
  expect_equal(res$mat[1, ], c(4.5, 4.5, 8, 8, 6))
})

test_that("sample-specific factors divide by a metadata column's values, matched on the sample names", {
  e <- .src("misc_utils.R", "norm_utils.R")
  dat <- matrix(c(10, 20, 30, 40, 100, 200, 300, 400), nrow = 2, byrow = TRUE,
                dimnames = list(c("P1", "P2"), c("A_T1", "A_T2", "B_T1", "B_T2")))
  # metadata columns are factors; "Sample" here is the biological sample shared by technical replicates
  meta <- data.frame(Sample = factor(c("A", "A", "B", "B")), TotalProtein = factor(c("2.5", "2.5", "10", "10")),
                     row.names = colnames(dat))
  out <- e$SampleNorm_Specific(dat, list(meta.info = meta), "TotalProtein")$data
  expect_equal(unname(out[1, ]), c(4, 8, 3, 4))
})
