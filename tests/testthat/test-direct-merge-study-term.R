context("Direct merging tests the merged table as it was measured, with the study as a term of the model")

# Direct merging: the merged table as it was measured, with the study as a term of the model
merge.once <- function(s, corrected = NULL, BHth = 0.05) {
  save.merged(s, corrected)
  seen <- NULL
  testthat::local_mocked_bindings(SetupMetaStats = function(BHth, paramSet, analSet) { seen <<- analSet; list(paramSet, analSet) }, .package = "ProteoAnalystR")
  n <- ProteoAnalystR::PerformMetaMerge(BHth)
  list(n = n, res = if (pa("ov_qs_exists")("allMeta.mat.qs")) pa("ov_qs_read")("allMeta.mat.qs"), msg = pa("readSet")(NULL, "msgSet")$current.msg, analSet = seen)
}

test_that("direct merging tests the table before ComBat with the study in the model, and says so", {
  in.workdir({
    s <- crossed.table()
    # what the old step tested: the merged table after ComBat with no groups (58% of the group difference left)
    old.way <- sva::ComBat(dat = s$expr, batch = s$study, mod = model.matrix(~1, data.frame(g = s$group)), par.prior = TRUE, prior.plots = FALSE)
    r <- merge.once(s, corrected = old.way)
    expect_gt(mean(r$res[seq_len(s$n.de), "logFC"]) / s$truth, 0.9)
    # the same numbers as limma on the merged table before the correction with the study as a term
    f <- limma::eBayes(limma::lmFit(s$expr, model.matrix(~ 0 + factor(s$group) + factor(s$study))))
    colnames(f$design) <- c("A", "B", "study2", "study3")
    ct <- limma::eBayes(limma::contrasts.fit(limma::lmFit(s$expr, f$design), limma::makeContrasts("B - A", levels = f$design)))
    own <- limma::topTable(ct, number = Inf, sort.by = "none")
    expect_equal(unname(r$res[rownames(own), "adj.P.Val"]), unname(own$adj.P.Val), tolerance = 1e-8)
    expect_match(r$msg, "before any batch correction")
    expect_match(r$msg, "study as a term of the model")
    expect_match(r$msg, "plots and export")
  })
})

test_that("direct merging with no correction made still has the study in the model", {
  in.workdir({
    s <- crossed.table()
    r <- merge.once(s)
    expect_gt(mean(r$res[seq_len(s$n.de), "logFC"]) / s$truth, 0.9)   # without the study term the crossed studies pull the estimate away
    expect_match(r$msg, "study as a term of the model")
    expect_no_match(r$msg, "plots and export")
  })
})

test_that("direct merging of studies that are the groups is refused with the reason", {
  in.workdir({
    s <- crossed.table(per.study = c(A1 = 12, A2 = 12, B3 = 12, B4 = 12))
    s$study <- rep(c("study1", "study2", "study3", "study4"), each = 12)
    r <- merge.once(s)
    expect_identical(as.numeric(r$n), 0)
    expect_match(r$msg, "Direct merging was not run")
    expect_match(r$msg, "cannot tell the batch from the groups")
  })
})

test_that("a study named as its file is (E-GEOD-1.txt) is a term of the model all the same", {
  in.workdir({
    s <- crossed.table()
    s$study <- paste0(sub("^study", "E-GEOD-", s$study), ".txt")   # not a name makeContrasts reads as it is
    r <- merge.once(s)
    expect_gt(mean(r$res[seq_len(s$n.de), "logFC"]) / s$truth, 0.9)
  })
})

test_that("PerformLimma without a study is as it was", {
  set.seed(2)
  x <- matrix(rnorm(40 * 10), 40, 10, dimnames = list(paste0("p", 1:40), paste0("s", 1:10))); g <- factor(rep(c("A", "B"), 5))
  a <- pa("GetLimmaResTable")(pa("PerformLimma")(x, g)$fit.obj)
  own <- limma::topTable(limma::eBayes(limma::lmFit(x, model.matrix(~ g))), coef = 2, number = Inf, sort.by = "none")
  expect_equal(a[rownames(own), "P.Value"], own$P.Value, tolerance = 1e-8)
})
