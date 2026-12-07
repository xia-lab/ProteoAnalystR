context("Cross-study batch: ComBat is given the sample groups, a study that is the groups is refused, and each study is tested on its own values")

correct <- function(s) {
  save.merged(s)
  testthat::local_mocked_bindings(.finalizeBatchCorrection = function() invisible(1), .package = "ProteoAnalystR")
  ret <- ProteoAnalystR::PerformBatchCorrection()
  list(ret = ret, table = pa("ov_qs_read")("inmex_meta.qs")$data, msg = pa("readSet")(NULL, "msgSet")$current.msg)
}

test_that("ComBat is given the groups: a group difference that is partly crossed with the studies is kept", {
  in.workdir({
    s <- crossed.table()
    r <- correct(s)
    # model.matrix(~1) keeps 58% here: the studies that are mostly A or mostly B take part of the group difference with them
    expect_gt(group.difference(r$table, s) / s$truth, 0.9)
    expect_match(r$msg, "groups kept in the model")
    expect_match(r$msg, "for plots and export")
  })
})

test_that("a study that is the groups is refused with the reason, and the table is left as it was", {
  in.workdir({
    # each study holds one group only: nothing can tell the study from the comparison
    s <- crossed.table(per.study = c(A1 = 12, A2 = 12, B3 = 12, B4 = 12))
    s$study <- rep(c("study1", "study2", "study3", "study4"), each = 12)
    r <- correct(s)
    expect_identical(as.numeric(r$ret), 0)
    expect_match(r$msg, "cannot tell the batch from the groups")
    expect_equal(r$table, s$expr, ignore_attr = TRUE)
  })
})

test_that("each study is tested on its own values, not on the table ComBat corrected", {
  in.workdir({
    set.seed(3)
    G <- 300; n <- 16; grp <- factor(rep(c("A", "B"), n / 2))
    X <- matrix(rnorm(G * n, 10, 1), G, n); X[1:50, grp == "B"] <- X[1:50, grp == "B"] + 1.2
    dimnames(X) <- list(paste0("p", 1:G), paste0("s", 1:n))
    meta <- data.frame(group = grp, row.names = colnames(X))
    q <- pa("ov_qs_save")
    q(list(data = X, data.lbl = rep("d1", n), cls.lbl = grp, id.type = "uniprot"), "inmex.meta.orig.qs")
    # the merged table after ComBat: other values for the same samples
    q(list(data = X * 0.5 + 3 + matrix(rnorm(G * n, 0, 0.3), G, n), data.lbl = rep("d1", n), cls.lbl = grp, id.type = "uniprot"), "inmex_meta.qs")
    pa("saveSet")(list(performedBatch = TRUE, anal.type = "metadata"), "paramSet")
    pa("saveSet")(list(current.msg = ""), "msgSet")
    ds <- list(name = "d1", data.norm = X, meta.info = meta, disc.inx = c(group = TRUE), cont.inx = c(group = FALSE), type = "array",
               enrich_ids = setNames(rownames(X), rownames(X)))
    seen <- NULL
    testthat::local_mocked_bindings(RegisterData = function(dataSet, ...) { seen <<- dataSet; invisible(1) }, .package = "ProteoAnalystR")
    suppressMessages(capture.output(pa(".multiCovariateRegression")(ds, "group", "A", "anova", "NA", "NA", FALSE, TRUE, TRUE)))
    own <- limma::topTable(limma::eBayes(limma::lmFit(X, model.matrix(~group, meta))), coef = 2, number = Inf, sort.by = "none")
    expect_equal(seen$comp.res[rownames(own), "P.Value"], own$P.Value, tolerance = 1e-8)
    expect_length(seen$de.adj, 0)   # the report's "Covariates" line reads de.adj
    expect_identical(names(seen$comp.res.list), "B-A")   # two groups, "All contrasts": named like the one contrast, not "logFC"

    ds$meta.info$batch <- factor(rep(c("b1", "b2"), each = n / 2))
    ds$disc.inx <- c(group = TRUE, batch = TRUE); ds$cont.inx <- c(group = FALSE, batch = FALSE)
    suppressMessages(capture.output(pa(".multiCovariateRegression")(ds, "group", "A", "anova", "NA", "batch", FALSE, TRUE, TRUE)))
    expect_identical(seen$de.adj, "batch")

    # a sample with no batch recorded is left out; its emptied "NA" level must not stay in the design
    ds$meta.info$batch <- factor(replace(as.character(ds$meta.info$batch), 1, "NA"), levels = c("b1", "NA", "b2"))
    suppressMessages(capture.output(pa(".multiCovariateRegression")(ds, "group", "A", "anova", "NA", "batch", FALSE, TRUE, TRUE)))
    expect_equal(dim(seen$design), c(n - 1, 3))
  })
})

test_that("the reading of the groups in the studies says none, ok, partial or confounded", {
  rd <- pa(".batch.group.reading")
  expect_equal(rd(rep(c("A", "B"), 12), rep(c("s1", "s2", "s3"), each = 8))$kind, "ok")
  expect_equal(rd(rep("A", 12), rep(c("b1", "b2"), each = 6))$kind, "none")
  expect_equal(rd(c(rep("A", 10), rep("B", 2), rep("A", 2), rep("B", 10)), rep(c("b1", "b2"), each = 12))$kind, "partial")
  expect_equal(rd(c(rep("A", 11), rep("B", 13)), rep(c("b1", "b2"), c(12, 12)))$kind, "confounded")
})
