# Batch and covariate effects removed from the normalized-data QC plots, for display only.
R_DIR <- normalizePath(file.path(testthat::test_path(), "..", "..", "R"), mustWork = FALSE)

test_that("QC plots can show the data with a batch and a covariate removed, keeping the group difference", {
  e <- new.env(parent = globalenv())
  sys.source(file.path(R_DIR, "qc_graphics.R"), envir = e)
  smp <- paste0("s", 1:8)
  meta <- data.frame(Group = factor(rep(c("A", "B"), 4)), Batch = factor(rep(c("b1", "b2"), each = 4)),
                     TP = factor(c(1, 2, 3, 4, 1, 2, 3, 4)), row.names = smp)
  tp <- as.numeric(as.character(meta$TP))
  x <- rbind(p1 = 10 + 2 * (meta$Group == "B") + 3 * (meta$Batch == "b2") + 0.5 * tp)
  colnames(x) <- smp
  ds <- list(data.norm = x, meta.info = meta, cont.inx = c(FALSE, FALSE, TRUE), qc.batch = c("Batch", "TP"))

  adj <- e$.qc.remove.metas(ds)
  expect_equal(unname(adj[1, meta$Group == "A"]), rep(adj[1, 1], 4))   # batch and TP gone within a group
  expect_equal(unname(adj[1, "s2"] - adj[1, "s1"]), 2)                  # group difference kept

  expect_identical(e$.qc.plot.view(ds, "qc_boxplot_0")$data.norm, x)   # plots before normalization untouched
  expect_equal(e$.qc.plot.view(ds, "qc_norm_pca_0")$data.norm, `attr<-`(adj, "unadjusted", NULL))

  expect_error(e$.qc.remove.metas(modifyList(ds, list(qc.batch = "Group"))), "groups the plots compare")
  expect_error(e$.qc.remove.metas(modifyList(ds, list(cont.inx = c(FALSE, FALSE, FALSE), qc.batch = c("Batch", "TP")))),
               "TP holds numbers but is used as categories")     # TP as 4 categories leaves no group difference to keep
  ds$meta.info$Batch <- meta$Group                                       # confounded with the groups
  expect_error(e$.qc.remove.metas(modifyList(ds, list(qc.batch = "Batch"))), "cannot be separated")
})

test_that("a sample missing a batch or covariate value is shown as it is; the others are still corrected", {
  e <- new.env(parent = globalenv())
  sys.source(file.path(R_DIR, "qc_graphics.R"), envir = e)
  smp <- paste0("s", 1:10)
  meta <- data.frame(Group = factor(rep(c("A", "B"), 5)), Batch = c(rep(c("b1", "b2"), each = 4), "NA", "b1"),
                     TP = c(1:4, 1:4, 2, NA), row.names = smp)
  x <- rbind(p1 = 10 + 2 * (meta$Group == "B") + 3 * (meta$Batch == "b2"))
  colnames(x) <- smp
  ds <- list(data.norm = x, meta.info = meta, cont.inx = c(FALSE, FALSE, TRUE), qc.batch = "Batch")

  adj <- e$.qc.remove.metas(ds)
  expect_identical(attr(adj, "unadjusted"), "s9")
  expect_equal(unname(adj[1, "s9"]), unname(x[1, "s9"]))                # left as it is
  expect_equal(unname(adj[1, c("s1", "s3", "s5", "s7")]), rep(adj[1, "s1"], 4))   # batch gone within a group
  expect_equal(unname(adj[1, "s2"] - adj[1, "s1"]), 2)
  expect_null(attr(e$.qc.plot.view(ds, "qc_norm_pca_0")$data.norm, "unadjusted"))

  expect_identical(attr(e$.qc.remove.metas(modifyList(ds, list(qc.batch = c("Batch", "TP")))), "unadjusted"), c("s9", "s10"))
  ds$meta.info$Batch[meta$Group == "B"] <- "NA"                          # only one group has it recorded
  expect_error(e$.qc.remove.metas(ds), "Too few samples have Batch recorded")
})
