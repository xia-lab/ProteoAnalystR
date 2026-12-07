# Technical replicates averaged after normalization and imputation, and put back before the next normalization.

test_that("the runs of one sample are averaged into it, and put back before normalizing again", {
  in.workdir({
    runs <- paste0("r", 1:12)
    meta <- data.frame(Group = factor(rep(c("A", "A", "B", "B"), 3)), Sample = factor(rep(paste0("s", 1:4), 3)),
                       Run = factor(rep(1:3, each = 4)), TP = factor(rep(c(10, 11, 12, 13), 3)), row.names = runs)
    set.seed(1)
    x <- matrix(rnorm(5 * 12, 10), 5, 12, dimnames = list(paste0("p", 1:5), runs))
    x[1, "r5"] <- NA
    pa("saveSet")(list(on.public.web = TRUE, mdata.all = list(), anal.type = "onedata"), "paramSet")
    pa("saveSet")(list(current.msg = ""), "msgSet")
    assign("dataSets", list(), envir = globalenv())
    pa("ov_qs_save")(as.data.frame(x), "data.missed.qs")   # what ImputeMissingVar leaves
    pa("RegisterData")(list(name = "d.txt", data.norm = as.data.frame(x), meta.info = meta))
    avg <- pa("AverageTechReps")
    ds <- function() pa("readDataset")("d.txt")
    msg <- function() pa("readSet")(NULL, "msgSet")$current.msg

    expect_equal(avg("d.txt", "Sample"), 1)
    expect_equal(colnames(ds()$data.norm), paste0("s", 1:4))
    expect_equal(ds()$data.norm["p2", "s1"], mean(x["p2", c("r1", "r5", "r9")]))
    expect_equal(ds()$data.norm["p1", "s1"], mean(x["p1", c("r1", "r9")]))         # the missing run left out
    expect_equal(rownames(ds()$meta.info), paste0("s", 1:4))
    expect_equal(as.character(ds()$meta.info$TP), c("10", "11", "12", "13"))
    expect_true(all(ds()$meta.info$Run == "NA"))                                     # differs between the runs
    expect_match(msg(), "12 runs into 4 samples.*Run differs")
    expect_equal(pa("readSet")(NULL, "paramSet")$tech.rep, "Sample (12 runs into 4 samples)")

    expect_equal(avg("d.txt", "NA"), 1)                                              # put back
    expect_equal(dim(ds()$data.norm), c(5, 12))
    expect_equal(rownames(ds()$meta.info), runs)
    expect_null(ds()$meta.info.runs)
    expect_null(pa("readSet")(NULL, "paramSet")$tech.rep)

    expect_equal(avg("d.txt", "Group"), 0)                                           # no replication left
    expect_match(msg(), "one sample per Group")
    m2 <- meta; m2$Sample[runs == "r9"] <- "s3"                                       # s3 now holds an A run
    pa("RegisterData")(list(name = "d.txt", data.norm = as.data.frame(x), meta.info = m2))
    expect_equal(avg("d.txt", "Sample"), 0)
    expect_match(msg(), "The runs of Sample s3 are in different Group groups")
    expect_equal(dim(ds()$data.norm), c(5, 12))                                      # left as it was
    expect_equal(avg("d.txt", "Nope"), 0)
  })
})

test_that("after averaging, the raw QC summary still pairs the runs with their groups", {
  in.workdir({
    runs <- paste0("r", 1:12)
    meta <- data.frame(Group = factor(rep(c("A", "A", "B", "B"), 3)), Sample = factor(rep(paste0("s", 1:4), 3)), row.names = runs)
    set.seed(1)
    x <- matrix(rnorm(5 * 12, 10), 5, 12, dimnames = list(paste0("p", 1:5), runs))
    pa("saveSet")(list(on.public.web = TRUE, mdata.all = list(), anal.type = "onedata"), "paramSet")
    pa("saveSet")(list(current.msg = ""), "msgSet")
    assign("dataSets", list(), envir = globalenv())
    pa("ov_qs_save")(as.data.frame(x), "data.missed.qs")
    pa("ov_qs_save")(x + 10, "data.anot.qs")     # raw runs
    pa("RegisterData")(list(name = "d.txt", data.norm = as.data.frame(x), meta.info = meta))
    expect_equal(pa("AverageTechReps")("d.txt", "Sample"), 1)

    suppressWarnings(pa("SummarizeQC")("d.txt", "proc", 0.1))
    ds <- pa("readDataset")("d.txt")
    expect_equal(sort(ds$summary_df$Sample), sort(runs))
    expect_false(anyNA(ds$summary_df$Dendrogram_Distance))   # runs matched to their groups
    expect_equal(rownames(ds$meta.info), paste0("s", 1:4))    # still averaged
  })
})

test_that("the Normalization page's before plots show the filtered runs, on log2 when the normalized values are", {
  in.workdir({
    runs <- paste0("r", 1:12)
    meta <- data.frame(Group = factor(rep(c("A", "A", "B", "B"), 3)), Sample = factor(rep(paste0("s", 1:4), 3)), row.names = runs)
    set.seed(1)
    x <- matrix(rnorm(5 * 12, 10), 5, 12, dimnames = list(paste0("p", 1:5), runs))
    raw <- 2^x; raw[1, 1] <- 0
    pa("saveSet")(list(on.public.web = TRUE, mdata.all = list(), anal.type = "onedata"), "paramSet")
    pa("saveSet")(list(current.msg = ""), "msgSet")
    assign("dataSets", list(), envir = globalenv())
    pa("ov_qs_save")(as.data.frame(x), "data.missed.qs")
    pa("ov_qs_save")(raw, "data.anot.qs")
    pa("RegisterData")(list(name = "d.txt", data.norm = as.data.frame(x), meta.info = meta))
    expect_equal(pa("AverageTechReps")("d.txt", "Sample"), 1)
    view <- pa(".qc.plot.view")

    b <- view(pa("readDataset")("d.txt"), "qc_norm_before_boxplot_0_")
    expect_equal(b$data.norm[-1], x[-1])                     # log2, as the normalized values
    expect_true(is.na(b$data.norm[1, 1]))                    # a zero is no value on the log scale
    expect_equal(rownames(b$meta.info), runs)                # the runs, not the averaged samples
    a <- view(pa("readDataset")("d.txt"), "qc_norm_boxplot_0_")
    expect_equal(colnames(a$data.norm), paste0("s", 1:4))    # after: untouched

    pa("ov_qs_save")(x, "data.anot.qs")                      # already log2 before normalization
    expect_equal(view(pa("readDataset")("d.txt"), "qc_norm_before_pca_0_")$data.norm, x)
  })
})
