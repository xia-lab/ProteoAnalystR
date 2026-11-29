# A merged table of three studies for the cross-study batch tests (shared by test-batch-comparison-protected.R and test-direct-merge-study-term.R)
# These tests run against the package sources (devtools::load_all / pkgload) or an installed ProteoAnalystR.
pa <- function(f) get(f, envir = asNamespace("ProteoAnalystR"))

# A merged table where the groups A and B are partly crossed with three studies (study 1 is mostly A, study 3 mostly B); 60 of 200
# features differ between the groups by 2 on top of the study shifts. `truth` is the group difference of those features without any study.
crossed.table <- function(per.study = c(A1 = 18, B1 = 2, A2 = 10, B2 = 10, A3 = 2, B3 = 18), seed = 5, p = 200, n.de = 60) {
  set.seed(seed)
  grp <- rep(substr(names(per.study), 1, 1), per.study)
  std <- rep(paste0("study", substr(names(per.study), 2, 2)), per.study)
  n <- length(grp)
  eff <- c(rnorm(n.de, 2, 0.4), rep(0, p - n.de))
  base <- matrix(rnorm(n * p, 10, 1), n, p)
  base[grp == "B", ] <- base[grp == "B", ] + rep(eff, each = sum(grp == "B"))
  b.shift <- matrix(rnorm(3 * p, 0, 1.5), 3, p); b.scale <- matrix(runif(3 * p, 0.7, 1.4), 3, p)
  obs <- base
  for (i in 1:3) {
    idx <- std == paste0("study", i)
    obs[idx, ] <- sweep(base[idx, ] - 10, 2, b.scale[i, ], "*") + 10 + rep(b.shift[i, ], each = sum(idx))
  }
  dimnames(obs) <- list(paste0("S", seq_len(n)), paste0("p", seq_len(p)))
  list(expr = t(obs), group = grp, study = std, truth = mean(eff[1:n.de]), n.de = n.de)
}
group.difference <- function(m, s) mean(rowMeans(m[1:s$n.de, s$group == "B"]) - rowMeans(m[1:s$n.de, s$group == "A"]))

# the merged table the way CheckMetaDataIntegrity leaves it: inmex_meta.qs (what the corrections change) and inmex.meta.orig.qs (as merged)
in.workdir <- function(code) {
  work <- tempfile("pa_meta_"); dir.create(work); old.wd <- setwd(work); on.exit(setwd(old.wd), add = TRUE)
  force(code)
}
save.merged <- function(s, corrected = NULL) {
  base <- list(data = s$expr, id.type = "uniprot", gene.symbls = setNames(rownames(s$expr), rownames(s$expr)),
               cls.lbl = factor(s$group), data.lbl = s$study)
  q <- pa("ov_qs_save")
  q(base, "inmex.meta.orig.qs")
  cur <- base; if (!is.null(corrected)) cur$data <- corrected
  q(cur, "inmex_meta.qs")
  pa("saveSet")(list(current.msg = ""), "msgSet")
  pa("saveSet")(list(), "analSet")
  assign("dataSets", list(), envir = globalenv())
  pa("saveSet")(list(performedBatch = !is.null(corrected), performedDE = TRUE, mdata.all = setNames(rep(1, 3), c("study1", "study2", "study3")),
                     anal.type = "metadata"), "paramSet")
}
