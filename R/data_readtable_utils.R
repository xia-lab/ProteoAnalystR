##################################################
## R script for ProteoAnalyst
## Description: functions for reading data table 
##
## Authors: 
## Jeff Xia, jeff.xia@mcgill.ca
## Guangyan Zhou, guangyan.zhou@mail.mcgill.ca
###################################################

.safe_numeric_column <- function(x) {
  if (inherits(x, "integer64") || is.numeric(x)) {
    return(as.numeric(x))
  }
  suppressWarnings(as.numeric(as.character(x)))
}

.safe_numeric_matrix <- function(df) {
  df <- as.data.frame(df, check.names = FALSE, stringsAsFactors = FALSE)
  out <- lapply(df, .safe_numeric_column)
  out <- as.data.frame(out, check.names = FALSE, stringsAsFactors = FALSE)
  as.matrix(out)
}

# Drop-in replica of stats::aggregate.data.frame(x, by, FUN, ...) (drop = TRUE,
# simplify = TRUE) that forms groups from integer factor codes instead of
# pasting/sorting "code.code" strings. Same rows (complete.cases(by)), same
# group order (last `by` variable slowest, levels as as.factor() orders them),
# same per-group values in original order, same output data.frame. Unusual
# inputs (see .agg_fast_ok) go to the original implementation via the wrappers.
.agg_fast_ok <- function(x, by) {
  is.data.frame(x) && NROW(x) > 0L && NCOL(x) > 0L && is.list(by) && length(by) > 0L &&
    !any(lengths(by) != NROW(x)) &&
    all(vapply(by, function(e) is.atomic(e) && is.null(dim(e)), logical(1)))
}
.fast_aggregate_df <- function(x, by, FUN, ...) {
  FUN <- match.fun(FUN)
  x0 <- x; by0 <- by
  if (is.null(names(by)) && length(by)) {
    names(by) <- paste0("Group.", seq_along(by))
  } else {
    nam <- names(by)
    ind <- which(!nzchar(nam))
    names(by)[ind] <- paste0("Group.", ind)
  }
  y <- as.data.frame(by, stringsAsFactors = FALSE)
  keep <- complete.cases(by)
  y <- y[keep, , drop = FALSE]
  x <- x[keep, , drop = FALSE]
  fs <- lapply(y, as.factor)
  nl <- vapply(fs, nlevels, integer(1))
  if (prod(as.numeric(nl)) > 2^52) {
    return(aggregate.data.frame(x0, by0, FUN = FUN, ...))
  }
  g <- numeric(NROW(x)); mult <- 1
  for (i in seq_along(fs)) {
    g <- g + (as.integer(fs[[i]]) - 1) * mult
    mult <- mult * nl[[i]]
  }
  ug <- sort(unique(g))
  gi <- match(g, ug)
  y <- y[match(seq_along(ug), gi), , drop = FALSE]
  grp <- structure(gi, levels = as.character(seq_along(ug)), class = "factor")
  dots <- list(...)
  med.fast <- identical(FUN, stats::median) &&
    (length(dots) == 0L || (identical(names(dots), "na.rm") && isTRUE(dots$na.rm)))
  z <- lapply(x, function(e) {
    if (med.fast && is.double(e) && is.null(attributes(e)) && !anyNA(e)) {
      # median() of a single non-NA double is that value; only groups with
      # >= 2 values need the median() call
      sz <- tabulate(gi, nbins = length(ug))
      ans <- numeric(length(ug))
      one <- sz == 1L
      ans[one] <- e[match(which(one), gi)]
      if (any(!one)) {
        sel <- !one[gi]
        ans[!one] <- vapply(unname(split(e[sel], factor(gi[sel], levels = which(!one)))),
                            function(v) FUN(v, ...), numeric(1))
      }
      return(ans)
    }
    ans <- lapply(X = unname(split(e, grp)), FUN = FUN, ...)
    if (length(len <- unique(lengths(ans))) == 1L) {
      if (len == 1L) {
        cl <- lapply(ans, oldClass)
        cl1 <- cl[[1L]]
        ans <- if (!is.null(cl1) && all(vapply(cl, identical, NA, y = cl1)))
          do.call(c, ans)
        else unlist(ans, recursive = FALSE, use.names = FALSE)
      } else if (len > 1L) {
        ans <- matrix(unlist(ans, recursive = FALSE, use.names = FALSE),
                      ncol = len, byrow = TRUE,
                      dimnames = if (!is.null(nms <- names(ans[[1L]]))) list(NULL, nms))
      }
    }
    ans
  })
  len <- length(y)
  for (i in seq_along(z)) y[[len + i]] <- z[[i]]
  names(y) <- c(names(by), names(x))
  row.names(y) <- NULL
  y
}

# Replica of stats::aggregate(<vector>, by = <list>, FUN = <fn>, ...); `by` must be named
.fast_aggregate_vec <- function(x, ...) {
  xd <- as.data.frame(x)
  if (!.agg_fast_ok(xd, list(...)[["by"]])) return(aggregate.data.frame(as.data.frame(x), ...))
  .fast_aggregate_df(xd, ...)
}

# Replica of stats::aggregate(<lhs> ~ <rhs>, data, FUN, ...) (na.action = na.omit)
.fast_aggregate_formula <- function(formula, data, FUN, ...) {
  # na.action as in aggregate.formula: not passed, so getOption("na.action") (na.omit)
  mf <- stats::model.frame(formula, data = data)
  lhs <- if (is.matrix(mf[[1L]])) as.data.frame(mf[[1L]]) else mf[1L]
  if (!.agg_fast_ok(lhs, mf[-1L])) return(aggregate.data.frame(lhs, mf[-1L], FUN = FUN, ...))
  .fast_aggregate_df(lhs, mf[-1L], FUN = FUN, ...)
}

# sapply(X, FUN) for a character vector X, evaluating FUN once per unique value.
# FUN must return a length-1 result; the result keeps sapply's names (= X).
.sapply_unique <- function(X, FUN) {
  u <- unique(X)
  ans <- sapply(u, FUN, USE.NAMES = FALSE)
  if (!is.atomic(ans) || !is.null(dim(ans)) || length(ans) != length(u)) {
    return(sapply(X, FUN))
  }
  ans <- ans[match(X, u)]
  names(ans) <- X
  ans
}

#' Read Tabular Expression Data and Metadata
#'
#' This function reads tabular expression data along with metadata and processes the data.
#'
#' @param fileName A character string specifying the name of the expression data file.
#' @param metafileName A character string specifying the name of the metadata file, ignore if metaContain = true
#' @param metaContain A logical value indicating whether metadata is contained in the data file if false, metadata is in separate file
#' @param oneDataAnalType The type of analysis to perform on the one-data setup.
#' @param path The path to the files if they are located in a different directory.
#'
#' @return A processed dataset object containing expression data and metadata.
#'
#' @author Guangyan Zhou \email{guangyan.zhou@mail.mcgill.ca}
#' @details Additional details about the function, if needed.
#'
#' @examples
#' \dontrun{
#' ReadTabExpressData(fileName = "expression_data.csv", metafileName = "metadata.csv",
#'                    metaContain = TRUE, oneDataAnalType = "default", path = "")
#' }
#'
#' @export
#' @license MIT License

.toolFormatLabels <- c(maxquant = "MaxQuant", diann = "DIA-NN", fragpipe = "FragPipe",
                       spectronaut = "Spectronaut", skyline = "Skyline")

# Identify which search tool exported a table from its header alone, so a file
# uploaded on the wrong tab can be reported as such instead of failing deep
# inside the reader. Returns list(formats, evidence) - formats is a character
# vector of matching tool keys (empty when nothing is recognised) and evidence
# maps each key to the header columns that identified it.
.sniffToolFormat <- function(filePath) {
  cols <- tryCatch(names(data.table::fread(filePath, nrows = 0, header = TRUE,
                                           check.names = FALSE, showProgress = FALSE)),
                   error = function(e) NULL)
  if (length(cols) == 0) return(list(formats = character(0), evidence = list()))
  key <- gsub("[^a-z0-9]", "", tolower(cols))
  ev <- list()

  # Spectronaut: R./PG./PEP./EG./FG./F. prefixed columns, or wide pivot
  # quantities such as "[1] run.htrms.PG.Quantity"
  spec.named <- cols[cols %in% c("PG.ProteinAccessions", "PG.ProteinGroups", "PG.ProteinNames",
                                 "PG.Genes", "R.FileName", "R.Condition", "EG.ModifiedSequence",
                                 "EG.PrecursorId", "FG.Quantity", "F.PeakArea", "PG.Quantity",
                                 "PEP.StrippedSequence")]
  spec.wide <- grep("\\.(PG|PEP|EG|FG)\\.(Quantity|MS1Quantity|MS2Quantity|TotalQuantity)", cols, value = TRUE)
  if (length(spec.named) >= 2 || length(spec.wide) > 0) ev$spectronaut <- c(spec.named, spec.wide)

  # DIA-NN: Protein.Group/Protein.Ids plus one of its other dotted columns
  di.id <- cols[cols %in% c("Protein.Group", "Protein.Ids")]
  di.other <- cols[cols %in% c("Protein.Names", "Genes", "First.Protein.Description",
                               "Precursor.Id", "Stripped.Sequence", "Modified.Sequence")]
  if (length(di.id) > 0 && length(di.other) > 0) ev$diann <- c(di.id, di.other)

  # MaxQuant: space-separated proteinGroups/evidence/peptides columns
  mq <- c(cols[cols %in% c("Protein IDs", "Majority protein IDs", "Majority.protein.IDs",
                           "Raw file", "Leading razor protein")],
          grep("^LFQ[ .]intensity[ .]", cols, value = TRUE))
  if (length(mq) > 0) ev$maxquant <- mq

  # FragPipe: combined_protein / combined_peptide tables
  fp <- c(cols[cols %in% c("Protein ID", "Entry Name", "Combined Total Peptides",
                           "Combined Spectral Count", "Protein Probability")],
          grep(" MaxLFQ Intensity$", cols, value = TRUE))
  if (length(fp) > 0) ev$fragpipe <- fp

  # Skyline MSstats-style transition report
  if (all(c("proteinname", "peptidemodifiedsequence") %in% key) &&
      any(c("filename", "replicatename") %in% key) && any(c("area", "totalarea") %in% key)) {
    ev$skyline <- cols[key %in% c("proteinname", "peptidemodifiedsequence")]
  }

  list(formats = names(ev), evidence = ev)
}

# Message for a file whose header belongs to a different tool than the
# selected upload tab; NULL when the header is consistent or unrecognised.
.wrongTabMessage <- function(filePath, dataFormat) {
  sniff <- .sniffToolFormat(filePath)
  if (length(sniff$formats) == 0 || dataFormat %in% sniff$formats) return(NULL)
  # The Skyline tab is not offered in the UI, so do not point users at it
  other <- setdiff(sniff$formats, "skyline")
  if (length(other) == 0) return(NULL)
  detected <- other[1]
  shown <- head(unique(sniff$evidence[[detected]]), 3)
  selected <- if (dataFormat %in% names(.toolFormatLabels)) .toolFormatLabels[[dataFormat]] else "Generic Tables"
  paste0("This file looks like a ", .toolFormatLabels[[detected]], " export (columns such as ",
         paste(shown, collapse = ", "), "), but it was uploaded on the ", selected,
         " tab. Please upload it on the ", .toolFormatLabels[[detected]], " Outputs tab instead.")
}

# Java shows only the first element of current.msg, so an upload error must
# replace earlier (info) messages rather than be appended after them.
.setUploadErrMsg <- function(msg) {
  msgSet <- readSet(msgSet, "msgSet")
  msgSet$current.msg <- msg
  saveSet(msgSet, "msgSet")
  message("[ERROR] ", msg)
}

ReadTabExpressData <- function(fileName, metafileName="",metaContain="true",oneDataAnalType="default", path="", dataFormat="default") {
  try(RecordRCommand(paste0("ReadTabExpressData(\"", fileName, "\")")), silent = TRUE)
  #msg("[ReadTabExpressData] start file=", fileName, " metaContain=", metaContain, " path=", path, " dataFormat=", dataFormat)
  # An explicit tool tab wins over file-name guessing: a Spectronaut report that
  # happens to be named "diann_..." must not be routed to the DIA-NN reader.
  tool.tab <- dataFormat %in% names(.toolFormatLabels)
  if (tool.tab) {
    wrong.tab <- .wrongTabMessage(paste0(path, fileName), dataFormat)
    if (!is.null(wrong.tab)) {
      .setUploadErrMsg(wrong.tab)
      return(0)
    }
  }
  n.msg.before <- length(readSet(msgSet, "msgSet")$current.msg)
  is.maxquant <- dataFormat == "maxquant" || (!tool.tab && grepl("proteinGroups", fileName, ignore.case = TRUE))
  is.fragpipe <- dataFormat == "fragpipe" || (!tool.tab && (grepl("fragpipe", fileName, ignore.case = TRUE) || grepl("fragpipe", metafileName, ignore.case = TRUE)))
  is.diann <- dataFormat == "diann" || (!tool.tab && (grepl("diann", fileName, ignore.case = TRUE) || grepl("diann", metafileName, ignore.case = TRUE)))
  is.spectronaut <- dataFormat == "spectronaut" || (!tool.tab && grepl("spectronaut", fileName, ignore.case = TRUE))
  is.skyline <- dataFormat == "skyline" || (!tool.tab && (grepl("skyline", fileName, ignore.case = TRUE) || grepl("skyline", metafileName, ignore.case = TRUE)))

  if (is.maxquant) {
    #msg("[ReadTabExpressData] MaxQuant format detected")
    mx.opts <- getOption("pa.maxquant.opts", list(quantType = "lfq", removeContaminants = TRUE, removeDecoys = TRUE))
    # evidence.txt is a long, run-resolved MaxQuant export. Detect it from the
    # header because the filename may be changed by an upload client.
    mq.header <- try(names(data.table::fread(paste0(path, fileName), nrows = 0,
                                             header = TRUE, check.names = FALSE)), silent = TRUE)
    is.evidence <- !inherits(mq.header, "try-error") &&
      all(c("Raw file", "Intensity") %in% mq.header) &&
      any(c("Modified sequence", "Sequence") %in% mq.header)
    # Route to appropriate reader based on quantType
    qtype <- if (!is.null(mx.opts$quantType)) tolower(mx.opts$quantType) else "lfq"
    if (is.evidence) {
      dataSet <- .readMaxQuantEvidence(paste0(path, fileName), mx.opts)
    } else if (qtype == "peptide") {
      # Use peptide-level reader for peptides.txt
      #msg("[ReadTabExpressData] Using peptide-level reader for MaxQuant (quantType=", qtype, ")")
      dataSet <- .readMaxQuantPeptides(paste0(path, fileName), mx.opts)
    } else {
      # Use protein-level reader for proteinGroups.txt (lfq, ibaq, intensity)
      #msg("[ReadTabExpressData] Using protein-level reader for MaxQuant (quantType=", qtype, ")")
      dataSet <- .readMaxQuantProteinGroups(paste0(path, fileName), mx.opts)
    }
    if (is.null(dataSet)) {
      #msg("[ReadTabExpressData] MaxQuant reader failed; falling back to standard reader")
      dataSet <- .readTabData(paste0(path, fileName))
    } else {
      #msg("[ReadTabExpressData] MaxQuant data loaded with meta.info rows=", nrow(dataSet$meta.info$meta.info))
      metaContain <- "false"  # metadata loaded by MaxQuant reader
    }
  } else if (is.fragpipe) {
  fp.opts <- getOption("pa.fragpipe.opts", list(quantType = "protein_maxlfq", removeContaminants = TRUE, minProb = NA, minPeptides = NA))
  # Route to appropriate reader based on quantType
  qtype <- if (!is.null(fp.opts$quantType)) fp.opts$quantType else "protein_maxlfq"
  if (qtype == "peptide") {
    # Use peptide-level reader for combined_peptide.tsv or combined_ion.tsv
    #msg("[ReadTabExpressData] Using peptide-level reader for FragPipe (quantType=", qtype, ")")
    dataSet <- .readFragpipePeptide(paste0(path, fileName), paste0(path, metafileName), fp.opts)
  } else {
    # Use protein-level reader for combined_protein.tsv
    #msg("[ReadTabExpressData] Using protein-level reader for FragPipe (quantType=", qtype, ")")
    dataSet <- .readFragpipeLfq(paste0(path, fileName), paste0(path, metafileName), fp.opts)
  }
  metaContain <- "false"  # metadata loaded separately
  } else if (is.diann) {
    di.opts <- getOption("pa.diann.opts", list(fileType = "protein_matrix", qvalueFilter = TRUE))
    dataSet <- .readDiannReport(paste0(path, fileName), paste0(path, metafileName), di.opts)
    metaContain <- "false"  # metadata loaded separately
  } else if (is.skyline) {
    sky.opts <- getOption("pa.skyline.opts", list(removeStandards = TRUE, censorTruncated = TRUE))
    dataSet <- .readSkylineReport(paste0(path, fileName), sky.opts)
    metaContain <- "false"  # Condition/BioReplicate come from the report itself
  } else if (is.spectronaut) {
    spec.opts <- getOption("pa.spectronaut.opts",
                           list(inputType = "peptide", featureLevel = "fragment", normArea = FALSE))
    dataSet <- .readSpectronaut(paste0(path, fileName), spec.opts)
    metaContain <- "false"  # metadata inferred from sample names
  } else {
    dataSet <- .readTabData(paste0(path, fileName));
  }
  if(is.null(dataSet)){
    # Several readers return NULL without explaining why; never leave the user
    # with an empty error box.
    if (length(readSet(msgSet, "msgSet")$current.msg) <= n.msg.before) {
      fmt.label <- if (tool.tab) .toolFormatLabels[[dataFormat]] else "a data table"
      .setUploadErrMsg(paste0("Could not read this file as ", fmt.label,
                              if (tool.tab) " output" else "",
                              ". Please check that you uploaded the right file on the right tab."))
    }
    return(0);
  }  
  datOrig <- dataSet$data_orig;

  row.num <- nrow(datOrig);
  col.num <- ncol(datOrig);
   if(row.num > 100){
       row.num <- 100;
   }
   if(col.num > 10){
        col.num <- 10;
   }

   write.csv(sanitizeSmallNumbers(datOrig[1:row.num, 1:col.num]), file="raw_dataview.csv");  

  use.external.meta <- (!is.null(metafileName) && nchar(metafileName) > 0)
  use.reader.meta <- !is.null(dataSet$meta.info) && (is.fragpipe || is.diann)

  if (use.reader.meta) {
    # Format-specific readers parse metadata according to their own conventions
    # (for example FragPipe experiment_annotation.tsv sample_name/condition columns).
    # Re-reading the same file with the generic parser can collapse conditions to
    # sample IDs and break downstream group comparisons.
    meta.info <- dataSet$meta.info;
    metaContain <- "false";
  } else if (use.external.meta) {
    #msg("[ReadTabExpressData] external metadata provided; loading meta file (metaContain=", metaContain, ")")
    meta.info <- .readMetaData(metafileName, dataSet$data_orig, metaContain)
  } else if (!is.null(dataSet$meta.info)) {
    #msg("[ReadTabExpressData] using meta.info injected by reader; metaContain set to false")
    meta.info <- dataSet$meta.info;
    metaContain <- "false";
  } else if (metaContain == "true") {
    #msg("[ReadTabExpressData] calling .readMetaData with metaContain=", metaContain, " metaFile=", metafileName)
    meta.info <- .readMetaData(metafileName,dataSet$data_orig,metaContain);
  } else {
    #msg("[ReadTabExpressData] no meta provided; synthesizing metadata from column names.")
    meta.info <- .synthesizeMetaFromRuns(colnames(dataSet$data));
  }
  if (is.null(meta.info) || is.null(meta.info$meta.info)) {
    if (!is.null(meta.info) && is.data.frame(meta.info)) {
      # Wrap plain data.frame metadata into expected list structure
      meta.df <- meta.info
      disc.inx <- setNames(rep(TRUE, ncol(meta.df)), colnames(meta.df))
      cont.inx <- setNames(rep(FALSE, ncol(meta.df)), colnames(meta.df))
      meta.info <- list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx)
    }
  }
  if (is.null(meta.info) || is.null(meta.info$meta.info)) {
    #msg("[ReadTabExpressData][WARN] meta.info missing; synthesizing from run/sample names.")
    meta.info <- .synthesizeMetaFromRuns(colnames(dataSet$data));
  }

  # Normalize metadata slots so downstream Java/JSF always see data frames and index vectors
  meta.df <- as.data.frame(meta.info$meta.info, stringsAsFactors = FALSE);
  meta.df[] <- lapply(meta.df, function(col) { factor(col) });
  rownames(meta.df) <- rownames(meta.info$meta.info);
  meta.info$meta.info <- meta.df;
  dataSet$meta.info <- meta.df;
  dataSet$cont.inx <- meta.info$cont.inx;
  dataSet$disc.inx <- meta.info$disc.inx;
  
  # Persist a legacy-friendly matrix for in-house processing (avoid MSstats normalization by default)
  if (dataSet$type == "prot") {
    prot.mat <- dataSet$data;
    if (!is.null(prot.mat)) {
      ov_qs_save(prot.mat, "int.mat.qs");
      ov_qs_save(prot.mat, "data.raw.qs");
      fast.write(sanitizeSmallNumbers(prot.mat), file="data_original.csv");
    }
    # NOTE: pepcount will be saved later after data filtering/alignment
  } else {
    ov_qs_save(dataSet$data, "data.raw.qs");
    fast.write(sanitizeSmallNumbers(dataSet$data), file="data_original.csv");
  }
  
  # Check metadata to determine if it resembles a "dose" pattern with at least 3 replicates per group
  metadata <- meta.info$meta.info
  if(is.null(oneDataAnalType) || oneDataAnalType == "") {
    if(is.numeric(metadata[, 1]) && length(unique(metadata[, 1])) > 1) {
      # Check if values consistently increase without requiring a fixed increment size
      sorted_values <- sort(unique(metadata[, 1]))
      consistent_increase <- all(diff(sorted_values) > 0)
      
      # Check if each unique value has at least 3 replicates
      replicate_counts <- table(metadata[, 1])
      sufficient_replicates <- all(replicate_counts >= 3)
      
      # If values consistently increase and each group has at least 3 replicates, assume dose
      if(consistent_increase && sufficient_replicates) {
        oneDataAnalType <- "dose"
      } else {
        oneDataAnalType <- "default"
      }
    } else {
      oneDataAnalType <- "default"
    }
  }
  
  msgSet <- readSet(msgSet, "msgSet");
  paramSet <- readSet(paramSet, "paramSet");
  paramSet$data.format <- if (!is.null(dataSet$format)) dataSet$format else "text";
  paramSet$has.lod <- !is.null(dataSet$lod);
  paramSet$isMetaContain <- metaContain
  paramSet$oneDataAnalType <- oneDataAnalType;
  
  # clean memory
  dataSet$data_orig <- NULL; 

  # rename data to data.orig
  int.mat <- dataSet$data;
  matched.cols <- colnames(int.mat)[colnames(int.mat) %in% rownames(meta.info$meta.info)]
  int.mat <- int.mat[, matched.cols, drop = FALSE]
  if (ncol(int.mat) == 0) {
    #msg("[ReadTabExpressData][ERROR] No columns matched between expression matrix and metadata runs.")
    msgSet$current.msg <- "No samples matched between expression matrix and metadata.";
    saveSet(msgSet, "msgSet");
    return(0);
  }
  # align to metadata order; a metadata row the data lacks is dropped, not kept as an empty sample
  meta.info$meta.info <- meta.info$meta.info[rownames(meta.info$meta.info) %in% matched.cols, , drop = FALSE]
  int.mat <- int.mat[, match(rownames(meta.info$meta.info), colnames(int.mat)), drop = FALSE]
  #msg("[ReadTabExpressData] aligned intensity dims=", paste(dim(int.mat), collapse = "x"),
  #        " meta rows=", nrow(meta.info$meta.info), " meta cols=", ncol(meta.info$meta.info))
  dataSet$data <- NULL;
  dataSet$name <- fileName;
  if (nrow(int.mat) == 0 || ncol(int.mat) == 0) {
    msgSet$current.msg <- "Expression matrix is empty after aligning to metadata.";
    saveSet(msgSet, "msgSet");
    return(0);
  }
  ov_qs_save(int.mat, "int.mat.qs");
  msg <- paste("a total of ", ncol(int.mat), " samples and ", nrow(int.mat), " features were found");
  # remove NA, null
  # OPTIMIZED: Use rowSums instead of apply for 60-100x speedup
  row.nas <- rowSums(is.na(int.mat)|is.null(int.mat));
  #good.inx<- row.nas/ncol(int.mat) < 0.5;
  #if(sum(!good.inx) > 0){
  #  int.mat <- int.mat[good.inx,];
  #  msg <- c(msg, paste("removed ", sum(!good.inx), " features with over 50% missing values"));
  #}
  
  finite_vals <- int.mat[is.finite(int.mat)];
  if (length(finite_vals) == 0) {
    msgSet$current.msg <- "All intensity values are missing or non-finite after filtering.";
    saveSet(msgSet, "msgSet");
    return(0);
  }
  minVal <- min(finite_vals, na.rm=TRUE);
  na.inx <- is.na(int.mat);

  # Store original missing value count BEFORE imputation for later reporting. A zero is a missing value unless the person said a zero is
  # a value (the session's zero rule, pa.zeros.missing): the MaxQuant, DIA-NN and FragPipe peptide readers turn zeros into NA before
  # this line, the FragPipe protein reader keeps them as zeros for the imputation step to read the same way, so they are counted here
  # too. Counting NA alone put "Total missing percentage: 0.00%" on the data check of a FragPipe LFQ table with 47.8% of its values
  # missing. Only the count: the values are left as they are.
  original.missing.count <- .paMissingCount(int.mat);
  paramSet$original.missing.count <- original.missing.count;
  saveSet(paramSet, "paramSet");

  # Save original data WITH missing values for QC plots (before imputation)
  ov_qs_save(int.mat, "data.with.missing.qs");

  if(sum(na.inx) > 0){
    ## experiment hook (benchmarks; default off): PA_NO_LOAD_FILL=1 preserves
    ## missing values at load so downstream na.rm summarization and the
    ## user-selected imputation step see the real missingness, instead of the
    ## legacy silent min/2 fill applied here.
    floor.val <- .load_fill_floor(minVal);
    if (!is.na(floor.val)) int.mat[na.inx] <- floor.val;   # NA: missing values are kept for the imputation step to decide
    # msg <- c(msg, "the remaining", sum(na.inx), "missing variables were replaced with data min");
  }
  if (nrow(int.mat) == 0 || ncol(int.mat) == 0) {
    msgSet$current.msg <- "No features or samples remain after filtering missing values.";
    saveSet(msgSet, "msgSet");
    return(0);
  }
  #msg("[ReadTabExpressData] dims after pruning missing values: ", paste(dim(int.mat), collapse = "x"))
  msgSet$current.msg <- paste(msg, collapse="; ");
  #res <- RemoveDuplicates(int.mat, "mean", quiet=T, paramSet, msgSet);Gene-level summarization
  data.proc <- int.mat #res[[1]];
  #msgSet <- res[[2]];
  paramSet$smpl.num <- ncol(data.proc);
  
  metadata <- meta.info$meta.info;
  dataSet$meta.info <- metadata;
  if(oneDataAnalType == "dose"){
    # re-order everything numerically by dose
    dose <- as.numeric(gsub(".*_", "", as.character(metadata[,1])))
    int.mat <- int.mat[ ,order(dose)]
    meta.reorder <- as.data.frame(metadata[order(dose),])
    colnames(meta.reorder) <- colnames(metadata)
    rownames(meta.reorder) <- rownames(meta.info$meta.info)[order(dose)]
    dataSet$meta.info <- meta.reorder
    
    # re-level the factor to be numeric instead of alphabetic
    dataSet$meta.info[,1] <- format(as.numeric(as.character(dataSet$meta.info[,1])), scientific = FALSE) # remove scientific notation
    dataSet$meta.info[,1] <- gsub(" ", "", dataSet$meta.info[,1])
    dataSet$meta.info[,1] <- factor(dataSet$meta.info[,1], levels = unique(dataSet$meta.info[,1]))
    
    # rename data to data.orig
    data.proc <- int.mat;
    paramSet$dataSet$meta.info <- dataSet$meta.info;
    dataSet$cls <- dataSet$meta.info[,1];
    dataSet$data <- NULL;
    dataSet$listData <- FALSE;
    
    dataSet$imgSet <- list();
    dataSet$reportSummary <- list();
    
  }
  
  # merge duplicate protein/feature IDs (user-selected statistic) so downstream
  # DE never hits duplicate rownames
  if (anyDuplicated(rownames(data.proc)) && exists("ov_merge_duplicate_features")) {
    dres <- ov_merge_duplicate_features(data.proc);
    if (!is.null(dres$data)) {
      data.proc <- dres$data;
      msgSet$current.msg <- paste0(msgSet$current.msg, "; ", dres$msg);
    } else {
      AddErrMsg(dres$msg);
      return(0);
    }
  }

  # save processed data for download user option
  data.proc <- sanitizeSmallNumbers(data.proc);
  fast.write(sanitizeSmallNumbers(data.proc), file="data_original.csv");
  ov_qs_save(data.proc, "data.raw.qs");
  dataSet$data.norm  <- data.proc;
  metaInx = which(rownames(dataSet$meta.info) %in% colnames(data.proc))
  
  paramSet$dataSet <- list();
  meta.types <- rep("disc", ncol(dataSet$meta.info));
  meta.types[meta.info$cont.inx] <- "cont";
  names(meta.types) <- colnames(dataSet$meta.info);

  paramSet$dataSet$meta.types <- meta.types;
  paramSet$dataSet$meta.info <- dataSet$metaOrig <- dataSet$meta.info[metaInx,,drop=F]
  paramSet$dataSet$disc.inx <- dataSet$disc.inx <-dataSet$disc.inx.orig <- meta.info$disc.inx
  paramSet$dataSet$cont.inx <- dataSet$cont.inx <-dataSet$cont.inx.orig  <- meta.info$cont.inx
  
  meta.types <- rep("disc", ncol(dataSet$meta.info));
  meta.types[meta.info$cont.inx] <- "cont";
  names(meta.types) <- colnames(dataSet$meta.info);
  dataSet$meta.types <-meta.types;
  paramSet$anal.type <- "onedata";
  if (is.null(paramSet$data.idType) || paramSet$data.idType == "") {
    paramSet$data.idType <- "NA";
  }
  paramSet$partialToBeSaved <- c(paramSet$partialToBeSaved, fileName);
  paramSet$jsonNms$dataName <- fileName;
  paramSet$dataName <- fileName;

  # Build an MSstats-ready long-format table for downstream proteomics processing.
  # For peptide-level inputs the rownames of data.proc are peptides, so the
  # peptide-to-protein map is required to fill ProteinName correctly.
  # IMPORTANT: use the pre-fill snapshot (data.with.missing.qs), not data.proc --
  # the load-time min/2 fill above would otherwise turn every censored missing
  # value into a fake floor measurement, which defeats MSstats' censored-value
  # model (MBimpute) and grossly inflates fold changes for on/off proteins.
  msstats.mat <- data.proc;
  if (file.exists("data.with.missing.qs")) {
    wm <- tryCatch(ov_qs_read("data.with.missing.qs"), error = function(e) NULL);
    if (is.matrix(wm) && !is.null(rownames(wm)) && ncol(wm) == ncol(data.proc)) {
      msstats.mat <- wm;
    }
  }
  msstats.input <- .buildMSstatsInput(int.mat = msstats.mat,
                                      metadata = dataSet$meta.info,
                                      fileName = fileName,
                                      pep.map = dataSet$prot.map);
  if (!is.null(msstats.input)) {
    ov_qs_save(msstats.input, "msstats_input.qs");
    fast.write(msstats.input, file = "msstats_input.csv");
    paramSet$dataSet$msstats.input <- "msstats_input.qs";
  }

  # Persist peptide-to-protein map for peptide-level data summarization (shadow save for Arrow)
  if (!is.null(dataSet$prot.map)) {
    shadow_save(dataSet$prot.map, "peptide_to_protein_map.qs");
    #msg("[ReadTabExpressData] Saved peptide-to-protein map: ", nrow(dataSet$prot.map), " peptides mapped")
  } else if (file.exists("peptide_to_protein_map.qs")) {
    file.remove("peptide_to_protein_map.qs")
  }

  # Save peptide/PSM counts aligned with final processed data (for DEqMS)
  if (!is.null(dataSet$pepcount) && dataSet$type == "prot") {
    #msg("[ReadTabExpressData] Aligning and saving pepcount for DEqMS")
    # Align pepcount with final data.proc rownames
    pepcount_aligned <- dataSet$pepcount[rownames(data.proc)]
    # Handle any missing values (proteins that were filtered out)
    pepcount_aligned[is.na(pepcount_aligned)] <- 1
    #msg("[ReadTabExpressData] DEBUG: Original pepcount length=", length(dataSet$pepcount))
    #msg("[ReadTabExpressData] DEBUG: Aligned pepcount length=", length(pepcount_aligned))
    #msg("[ReadTabExpressData] DEBUG: data.proc rows=", nrow(data.proc))
    #msg("[ReadTabExpressData] DEBUG: pepcount range: ", min(pepcount_aligned, na.rm=TRUE), " - ", max(pepcount_aligned, na.rm=TRUE))
    #msg("[ReadTabExpressData] DEBUG: pepcount unique values: ", length(unique(pepcount_aligned)))
    #msg("[ReadTabExpressData] DEBUG: First 10 values: ", paste(head(pepcount_aligned, 10), collapse=", "))
    ov_qs_save(pepcount_aligned, "pepcount.qs");
  } else if (is.null(dataSet$pepcount)) {
    #msg("[ReadTabExpressData] INFO: dataSet$pepcount is NULL - no peptide counts available")
  }

  saveSet(paramSet, "paramSet");
  saveSet(msgSet, "msgSet");
  return(RegisterData(dataSet));
}

.readMSstatsLong <- function(filePath) {
  msgSet <- readSet(msgSet, "msgSet");
  if (!file.exists(filePath)) {
    return(NULL);
  }
  # Peek header to see if it looks like MSstats long
  header <- try(readLines(filePath, n = 1), silent = TRUE);
  if (inherits(header, "try-error")) {
    return(NULL);
  }
  required <- c("ProteinName", "Run", "Condition", "BioReplicate", "Intensity");
  cols0 <- strsplit(header, "[,\t]")[[1]];
  if (!all(required %in% cols0)) {
    return(NULL);
  }
  #msg("[MSstats-long] reading ", filePath)
  dat <- try(data.table::fread(filePath, header = TRUE, check.names = FALSE, data.table = FALSE));
  if (inherits(dat, "try-error")) {
    msgSet$current.msg <- "Failed to read MSstats long-format file.";
    saveSet(msgSet, "msgSet");
    return(NULL);
  }
  if (!all(required %in% colnames(dat))) {
    msgSet$current.msg <- "MSstats long-format file missing required columns.";
    saveSet(msgSet, "msgSet");
    return(NULL);
  }
  value.col <- if ("LogIntensities" %in% colnames(dat)) "LogIntensities" else "Intensity";
  if (!requireNamespace("reshape2", quietly = TRUE)) {
    msgSet$current.msg <- "reshape2 package not available to reshape MSstats long-format.";
    saveSet(msgSet, "msgSet");
    return(NULL);
  }
  # MSstats long tables commonly contain several peptide/transition features for
  # each protein and run. reshape2::dcast() defaults to length() when keys are
  # duplicated, which silently turns intensities into feature counts. Collapse
  # duplicates explicitly and deterministically instead.
  wide <- reshape2::dcast(
    dat,
    ProteinName ~ Run,
    value.var = value.col,
    fun.aggregate = function(x) {
      x <- suppressWarnings(as.numeric(x));
      if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
    },
    fill = NA_real_
  );
  int.mat <- as.matrix(wide[, -1, drop = FALSE]);
  storage.mode(int.mat) <- "numeric";
  rownames(int.mat) <- wide$ProteinName;
  # Build metadata from Condition/BioReplicate per Run
  meta.df <- unique(dat[, c("Run", "Condition", "BioReplicate")]);
  if (anyDuplicated(meta.df$Run)) {
    msgSet$current.msg <- "MSstats long-format file maps at least one Run to multiple Condition/BioReplicate values.";
    saveSet(msgSet, "msgSet");
    return(NULL);
  }
  rownames(meta.df) <- meta.df$Run;
  meta.df$Run <- NULL;
  disc.inx <- rep(TRUE, ncol(meta.df)); names(disc.inx) <- colnames(meta.df);
  cont.inx <- rep(FALSE, ncol(meta.df)); names(cont.inx) <- colnames(meta.df);
  # Order matrix columns to match metadata row order
  run.order <- intersect(rownames(meta.df), colnames(int.mat));
  int.mat <- int.mat[, run.order, drop = FALSE];
  meta.df <- meta.df[run.order, , drop = FALSE];
  meta.list <- list(meta.info = meta.df, cont.inx = cont.inx, disc.inx = disc.inx);
  # Unique-peptide counts per protein (from the pre-aggregation long rows) so
  # DEqMS's count-based variance model can engage on MSstats-long uploads.
  pepcount <- NULL;
  if ("PeptideSequence" %in% colnames(dat)) {
    pc <- tapply(as.character(dat$PeptideSequence), as.character(dat$ProteinName),
                 function(x) length(unique(x)));
    pepcount <- setNames(as.integer(pc), names(pc));
  }
  #msg("[MSstats-long] matrix dims: ", paste(dim(int.mat), collapse = "x"))
  list(
    name = basename(filePath),
    data_orig = dat,
    data = int.mat,
    type = "prot",
    meta.info = meta.list,
    format = "msstats-long",
    aggregation = "median",
    pepcount = pepcount
  );
}

# Synthesize minimal metadata when missing
.synthesizeMetaFromRuns <- function(run.names) {
  if (is.null(run.names) || length(run.names) == 0) {
    return(list(meta.info = data.frame(Condition = factor(), row.names = character(0)),
                disc.inx = c(Condition = TRUE),
                cont.inx = c(Condition = FALSE)))
  }
  cond.vec <- run.names;
  meta.df <- data.frame(Condition = factor(cond.vec), row.names = run.names, stringsAsFactors = FALSE);
  disc.inx <- c(Condition = TRUE);
  cont.inx <- c(Condition = FALSE);
  list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx);
}

#read annotation table file when user selects custom annotdataSet$meta.info <-ation option
ReadAnnotationTable <- function(fileName) {
  anot.data <- .readDataTable(fileName);
  msgSet <- readSet(msgSet, "msgSet");
  
  if(length(colnames(anot.data)) != 3){
    msgSet$current.msg <- "Please make sure the annotation contains exactly 3 columns";
  }
  colnames(anot.data) = c("gene_id", "symbol", "name");
  ov_qs_save(anot.data, "anot_table.qs");
  saveSet(msgSet, "msgSet");
  return(1);
}

# Internal helper: convert wide expression matrix + metadata to MSstats long format
.buildMSstatsInput <- function(int.mat, metadata, fileName, pep.map = NULL) {
  if (is.null(int.mat) || is.null(metadata)) {
    return(NULL)
  }

  # For peptide-level inputs the matrix rownames are peptides/precursors;
  # resolve their parent proteins through the peptide-to-protein map so
  # MSstats sees real protein groups (ProteinName) with multiple features.
  # Two MSstats-converter conventions are applied to mirror
  # MaxQtoMSstatsFormat defaults (verified to be required for benchmark
  # parity with the published MSstats iPRG-2015 result):
  #   - useUniquePeptide: drop peptides shared between protein groups
  #     (the map's optional Shared column, recorded at read time)
  #   - removeFewMeasurements: drop features observed in fewer than 3 runs
  protein.names <- rownames(int.mat)
  if (!is.null(pep.map) && is.data.frame(pep.map) && ncol(pep.map) >= 2) {
    pm <- pep.map[, 1:2]
    colnames(pm) <- c("Peptide", "Protein")
    mapped <- pm$Protein[match(rownames(int.mat), pm$Peptide)]
    if (sum(!is.na(mapped)) > 0.5 * nrow(int.mat)) {
      keep <- !is.na(mapped)
      if ("Shared" %in% colnames(pep.map)) {
        shared <- pep.map$Shared[match(rownames(int.mat), pm$Peptide)]
        keep <- keep & !(shared %in% TRUE)
      }
      int.mat <- int.mat[keep, , drop = FALSE]
      protein.names <- as.character(pm$Protein[match(rownames(int.mat), pm$Peptide)])
    }
  }
  few <- rowSums(is.finite(as.matrix(int.mat))) < 3
  if (any(few) && sum(few) < nrow(int.mat)) {
    int.mat <- int.mat[!few, , drop = FALSE]
    protein.names <- protein.names[!few]
  }

  runs <- colnames(int.mat);
  if (is.null(runs)) {
    return(NULL)
  }

  # Ensure metadata rows match runs
  shared <- intersect(runs, rownames(metadata));
  if (length(shared) == 0) {
    return(NULL)
  }
  runs <- shared

  # Pick first metadata column as condition; fall back to "Condition"
  cond.col <- metadata[runs, 1, drop = TRUE];
  if (is.null(cond.col)) {
    cond.col <- rep("Condition", length(runs));
  }

  # BioReplicate defaults to sample name
  bio.rep <- rownames(metadata)[match(runs, rownames(metadata))];
  if (is.null(bio.rep)) {
    bio.rep <- runs;
  }

  # Expand to long format
  long.df <- data.frame(
    ProteinName = rep(protein.names, times = length(runs)),
    PeptideSequence = rep(rownames(int.mat), times = length(runs)),
    PrecursorCharge = NA_integer_,
    FragmentIon = NA_character_,
    ProductCharge = NA_integer_,
    IsotopeLabelType = "L",
    Condition = rep(cond.col, each = nrow(int.mat)),
    BioReplicate = rep(bio.rep, each = nrow(int.mat)),
    Run = rep(runs, each = nrow(int.mat)),
    Intensity = as.numeric(c(int.mat[, runs, drop = FALSE])),
    stringsAsFactors = FALSE
  );

  # Remove rows with missing intensity
  long.df <- long.df[!is.na(long.df$Intensity), , drop = FALSE];

  # Add source name for traceability
  attr(long.df, "source_file") <- fileName;

  return(long.df);
}


ReadCustomLib <- function(fileName) {
  # Load the msgSet and paramSet objects
  msgSet <- readSet(msgSet, "msgSet")
  paramSet <- readSet(paramSet, "paramSet")
  
  paramSet$init.lib <- "custom";
  org <- paramSet$data.org
  idType <- paramSet$data.idType
  
  # Sanity check: Ensure the file exists
  if (!file.exists(fileName)) {
    msgSet$current.msg <- paste("Error: Gene set file", fileName, "not found.")
    saveSet(msgSet, "msgSet")
    return(0)
  }
  
  # Read the file into a character vector, line by line
  gene_data <- readLines(fileName)
  
  # Sanity check: Ensure the file is not empty
  if (length(gene_data) == 0) {
    msgSet$current.msg <- "Error: The input gene set file is empty."
    saveSet(msgSet, "msgSet")
    return(0)
  }
  
  # Step 1: Get the universe of all features across all sets
  universe_features <- unlist(lapply(gene_data, function(line) {
    line_parts <- strsplit(line, "\t+")[[1]]
    return(line_parts[-1])  # Return only the features, exclude the set name
  }))
  
  # Step 2: Perform ID conversion if idType is not "NA"
  if (idType != "NA") {
    # Perform ID conversion on the entire universe of features
    converted_universe <- .doAnnotation(universe_features, idType, paramSet)
    converted_universe <- unname(converted_universe)
    
    # Create a mapping of original gene IDs to converted IDs (for subsetting later)
    universe_map <- setNames(converted_universe, universe_features)
    
    if(!file.exists("symbol.map.qs")){
      if(idType %in% c("s2f", "generic", "ko")){
        symbol.map <- .doGeneIDMapping(anot.id, idType, paramSet, "matrix");
      }else{
        symbol.map <- .doGeneIDMapping(anot.id, "entrez", paramSet, "matrix");
      }
      symbol.map <- symbol.map[which(symbol.map$gene_id %in% anot.id),];
      saveDataQs(symbol.map, "symbol.map.qs", paramSet$anal.type, dataName);
      
    }
    
  } else {
    # If no ID conversion, keep the original gene IDs as the universe map
    universe_map <- setNames(universe_features, universe_features)
    symbol.map <- data.frame(gene_id=universe_features,symbol=universe_features);
    saveDataQs(symbol.map, "symbol.map.qs", paramSet$anal.type, dataName);
  }
  
  
  # Step 3: Initialize an empty list to store gene sets by cell line
  gene_set_list <- list()
  
  # Step 4: Loop through each line and use the pre-processed universe map
  for (line in gene_data) {
    # Split the line by tabs
    line_parts <- strsplit(line, "\t+")[[1]]
    
    # Sanity check: Ensure the line has at least one gene
    if (length(line_parts) < 2) {
      msgSet$current.msg <- paste("Error: Gene set for", line_parts[1], "is missing gene entries.")
      saveSet(msgSet, "msgSet")
      return(0)
    }
    
    # The first part is the set (e.g., cell line), the rest are the features
    set_name <- line_parts[1]
    features <- line_parts[-1]  # Everything after the first element
    
    # Step 5: Subset the universe map to get the converted IDs (or original IDs if no conversion)
    converted_ids <- universe_map[features]
    
    # Filter out any NA values (unmatched IDs)
    hit_inx <- !is.na(converted_ids)
    
    # Store the successfully converted IDs (or original IDs) for the gene set
    gene_set_list[[set_name]] <- converted_ids[hit_inx]
  }
  
  # Step 6: Save the gene set list into a .qs file
  ov_qs_save(gene_set_list, "custom_lib.qs")
  
  # Update paramSet with the custom library file name
  paramSet$custom.lib <- fileName
  
  # Save msgSet and paramSet after the process
  saveSet(msgSet, "msgSet")
  saveSet(paramSet, "paramSet")
  
  return(1)
}




GetCustomLibColNames <- function(){
  paramSet <- readSet(paramSet, "paramSet")
  return(paramSet$custom.lib);
}

#' Read Metadata for Meta-Analysis Mode
#'
#' This function reads metadata for meta-analysis mode and performs necessary checks.
#'
#' @param metafilename A character string specifying the name of the metadata file.
#'
#' @return An integer indicating the success of reading and processing metadata.
#'
#' @author Guangyan Zhou \email{guangyan.zhou@mail.mcgill.ca}
#' @details Additional details about the function, if needed.
#'
#' @examples
#' \dontrun{
#' ReadMetaData(metafilename = "metadata.csv")
#' }
#'
#' @export
#' @license MIT License
#'
ReadMetaData <- function(metafilename){
  paramSet <- readSet(paramSet, "paramSet");
  msgSet <- readSet(msgSet,"msgSet");
  metadata <- try(data.table::fread(metafilename, header=TRUE, check.names=FALSE, data.table=FALSE));
  metadata[is.na(metadata)] = "NA"
  if(class(metadata) == "try-error"){
    msgSet$current.msg = "Failed to read in the metadata file! Please make sure that the metadata file is in the right format and does not have empty cells or contains NA."
    saveSet(msgSet, "msgSet");
    return(NULL);
  }
  # look for #NAME, store in a list
  sam.inx <- grep("^#NAME", colnames(metadata)[1]);
  if(length(sam.inx) > 0){
    smpl_nms<-metadata[,1];
    smpl_var<-colnames(metadata[-1]);
  }else{
    msgSet$current.msg = "Please make sure you have the label #NAME in your sample data file!"
    saveSet(msgSet, "msgSet");
    return(NULL);
  }
  # converting to character matrix as duplicate row names not allowed in data frame.
  metadata <-data.frame(lapply(1:ncol(metadata),function(x){
    metadata[,x]=unlist(ClearFactorStrings(metadata[,x]))
  }))
  metadata <- metadata[,-1,drop=F];
  if(nrow(metadata)==1){
    msgSet$current.msg = "Only one sample in the dataset or the metadata file must be transposed!"
    saveSet(msgSet, "msgSet");
    return(NULL);
  }
  rownames(metadata) <- smpl_nms;
  colnames(metadata) <- smpl_var;
  
  na.msg <- ""
  disc.inx <- GetDiscreteInx(metadata);
  if(sum(disc.inx) == length(disc.inx)){
    msgSet$na.msg <- "All metadata columns are OK!"
  }else{
    bad.meta<- paste(names(disc.inx)[!disc.inx], collapse="; ");
    msgSet$na.msg <- paste0("<font style=\"color:red\">Detected presence of unique values in the following columns: <b>", bad.meta, "</b></font>","Please make sure the metadata is in right format! You can use meta editor to update the information !");
  }
  
  
  cont.inx <- GetNumbericalInx(metadata);
  cont.inx <- !disc.inx & cont.inx; # discrete is first
  
  if(sum(cont.inx)>0){
    # make sure the discrete data is on the left side
    metadata <- cbind(metadata[,disc.inx, drop=FALSE], metadata[,cont.inx, drop=FALSE]);
  }
  
  metadata$Dataset <- rep("NA", nrow(metadata));
  
  mdata.all <- paramSet$mdata.all;
  # need to add metadata sanity check
  # are sample names identical to data$orig
  # order samples in same way as in abundance table
  sel.nms <- names(mdata.all);
  
  for(i in 1:length(sel.nms)){
    dataSet <- readDataset(sel.nms[i]);
    data.smpl.nms <- colnames(dataSet$data.norm)
    nm.hits <- data.smpl.nms %in% smpl_nms;
    if(!all(nm.hits)){
      mis.nms <- data.smpl.nms[!nm.hits];
      msgSet$current.msg = paste0("Some sample names including ",paste(mis.nms, collapse="; ") ," in your data are not in the metadata file!")
      saveSet(msgSet, "msgSet");
      return(NULL);
    }
    
    # now remove extra meta if present, and order them
    nm.hits2 <- which(smpl_nms %in% data.smpl.nms);
    metadata$Dataset[nm.hits2] <- sel.nms[i];
    # Put the rows in the same order as the data's samples, so each sample keeps its own group.
    metadata1 <- metadata[match(data.smpl.nms, smpl_nms),,drop=F];
    metadata1[] <- lapply( metadata1, factor)
    dataSet$meta.info <- dataSet$metaOrig <- metadata1
    dataSet$disc.inx <-dataSet$disc.inx.orig <- disc.inx[colnames(metadata1)]
    dataSet$cont.inx <-dataSet$cont.inx.orig  <- cont.inx[colnames(metadata1)]
    dataSet$cls <- dataSet$meta.info[,1];
    meta.types <- rep("disc", ncol(dataSet$meta.info));
    meta.types[cont.inx[colnames(metadata1)]] <- "cont";
    names(meta.types) <- colnames(dataSet$meta.info);
    dataSet$meta.types <-meta.types;
    
    RegisterData(dataSet);
  }
  
  paramSet$dataSet <- list();
  meta.types <- rep("disc", ncol(metadata));
  meta.types[cont.inx] <- "cont";
  names(meta.types) <- colnames(metadata);
  
  paramSet$dataSet$meta.types <- meta.types;
  paramSet$dataSet$meta.status <- rep("OK", ncol(metadata));
  paramSet$dataSet$cont.inx <- cont.inx;
  paramSet$dataSet$disc.inx <- disc.inx;
  paramSet$dataSet$meta.info <- metadata;
  paramSet$dataSet$metaOrig <- metadata;
  saveSet(msgSet, "msgSet");
  saveSet(paramSet, "paramSet");
  return(1);
}

# read tab delimited file
# can have many classes, stored in meta.info (starts with #)
# return a list (data.name, data.frame, meta.data)
.readTabData <- function(dataName) {

  msgSet <- readSet(msgSet, "msgSet");
  #msg("[readTabData] entry: ", dataName)
  # MaxQuant handling moved to ReadTabExpressData

  # Special handling for Proteome Discoverer allProteins exports (example and uploads)
  pd.res <- .readProteomeDiscoverer(dataName);
  if (!is.null(pd.res)) {
    #msg("[readTabData] returning Proteome Discoverer object with meta.info rows=", nrow(pd.res$meta.info$meta.info))
    return(pd.res);
  }

  # Special handling for MSstats long-format inputs
  msstats.res <- .readMSstatsLong(dataName);
  if (!is.null(msstats.res)) {
    #msg("[readTabData] returning MSstats-long object with meta.info rows=", nrow(msstats.res$meta.info$meta.info))
    return(msstats.res);
  }
  if(length(grep('\\.zip$',dataName,perl=TRUE))>0){
    dataName <- unzip(dataName);
    if(length(dataName) > 1){
      # test if "__MACOSX" or ".DS_Store"
      osInx <- grep('MACOSX',dataName,perl=TRUE);
      if(length(osInx) > 0){
        dataName <- dataName[-osInx];
      }
      dsInx <- grep('DS_Store',dataName,perl=TRUE);
      if(length(dsInx) > 0){
        dataName <- dataName[-dsInx];
      }
      dat.inx <- grep(".[Tt][Xx][Tt]$", dataName);
      if(length(dat.inx) != 1){
        msgSet$current.msg <- "More than one text files (.txt) found in the zip file.";
        saveSet(msgSet, "msgSet");        
        return(NULL);
      }
    }
  }
  
  msg <- NULL;
  # using the powerful fread function, 10 times faster, note: default return data.table, turn off
  datOrig <- .readDataTable(dataName);
  if(is.null(datOrig)){
    return(NULL);
  }
  lim <- .splitDetectionLimits(datOrig);
  datOrig <- lim$dat;
  dat1 <- .to.numeric.mat(datOrig);
  lod <- NULL;
  if (!is.null(lim$lod)) {
    lod <- lim$lod;
    rownames(lod) <- rownames(dat1);
    dat1 <- .clampToLimits(dat1, lod);
  }
  list(
    name= basename(dataName),
    data_orig = datOrig,
    data=dat1,
    lod = lod,
    type="count", # to be updated later
    format = "text"
  );
}

# Optional per-feature detection limits in a generic table (affinity panels: nELISA, Olink,
# SomaScan, Luminex, ELISA): columns LLOD (or LOD, LLOQ) and ULOD (or ULOQ), in the units of the
# data. They are taken out of the sample columns; a missing limit is -Inf / Inf.
.splitDetectionLimits <- function(dat) {
  lo <- grep("^(LLOD|LOD|LLOQ)$", colnames(dat), ignore.case = TRUE)[1]
  hi <- grep("^(ULOD|ULOQ)$", colnames(dat), ignore.case = TRUE)[1]
  if (is.na(lo) && is.na(hi)) return(list(dat = dat, lod = NULL))
  feat <- !grepl("^#", dat[, 1])
  num <- function(i, absent) {
    v <- if (is.na(i)) rep(NA_real_, sum(feat)) else suppressWarnings(as.numeric(dat[feat, i]))
    v[is.na(v)] <- absent
    v
  }
  lod <- cbind(LLOD = num(lo, -Inf), ULOD = num(hi, Inf))
  list(dat = dat[, -na.omit(c(lo, hi)), drop = FALSE], lod = lod)
}

# A value beyond a limit is not a measurement: pin it to the limit (what vendors export), so
# the imputation step can find it again as censored after normalization moves it.
.clampToLimits <- function(mat, lod) {
  L <- matrix(lod[, "LLOD"], nrow(mat), ncol(mat))
  U <- matrix(lod[, "ULOD"], nrow(mat), ncol(mat))
  low <- which(mat <= L * (1 + sign(L) * 1e-9))   # tolerance: limits x dilution rarely match to the last bit
  mat[low] <- L[low]
  high <- which(mat >= U * (1 - sign(U) * 1e-9))
  mat[high] <- U[high]
  mat
}

#' Whether the uploaded table carried detection limits (LLOD/ULOD columns): 1 or 0
#' @export
HasDetectionLimits <- function() {
  as.integer(isTRUE(readSet(paramSet, "paramSet")$has.lod))
}
.readMaxQuantProteinGroups <- function(filePath, opts = list(quantType = "lfq", removeContaminants = TRUE, removeDecoys = TRUE, removeOnlyBySite = FALSE, minPeptides = NA)) {
  
  #msg("[MaxQuant] reading proteinGroups via MSnbase at ", filePath)
  
  if (!file.exists(filePath)) {
    AddErrMsg(paste0("[MaxQuant] file not found: ", filePath))
    return(NULL)
  }

  # --- Step 1: Detect Columns (Quantification & IDs) ---
  # We read just the header first to find the column indices for MSnbase
  header <- names(data.table::fread(filePath, nrows = 1, header = TRUE, check.names = FALSE))
  
  # Regex logic to find Quant columns (LFQ, iBAQ, or Intensity)
  lfq.cols <- grep("(?i)^lfq[ ._]intensity[ ._]", header, perl = TRUE)
  ibaq.cols <- grep("(?i)^ibaq[ ._]", header, perl = TRUE)
  int.cols <- grep("(?i)^intensity[ ._]", header, perl = TRUE)
  
  qtype <- if (!is.null(opts$quantType)) tolower(opts$quantType) else "lfq"
  
  if (qtype == "lfq" && length(lfq.cols) > 0) {
    ecols <- lfq.cols; source.label <- "LFQ.intensity"
  } else if (qtype == "ibaq" && length(ibaq.cols) > 0) {
    ecols <- ibaq.cols; source.label <- "iBAQ"
  } else if (qtype == "intensity" && length(int.cols) > 0) {
    ecols <- int.cols; source.label <- "Intensity"
  } else {
    # Fallback priority
    if (length(lfq.cols) > 0) { ecols <- lfq.cols; source.label <- "LFQ.intensity" }
    else if (length(ibaq.cols) > 0) { ecols <- ibaq.cols; source.label <- "iBAQ" }
    else if (length(int.cols) > 0) { ecols <- int.cols; source.label <- "Intensity" }
    else {
      AddErrMsg(paste0("[MaxQuant] No quantification columns found (expected LFQ intensity / iBAQ / Intensity columns). Columns present: ",
                        paste(header, collapse = ", ")))
      return(NULL)
    }
  }

  # Regex logic to find ID column
  id.col.cands <- c("^Protein IDs$", "^Protein\\.IDs$", "^Majority protein IDs$", "^Majority\\.protein\\.IDs$")
  id.col.name <- NULL
  for(cand in id.col.cands) {
    hits <- grep(cand, header, perl=TRUE, value=TRUE)
    if(length(hits) > 0) { id.col.name <- hits[1]; break }
  }
  if(is.null(id.col.name)) {
    # Broad fallback
    broad <- grep("(?i)protein[ ._]IDs?$", header, perl = TRUE, value = TRUE)
    if(length(broad) > 0) {
      id.col.name <- broad[1]
    } else {
      AddErrMsg(paste0("[MaxQuant] No Protein ID column found (expected 'Protein IDs' / 'Majority protein IDs'). Columns present: ",
                        paste(header, collapse = ", ")))
      return(NULL)
    }
  }

  # --- Step 2: Ingest Data using fread ---
  dat <- tryCatch(
    data.table::fread(filePath, header = TRUE, check.names = FALSE, data.table = FALSE),
    error = function(e) {
      AddErrMsg(paste0("[MaxQuant] Failed to read file: ", e$message))
      NULL
    }
  )

  if (is.null(dat) || nrow(dat) == 0) {
    AddErrMsg("[MaxQuant] file is empty or failed to load.")
    return(NULL)
  }

  if (!id.col.name %in% colnames(dat)) {
    AddErrMsg(paste0("[MaxQuant] Protein ID column '", id.col.name, "' not found in file body."))
    return(NULL)
  }

  quant.names <- header[ecols]
  quant.names <- quant.names[quant.names %in% colnames(dat)]
  if (length(quant.names) == 0) {
    AddErrMsg("[MaxQuant] No quantification columns found in file body.")
    return(NULL)
  }

  # --- Step 3: Filtering (Contaminants & Decoys) ---
  fd <- dat
  
  # Helper to find column case-insensitive
  find_col <- function(pattern, cols) { grep(pattern, cols, ignore.case=TRUE, value=TRUE)[1] }
  
  # Filter Contaminants
  if (isTRUE(opts$removeContaminants)) {
    cont_col <- find_col("^Potential[ .]contaminant$", colnames(fd))
    if (!is.na(cont_col)) {
      # Keep rows where column is NOT "+" and NOT "TRUE"
      keep <- fd[[cont_col]] != "+" & fd[[cont_col]] != "TRUE"
      # Handle NAs (sometimes MaxQuant leaves blank instead of -)
      keep[is.na(keep)] <- TRUE 
      dat <- dat[keep, , drop = FALSE]
    }
  }

  # Filter Decoys (Reverse)
  if (isTRUE(opts$removeDecoys)) {
    rev_col <- find_col("^Reverse$", colnames(fd))
    if (!is.na(rev_col)) {
      keep <- fd[[rev_col]] != "+" & fd[[rev_col]] != "TRUE"
      keep[is.na(keep)] <- TRUE
      dat <- dat[keep, , drop = FALSE]
    }
  }
  
  # Keep only-by-site entries at import; let normalization-view filtering decide later.
  site_col <- find_col("^Only[ .]identified[ .]by[ .]site$", colnames(fd))
  if (isTRUE(opts$removeOnlyBySite) && !is.na(site_col)) {
    keep <- fd[[site_col]] != "+" & fd[[site_col]] != "TRUE"
    keep[is.na(keep)] <- TRUE
    dat <- dat[keep, , drop = FALSE]
  }
  # refresh feature data after filtering
  fd <- dat

  # Optional min peptides per protein (razor + unique)
  if (!is.null(opts$minPeptides) && !is.na(opts$minPeptides)) {
    pep_col <- find_col("^Razor[ .+]unique[ .+]peptides$", colnames(fd))
    if (is.na(pep_col)) {
      # try sanitized name
      pep_col <- find_col("^Razor\\.\\.\\.unique\\.peptides$", colnames(fd))
    }
    if (!is.na(pep_col)) {
      keep <- suppressWarnings(as.numeric(fd[[pep_col]]) >= as.numeric(opts$minPeptides))
      keep[is.na(keep)] <- FALSE
      dat <- dat[keep, , drop = FALSE]
      fd <- dat
    }
  }

  # --- Step 4: Clean IDs and Quantification Matrix ---
  
  # Clean IDs: MaxQuant returns "ID1;ID2", we want just "ID1"
  current_ids <- as.character(dat[[id.col.name]])
  clean_ids <- vapply(strsplit(current_ids, ";"), function(x) x[1], character(1))
  
  # Assign clean IDs back. Note: If duplicates exist after splitting, MSnbase might complain.
  # We make unique just in case, matching your original script logic
  if(any(duplicated(clean_ids))) clean_ids <- make.unique(clean_ids)
  rownames(dat) <- clean_ids
  
  # Clean Quant Data: Replace 0 with NA (Standard MaxQuant practice)
  # Use .safe_numeric_matrix: proteinGroups LFQ/Intensity columns often exceed
  # 2^31 and are read as integer64, which as.matrix() bit-reinterprets into
  # garbage (~1e-313). .safe_numeric_matrix coerces each column by value first.
  int.mat <- .safe_numeric_matrix(dat[, quant.names, drop = FALSE])
  rownames(int.mat) <- rownames(dat)
  if (isTRUE(getOption("pa.zeros.missing", TRUE))) int.mat[int.mat == 0] <- NA   # zeros are not detected unless the person said a zero is a value (WfSetPaLoadChoices)

  # --- Step 5: Format Output to Match Original Function ---
  
  # 1. Intensity Matrix
  # Remove rows that are all NA after zero->NA
  keep.non.na <- rowSums(!is.na(int.mat)) > 0
  if (!any(keep.non.na)) {
    warning("No data left after filtering (all rows NA).")
    return(NULL)
  }
  dat <- dat[keep.non.na, , drop = FALSE]
  int.mat <- int.mat[keep.non.na, , drop = FALSE]
  clean_ids <- clean_ids[keep.non.na]
  rownames(int.mat) <- clean_ids
  fd_final <- dat[, setdiff(colnames(dat), quant.names), drop = FALSE]
  rownames(fd_final) <- clean_ids
  
  # Clean column names (Remove "LFQ intensity " prefix)
  # The column names in MSnbase correspond to the selected ecols
  raw_colnames <- colnames(int.mat)
  run_ids <- sub("(?i)^lfq[ ._]intensity[ ._]|(?i)^intensity[ ._]|(?i)^ibaq[ ._]", "", raw_colnames, perl = TRUE)
  
  # Handle duplicates in run IDs
  if(any(duplicated(run_ids))) run_ids <- make.unique(run_ids, sep="_")
  colnames(int.mat) <- run_ids

  # 2. Metadata (Conditions)
  cond.vec <- sub("\\.[^.]+$", "", run_ids)
  meta.df <- data.frame(Condition = cond.vec, row.names = run_ids, check.names = FALSE, stringsAsFactors = FALSE)
  disc.inx <- rep(TRUE, ncol(meta.df)); names(disc.inx) <- colnames(meta.df)
  cont.inx <- rep(FALSE, ncol(meta.df)); names(cont.inx) <- colnames(meta.df)
  meta.info <- list(meta.info = meta.df, cont.inx = cont.inx, disc.inx = disc.inx)

  # 3. Peptide Counts (for DEqMS)
  # We look inside fd_final for the count columns
  pepcount <- NULL

  # Priority list for peptide counts
  # Note: "Razor...unique.peptides" is how R usually sanitizes "Razor + unique peptides"
  # But since we used check.names=FALSE in readMSnSet2, we might find "Razor + unique peptides"
  count_candidates <- c("Peptides", "Razor + unique peptides", "Razor...unique.peptides", "MS.MS.count", "MS.MS.Count")

  #msg("[MaxQuant] DEBUG: Looking for peptide count columns")
  #msg("[MaxQuant] DEBUG: Available fData columns: ", paste(colnames(fd_final), collapse=", "))
  #msg("[MaxQuant] DEBUG: Checking candidates: ", paste(count_candidates, collapse=", "))

  for(col in count_candidates) {
    if(col %in% colnames(fd_final)) {
      pepcount <- as.numeric(fd_final[[col]])
      names(pepcount) <- clean_ids
      #msg("[MaxQuant] Extracted '", col, "' for DEqMS.")
      #msg("[MaxQuant] DEBUG: pepcount range: ", min(pepcount, na.rm=TRUE), " - ", max(pepcount, na.rm=TRUE))
      #msg("[MaxQuant] DEBUG: pepcount unique values: ", length(unique(pepcount)))
      #msg("[MaxQuant] DEBUG: First 10 values: ", paste(head(pepcount, 10), collapse=", "))
      break
    }
  }

  if(is.null(pepcount)) {
    #msg("[MaxQuant] WARNING: No peptide count column found. Available columns: ", paste(colnames(fd_final), collapse=", "))
  }

  # Save MaxQuant metadata for later filtering during normalization
  # Include Protein IDs, contaminant flags, reverse flags, and peptide counts
  mq_metadata <- data.frame(
    Protein.IDs = clean_ids,
    stringsAsFactors = FALSE
  )

  # Add contaminant column if present
  cont_col <- grep("(?i)^Potential[ .]contaminant$", colnames(fd_final), perl = TRUE, value = TRUE)
  if (length(cont_col) > 0) {
    mq_metadata$Potential.contaminant <- fd_final[[cont_col[1]]]
  }

  # Add reverse column if present
  rev_col <- grep("(?i)^Reverse$", colnames(fd_final), perl = TRUE, value = TRUE)
  if (length(rev_col) > 0) {
    mq_metadata$Reverse <- fd_final[[rev_col[1]]]
  }

  # Add peptide count if available
  if (!is.null(pepcount)) {
    pep_col_name <- NULL
    for (col in c("Peptides", "Razor...unique.peptides", "Razor.unique.peptides")) {
      if (col %in% colnames(fd_final)) {
        pep_col_name <- col
        break
      }
    }
    if (!is.null(pep_col_name)) {
      mq_metadata[[pep_col_name]] <- fd_final[[pep_col_name]]
    }
  }

  ov_qs_save(mq_metadata, "maxquant_metadata.qs")
  #msg("[MaxQuant] Saved metadata with ", nrow(mq_metadata), " proteins for later filtering")

  # Return the exact list structure your workflow expects
  list(
    name = basename(filePath),
    # Combine feature data and expression data to mimic the "original full dataframe"
    data_orig = cbind(fd_final, int.mat),
    data = int.mat,
    type = "prot",
    meta.info = meta.info,
    format = "maxquant",
    pepcount = pepcount
  )
}

# Read MaxQuant evidence.txt as a run-resolved peptide/precursor matrix. Unlike
# peptides.txt, evidence.txt stores one intensity column and identifies the run
# in `Raw file`. Keeping this route peptide-level lets ProteoAnalyst apply its
# own summarization during a benchmark instead of pre-summarizing the proteins.
.readMaxQuantEvidence <- function(filePath, opts = list(removeContaminants = TRUE,
                                                        removeDecoys = TRUE)) {
  if (!file.exists(filePath) || !requireNamespace("reshape2", quietly = TRUE)) return(NULL)
  dat <- try(data.table::fread(filePath, header = TRUE, check.names = FALSE,
                              data.table = FALSE), silent = TRUE)
  if (inherits(dat, "try-error") || nrow(dat) == 0) return(NULL)

  required <- c("Raw file", "Intensity")
  if (!all(required %in% colnames(dat))) return(NULL)
  peptide.col <- c("Modified sequence", "Sequence")
  peptide.col <- peptide.col[peptide.col %in% colnames(dat)][1]
  protein.col <- c("Leading razor protein", "Leading proteins", "Proteins")
  protein.col <- protein.col[protein.col %in% colnames(dat)][1]
  if (is.na(peptide.col) || is.na(protein.col)) return(NULL)

  keep <- rep(TRUE, nrow(dat))
  if (isTRUE(opts$removeContaminants)) {
    if ("Potential contaminant" %in% colnames(dat)) {
      flag <- as.character(dat[["Potential contaminant"]])
      keep <- keep & (is.na(flag) | !flag %in% c("+", "TRUE"))
    }
    keep <- keep & !grepl("CON__|^CON_", as.character(dat[[protein.col]]))
  }
  if (isTRUE(opts$removeDecoys)) {
    if ("Reverse" %in% colnames(dat)) {
      flag <- as.character(dat$Reverse)
      keep <- keep & (is.na(flag) | !flag %in% c("+", "TRUE"))
    }
    keep <- keep & !grepl("REV__|^REV_", as.character(dat[[protein.col]]))
  }
  dat <- dat[keep, , drop = FALSE]
  if (nrow(dat) == 0) return(NULL)

  peptide <- as.character(dat[[peptide.col]])
  protein <- vapply(strsplit(as.character(dat[[protein.col]]), ";", fixed = TRUE),
                    function(x) x[1], character(1))
  charge <- if ("Charge" %in% colnames(dat)) as.character(dat$Charge) else "NA"
  # Peptides mapping to multiple protein groups ("Proteins" lists them with
  # semicolons). Recorded per feature so the MSstats input builder can apply
  # the MSstats useUniquePeptide convention without changing this matrix.
  shared <- if ("Proteins" %in% colnames(dat)) {
    grepl(";", as.character(dat$Proteins), fixed = TRUE)
  } else {
    rep(FALSE, nrow(dat))
  }
  long <- data.frame(
    FeatureKey = paste(peptide, charge, protein, sep = "\u241F"),
    Peptide = peptide,
    Protein = protein,
    Charge = charge,
    Shared = shared,
    Run = trimws(as.character(dat[["Raw file"]])),
    Intensity = suppressWarnings(as.numeric(dat$Intensity)),
    stringsAsFactors = FALSE
  )
  valid <- !is.na(long$Peptide) & nzchar(long$Peptide) &
    !is.na(long$Protein) & nzchar(long$Protein) &
    !is.na(long$Run) & nzchar(long$Run) &
    is.finite(long$Intensity) & long$Intensity > 0
  long <- long[valid, , drop = FALSE]
  if (nrow(long) == 0) return(NULL)

  # MaxQuant evidence can contain repeated matches for the same precursor/run.
  # Match the MSstats paper conversion and retain the maximum evidence intensity.
  wide <- reshape2::dcast(long, FeatureKey ~ Run, value.var = "Intensity",
                          fun.aggregate = function(x) max(x, na.rm = TRUE),
                          fill = NA_real_)
  int.mat <- as.matrix(wide[, -1, drop = FALSE])
  storage.mode(int.mat) <- "numeric"
  key.map <- unique(long[, c("FeatureKey", "Peptide", "Protein", "Charge", "Shared")])
  key.map <- key.map[match(wide$FeatureKey, key.map$FeatureKey), , drop = FALSE]
  feature.ids <- paste0(key.map$Peptide, "_z", key.map$Charge)
  feature.ids <- make.unique(feature.ids)
  rownames(int.mat) <- feature.ids

  prot.map <- data.frame(Peptide = feature.ids, Protein = key.map$Protein,
                         Shared = key.map$Shared,
                         stringsAsFactors = FALSE)
  runs <- colnames(int.mat)
  meta.df <- data.frame(Condition = factor(runs), row.names = runs,
                        stringsAsFactors = FALSE)
  list(
    data = int.mat,
    data_orig = int.mat,
    type = "peptide",
    format = "maxquant-evidence",
    meta.info = list(meta.info = meta.df,
                     disc.inx = c(Condition = TRUE),
                     cont.inx = c(Condition = FALSE)),
    prot.map = prot.map,
    aggregation = "maximum evidence intensity"
  )
}

# Per-peptide metadata for isoform usage analysis and the proteotypic filter,
# saved as diann_metadata.qs because those are the files they read. Only these
# columns on purpose: Q.Value/PEP/Peptide.Count would switch on DIA-NN-only
# filters and Modified.Sequence would offer modification fraction analysis.
# `proteotypic` takes MaxQuant "yes"/"+" and Spectronaut "True" (or logicals).
.savePeptideIsoformMeta <- function(ids, protein, proteotypic, gene = NULL, stripped = NULL) {
  ov_qs_save(data.frame(
    Protein.IDs = as.character(ids),
    Protein.Group = as.character(protein),
    Gene = if (is.null(gene)) NA_character_ else trimws(sub(";.*$", "", as.character(gene))),
    Proteotypic = as.integer(tolower(trimws(as.character(proteotypic))) %in% c("yes", "+", "true", "1")),
    Stripped.Sequence = if (is.null(stripped)) NA_character_ else as.character(stripped),
    stringsAsFactors = FALSE
  ), "diann_metadata.qs")
}

# Upload checks behind UploadBean.is*Available, which pages evaluate many times
# per render: one read of the metadata files, cached until those files change.
# Returns integer flags: 1 PEP column (DIA-NN PEP filter), 2 Peptide.Count
# (evidence filter), 3 proteotypic filter, 4 isoform usage (DetectProteoformAnalysis:
# proteotypic flags + peptide-to-protein map), 5 modification fraction
# (DetectPTMOccupancy: a DIA-NN UniMod tag other than fixed UniMod:4).
GetPeptideMetaFlags <- function() {
  files <- c("diann_metadata", "maxquant_metadata", "peptide_to_protein_map")
  info <- file.info(c(paste0(files, ".qs"), paste0(files, ".qs2")), extra_cols = FALSE)
  key <- paste(as.numeric(info$mtime), info$size, collapse = "|")
  cache <- get0(".pa.meta.flags", envir = .GlobalEnv)
  if (identical(cache$key, key)) return(cache$flags)

  dm <- if (ov_qs_exists("diann_metadata.qs")) ov_qs_read("diann_metadata.qs")
  has <- function(col) col %in% colnames(dm)
  pt <- if (has("Proteotypic")) dm$Proteotypic
  proteo.filter <- if (!is.null(dm)) {
    any(pt == 0L, na.rm = TRUE)
  } else if (ov_qs_exists("maxquant_metadata.qs")) {
    m <- ov_qs_read("maxquant_metadata.qs")
    "Unique.peptides" %in% colnames(m) && any(m$Unique.peptides == 0L, na.rm = TRUE)
  } else FALSE
  flags <- as.integer(c(
    has("PEP"), has("Peptide.Count"), proteo.filter,
    ov_qs_exists("peptide_to_protein_map.qs") && any(pt == 1L, na.rm = TRUE),
    has("Stripped.Sequence") && has("Modified.Sequence") &&
      any(grepl("UniMod:(?!4(?![0-9]))[0-9]+", dm$Modified.Sequence, perl = TRUE))
  ))
  assign(".pa.meta.flags", list(key = key, flags = flags), envir = .GlobalEnv)
  flags
}

# Helper: read MaxQuant peptides.txt for peptide-level analysis
.readMaxQuantPeptides <- function(filePath, opts = list(quantType = "intensity", removeContaminants = TRUE, removeDecoys = TRUE)) {

  #msg("[MaxQuantPep] reading peptides.txt at ", filePath)

  if (!file.exists(filePath)) {
    warning("MaxQuantPep peptides file not found: ", filePath)
    return(NULL)
  }

  # Read the full table
  dat <- tryCatch(
    data.table::fread(filePath, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) {
      warning("Failed to read MaxQuantPep peptides.txt: ", e$message)
      return(NULL)
    }
  )

  if (is.null(dat) || nrow(dat) == 0) {
    warning("MaxQuantPep peptides.txt is empty or failed to load")
    return(NULL)
  }

  # Convert to data.frame for easier manipulation
  dat <- as.data.frame(dat, stringsAsFactors = FALSE)

  # --- Step 1: Filter Contaminants and Decoys ---
  if (isTRUE(opts$removeContaminants)) {
    cont_col <- grep("(?i)^Potential[ .]contaminant$", colnames(dat), perl = TRUE, value = TRUE)
    if (length(cont_col) > 0) {
      keep <- dat[[cont_col[1]]] != "+" & dat[[cont_col[1]]] != "TRUE"
      keep[is.na(keep)] <- TRUE
      dat <- dat[keep, , drop = FALSE]
    }
    # Also check Proteins column for CON__ contaminants
    if ("Proteins" %in% colnames(dat)) {
      keep <- !grepl("CON__|^CON_", dat$Proteins)
      dat <- dat[keep, , drop = FALSE]
    }
  }

  if (isTRUE(opts$removeDecoys)) {
    rev_col <- grep("(?i)^Reverse$", colnames(dat), perl = TRUE, value = TRUE)
    if (length(rev_col) > 0) {
      keep <- dat[[rev_col[1]]] != "+" & dat[[rev_col[1]]] != "TRUE"
      keep[is.na(keep)] <- TRUE
      dat <- dat[keep, , drop = FALSE]
    }
    # Also check Proteins column for REV__ decoys
    if ("Proteins" %in% colnames(dat)) {
      keep <- !grepl("REV__|^REV_", dat$Proteins)
      dat <- dat[keep, , drop = FALSE]
    }
  }

  if (nrow(dat) == 0) {
    warning("No peptides remain after filtering contaminants/decoys")
    return(NULL)
  }

  # --- Step 2: Identify Intensity Columns ---
  # MaxQuant peptides.txt uses "Intensity {sample}" columns
  int_cols <- grep("^Intensity ", colnames(dat), value = TRUE)

  if (length(int_cols) == 0) {
    warning("No 'Intensity' columns found in peptides.txt")
    return(NULL)
  }

  # Extract sample names from column names (remove "Intensity " prefix)
  sample_names <- sub("^Intensity ", "", int_cols)

  # --- Step 3: Build Intensity Matrix ---
  intens <- dat[, int_cols, drop = FALSE]
  intens <- .safe_numeric_matrix(intens)

  # Replace 0 with NA (MaxQuant convention)
  if (isTRUE(getOption("pa.zeros.missing", TRUE))) intens[intens == 0] <- NA   # zeros are not detected unless the person said a zero is a value (WfSetPaLoadChoices)

  # Remove rows that are all NA
  keep_rows <- rowSums(!is.na(intens)) > 0
  if (!any(keep_rows)) {
    warning("All peptide intensities are NA/zero")
    return(NULL)
  }

  intens <- intens[keep_rows, , drop = FALSE]
  dat <- dat[keep_rows, , drop = FALSE]

  # --- Step 4: Set Row IDs ---
  # Prefer "Modified sequence" to distinguish PTMs, fallback to "Sequence"
  if ("Modified sequence" %in% colnames(dat)) {
    peptide_ids <- dat[["Modified sequence"]]
  } else if ("Sequence" %in% colnames(dat)) {
    peptide_ids <- dat[["Sequence"]]
  } else {
    warning("No 'Sequence' or 'Modified sequence' column found")
    return(NULL)
  }

  # Handle duplicates
  if (any(duplicated(peptide_ids))) {
    #msg("[MaxQuantPep] Warning: Duplicate peptide sequences found. Making IDs unique.")
    peptide_ids <- make.unique(as.character(peptide_ids))
  }

  rownames(intens) <- peptide_ids
  colnames(intens) <- sample_names

  # --- Step 5: Build Peptide-to-Protein Map ---
  prot_col <- NULL
  if ("Proteins" %in% colnames(dat)) {
    prot_col <- dat[["Proteins"]]
  } else if ("Leading razor protein" %in% colnames(dat)) {
    prot_col <- dat[["Leading razor protein"]]
  } else if ("Leading proteins" %in% colnames(dat)) {
    prot_col <- dat[["Leading proteins"]]
  }

  prot_map <- NULL
  if (!is.null(prot_col)) {
    # Clean protein IDs: MaxQuant uses semicolon-separated lists, take first
    clean_prots <- vapply(strsplit(as.character(prot_col), ";"), function(x) x[1], character(1))
    prot_map <- data.frame(
      Peptide = peptide_ids,
      Protein = clean_prots,
      stringsAsFactors = FALSE
    )
    # "Unique (Proteins)" = unique to one FASTA entry; older tables without it
    # fall back to a single accession in "Proteins".
    proteotypic <- dat[["Unique (Proteins)"]]
    if (is.null(proteotypic) && "Proteins" %in% colnames(dat))
      proteotypic <- lengths(strsplit(as.character(dat[["Proteins"]]), ";")) == 1
    if (!is.null(proteotypic))
      .savePeptideIsoformMeta(peptide_ids, clean_prots, proteotypic, dat[["Gene names"]], dat[["Sequence"]])
  }

  # --- Step 6: Infer Metadata from Sample Names ---
  # Use same logic as protein reader: split by last dot/underscore
  cond_vec <- sub("\\.[^.]+$", "", sample_names)
  meta_df <- data.frame(
    Condition = factor(cond_vec),
    stringsAsFactors = FALSE
  )
  rownames(meta_df) <- sample_names

  disc_inx <- c(Condition = TRUE)
  cont_inx <- c(Condition = FALSE)

  #msg("[MaxQuant] Peptide data loaded: ", nrow(intens), " peptides x ", ncol(intens), " samples")

  # --- Step 7: Return Structure ---
  list(
    data = intens,
    data_orig = intens,
    type = "peptide",  # Flag as peptide-level
    format = "maxquant-peptide",
    meta.info = list(meta.info = meta_df, disc.inx = disc_inx, cont.inx = cont_inx),
    prot.map = prot_map  # Peptide-to-protein mapping
  )
}

# Record MaxQuant options from UI (stored in R options)
SetMaxQuantOptions <- function(quantType = "lfq", removeContaminants = TRUE, removeDecoys = TRUE, minPeptides = NA) {
  paramSet <- readSet(paramSet, "paramSet")
  opts <- list(
    quantType = tolower(quantType),
    removeContaminants = isTRUE(as.logical(removeContaminants)),
    removeDecoys = isTRUE(as.logical(removeDecoys)),
    minPeptides = suppressWarnings(as.numeric(minPeptides))
  )
  options(pa.maxquant.opts = opts)
  paramSet$maxquant <- opts
  saveSet(paramSet, "paramSet")
  #msg("[MaxQuant] options set: quantType=", opts$quantType,
  #        " removeContaminants=", opts$removeContaminants,
  #        " removeDecoys=", opts$removeDecoys,
  #        " minPeptides=", opts$minPeptides)
  return(1L)
}

# Record DIA-NN options from UI (stored in R options + paramSet)
SetDiannOptions <- function(fileType = "protein_matrix", qvalueFilter = TRUE) {
  paramSet <- readSet(paramSet, "paramSet")
  opts <- list(
    fileType = fileType,
    qvalueFilter = isTRUE(as.logical(qvalueFilter))
  )
  options(pa.diann.opts = opts)
  paramSet$diann <- opts
  saveSet(paramSet, "paramSet")
  #msg("[DIA-NN] options set: fileType=", opts$fileType, " qvalueFilter=", opts$qvalueFilter)
  return(1L)
}

# Record FragPipe options from UI (stored in R options + paramSet)
SetFragpipeOptions <- function(quantType = "protein_maxlfq", removeContaminants = TRUE, minProb = NA, minPeptides = NA) {
  paramSet <- readSet(paramSet, "paramSet")
  opts <- list(
    quantType = quantType,
    removeContaminants = isTRUE(as.logical(removeContaminants)),
    minProb = suppressWarnings(as.numeric(minProb)),
    minPeptides = suppressWarnings(as.numeric(minPeptides))
  )
  options(pa.fragpipe.opts = opts)
  paramSet$fragpipe <- opts
  saveSet(paramSet, "paramSet")
  #msg("[FragPipe] options set: quantType=", opts$quantType, " removeContaminants=", opts$removeContaminants,
  #        " minProb=", opts$minProb, " minPeptides=", opts$minPeptides)
  return(1L)
}

SetSpectronautOptions <- function(inputType = "peptide", featureLevel = "fragment", normArea = FALSE) {
  paramSet <- readSet(paramSet, "paramSet")
  # featureLevel: "precursor" (FG.Quantity) or "fragment" (F.PeakArea per
  # transition with F.ExcludedFromQuantification filtering -- the MSstats
  # SpectronauttoMSstatsFormat feature definition). Fragment-level features give
  # more measurements per protein and interference filtering, which materially
  # improve DIA calibration when paired with MSstats TMP+MBimpute summarization.
  fl <- if (is.null(featureLevel) || !nzchar(featureLevel)) "fragment" else tolower(featureLevel)
  if (!fl %in% c("precursor", "fragment")) fl <- "precursor"
  opts <- list(
    inputType = if (is.null(inputType) || !nzchar(inputType)) "peptide" else tolower(inputType),
    featureLevel = fl,
    normArea = isTRUE(as.logical(normArea))
  )
  options(pa.spectronaut.opts = opts)
  paramSet$spectronaut <- opts
  saveSet(paramSet, "paramSet")
  return(1L)
}

.readProteomeDiscoverer <- function(filePath) {
  msgSet <- readSet(msgSet, "msgSet");
  # peek header, support .gz
  header <- tryCatch({
    con <- if (grepl("\\.gz$", filePath, ignore.case = TRUE)) gzfile(filePath, "rt") else file(filePath, "rt")
    on.exit(close(con), add = TRUE)
    readLines(con, n = 1)
  }, error = function(e) NA_character_)
  if (length(header) == 0 || all(is.na(header)) || !grepl("Abundance\\.", header)) {
    return(NULL);
  }
  #msg("[ProteomeDiscoverer] reading allProteins at ", filePath)
  # only keep accession + abundance columns
  dat <- try({
    cols <- data.table::fread(filePath, header = TRUE, nrows = 0, data.table = FALSE, check.names = FALSE);
    ab.cols <- grep("^Abundance[[:space:].]", colnames(cols), value = TRUE);
    keep.cols <- c("Accession", ab.cols);
    if (length(ab.cols) == 0) stop("no Abundance columns");
    data.table::fread(filePath, header = TRUE, check.names = FALSE, data.table = FALSE, select = keep.cols)
  }, silent = TRUE);
  if (inherits(dat, "try-error")) {
    msgSet$current.msg <- c(msgSet$current.msg, "Failed to read Proteome Discoverer file.");
    saveSet(msgSet, "msgSet");
    return(NULL);
  }
  abund.idx <- grep("^Abundance", colnames(dat));
  if (length(abund.idx) == 0) {
    return(NULL);
  }
  ab.names <- colnames(dat)[abund.idx];
  ab.names <- sub("^Abundance[[:space:].]*", "", ab.names);
  samp.names <- ab.names;
  cond <- gsub("[._]?rep.*$", "", samp.names, ignore.case = TRUE);
  cond[cond == ""] <- "Condition";
  # Attempt ingestion via MSstats PD converter if available
  int.mat <- NULL; meta.list <- NULL; used_msstats <- FALSE;
  if (requireNamespace("MSstats", quietly = TRUE) && requireNamespace("reshape2", quietly = TRUE)) {
    ann <- data.frame(Run = samp.names,
                      Condition = cond,
                      BioReplicate = samp.names,
                      stringsAsFactors = FALSE);
    msin <- try(MSstats::PDtoMSstatsFormat(raw = dat,
                                           annotation = ann,
                                           useUniquePeptide = TRUE,
                                           removeFewMeasurements = FALSE,
                                           removeOxidationMpeptide = FALSE,
                                           removeProtein_with1Peptide = FALSE,
                                           summaryMethod = "TMP",
                                           MBimpute = TRUE,
                                           logTrans = 2),
                silent = TRUE);
    if (!inherits(msin, "try-error") &&
        all(c("ProteinName", "Run", "Condition", "BioReplicate", "Intensity") %in% colnames(msin))) {
      wide <- reshape2::dcast(msin, ProteinName ~ Run, value.var = "Intensity");
      int.mat <- as.matrix(wide[, -1, drop = FALSE]);
      rownames(int.mat) <- wide$ProteinName;
      storage.mode(int.mat) <- "numeric";
      meta.df <- unique(msin[, c("Run", "Condition", "BioReplicate")]);
      rownames(meta.df) <- meta.df$Run;
      meta.df$Run <- NULL;
      disc.inx <- c(Condition = TRUE, BioReplicate = TRUE);
      cont.inx <- c(Condition = FALSE, BioReplicate = FALSE);
      meta.list <- list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx);
      used_msstats <- TRUE;
    }
  }

  # Fallback to manual matrix build
  if (is.null(int.mat)) {
    int.mat <- as.matrix(dat[, abund.idx, drop = FALSE]);
    storage.mode(int.mat) <- "numeric";
    colnames(int.mat) <- samp.names;

    # feature IDs: prefer Accession, else rownames
    if ("Accession" %in% colnames(dat)) {
      row.ids <- dat$Accession;
    } else {
      row.ids <- seq_len(nrow(int.mat));
    }
    rownames(int.mat) <- row.ids;

    # metadata: Condition inferred from prefix before first digit/underscore; BioReplicate = sample name
    meta.df <- data.frame(
      Condition = factor(cond),
      BioReplicate = factor(samp.names),
      row.names = samp.names,
      stringsAsFactors = FALSE
    );
    disc.inx <- c(Condition = TRUE, BioReplicate = TRUE);
    cont.inx <- c(Condition = FALSE, BioReplicate = FALSE);
    meta.list <- list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx);
  }

  list(
    name = basename(filePath),
    data_orig = dat,
    data = int.mat,
    type = "prot",
    meta.info = meta.list,
    format = "proteome-discoverer"
  );
}


# note, try to use the fread, however, it has issues with 
# some windows 10 files "Line ending is \r\r\n. .... appears to add the extra \r in text mode on Windows"
# in such as, use the slower read.table method
.readDataTable <- function(fileName){
  msgSet <- readSet(msgSet, "msgSet");
  if(length(grep('\\.zip$',fileName,perl=TRUE))>0){
    fileName <- unzip(fileName);
    if(length(fileName) > 1){
      # test if "__MACOSX" or ".DS_Store"
      osInx <- grep('MACOSX',fileName,perl=TRUE);
      if(length(osInx) > 0){
        fileName <- fileName[-osInx];
      }
      dsInx <- grep('DS_Store',fileName,perl=TRUE);
      if(length(dsInx) > 0){
        fileName <- fileName[-dsInx];
      }
      dat.inx <- grep(".[Tt][Xx][Tt]$", fileName);
      if(length(dat.inx) != 1){
        msgSet$current.msg <- "More than one text files (.txt) found in the zip file.";
        return(NULL);
      }
    }
  }
  dat <- try(data.table::fread(fileName, header=TRUE, check.names=FALSE, blank.lines.skip=TRUE, data.table=FALSE));
  rm.inx <- apply(dat,2,function(x){all(is.na(x))});
  dat <- dat[,!rm.inx];
  if(class(dat) == "try-error"){
    #try to use "tr" to remove double return characters
    trFileName <- paste("tr -d \'\\r\' <", fileName);
    dat <- try(data.table::fread(trFileName, header=TRUE, check.names=FALSE, blank.lines.skip=TRUE, data.table=FALSE));
    if(class(dat) == "try-error"){
      print("Using slower file reader ...");
      formatStr <- substr(fileName, nchar(fileName)-2, nchar(fileName))
      if(formatStr == "txt"){
        dat <-try(read.table(fileName,header=TRUE,comment.char = "", check.names=F, as.is=T));
      }else{ # note, read.csv is more than read.table with sep=","
        dat <-try(read.csv(fileName,header=TRUE,comment.char = "", check.names=F, as.is=T));
      }  
    }
  }
  if(class(dat) == "try-error"){
    msgSet$current.msg <- "Failed to read the data table! Please check your data format.";
    saveSet(msgSet, "msgSet");
    return(NULL);
  }
  
  
  # need to remove potential empty columns
  dat <- dat[!sapply(dat, function(x) all(x == "" | is.na(x)))];
  
  return(dat);
}


####read meta file
#### return a list
.readMetaData <- function(metafileName, datOrig, metaContain) {
  #msg("[.readMetaData] entered function; metafileName=", metafileName)
  msgSet <- readSet(msgSet, "msgSet");
  na.msg <- ""
  if(is.null(msgSet$current.msg)){
    msg <-""
  }else{
    msg <- msgSet$current.msg
  }
  match.msg <- "";
  
  if(metaContain=="true"){
    meta.info <- list();
    # look for #CLASS, could have more than 1 class labels, store in a list
    cls.inx <- grep("^#CLASS", datOrig[,1]);
    if(length(cls.inx) > 0){ 
      for(i in 1:length(cls.inx)){
        inx <- cls.inx[i];
        cls.nm <- substring(datOrig[inx, 1],2); # discard the first char #
        if(nchar(cls.nm) > 6){
          cls.nm <- substring(cls.nm, 7); # remove class
        }
        if(grepl("[[:blank:]]", cls.nm)){
          cls.nm<- gsub("\\s+","_", cls.nm);
          msg <- c(msg, " Blank spaces in group names are replaced with underscore '_'! ");
        }
        cls.lbls <- setNames(as.character(datOrig[inx, -1]),colnames(datOrig)[-1]);
        # test NA
        na.inx <- is.na(cls.lbls);
        cls.lbls[na.inx] <- "NA";
        cls.lbls <- ClearFactorStrings(cls.lbls);
        meta.info[[cls.nm]] <- cls.lbls;
      }
    }else{
      msgSet$current.msg <- "No metadata labels #CLASS found in your data!";
      saveSet(msgSet, "msgSet");
      return(NULL);
    }
    
    meta.info <- data.frame(meta.info);
    rownames(meta.info) = colnames(datOrig)[-1]
  }else{ # metadata input as an individual table
    #msg("[.readMetaData] reading external metadata file.")
    mydata <- try(data.table::fread(metafileName, header=TRUE, check.names=FALSE, data.table=FALSE));
    if(class(mydata) == "try-error"){
      msgSet$current.msg <- "Failed to read the metadata table! Please check your data format.";
      saveSet(msgSet, "msgSet");
      return(NULL);
    }
    #msg("[.readMetaData] mydata head:\n", paste(capture.output(head(mydata)), collapse="\n"))

    # standardize column name for #NAME
    name_col_inx <- which(tolower(colnames(mydata)) == "#name")
    if (length(name_col_inx) > 0) {
        colnames(mydata)[name_col_inx[1]] <- "#NAME"
        #msg("[.readMetaData] Found and standardized #NAME column.")
    }

    # trim whitespace from sample names before matching
    if (!("#NAME" %in% colnames(mydata))) {
      if ("SampleID" %in% colnames(mydata)) {
        mydata$`#NAME` <- mydata$SampleID
      } else if ("Sample" %in% colnames(mydata)) {
        mydata$`#NAME` <- mydata$Sample
      } else if ("Run" %in% colnames(mydata)) {
        mydata$`#NAME` <- mydata$Run
      } else if ("Raw.file" %in% colnames(mydata)) {
        mydata$`#NAME` <- mydata$Raw.file
      } else if ("Raw file" %in% colnames(mydata)) {
        mydata$`#NAME` <- mydata[["Raw file"]]
      } else if ("R.FileName" %in% colnames(mydata)) {
        mydata$`#NAME` <- mydata$R.FileName
      } else if (ncol(mydata) >= 2 &&
                 length(intersect(
                   trimws(as.character(mydata[[1]])),
                   trimws(if (is.matrix(datOrig)) colnames(datOrig) else colnames(datOrig)[-1]))) > 0) {
        # No explicit identifier header. A metadata sheet saved with row names
        # (write.csv / fast.write(row.names = TRUE)) has an EMPTY first-column header,
        # which fread auto-names "V1". .readMetaData ITSELF writes exactly such a file
        # (fast.write(meta.info, "metadata_processed.csv", row.names = TRUE) below), so a
        # saved project re-fed through "Start a new analysis" would otherwise fail to
        # round-trip: the reader rejected the file it just wrote, meta.info came back
        # NULL, and ReadTabExpressData fell back to .synthesizeMetaFromRuns() -- one group
        # per sample (the primary factor collapses to the sample IDs). Treat the first
        # column as the sample identifier when its values match the data's sample columns.
        colnames(mydata)[1] <- "#NAME"
      } else {
        msgSet$current.msg <- "Metadata file must contain a sample identifier column (#NAME, SampleID, Sample, Run, Raw.file, Raw file, or R.FileName).";
        saveSet(msgSet, "msgSet");
        return(NULL);
      }
    }
    # Ensure #NAME is the first column for downstream processing
    mydata <- mydata[, c("#NAME", setdiff(colnames(mydata), "#NAME")), drop = FALSE]
    # Drop duplicate sample identifier columns (e.g., Sample / SampleID) to avoid treating them as metadata
    dup_cols <- setdiff(which(vapply(mydata, function(col) {
      identical(trimws(as.character(col)), mydata$`#NAME`)
    }, logical(1))), 1)
    if (length(dup_cols) > 0) {
      mydata <- mydata[, -dup_cols, drop = FALSE]
    }
    mydata$`#NAME` <- trimws(as.character(mydata$`#NAME`))
    colnames(datOrig) <- trimws(colnames(datOrig))
    #msg("[.readMetaData] datOrig dim=", paste(dim(datOrig), collapse="x"), "; is.matrix=", is.matrix(datOrig))
    #msg("[.readMetaData] head(colnames(datOrig)): ", paste(head(colnames(datOrig)), collapse=", "))

    # Align to data columns (exclude feature column)
    smpl_nms <- colnames(datOrig)
    if (!is.matrix(datOrig)) {
      smpl_nms <- smpl_nms[-1]
    }
    #msg("[.readMetaData] smpl_nms to match: ", paste(head(smpl_nms), collapse=", "))
    
    hit.inx <- match(smpl_nms, mydata$`#NAME`)
    if (anyNA(hit.inx) && is.character(mydata$`#NAME`)) {
      # Spectronaut pivot headers ("[1] run.htrms.PG.Quantity") are read as the
      # bare run name; accept metadata written with either form.
      alt.hit <- match(smpl_nms, .cleanSpectronautRunName(mydata$`#NAME`))
      fix <- is.na(hit.inx) & !is.na(alt.hit)
      if (any(fix)) {
        mydata$`#NAME`[alt.hit[fix]] <- smpl_nms[fix]
        hit.inx <- match(smpl_nms, mydata$`#NAME`)
      }
    }
    #msg("[.readMetaData] hit.inx: ", paste(head(hit.inx), collapse=", "))

    miss.meta <- is.na(hit.inx)
    if (any(miss.meta)) {
      drop.smpl <- smpl_nms[miss.meta]
      if (is.matrix(datOrig)) {
        datOrig <- datOrig[, !miss.meta, drop=FALSE]
      } else {
        datOrig <- datOrig[, c(TRUE, !miss.meta), drop=FALSE]
      }
      match.msg <- paste0(match.msg, length(drop.smpl), " samples not found in metadata dropped: ", paste(drop.smpl, collapse=", "), ". ")
      smpl_nms <- smpl_nms[!miss.meta]
      #msg("[.readMetaData] smpl_nms updated after dropping non-meta samples: ", paste(head(smpl_nms), collapse=", "))
      hit.inx <- hit.inx[!miss.meta]
    }
    miss.data <- is.na(match(mydata$`#NAME`, smpl_nms))
    if (any(miss.data)) {
      drop.meta <- mydata$`#NAME`[miss.data]
      mydata <- mydata[!miss.data, , drop=FALSE]
      match.msg <- paste0(match.msg, length(drop.meta), " metadata rows removed (no matching data): ", paste(head(drop.meta, 3), collapse=", "), ". ")
    }
    mydata <- mydata[match(smpl_nms, mydata$`#NAME`), , drop=FALSE]
    rownames(mydata) <- mydata$`#NAME`
    # Replace common Excel error tokens with NA so downstream checks keep the samples
    errTokens <- c("#VALUE!", "#DIV/0!", "#N/A", "#NULL!", "#NUM!", "#REF!")
    for(token in errTokens) {
      mydata[mydata == token] <- NA
    }
    mydata[mydata == ""] <- NA
    mydata[is.na(mydata)] <- "NA";
    # look for #NAME, store in a list
    sam.inx <- which(colnames(mydata) == "#NAME")
    if(length(sam.inx) > 0){
      name_col <- sam.inx[1]
      smpl_nm<-mydata[, name_col];
    smpl_var<-colnames(mydata[-name_col]);
    }else{
      msgSet$current.msg <- "Please make sure you have the label #NAME in your sample data file!";
      saveSet(msgSet, "msgSet");
      return(NULL);
    }

    empt <- remove_empty_cols(mydata)
    mydata <- empt$cleaned
    if (length(empt$droppedNames)) {
      match.msg <- paste0(
        match.msg, "Columns ",
        paste(empt$droppedNames, collapse = ", "),
        " were completely empty and removed from metadata file.   "
      )
    }
    
    # covert to factor
    mydata <-data.frame(lapply(1:ncol(mydata),function(x){
      mydata[,x]=unlist(ClearFactorStrings(mydata[,x]))
    }))
    mydata <- mydata[,-name_col,drop=F]; # converting to character matrix as duplicate row names not allowed in data frame.
    if(nrow(mydata)==1){
      msgSet$current.msg <- "Only one sample in the dataset or the metadata file must be transposed!";
      saveSet(msgSet, "msgSet");
      return(NULL);
    }
    rownames(mydata) <- smpl_nm;
    colnames(mydata) <- smpl_var;
    
    # empty cell or NA cannot be tolerated in metadata
    na.inx  <- is.na(mydata);
    na.msg <- na.msg1 <- NULL;
    if(sum(na.inx) > 0){
      na.msg1 <- paste("A total of", sum(na.inx), "empty or NA values were detected. Please update in using metadata editor");
    }
    
    #Check group label names for spaces and replace with underscore
    meta.info <- data.frame(mydata,check.names=FALSE);
    if(any(grepl("[[:blank:]]", names(meta.info)))){
      names(meta.info) <- gsub("\\s+","_", names(meta.info));
      na.msg1 <- c(na.msg1, "Blank spaces in group names are replaced with underscore '_'");
    }
    
  }
  
  # Ensure meta.info is a data.frame
  if (!is.data.frame(meta.info)) {
    meta.info <- as.data.frame(meta.info, stringsAsFactors = FALSE)
    if (is.null(rownames(meta.info)) || any(rownames(meta.info) == "")) {
      rownames(meta.info) <- colnames(datOrig)[-1][seq_len(nrow(meta.info))]
    }
  }

  # expose sanitized metadata for debugging
  fast.write(meta.info, file = "metadata_processed.csv", row.names = TRUE)
  disc.inx <- GetDiscreteInx(meta.info);
  if(sum(disc.inx) == length(disc.inx)){
    na.msg <- c(na.msg,"All metadata columns are OK!")
  }else{
    bad.meta<- paste(names(disc.inx)[!disc.inx], collapse="; ");
    na.msg <- c(na.msg, paste0("<font style=\"color:red\">Detected presence of unique values in the following columns: <b>", bad.meta, "</b></font>","Please make sure the metadata is in right format! You can use meta editor to update the information !"));
  }
  
  cont.inx <- GetNumbericalInx(meta.info);
  cont.inx <- !disc.inx & cont.inx; # discrete is first
  
  rmcol <- intersect(which(!disc.inx),which(!cont.inx ))
  
  if(length(rmcol)==1){
    match.msg <- paste0(match.msg, "Column ",names(meta.info)[rmcol]," is removed due to lack of replicates!   " )
  }else if(length(rmcol)>1){
    match.msg <- paste0(match.msg, "Columns ",paste(names(meta.info)[rmcol],collapse = ", ")," are removed due to lack of replicates!   " )
  }
  
  # Removal and re-ordering are separate concerns. Folding them into one guard made the message
  # above true only half the time: rmcol columns are announced as removed whenever any exist, but
  # the cbind that removed them ran only when a continuous column happened to be present. A column
  # dropped here also disappears from colnames(meta.info), which is what the covariate resolver
  # intersects against, so a covariate assigned to it was discarded silently.
  if(length(rmcol) > 0){
    meta.info <- meta.info[, -rmcol, drop=FALSE];
    disc.inx  <- disc.inx[colnames(meta.info)];
    cont.inx  <- cont.inx[colnames(meta.info)];
  }
  if(sum(cont.inx)>0){
    # make sure the discrete data is on the left side
    meta.info <- cbind(meta.info[,disc.inx, drop=FALSE], meta.info[,cont.inx, drop=FALSE]);
  }
  disc.inx <- disc.inx[colnames(meta.info)]
  cont.inx <- cont.inx[colnames(meta.info)]
  msgSet$match.msg <-match.msg
  msgSet$na.msg <- na.msg
  saveSet(msgSet, "msgSet");  
  return(list(meta.info=meta.info,disc.inx=disc.inx,cont.inx=cont.inx))
}

# Helper: read FragPipe LFQ protein table + experiment annotation
.readFragpipeLfq <- function(data.file, meta.file, opts = list(quantType = "protein_maxlfq", removeContaminants = TRUE, minProb = NA, minPeptides = NA)) {
  if (!file.exists(data.file)) {
    AddErrMsg(paste0("[FragPipe] data file not found: ", data.file))
    return(NULL)
  }
  if (is.null(meta.file) || meta.file == "" || !file.exists(meta.file)) {
    AddErrMsg("[FragPipe] metadata file (experiment annotation) is required but was not provided or not found.")
    return(NULL)
  }
  dat <- tryCatch(read.delim(data.file, check.names = FALSE, stringsAsFactors = FALSE, comment.char = ""), error = function(e) NULL)
  if (is.null(dat)) {
    AddErrMsg(paste0("[FragPipe] unable to read data file: ", data.file))
    return(NULL)
  }
  meta <- tryCatch(read.delim(meta.file, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(meta)) {
    AddErrMsg(paste0("[FragPipe] unable to read metadata file: ", meta.file))
    return(NULL)
  }

  # Identify run column
  run.col.cands <- c("Run", "Filename", "Raw.file", "Raw", "Experiment", "experiment", "BioReplicate", "BioRep",
                     "sample_name", "Sample.Name", "Sample", "sample", "#NAME", "NAME")
  run.col <- run.col.cands[run.col.cands %in% colnames(meta)]
  if (length(run.col) == 0) {
    run.col <- colnames(meta)[1]
  } else {
    run.col <- run.col[1]
  }
  runs <- as.character(meta[[run.col]])

  # Condition and BioReplicate
  cond.col.cands <- c("Condition", "Group", "BioGroup", "condition", "group")
  cond.col <- cond.col.cands[cond.col.cands %in% colnames(meta)]
  condition <- if (length(cond.col) > 0) meta[[cond.col[1]]] else rep("Group1", length(runs))
  biorep.col <- c("BioReplicate", "BioRep", "Replicate", "replicate")[c("BioReplicate", "BioRep", "Replicate", "replicate") %in% colnames(meta)]
  biorep <- if (length(biorep.col) > 0) meta[[biorep.col[1]]] else seq_along(runs)

  meta.df <- data.frame(Condition = factor(condition), BioReplicate = factor(biorep), stringsAsFactors = FALSE)
  rownames(meta.df) <- runs
  disc.inx <- c(Condition = TRUE, BioReplicate = TRUE)
  cont.inx <- c(Condition = FALSE, BioReplicate = FALSE)

  # optional contaminant filtering (marked by "is contaminant" or similar)
  if (isTRUE(opts$removeContaminants)) {
    contam.cols <- grep("contaminant", tolower(colnames(dat)), value = TRUE)
    if (length(contam.cols) > 0) {
      keep <- dat[[contam.cols[1]]] != "+" & dat[[contam.cols[1]]] != TRUE
      if (any(keep)) {
        dat <- dat[keep, , drop = FALSE]
      }
    }
  }

  # optional evidence thresholds
  if (!is.null(opts$minProb) && !is.na(opts$minProb)) {
    prob.cols <- grep("(?i)^protein[ ._]probability$", colnames(dat), perl = TRUE, value = TRUE)
    if (length(prob.cols) > 0) {
      dat <- dat[as.numeric(dat[[prob.cols[1]]]) >= as.numeric(opts$minProb), , drop = FALSE]
    }
  }
  if (!is.null(opts$minPeptides) && !is.na(opts$minPeptides)) {
    pep.cols <- grep("(?i)^combined[ ._]total[ ._]peptides$", colnames(dat), perl = TRUE, value = TRUE)
    if (length(pep.cols) > 0) {
      dat <- dat[as.numeric(dat[[pep.cols[1]]]) >= as.numeric(opts$minPeptides), , drop = FALSE]
    }
  }

  # Intensity columns
  norm <- function(x) gsub("[^A-Za-z0-9]", "", tolower(x))
  runs.norm <- norm(runs)
  cols <- colnames(dat)
  cols.norm <- norm(cols)

  pick_col_for_run <- function(rn) {
    idx <- which(grepl(rn, cols.norm, fixed = TRUE))
    if (length(idx) == 0) return(NA_character_)
    qtype <- if (!is.null(opts$quantType)) opts$quantType else "protein_maxlfq"
    if (qtype == "protein_maxlfq") {
      maxlfq <- idx[grepl("maxlfq", cols.norm[idx])]
      if (length(maxlfq) > 0) return(cols[maxlfq[1]])
      inten <- idx[grepl("intensity", cols.norm[idx])]
      if (length(inten) > 0) return(cols[inten[1]])
      return(cols[idx[1]])
    } else if (qtype == "protein_intensity") {
      inten <- idx[grepl("intensity", cols.norm[idx])]
      if (length(inten) > 0) return(cols[inten[1]])
      maxlfq <- idx[grepl("maxlfq", cols.norm[idx])]
      if (length(maxlfq) > 0) return(cols[maxlfq[1]])
      return(cols[idx[1]])
    } else if (qtype == "ion_msstats") {
      # allow precursor/ion level: prefer Ion or Precursor columns if present
      ion <- idx[grepl("ion|precursor", cols.norm[idx])]
      if (length(ion) > 0) return(cols[ion[1]])
      inten <- idx[grepl("intensity", cols.norm[idx])]
      if (length(inten) > 0) return(cols[inten[1]])
      return(cols[idx[1]])
    } else {
      cols[idx[1]]
    }
  }

  match.cols <- vapply(runs.norm, pick_col_for_run, character(1))
  missing <- is.na(match.cols) | match.cols == ""
  if (any(missing)) {
    #msg("[FragPipe][WARN] could not find intensity columns for runs: ", paste(runs[missing], collapse = ", "))
    match.cols <- match.cols[!missing]
    runs <- runs[!missing]
    runs.norm <- runs.norm[!missing]
  }
  if (length(match.cols) == 0) {
    # fallback: any column starting with Intensity or LFQ.intensity
    match.cols <- grep("^(Intensity|LFQ.intensity)", colnames(dat), value = TRUE, ignore.case = TRUE)
  }
  if (length(match.cols) == 0) {
    AddErrMsg(paste0("[FragPipe] could not match intensity columns to runs (checked normalized run names and Intensity*/LFQ.intensity* columns). Metadata sample names: ",
                      paste(meta[[run.col]], collapse = ", ")))
    return(NULL)
  }

  # keep in the same order as runs vector (mapping run -> selected column)
  run_cols <- setNames(match.cols, runs)
  intens <- dat[, unname(run_cols), drop = FALSE]
  intens <- .safe_numeric_matrix(intens)
  id.col <- if ("Protein ID" %in% colnames(dat)) {
    dat[["Protein ID"]]
  } else if ("Protein" %in% colnames(dat)) {
    dat$Protein
  } else if ("Protein.IDs" %in% colnames(dat)) {
    dat$Protein.IDs
  } else if ("Protein.ID" %in% colnames(dat)) {
    dat$Protein.ID
  } else {
    dat[[1]]
  }
  rownames(intens) <- id.col
  colnames(intens) <- names(run_cols)[seq_len(ncol(intens))]

  # Extract peptide/spectral count for DEqMS
  pepcount <- NULL
  count.col.candidates <- c("Combined Total Peptides", "Total Peptides", "Peptides",
                            "Combined Spectral Count", "Spectral Count", "Total Spectral Count")
  for (col.name in count.col.candidates) {
    if (col.name %in% colnames(dat)) {
      pepcount <- as.numeric(dat[[col.name]])
      names(pepcount) <- id.col
      #msg("[FragPipe] Extracted ", col.name, " for DEqMS (range: ", min(pepcount, na.rm=TRUE), "-", max(pepcount, na.rm=TRUE), ")")
      break
    }
  }

  # Save FragPipe metadata for later filtering during normalization
  fp_metadata <- data.frame(
    Protein = id.col,
    stringsAsFactors = FALSE
  )

  # Helper function to find column with flexible name matching (space vs dot)
  find_column <- function(dat, candidates) {
    for (name in candidates) {
      if (name %in% colnames(dat)) return(name)
    }
    return(NULL)
  }

  # Add contaminant flag if present (check both space and dot versions)
  contam_col <- find_column(dat, c("Is Contaminant", "Is.Contaminant"))
  if (!is.null(contam_col)) {
    fp_metadata$Is.Contaminant <- dat[[contam_col]]
  }

  # Add protein probability if present (check both space and dot versions)
  prob_col <- find_column(dat, c("Protein Probability", "Protein.Probability"))
  if (!is.null(prob_col)) {
    fp_metadata$Protein.Probability <- as.numeric(dat[[prob_col]])
  }

  # Add peptide counts if present
  if (!is.null(pepcount)) {
    for (col.name in count.col.candidates) {
      if (col.name %in% colnames(dat)) {
        fp_metadata$Combined.Total.Peptides <- as.numeric(dat[[col.name]])
        break
      }
    }
  }

  ov_qs_save(fp_metadata, "fragpipe_metadata.qs")
  #msg("[FragPipe] Saved metadata with ", nrow(fp_metadata), " proteins for later filtering")

  list(
    data = intens,
    data_orig = intens,
    type = "prot",
    format = "fragpipe-lfq",
    meta.info = list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx),
    pepcount = pepcount
  )
}

  remove_empty_cols <- function(df) {
    keep <- vapply(df, function(col) {
      any(nzchar(trimws(col)) & !is.na(col))
    }, logical(1))
    list(
      cleaned = df[ , keep, drop = FALSE],
      droppedNames = names(keep)[!keep]
    )
  }

GetAnalysisType <- function(){
  paramSet <- readSet(paramSet, "paramSet");
  return(paramSet$oneDataAnalType);
}

 GetViewData <- function(dataname){
    dat <- .readDataTable(dataname);   
        row.num <- nrow(dat);
        col.num <- ncol(dat);
        if(row.num > 100){
            row.num <- 100;
        }
        if(col.num > 10){
            col.num <- 10;
        }
        write.csv(dat[1:row.num, 1:col.num], file="raw_dataview.csv");
 
}


 


# Helper: read DIA-NN report.tsv (toy example from diann-rpackage)
.readDiannReport <- function(data.file, meta.file = "", opts = list(fileType = "protein_matrix", qvalueFilter = TRUE)) {
  if (!file.exists(data.file)) {
    AddErrMsg(paste0("[DIA-NN] data file not found: ", data.file))
    return(NULL)
  }
  normalize.cached.diann <- function(obj) {
    if (!is.list(obj)) {
      return(NULL)
    }
    mat <- NULL
    if (!is.null(obj$data) && (is.matrix(obj$data) || is.data.frame(obj$data))) {
      mat <- as.matrix(obj$data)
    } else if (!is.null(obj$data.norm) && (is.matrix(obj$data.norm) || is.data.frame(obj$data.norm))) {
      mat <- as.matrix(obj$data.norm)
    }
    if (is.null(mat)) {
      return(NULL)
    }
    storage.mode(mat) <- "numeric"

    meta.info <- obj$meta.info
    if (is.data.frame(meta.info)) {
      meta.df <- meta.info
      disc.inx <- if (!is.null(obj$disc.inx)) obj$disc.inx else GetDiscreteInx(meta.df)
      cont.inx <- if (!is.null(obj$cont.inx)) obj$cont.inx else (!disc.inx & GetNumbericalInx(meta.df))
      meta.info <- list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx)
    }
    if (is.null(meta.info) || is.null(meta.info$meta.info)) {
      meta.info <- .synthesizeMetaFromRuns(colnames(mat))
    }

    list(
      data = mat,
      data_orig = mat,
      type = if (!is.null(obj$type)) obj$type else "peptide",
      format = if (!is.null(obj$format)) obj$format else "diann-pr_matrix",
      idType = if (!is.null(obj$idType)) obj$idType else "uniprot",
      organism = if (!is.null(obj$organism)) obj$organism else "human",
      meta.info = meta.info,
      prot.map = obj$prot.map,
      pepcount = obj$pepcount
    )
  }

  dat <- tryCatch(
    suppressWarnings(read.delim(data.file, check.names = FALSE, stringsAsFactors = FALSE, comment.char = "")),
    error = function(e) NULL
  )
  if (is.null(dat)) {
    cached <- tryCatch(normalize.cached.diann(ov_qs_read(data.file)), error = function(e) NULL)
    if (!is.null(cached)) {
      return(cached)
    }
    msgSet <- readSet(msgSet, "msgSet")
    if (!is.null(msgSet)) {
      msgSet$current.msg <- "Unable to read DIA-NN data file. Expected a tab-delimited DIA-NN report/pr_matrix table."
      saveSet(msgSet, "msgSet")
    }
    return(NULL)
  }

  file.type <- if (!is.null(opts$fileType)) opts$fileType else "protein_matrix"
  q.filter <- isTRUE(opts$qvalueFilter)

  # Read metadata file if provided
  meta <- NULL
  has.external.meta <- !is.null(meta.file) && meta.file != "" && file.exists(meta.file)
  if (has.external.meta) {
    #msg('[DIA-NN] Reading external metadata file: ', meta.file)
    # Try tab-separated first (most common for .tsv), then comma-separated
    meta <- tryCatch(read.delim(meta.file, check.names = FALSE, stringsAsFactors = FALSE, sep = "\t", comment.char = ""),
                     error = function(e) NULL)

    # Check if tab-separated reading resulted in only 1 column - likely a CSV file
    if (!is.null(meta) && ncol(meta) == 1) {
      #msg('[DIA-NN] Tab-separated read yielded only 1 column; trying comma-separated')
      meta <- tryCatch(read.delim(meta.file, check.names = FALSE, stringsAsFactors = FALSE, sep = ",", comment.char = ""),
                       error = function(e) NULL)
    }

    # If still null or failed, try auto-detect
    if (is.null(meta)) {
      meta <- tryCatch(read.table(meta.file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, comment.char = ""),
                       error = function(e) NULL)
    }

    if (is.null(meta)) {
      #msg('[DIA-NN][WARN] unable to read metadata file; will use defaults')
      has.external.meta <- FALSE
    }
  }

  # Check if this is matrix format (has Protein.Ids column + multiple intensity columns)
  cols <- colnames(dat)

  # Detect precursor/peptide matrix format (pr_matrix): has Precursor.Id column
  is.pr.matrix.format <- any(c("Precursor.Id", "Precursor.ID", "PrecursorId", "Precursor_Id") %in% cols)

  if (is.pr.matrix.format || file.type == "pr_matrix") {
    #msg('[DIA-NN] Detected precursor matrix format (pr_matrix)')

    precursor.col <- intersect(c("Precursor.Id", "Precursor.ID", "PrecursorId", "Precursor_Id"), cols)[1]
    if (is.na(precursor.col)) {
      AddErrMsg("[DIA-NN] Precursor.Id column not found in pr_matrix format")
      return(NULL)
    }

    # Annotation columns to exclude from intensity matrix
    annot.cols.pr <- c("Protein.Group", "Protein.Groups", "Protein.Ids", "Protein.Names",
                       "Genes", "Gene.Names", "Gene", "First.Protein.Description", "Description",
                       "Proteotypic", "Stripped.Sequence", "Modified.Sequence", "Modified.Sequence.Unique",
                       "Precursor.Charge", "Precursor.Id", "Precursor.ID", "PrecursorId", "Precursor_Id",
                       "Q.Value", "PEP", "Global.Q.Value", "Protein.Q.Value", "PG.Q.Value",
                       "Run", "File.Name", "Condition", "BioReplicate", "Experiment", "Mass",
                       "Decoy", "Decoy.Evidence")
    annot.cols.pr.present <- intersect(annot.cols.pr, cols)

    candidate.cols <- setdiff(cols, annot.cols.pr.present)
    intensity.cols <- sapply(candidate.cols, function(col) {
      col.data <- dat[[col]]
      has.path <- grepl("[/\\\\]", col)
      sample.vals <- head(col.data[!is.na(col.data)], 10)
      if (length(sample.vals) == 0) return(FALSE)
      is.numeric.col <- !any(is.na(suppressWarnings(as.numeric(sample.vals))))
      return(has.path || is.numeric.col)
    })
    intensity.cols <- names(intensity.cols)[intensity.cols]

    if (length(intensity.cols) == 0) {
      AddErrMsg("[DIA-NN] No intensity columns found in pr_matrix format")
      return(NULL)
    }

    intens <- as.matrix(dat[, intensity.cols, drop = FALSE])
    storage.mode(intens) <- "numeric"

    # Use Precursor.Id as row identifiers (peptide-level)
    precursor.ids <- as.character(dat[[precursor.col]])
    if (any(is.na(precursor.ids) | precursor.ids == "")) {
      valid.rows <- !is.na(precursor.ids) & precursor.ids != ""
      intens <- intens[valid.rows, , drop = FALSE]
      dat <- dat[valid.rows, , drop = FALSE]
      precursor.ids <- precursor.ids[valid.rows]
    }

    # Make unique if duplicated
    if (any(duplicated(precursor.ids))) {
      precursor.ids <- make.unique(precursor.ids)
    }
    rownames(intens) <- precursor.ids

    # Remove all-NA rows
    all.na.rows <- rowSums(!is.na(intens)) == 0
    if (any(all.na.rows)) {
      intens <- intens[!all.na.rows, , drop = FALSE]
      dat <- dat[!all.na.rows, , drop = FALSE]
      precursor.ids <- rownames(intens)
    }

    # Build peptide-to-protein map
    prot.map <- NULL
    if ("Protein.Ids" %in% cols) {
      # parse each distinct Protein.Ids string once, expand back by match()
      pid.all <- as.character(dat$Protein.Ids)
      pid.u <- unique(pid.all)
      clean.prots <- vapply(strsplit(pid.u, "[;|,]"), function(x) {
        x <- x[nchar(trimws(x)) > 0]
        if (length(x) == 0) return(NA_character_)
        trimws(x[1])
      }, character(1))[match(pid.all, pid.u)]
      prot.map <- data.frame(
        Peptide = rownames(intens),
        Protein = clean.prots,
        stringsAsFactors = FALSE
      )
    }

    # Metadata
    runs <- colnames(intens)
    if (has.external.meta) {
      run.col.cands <- c("Run", "Filename", "Raw.file", "File.Name", "Sample.Name", "Sample",
                         "sample", "Name", "#Name", "experiment", "Experiment")
      run.col <- run.col.cands[run.col.cands %in% colnames(meta)]
      run.col <- if (length(run.col) == 0) colnames(meta)[1] else run.col[1]
      meta.runs <- as.character(meta[[run.col]])
      run.map <- sapply(runs, function(r) {
        idx <- which(meta.runs == r); if (length(idx) > 0) return(idx[1])
        r.base <- basename(r); idx <- which(meta.runs == r.base); if (length(idx) > 0) return(idx[1])
        r.noext <- gsub("\\.[^.]*$", "", r.base); idx <- which(meta.runs == r.noext); if (length(idx) > 0) return(idx[1])
        return(NA)
      })
      if (all(is.na(run.map))) {
        msg("[DIA-NN][WARN] pr_matrix: could not match data columns to metadata rows; using default metadata")
        has.external.meta <- FALSE
      } else {
        meta.df <- meta[run.map[!is.na(run.map)], , drop = FALSE]
        meta.df[[run.col]] <- NULL
        rownames(meta.df) <- runs[!is.na(run.map)]
        if (any(is.na(run.map))) intens <- intens[, !is.na(run.map), drop = FALSE]
      }
    }
    if (!has.external.meta) {
      meta.df <- data.frame(Condition = factor(rep('Group1', length(colnames(intens)))), stringsAsFactors = FALSE)
      rownames(meta.df) <- colnames(intens)
    }
    disc.inx <- sapply(meta.df, function(col) is.character(col) || is.factor(col) || (is.numeric(col) && length(unique(col)) <= 10))
    cont.inx <- !disc.inx
    names(disc.inx) <- colnames(meta.df)
    names(cont.inx) <- colnames(meta.df)
    for (i in which(disc.inx)) if (!is.factor(meta.df[[i]])) meta.df[[i]] <- factor(meta.df[[i]])

    # Save DIA-NN metadata (row-aligned with intens after filtering)
    diann_meta <- data.frame(Protein.IDs = rownames(intens), stringsAsFactors = FALSE)
    if ("Proteotypic" %in% cols) {
      diann_meta$Proteotypic <- as.integer(dat$Proteotypic)
    }

    # Parse OpenProt/DIA-NN tags from Protein.Ids column.
    # The Genes column in DIA-NN output is unreliable for OpenProt FASTAs:
    # DIA-NN reads "GN=GENE TA=..." as one gene name string, and most rows are empty.
    # Protein.Ids always carries the full header, so parse tags directly from it.
    parse.openprot.tag <- function(strings, tag) {
      pattern <- paste0("\\b", tag, "=([^ ]+)")
      has.tag  <- grepl(pattern, strings, perl = TRUE)
      values   <- ifelse(has.tag,
                         sub(paste0(".*\\b", tag, "=([^ ]+).*"), "\\1", strings, perl = TRUE),
                         NA_character_)
      sub(",.*$", "", values)  # keep only the first accession when comma-separated
    }

    if ("Protein.Ids" %in% cols) {
      raw.pids    <- as.character(dat$Protein.Ids)
      diann_meta$GN <- parse.openprot.tag(raw.pids, "GN")   # clean gene name
      diann_meta$TA <- parse.openprot.tag(raw.pids, "TA")   # first transcript accession
      diann_meta$PA <- parse.openprot.tag(raw.pids, "PA")   # first protein accession
      # Gene = GN when available; fall through to Genes column below if not
      diann_meta$Gene <- diann_meta$GN
    }

    # Fallback: parse Gene from the Genes column (standard DIA-NN / non-OpenProt FASTAs)
    if (all(is.na(diann_meta$Gene))) {
      gene.col.nm <- intersect(c("Genes", "Gene", "Gene.Names"), cols)[1]
      if (!is.na(gene.col.nm)) {
        raw.genes <- as.character(dat[[gene.col.nm]])
        diann_meta$Gene <- vapply(strsplit(raw.genes, "[;|,]"), function(x) {
          x <- trimws(x[nchar(trimws(x)) > 0])
          if (length(x) == 0) return(NA_character_)
          gsub("\\s+TA=.*$", "", x[1])  # strip TA= tag if DIA-NN included it
        }, character(1))
      }
    }

    # Precursor count per protein group
    if (!is.null(prot.map)) {
      prot_prec_counts <- table(prot.map$Protein)
      diann_meta$Peptide.Count <- as.integer(prot_prec_counts[prot.map$Protein[match(rownames(intens), prot.map$Peptide)]])
    }
    # Sequence columns needed for PTM occupancy analysis
    if ("Stripped.Sequence" %in% cols)
      diann_meta$Stripped.Sequence <- as.character(dat$Stripped.Sequence)
    if ("Modified.Sequence" %in% cols)
      diann_meta$Modified.Sequence <- as.character(dat$Modified.Sequence)
    if ("Precursor.Charge" %in% cols)
      diann_meta$Precursor.Charge <- as.integer(dat$Precursor.Charge)
    ov_qs_save(diann_meta, "diann_metadata.qs")

    return(list(
      data = intens,
      data_orig = intens,
      type = 'peptide',
      format = 'diann-pr_matrix',
      idType = 'uniprot',
      organism = 'human',
      meta.info = list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx),
      prot.map = prot.map
    ))
  }

  # Newer DIA-NN versions write pg_matrix.tsv with a "Protein.Group" column
  # instead of "Protein.Ids" -- accept either as the protein-id column.
  id.col <- intersect(c("Protein.Ids", "Protein.Group"), cols)[1]

  is.matrix.format <- !is.na(id.col) &&
                      ("Protein.Names" %in% cols || "features" %in% cols) &&
                      ncol(dat) > 3  # More than just annotation columns
  if (file.type == "protein_matrix" && !is.matrix.format) {
    #msg("[DIA-NN] WARNING: fileType=protein_matrix but could not detect matrix format; attempting anyway")
  }

  if (is.matrix.format || file.type == "protein_matrix") {
    #msg('[DIA-NN] Detected matrix format with Protein.Ids column')

    # Use Protein.Ids/Protein.Group as rownames (keep full IDs, don't split)
    if (is.na(id.col)) {
      AddErrMsg(paste0("[DIA-NN] Protein.Ids/Protein.Group column not found in matrix format. Columns present: ",
                        paste(cols, collapse = ", ")))
      return(NULL)
    }

    # Identify annotation columns to remove (more comprehensive list)
    annot.cols <- c("Protein.Ids", "Protein.Names", "features", "Protein.Groups",
                    "First.Protein.Description", "Proteotypic", "Stripped.Sequence",
                    "Modified.Sequence", "Precursor.Charge", "Q.Value", "PEP",
                    "Global.Q.Value", "Protein.Q.Value", "PG.Q.Value", "GG.Q.Value",
                    "Translated.Q.Value", "Lib.Q.Value", "Lib.PG.Q.Value",
                    "Protein.Group", "Protein.Names", "Protein.Descriptions",
                    "Gene.Names", "Gene.Symbols", "Gene", "Description",
                    "Organism", "Species", "UniProt", "Accession", "Entry",
                    "Length", "Mass", "Sequence.Coverage", "Coverage",
                    "Unique.Peptides", "Peptides", "PSMs", "Razor.Peptides",
                    "MW", "Calc.pI", "Score", "iBAQ", "Fasta.headers")
    annot.cols.present <- intersect(annot.cols, cols)

    # Intensity columns are columns that:
    # 1. Are NOT in the annotation list
    # 2. Contain file paths (have "/" or "\") OR are all numeric
    candidate.cols <- setdiff(cols, annot.cols.present)

    intensity.cols <- sapply(candidate.cols, function(col) {
      col.data <- dat[[col]]
      # Check if column name looks like a file path
      has.path <- grepl("[/\\\\]", col)
      # Check if values are numeric (try converting first few non-NA values)
      sample.vals <- head(col.data[!is.na(col.data)], 10)
      if (length(sample.vals) == 0) return(FALSE)
      is.numeric.col <- !any(is.na(suppressWarnings(as.numeric(sample.vals))))
      # Accept if it's a file path OR all numeric
      return(has.path || is.numeric.col)
    })

    intensity.cols <- names(intensity.cols)[intensity.cols]

    if (length(intensity.cols) == 0) {
      AddErrMsg(paste0("[DIA-NN] No intensity columns found in matrix format. Candidate columns were: ",
                        paste(candidate.cols, collapse = ", ")))
      return(NULL)
    }

    #msg('[DIA-NN] Found ', length(intensity.cols), ' intensity columns')

    # Extract intensity matrix
    intens <- as.matrix(dat[, intensity.cols, drop = FALSE])

    # Split Protein.Ids/Protein.Group and take first protein (leading protein)
    # This is consistent with the workflow assumption of one protein per row
    protein.ids <- .sapply_unique(as.character(dat[[id.col]]), function(x) {
      parts <- strsplit(x, "[;|,]", perl = TRUE)[[1]]
      if (length(parts) == 0) return(NA_character_)
      parts[1]  # Take first/leading protein
    })

    # Remove rows with NA protein IDs
    valid.rows <- !is.na(protein.ids)
    if (any(!valid.rows)) {
      #msg('[DIA-NN] Removing ', sum(!valid.rows), ' rows with invalid Protein.Ids')
      intens <- intens[valid.rows, , drop = FALSE]
      protein.ids <- protein.ids[valid.rows]
    }

    rownames(intens) <- protein.ids

    # Convert to numeric and handle missing values
    storage.mode(intens) <- "numeric"

    # If there are duplicate protein IDs after splitting, aggregate them (sum intensities)
    if (any(duplicated(protein.ids))) {
      n.dup <- sum(duplicated(protein.ids))
      #msg('[DIA-NN] Found ', n.dup, ' duplicate protein IDs after splitting; aggregating by sum')
      intens.df <- as.data.frame(intens)
      intens.df$Protein <- protein.ids
      # na.pass keeps rows with any NA (na.omit dropped them); an all-NA group stays NA
      intens.agg <- stats::aggregate(. ~ Protein, data = intens.df, na.action = na.pass,
                                     FUN = function(x) if (all(is.na(x))) x[NA_integer_] else sum(x, na.rm = TRUE))
      rownames(intens.agg) <- intens.agg$Protein
      intens.agg$Protein <- NULL
      intens <- as.matrix(intens.agg)
    }

    # Remove rows that are all NA
    all.na.rows <- apply(intens, 1, function(x) all(is.na(x)))
    if (any(all.na.rows)) {
      #msg('[DIA-NN] Removing ', sum(all.na.rows), ' rows with all NA values')
      intens <- intens[!all.na.rows, , drop = FALSE]
    }

    #msg('[DIA-NN] Final matrix dimensions: ', nrow(intens), ' x ', ncol(intens))

    # Create or use metadata
    runs <- colnames(intens)

    if (has.external.meta) {
      #msg('[DIA-NN] Using external metadata file')

      # Identify run column in metadata
      run.col.cands <- c("Run", "Filename", "Raw.file", "Raw", "File.Name", "Experiment", "experiment",
                         "BioReplicate", "BioRep", "sample_name", "Sample.Name", "Sample", "sample",
                         "Name", "#Name", "X.NAME", "NAME")
      run.col <- run.col.cands[run.col.cands %in% colnames(meta)]
      if (length(run.col) == 0) {
        run.col <- colnames(meta)[1]
        #msg('[DIA-NN] Using first column as run identifier: ', run.col)
      } else {
        run.col <- run.col[1]
        #msg('[DIA-NN] Using column as run identifier: ', run.col)
      }

      meta.runs <- as.character(meta[[run.col]])

      # Try to match metadata runs to intensity column names
      # Match by basename or full path
      run.map <- sapply(runs, function(r) {
        # Try exact match first
        idx <- which(meta.runs == r)
        if (length(idx) > 0) return(idx[1])
        # Try basename match
        r.base <- basename(r)
        idx <- which(meta.runs == r.base)
        if (length(idx) > 0) return(idx[1])
        # Try basename without extension
        r.base.noext <- gsub("\\.[^.]*$", "", r.base)
        idx <- which(meta.runs == r.base.noext)
        if (length(idx) > 0) return(idx[1])
        # Try matching just the core filename (before first dot)
        r.core <- gsub("\\..*$", "", r.base)
        for (i in seq_along(meta.runs)) {
          meta.core <- gsub("\\..*$", "", basename(as.character(meta.runs[i])))
          if (r.core == meta.core) return(i)
        }
        return(NA)
      })

      # If all matches failed, provide detailed error message
      if (all(is.na(run.map))) {
        msg("[DIA-NN][ERROR] Could not match ANY data columns to metadata rows!")
        msg("[DIA-NN] Data column examples: ", paste(head(runs, 3), collapse=", "))
        msg("[DIA-NN] Metadata row examples: ", paste(head(meta.runs, 3), collapse=", "))
        AddErrMsg("[DIA-NN] No matches found between data columns and metadata rows. Check that sample names match between files."); return(0);
      }

      if (any(is.na(run.map))) {
        msg('[DIA-NN][WARN] Could not match all runs to metadata. Matched: ', sum(!is.na(run.map)), '/', length(run.map))
        msg('[DIA-NN][WARN] Unmatched samples: ', paste(runs[is.na(run.map)], collapse=", "))
      }

      # Build metadata data frame with matching rows
      meta.df <- meta[run.map[!is.na(run.map)], , drop = FALSE]
      # Remove the run column
      meta.df[[run.col]] <- NULL
      rownames(meta.df) <- runs[!is.na(run.map)]

      # Subset intensity matrix to matched runs only
      if (any(is.na(run.map))) {
        intens <- intens[, !is.na(run.map), drop = FALSE]
        msg('[DIA-NN] Retained ', ncol(intens), ' matched samples out of ', length(runs), ' total')
      }

      # Determine which columns are discrete vs continuous
      if (ncol(meta.df) == 0 || nrow(meta.df) == 0) {
        msg("[DIA-NN][ERROR] Metadata is empty after processing (", nrow(meta.df), " rows, ", ncol(meta.df), " cols)")
        msg("[DIA-NN][ERROR] Original metadata had ", nrow(meta), " rows and ", ncol(meta), " columns")
        msg("[DIA-NN][ERROR] Run column used: ", run.col)
        AddErrMsg("[DIA-NN] Metadata is empty after processing. Check that metadata file has valid data and sample names match between data and metadata files."); return(0);
      }

      disc.inx <- sapply(meta.df, function(col) {
        is.character(col) || is.factor(col) || (is.numeric(col) && length(unique(col)) <= 10)
      })

      # Ensure disc.inx is a properly named logical vector
      if (!is.logical(disc.inx) || is.null(names(disc.inx))) {
        names(disc.inx) <- colnames(meta.df)
      }

      cont.inx <- !disc.inx
      names(cont.inx) <- colnames(meta.df)

      # Convert discrete to factors
      if (any(disc.inx)) {
        for (i in which(disc.inx)) {
          if (!is.factor(meta.df[[i]])) {
            meta.df[[i]] <- factor(meta.df[[i]])
          }
        }
      }

    } else {
      # No external metadata; create defaults
      #msg('[DIA-NN] No external metadata; creating default metadata')
      meta.df <- data.frame(Condition = factor(rep('Group1', length(runs))), stringsAsFactors = FALSE)
      rownames(meta.df) <- runs
      disc.inx <- setNames(rep(TRUE, ncol(meta.df)), colnames(meta.df))
      cont.inx <- setNames(rep(FALSE, ncol(meta.df)), colnames(meta.df))
    }

    # Extract peptide/precursor count for DEqMS (from original data before filtering)
    pepcount <- NULL
    count.col.candidates <- c("Unique.Peptides", "Peptides", "PSMs", "Precursors")
    for (col.name in count.col.candidates) {
      if (col.name %in% annot.cols.present) {
        # Get count for valid rows only
        count.vals <- as.numeric(dat[[col.name]][valid.rows])
        # After aggregation, we need to map back to aggregated protein IDs
        if (any(duplicated(protein.ids))) {
          # If there were duplicates, sum the counts for aggregated proteins
          count.df <- data.frame(Protein = rownames(intens), stringsAsFactors = FALSE)
          count.df$Count <- 0  # Initialize
          # Match back to original protein IDs and sum (rownames(intens) are
          # unique after the aggregation above, so match() == which(); same
          # left-to-right accumulation order as before)
          cnt.sum <- count.df$Count
          hit <- match(protein.ids, rownames(intens))
          for (i in which(!is.na(hit))) {
            cnt.sum[hit[i]] <- cnt.sum[hit[i]] + count.vals[i]
          }
          count.df$Count <- cnt.sum
          pepcount <- count.df$Count
          names(pepcount) <- count.df$Protein
        } else {
          pepcount <- count.vals
          names(pepcount) <- protein.ids
        }
        #msg('[DIA-NN] Extracted ', col.name, ' for DEqMS (range: ', min(pepcount, na.rm=TRUE), '-', max(pepcount, na.rm=TRUE), ')')
        break
      }
    }

    # Save DIA-NN metadata for later filtering during normalization
    # Note: For matrix format, Q-values are typically pre-filtered, but we save what we have
    diann_metadata <- data.frame(
      Protein.IDs = rownames(intens),
      stringsAsFactors = FALSE
    )
    if (!is.null(pepcount)) {
      diann_metadata$Peptide.Count <- pepcount[rownames(intens)]
    }
    ov_qs_save(diann_metadata, "diann_metadata.qs")
    #msg("[DIA-NN] Saved metadata with ", nrow(diann_metadata), " proteins for later filtering")

    return(list(
      data = intens,
      data_orig = intens,
      type = 'prot',
      format = 'diann-matrix',
      idType = 'uniprot',
      organism = 'human',
      meta.info = list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx),
      pepcount = pepcount
    ))
  }

  # Original report.tsv format processing
  # Prefer MSstatsConvert/MSstats importer when available
  if (q.filter && "Q.Value" %in% colnames(dat)) {
    before <- nrow(dat)
    dat <- dat[dat$Q.Value < 0.01, , drop = FALSE]
    #msg("[DIA-NN] Q.Value filter < 0.01 removed ", before - nrow(dat), " rows")
  }
  if (!"Run" %in% colnames(dat)) dat$Run <- dat$File.Name
  if (!"BioReplicate" %in% colnames(dat)) dat$BioReplicate <- dat$Run
  if (!"Condition" %in% colnames(dat)) dat$Condition <- factor(make.names(basename(as.character(dat$Run))))
  if (!"LibPGQValue" %in% colnames(dat)) dat$LibPGQValue <- 0
  annot <- unique(dat[, c("Run", "BioReplicate", "Condition")])

  fmt <- NULL
  if (requireNamespace("MSstatsConvert", quietly = TRUE)) {
    fmt <- tryCatch({
      MSstatsConvert::DIANNtoMSstatsFormat(dat,
                                           annotation = annot,
                                           useUniquePeptide = TRUE,
                                           removeFewMeasurements = TRUE,
                                           summary = FALSE)
    }, error = function(e) NULL)
  } else if (requireNamespace("MSstats", quietly = TRUE)) {
    fmt <- tryCatch({
      MSstats::DIANNtoMSstatsFormat(dat,
                                    useUniquePeptide = TRUE,
                                    removeFewMeasurements = TRUE,
                                    summary = FALSE,
                                    annotation = annot)
    }, error = function(e) NULL)
  }

  if (!is.null(fmt)) {
    diann.df <- as.data.frame(fmt, stringsAsFactors = FALSE)
    diann.df$Intensity <- as.numeric(diann.df$Intensity)
    diann.df <- diann.df[!is.na(diann.df$Intensity), ]
    agg <- .fast_aggregate_formula(Intensity ~ ProteinName + Run, data = diann.df, FUN = mean)
    wide <- reshape(agg, idvar = "ProteinName", timevar = "Run", direction = "wide")
    if (nrow(wide) == 0) {
      #msg("[DIA-NN][ERROR] MSstats returned empty data after filtering")
    } else if (ncol(wide) >= 2) {
      rownames(wide) <- wide$ProteinName
      wide$ProteinName <- NULL
      colnames(wide) <- sub("^Intensity\\.", "", colnames(wide))
      intens <- as.matrix(wide)

      meta.df <- unique(diann.df[, c("Run", "BioReplicate", "Condition")])
      rownames(meta.df) <- meta.df$Run
      meta.df$Run <- NULL
      meta.df$BioReplicate <- factor(meta.df$BioReplicate)
      meta.df$Condition <- factor(meta.df$Condition)
      disc.inx <- setNames(rep(TRUE, ncol(meta.df)), colnames(meta.df))
      cont.inx <- setNames(rep(FALSE, ncol(meta.df)), colnames(meta.df))

      diann_meta <- data.frame(Protein.IDs = rownames(intens), stringsAsFactors = FALSE)
      # leading protein per report row, computed once (was recomputed per aggregate)
      lead.prot <- NULL
      get.lead.prot <- function() {
        if (is.null(lead.prot)) lead.prot <<- .sapply_unique(as.character(dat$Protein.Ids), function(x) strsplit(x, "[;|,]", perl = TRUE)[[1]][1])
        lead.prot
      }
      if ("Q.Value" %in% colnames(dat)) {
        qv <- .fast_aggregate_vec(as.numeric(dat$Q.Value), by = list(Protein = get.lead.prot()), FUN = min, na.rm = TRUE)
        diann_meta$Q.Value <- qv$x[match(diann_meta$Protein.IDs, qv$Protein)]
      }
      if ("PEP" %in% colnames(dat)) {
        pepv <- .fast_aggregate_vec(as.numeric(dat$PEP), by = list(Protein = get.lead.prot()), FUN = min, na.rm = TRUE)
        diann_meta$PEP <- pepv$x[match(diann_meta$Protein.IDs, pepv$Protein)]
      }
      count_col <- NULL
      for (cand in c("Unique.Peptides", "Peptides", "PSMs", "Precursors")) {
        if (cand %in% colnames(dat)) {
          count_col <- cand
          break
        }
      }
      if (!is.null(count_col)) {
        cnt <- .fast_aggregate_vec(as.numeric(dat[[count_col]]), by = list(Protein = get.lead.prot()), FUN = max, na.rm = TRUE)
        diann_meta$Peptide.Count <- cnt$x[match(diann_meta$Protein.IDs, cnt$Protein)]
      }
      ov_qs_save(diann_meta, "diann_metadata.qs")

      return(list(
        data = intens,
        data_orig = intens,
        type = 'prot',
        format = 'diann-report',
        idType = 'uniprot',
        organism = 'human',
        meta.info = list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx)
      ))
    } else {
      #msg("[DIA-NN][WARN] MSstats returned <2 runs; falling back to manual parser.")
    }
  }

  # Fallback manual parse
  cols <- colnames(dat)
  run.vec <- dat$File.Name
  if (is.null(run.vec)) {
    #msg("[DIA-NN][ERROR] File.Name column missing")
    return(NULL)
  }
  qty_col <- NULL
  for (cand in c("features.MaxLFQ", "PG.Quantity", "features.Quantity", "Precursor.Quantity")) {
    if (cand %in% cols) { qty_col <- cand; break }
  }
  if (is.null(qty_col)) {
    #msg("[DIA-NN][ERROR] no quantity column found")
    return(NULL)
  }
  df <- data.frame(Protein = dat$Protein.Ids, Run = run.vec, Qty = as.numeric(dat[[qty_col]]), stringsAsFactors = FALSE)
  df$Protein <- .sapply_unique(as.character(df$Protein), function(x) {
    parts <- strsplit(x, "[;|,]", perl = TRUE)[[1]]
    if (length(parts) == 0) return(NA_character_)
    parts[1]
  })
  keep <- !is.na(df$Protein) & !is.na(df$Qty)
  df <- df[keep, ]
  agg <- .fast_aggregate_formula(Qty ~ Protein + Run, data = df, FUN = mean)
  wide <- reshape(agg, idvar = "Protein", timevar = "Run", direction = "wide")
  rownames(wide) <- wide$Protein
  wide$Protein <- NULL
  colnames(wide) <- sub("^Qty\\.", "", colnames(wide))
  intens <- as.matrix(wide)
  diann_meta <- data.frame(Protein.IDs = rownames(intens), stringsAsFactors = FALSE)
  if ("Q.Value" %in% colnames(dat)) {
    qv <- .fast_aggregate_vec(as.numeric(dat$Q.Value[keep]), by = list(Protein = df$Protein), FUN = min, na.rm = TRUE)
    diann_meta$Q.Value <- qv$x[match(diann_meta$Protein.IDs, qv$Protein)]
  }
  if ("PEP" %in% colnames(dat)) {
    pepv <- .fast_aggregate_vec(as.numeric(dat$PEP[keep]), by = list(Protein = df$Protein), FUN = min, na.rm = TRUE)
    diann_meta$PEP <- pepv$x[match(diann_meta$Protein.IDs, pepv$Protein)]
  }
  count_col <- NULL
  for (cand in c("Unique.Peptides", "Peptides", "PSMs", "Precursors")) {
    if (cand %in% colnames(dat)) {
      count_col <- cand
      break
    }
  }
  if (!is.null(count_col)) {
    cnt <- .fast_aggregate_vec(as.numeric(dat[[count_col]][keep]), by = list(Protein = df$Protein), FUN = max, na.rm = TRUE)
    diann_meta$Peptide.Count <- cnt$x[match(diann_meta$Protein.IDs, cnt$Protein)]
  }
  ov_qs_save(diann_meta, "diann_metadata.qs")
  runs <- colnames(intens)
  meta.df <- data.frame(Condition = factor(rep('Group1', length(runs))), stringsAsFactors = FALSE)
  rownames(meta.df) <- runs
  disc.inx <- setNames(rep(TRUE, ncol(meta.df)), colnames(meta.df))
  cont.inx <- setNames(rep(FALSE, ncol(meta.df)), colnames(meta.df))
  list(
    data = intens,
    data_orig = intens,
    type = 'prot',
    format = 'diann-report',
    idType = 'uniprot',
    organism = 'human',
    meta.info = list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx)
  )
}

# Helper: read Spectronaut report
# --- Spectronaut pivot-report helpers -------------------------------------
# Spectronaut writes these into quantity cells it did not report a value for.
.SPEC_MISSING_TOKENS <- c("Filtered", "NaN", "NA", "N/A", "#N/A", "")

.specNumeric <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  x <- trimws(as.character(x))
  x[x %in% .SPEC_MISSING_TOKENS] <- NA
  suppressWarnings(as.numeric(x))
}

# "[3] F1RS_TB_BR_1_10.htrms.PG.Quantity" -> "F1RS_TB_BR_1_10"
.cleanSpectronautRunName <- function(x) {
  y <- sub("^\\[[0-9]+\\]\\s*", "", x)
  y <- sub("\\.(PG|PEP|EG|FG)\\.[A-Za-z0-9]+$", "", y)
  y <- sub("\\.(htrms|raw|d|wiff|mzML|dia)$", "", y, ignore.case = TRUE)
  if (anyDuplicated(y) || any(!nzchar(y))) return(x)
  y
}

# Intensity matrix (rows as in dat, columns = runs) of a Spectronaut pivot
# report. Per-run quantity columns ("<run>.PG.Quantity") are taken directly, one
# quantity family only, in the order of `levels`. Without them, columns are
# kept when their values are numeric once Spectronaut's missing-value tokens are
# read as NA; columns with no value at all (e.g. an empty PG.Genes) are not runs.
.specIntensityMatrix <- function(dat, annot.cols, levels = c("PG", "PEP", "EG", "FG")) {
  cols <- colnames(dat)
  intensity.cols <- character(0)
  for (lv in levels) {
    for (q in c("Quantity", "MS2Quantity", "MS1Quantity", "TotalQuantity")) {
      intensity.cols <- grep(paste0("\\.", lv, "\\.", q, "$"), cols, value = TRUE)
      if (length(intensity.cols) > 0) break
    }
    if (length(intensity.cols) > 0) break
  }
  if (length(intensity.cols) == 0) {
    intensity.cols <- grep("^[^P].*\\.[HEW]", cols, value = TRUE, ignore.case = FALSE)
  }
  if (length(intensity.cols) == 0) {
    candidate.cols <- setdiff(cols, annot.cols)
    candidate.cols <- grep("^RtoF|^Ratio|^FC_", candidate.cols, value = TRUE, invert = TRUE, ignore.case = TRUE)
    is.quant <- vapply(candidate.cols, function(col) {
      raw <- dat[[col]]
      vals <- .specNumeric(raw)
      present <- !is.na(raw) & !(trimws(as.character(raw)) %in% .SPEC_MISSING_TOKENS)
      any(present) && !any(is.na(vals[present]))
    }, logical(1))
    intensity.cols <- candidate.cols[is.quant]
  }
  if (length(intensity.cols) == 0) return(NULL)
  intens <- vapply(intensity.cols, function(col) .specNumeric(dat[[col]]), numeric(nrow(dat)))
  intens <- matrix(intens, nrow = nrow(dat), dimnames = list(NULL, .cleanSpectronautRunName(intensity.cols)))
  intens
}

.readSpectronaut <- function(data.file, opts = list(inputType = "protein")) {
  if (!file.exists(data.file)) {
    #msg('[Spectronaut] data file not found: ', data.file)
    return(NULL)
  }

  pepcount <- NULL

  dat <- try(data.table::fread(data.file, header = TRUE, check.names = FALSE, data.table = FALSE, quote = "\""))
  if (inherits(dat, "try-error") || is.null(dat)) {
    #msg('[Spectronaut] Failed to read data file: ', data.file)
    return(NULL)
  }

  protein.id.candidates <- c('PG.ProteinAccessions', 'PG.ProteinGroups', 'PG.features',
                             'Accession', 'Protein.Group', 'ProteinName', 'PG.UniProtIds')
  get.spectronaut.protein.ids <- function(x, protein.col) {
    proteins <- as.character(x[[protein.col]])
    # parse each distinct ID string once, then expand back by match()
    proteins.all <- proteins
    proteins <- proteins.u <- unique(proteins.all)
    # Semicolon/comma delimit protein groups, whereas pipes are part of UniProt
    # identifiers (for example 1/sp|P37108|SRP14_HUMAN). Splitting on `|`
    # previously reduced thousands of proteins to a handful of FASTA prefixes.
    proteins <- vapply(strsplit(proteins, "[;,]", perl = TRUE), function(parts) {
      if (length(parts) == 0) return(NA_character_)
      id <- trimws(parts[1])
      id <- sub("^[0-9]+/", "", id)
      if (grepl("^(sp|tr)\\|[^|]+\\|", id)) {
        id <- sub("^(sp|tr)\\|([^|]+)\\|.*$", "\\2", id)
      }
      id
    }, character(1))
    proteins[match(proteins.all, proteins.u)]
  }

  build.spectronaut.metadata <- function(raw.dat, protein.col, protein.ids, keep.ids, pepcount = NULL) {
    spec_metadata <- data.frame(
      PG.ProteinGroups = keep.ids,
      stringsAsFactors = FALSE
    )

    valid <- !is.na(protein.ids) & protein.ids != ""
    if (!any(valid)) {
      if (!is.null(pepcount)) {
        spec_metadata$Peptide.Count <- pepcount[keep.ids]
      }
      return(spec_metadata)
    }

    protein.ids <- protein.ids[valid]
    raw.sub <- raw.dat[valid, , drop = FALSE]

    if ("PG.IsContaminant" %in% colnames(raw.sub)) {
      cont.df <- .fast_aggregate_vec(as.logical(raw.sub$PG.IsContaminant), by = list(Protein = protein.ids), FUN = function(x) any(isTRUE(x), na.rm = TRUE))
      spec_metadata$PG.IsContaminant <- cont.df$x[match(keep.ids, cont.df$Protein)]
      spec_metadata$PG.IsContaminant[is.na(spec_metadata$PG.IsContaminant)] <- FALSE
    }

    qval.col <- if ("PG.Qvalue" %in% colnames(raw.sub)) {
      "PG.Qvalue"
    } else if ("Qvalue" %in% colnames(raw.sub)) {
      "Qvalue"
    } else if ("EG.Qvalue" %in% colnames(raw.sub)) {
      "EG.Qvalue"
    } else {
      NULL
    }
    if (!is.null(qval.col)) {
      qvals <- suppressWarnings(as.numeric(raw.sub[[qval.col]]))
      qval.df <- .fast_aggregate_vec(qvals, by = list(Protein = protein.ids), FUN = function(x) suppressWarnings(min(x, na.rm = TRUE)))
      spec_metadata$PG.Qvalue <- qval.df$x[match(keep.ids, qval.df$Protein)]
      spec_metadata$PG.Qvalue[!is.finite(spec_metadata$PG.Qvalue)] <- NA_real_
    }

    if (!is.null(pepcount)) {
      spec_metadata$Peptide.Count <- pepcount[keep.ids]
    } else {
      pep.col <- if ("PG.NrOfStrippedSequencesIdentified" %in% colnames(raw.sub)) {
        "PG.NrOfStrippedSequencesIdentified"
      } else if ("Stripped.Sequence" %in% colnames(raw.sub)) {
        "Stripped.Sequence"
      } else if ("Sequence" %in% colnames(raw.sub)) {
        "Sequence"
      } else if ("EG.ModifiedSequence" %in% colnames(raw.sub)) {
        "EG.ModifiedSequence"
      } else if ("ModifiedSequence" %in% colnames(raw.sub)) {
        "ModifiedSequence"
      } else if ("PG.Quantity" %in% colnames(raw.sub)) {
        NULL
      } else {
        NULL
      }
      if (!is.null(pep.col)) {
        if (pep.col %in% c("Stripped.Sequence", "Sequence", "EG.ModifiedSequence", "ModifiedSequence")) {
          pepvals <- as.character(raw.sub[[pep.col]])
          pep.df <- .fast_aggregate_vec(pepvals, by = list(Protein = protein.ids), FUN = function(x) length(unique(stats::na.omit(x))))
        } else {
          pepvals <- suppressWarnings(as.numeric(raw.sub[[pep.col]]))
          pep.df <- .fast_aggregate_vec(pepvals, by = list(Protein = protein.ids), FUN = function(x) suppressWarnings(max(x, na.rm = TRUE)))
        }
        spec_metadata$Peptide.Count <- pep.df$x[match(keep.ids, pep.df$Protein)]
        spec_metadata$Peptide.Count[!is.finite(spec_metadata$Peptide.Count)] <- NA_real_
      }
    }

    spec_metadata
  }

  # Isoform usage needs Spectronaut's per-peptide PEP.IsProteotypic flag; a
  # report exported without it gets no metadata, so the feature stays off.
  save.iso.meta <- function(src, ids, proteins, protein.col) {
    if (!"PEP.IsProteotypic" %in% colnames(src)) return(invisible(NULL))
    proteotypic <- as.character(src[["PEP.IsProteotypic"]])
    # only the first accession is kept, so a flag on a multi-accession group
    # cannot say which isoform the peptide belongs to
    proteotypic[grepl("[;,]", as.character(src[[protein.col]]))] <- "False"
    .savePeptideIsoformMeta(ids, proteins, proteotypic, src[["PG.Genes"]], src[["PEP.StrippedSequence"]])
  }

  read.spectronaut.peptide <- function(raw.dat, opts = list()) {
    peptide.col <- if ("ModifiedSequence" %in% colnames(raw.dat)) {
      "ModifiedSequence"
    } else if ("EG.ModifiedSequence" %in% colnames(raw.dat)) {
      "EG.ModifiedSequence"
    } else if ("Sequence" %in% colnames(raw.dat)) {
      "Sequence"
    } else if ("Stripped.Sequence" %in% colnames(raw.dat)) {
      "Stripped.Sequence"
    } else {
      NULL
    }

    protein.col <- protein.id.candidates[protein.id.candidates %in% colnames(raw.dat)][1]
    if (is.null(peptide.col) || is.na(protein.col) || !nzchar(protein.col)) {
      return(NULL)
    }

    run.col <- if ("R.FileName" %in% colnames(raw.dat)) {
      "R.FileName"
    } else if ("Run" %in% colnames(raw.dat)) {
      "Run"
    } else {
      NULL
    }

    quantity.col <- c("FG.Quantity", "F.PeakArea", "PeakArea", "EG.Quantity", "Quantity")
    quantity.col <- quantity.col[quantity.col %in% colnames(raw.dat)][1]

    if (!is.na(run.col) && !is.null(run.col) && !is.na(quantity.col) && !is.null(quantity.col)) {
      ## experiment hooks (benchmarks; default off):
      ##   PA_SPEC_QVALUE=<thr>  gate rows by EG.Qvalue (MSstats converter
      ##                         convention, typically 0.01)
      ##   PA_SPEC_CHARGE=1      keep precursor charge in the feature key
      ##                         instead of collapsing charge states by median
      ##   PA_SPEC_FRAGMENT=1    ingest fragment-level features (F.PeakArea per
      ##                         peptide x precursor charge x fragment ion,
      ##                         honoring F.ExcludedFromQuantification) -- the
      ##                         SpectronauttoMSstatsFormat feature definition --
      ##                         instead of precursor-level FG.Quantity
      ## Fragment-level ingestion: UI option (SetSpectronautOptions featureLevel=
      ## "fragment") or the PA_SPEC_FRAGMENT env override.
      frag.opt <- !is.null(opts$featureLevel) && tolower(opts$featureLevel) == "fragment"
      frag <- (frag.opt || nzchar(Sys.getenv("PA_SPEC_FRAGMENT"))) &&
        "F.PeakArea" %in% colnames(raw.dat)
      if (frag) {
        quantity.col <- "F.PeakArea"
        ## normArea: use Spectronaut's RT-local cross-run normalized fragment
        ## areas (the reference MSstats conversion's quantity) instead of raw
        ## peak areas. Option (opts$normArea) or PA_SPEC_NORMAREA env override.
        if ((isTRUE(opts$normArea) || nzchar(Sys.getenv("PA_SPEC_NORMAREA"))) &&
            "F.NormalizedPeakArea" %in% colnames(raw.dat)) {
          quantity.col <- "F.NormalizedPeakArea"
        }
        if ("F.ExcludedFromQuantification" %in% colnames(raw.dat)) {
          ex <- tolower(as.character(raw.dat[["F.ExcludedFromQuantification"]]))
          raw.dat <- raw.dat[!(ex %in% c("true", "t", "1")), , drop = FALSE]
        }
      }
      qthr <- suppressWarnings(as.numeric(Sys.getenv("PA_SPEC_QVALUE")))
      if (is.finite(qthr) && "EG.Qvalue" %in% colnames(raw.dat)) {
        qv <- suppressWarnings(as.numeric(raw.dat[["EG.Qvalue"]]))
        raw.dat <- raw.dat[!is.na(qv) & qv <= qthr, , drop = FALSE]
      }
      pepid <- as.character(raw.dat[[peptide.col]])
      if ((frag || nzchar(Sys.getenv("PA_SPEC_CHARGE"))) && "FG.Charge" %in% colnames(raw.dat)) {
        pepid <- paste0(pepid, "_z", as.character(raw.dat[["FG.Charge"]]))
      }
      if (frag && "F.FrgIon" %in% colnames(raw.dat)) {
        fid <- as.character(raw.dat[["F.FrgIon"]])
        if ("F.FrgLossType" %in% colnames(raw.dat)) {
          loss <- as.character(raw.dat[["F.FrgLossType"]])
          fid <- ifelse(is.na(loss) | loss %in% c("", "noloss"), fid, paste0(fid, "-", loss))
        }
        if ("F.Charge" %in% colnames(raw.dat)) {
          fid <- paste0(fid, ".", as.character(raw.dat[["F.Charge"]]))
        }
        pepid <- paste0(pepid, "_", fid)
      }
      long.df <- data.frame(
        Peptide = pepid,
        Protein = get.spectronaut.protein.ids(raw.dat, protein.col),
        Run = as.character(raw.dat[[run.col]]),
        Intensity = suppressWarnings(as.numeric(raw.dat[[quantity.col]])),
        Row = seq_len(nrow(raw.dat)),
        stringsAsFactors = FALSE
      )
      long.df <- long.df[!is.na(long.df$Peptide) & nzchar(long.df$Peptide) &
                           !is.na(long.df$Protein) & nzchar(long.df$Protein) &
                           !is.na(long.df$Run) & nzchar(long.df$Run) &
                           is.finite(long.df$Intensity), , drop = FALSE]
      if (nrow(long.df) == 0) {
        return(NULL)
      }

      # A sequence can occur under multiple protein groups. Reshaping on the
      # peptide alone merges those groups and then leaves the made-unique row
      # names unmatched in prot.map. Preserve peptide/protein identity through
      # the reshape and expose unique peptide feature IDs afterwards.
      long.df$FeatureKey <- paste(long.df$Peptide, long.df$Protein, sep = "\u241F")
      agg <- .fast_aggregate_formula(Intensity ~ FeatureKey + Run, data = long.df,
                              FUN = median, na.rm = TRUE)
      if (!requireNamespace("reshape2", quietly = TRUE)) {
        return(NULL)
      }
      wide <- reshape2::dcast(agg, FeatureKey ~ Run, value.var = "Intensity")
      intens <- as.matrix(wide[, -1, drop = FALSE])
      feature.map <- unique(long.df[, c("FeatureKey", "Peptide", "Protein"), drop = FALSE])
      feature.map <- feature.map[match(wide$FeatureKey, feature.map$FeatureKey), , drop = FALSE]
      feature.ids <- make.unique(as.character(feature.map$Peptide))
      rownames(intens) <- feature.ids
      storage.mode(intens) <- "numeric"

      prot.map <- data.frame(Peptide = feature.ids, Protein = feature.map$Protein,
                             stringsAsFactors = FALSE)
      save.iso.meta(raw.dat[long.df$Row[match(wide$FeatureKey, long.df$FeatureKey)], , drop = FALSE],
                    feature.ids, feature.map$Protein, protein.col)
      runs <- colnames(intens)
      meta.df <- data.frame(Condition = factor(runs), stringsAsFactors = FALSE)
      rownames(meta.df) <- runs
      disc.inx <- setNames(rep(TRUE, ncol(meta.df)), colnames(meta.df))
      cont.inx <- setNames(rep(FALSE, ncol(meta.df)), colnames(meta.df))

      return(list(
        data = intens,
        data_orig = intens,
        type = "peptide",
        format = "spectronaut-peptide",
        meta.info = list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx),
        prot.map = prot.map
      ))
    }

    annot.cols <- c('PG.ProteinGroups', 'PG.ProteinAccessions', 'PG.features', 'PG.ProteinNames',
                    'PG.ProteinDescriptions', 'PG.Organisms', 'PG.FastaFiles',
                    'EG.ModifiedSequence', 'EG.Cscore', 'EG.Qvalue', 'FG.Quantity',
                    'PG.Quantity', 'PG.NrOfStrippedSequencesIdentified',
                    'Experiment', 'Run', 'Accession', 'ModifiedSequence', 'Sequence', 'Precursor',
                    'PrecursorCharge', 'Protein.Group', 'ProteinName')
    intens <- .specIntensityMatrix(raw.dat, annot.cols, levels = c("PEP", "EG", "FG", "PG"))
    if (is.null(intens)) {
      return(NULL)
    }
    peptide.ids <- as.character(raw.dat[[peptide.col]])
    proteins <- get.spectronaut.protein.ids(raw.dat, protein.col)
    valid.rows <- !is.na(peptide.ids) & nzchar(peptide.ids) & !is.na(proteins) & nzchar(proteins)
    if (!any(valid.rows)) {
      return(NULL)
    }
    intens <- intens[valid.rows, , drop = FALSE]
    peptide.ids <- make.unique(peptide.ids[valid.rows])
    proteins <- proteins[valid.rows]
    rownames(intens) <- peptide.ids
    prot.map <- data.frame(Peptide = peptide.ids, Protein = proteins, stringsAsFactors = FALSE)
    save.iso.meta(raw.dat[valid.rows, , drop = FALSE], peptide.ids, proteins, protein.col)
    runs <- colnames(intens)
    meta.df <- data.frame(Condition = factor(runs), stringsAsFactors = FALSE)
    rownames(meta.df) <- runs
    disc.inx <- setNames(rep(TRUE, ncol(meta.df)), colnames(meta.df))
    cont.inx <- setNames(rep(FALSE, ncol(meta.df)), colnames(meta.df))

    list(
      data = intens,
      data_orig = intens,
      type = "peptide",
      format = "spectronaut-peptide",
      meta.info = list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx),
      prot.map = prot.map
    )
  }

  # If no obvious protein column is present, Spectronaut header likely misaligned (e.g., missing a column)
  if (!any(protein.id.candidates %in% colnames(dat))) {
    dat <- tryCatch({
      raw.lines <- readLines(data.file, n = 2)
      header.tokens.orig <- if (length(raw.lines) >= 1) strsplit(raw.lines[1], "\t")[[1]] else character(0)
      header.tokens.orig <- gsub('^\"|\"$', '', header.tokens.orig)

      first.data.tokens <- if (length(raw.lines) >= 2) strsplit(raw.lines[2], "\t")[[1]] else header.tokens.orig
      data.len <- length(first.data.tokens)

      build.header <- function(tokens, insert.after, filler) {
        if (length(tokens) == 0) return(NULL)
        insert.after <- ifelse(length(insert.after) == 0, length(tokens), insert.after[1])
        if (data.len > length(tokens)) {
          tokens <- append(tokens, rep(filler, data.len - length(tokens)), after = insert.after)
        } else if (data.len < length(tokens)) {
          tokens <- tokens[seq_len(data.len)]
        }
        tokens
      }

      header.tries <- list(
        build.header(header.tokens.orig, which(header.tokens.orig %in% c('Precursor', 'Precursor.Id', 'ModifiedSequence', 'Sequence')), 'PrecursorCharge'),
        build.header(header.tokens.orig, 1, 'Run')
      )

      dat.repaired <- NULL
      for (hdr in header.tries) {
        if (is.null(hdr)) next
        dat.try <- try(data.table::fread(
          data.file,
          header = FALSE,
          skip = 1,
          col.names = hdr,
          check.names = FALSE,
          data.table = FALSE,
          quote = "\"",
          fill = TRUE
        ), silent = TRUE)

        protein.matches <- intersect(protein.id.candidates, colnames(dat.try))
        has.valid.protein.ids <- FALSE
        if (!inherits(dat.try, "try-error") && length(protein.matches) > 0) {
          uniq.counts <- sapply(protein.matches, function(col) length(unique(stats::na.omit(dat.try[[col]]))))
          has.valid.protein.ids <- any(uniq.counts > 1)
        }

        if (!inherits(dat.try, "try-error") && has.valid.protein.ids) {
          #msg('[Spectronaut] Repairing header mismatch: ', length(header.tokens.orig), ' -> ', length(hdr), ' columns')
          dat.repaired <- dat.try
          break
        }
      }

      dat.repaired
    }, error = function(e) {
      #msg('[Spectronaut] Failed to repair Spectronaut header: ', e$message)
      NULL
    })

    if (inherits(dat, "try-error") || is.null(dat)) {
      return(NULL)
    }
  }

  #msg('[Spectronaut] Read data table with ', nrow(dat), ' rows, ', ncol(dat), ' columns')

  input.type <- if (!is.null(opts$inputType)) tolower(opts$inputType) else "protein"
  # Fragment-level ingestion requires the peptide/feature reader path.
  frag.req <- !is.null(opts$featureLevel) && tolower(opts$featureLevel) == "fragment"
  if (identical(input.type, "peptide") || frag.req) {
    peptide.res <- read.spectronaut.peptide(dat, opts)
    if (!is.null(peptide.res)) {
      return(peptide.res)
    }
  }

  # Check if this is a pivot table format (peptides x samples) or long format
  is.pivot.format <- ("Accession" %in% colnames(dat) || "Protein.Group" %in% colnames(dat)) &&
                      ("Sequence" %in% colnames(dat) || "ModifiedSequence" %in% colnames(dat)) &&
                      !("R.FileName" %in% colnames(dat))
  # Wide per-run quantity columns ("<run>.PG.Quantity") without R.FileName are a
  # pivot report too; MSstatsConvert expects the long (Normal) report.
  is.pivot.format <- is.pivot.format ||
    (!("R.FileName" %in% colnames(dat)) &&
       any(grepl("\\.(PG|PEP|EG|FG)\\.[A-Za-z0-9]*Quantity$", colnames(dat))))

  if (is.pivot.format) {
    #msg('[Spectronaut] Pivot table format detected; using manual parser')
  }

  # Prefer MSstatsConvert/MSstats pipeline when available and data is in long format
  if (!is.pivot.format &&
      requireNamespace("MSstatsConvert", quietly = TRUE) &&
      requireNamespace("MSstats", quietly = TRUE)) {

    #msg('[Spectronaut] Attempting MSstats pipeline')

    # Prepare annotation if needed
    # Spectronaut reports typically have R.Condition, R.Replicate columns
    # If not present, infer from R.FileName
    annot <- NULL
    if ("R.Condition" %in% colnames(dat) && "R.Replicate" %in% colnames(dat)) {
      annot <- unique(dat[, c("R.FileName", "R.Condition", "R.Replicate")])
      colnames(annot) <- c("Run", "Condition", "BioReplicate")
    } else if ("R.FileName" %in% colnames(dat)) {
      runs <- unique(dat$R.FileName)
      conditions <- gsub("_[0-9]+$", "", runs)
      conditions <- gsub("_DIA.*$", "", conditions, ignore.case = TRUE)
      annot <- data.frame(Run = runs,
                          Condition = conditions,
                          BioReplicate = runs,
                          stringsAsFactors = FALSE)
    }

    msstats.fmt <- tryCatch({
      MSstatsConvert::SpectronauttoMSstatsFormat(
        input = dat,
        annotation = annot,
        intensity = 'PeakArea',  # or 'NormalizedArea' depending on export
        filter_with_Qvalue = FALSE,
        qvalue_cutoff = 0.01,
        useUniquePeptide = TRUE,
        removeFewMeasurements = TRUE,
        removeProtein_with1Feature = FALSE
      )
    }, error = function(e) {
      #msg('[Spectronaut] MSstatsConvert failed: ', e$message)
      NULL
    })

    if (!is.null(msstats.fmt)) {
      # Save msstats input for later use (normalization, imputation, summarization in ProteoAnalyst pipeline)
      ov_qs_save(msstats.fmt, "msstats_input.qs")
      # MSstatsConvert returns an S4 MSstatsValidated object, which model.frame() rejects
      msstats.fmt <- as.data.frame(msstats.fmt)
      #msg('[Spectronaut] MSstats format saved with ', length(unique(msstats.fmt$ProteinName)), ' proteins')

      # Simple aggregation to protein level (median intensity per protein per run)
      # Full MSstats processing (normalization, TMP summarization) will be done later
      if (requireNamespace("reshape2", quietly = TRUE)) {
        # Aggregate peptide intensities to protein level using median
        agg <- .fast_aggregate_formula(Intensity ~ ProteinName + Run, data = msstats.fmt, FUN = median, na.rm = TRUE)
        wide <- reshape2::dcast(agg, ProteinName ~ Run, value.var = "Intensity")
        intens <- as.matrix(wide[, -1, drop = FALSE])
        rownames(intens) <- wide$ProteinName
        storage.mode(intens) <- "numeric"

        runs <- colnames(intens)
        # Extract condition info from MSstats annotation
        if (!is.null(annot)) {
          meta.map <- unique(msstats.fmt[, c("Run", "Condition")])
          rownames(meta.map) <- meta.map$Run
          conditions <- meta.map[runs, "Condition"]
        } else {
          conditions <- gsub("_[0-9]+$", "", runs)
          conditions <- gsub("_DIA.*$", "", conditions, ignore.case = TRUE)
        }

        meta.df <- data.frame(Condition = factor(conditions), stringsAsFactors = FALSE)
        rownames(meta.df) <- runs
        disc.inx <- setNames(rep(TRUE, ncol(meta.df)), colnames(meta.df))
        cont.inx <- setNames(rep(FALSE, ncol(meta.df)), colnames(meta.df))

        # Extract peptide count per protein for DEqMS
        pepcount <- NULL
        if ("PeptideSequence" %in% colnames(msstats.fmt) || "FullPeptideName" %in% colnames(msstats.fmt)) {
          pep.col <- if ("PeptideSequence" %in% colnames(msstats.fmt)) "PeptideSequence" else "FullPeptideName"
          pep.counts <- .fast_aggregate_formula(as.formula(paste(pep.col, "~ ProteinName")),
                                        data = msstats.fmt,
                                        FUN = function(x) length(unique(x)))
          colnames(pep.counts)[2] <- "Count"
          pepcount <- pep.counts$Count
          names(pepcount) <- pep.counts$ProteinName
          pepcount <- pepcount[rownames(intens)]  # Match to final protein order
          #msg('[Spectronaut] Extracted unique peptide counts for DEqMS (range: ', min(pepcount, na.rm=TRUE), '-', max(pepcount, na.rm=TRUE), ')')
        }

        protein.col <- protein.id.candidates[protein.id.candidates %in% colnames(dat)][1]
        if (!is.na(protein.col) && nzchar(protein.col)) {
          spec_metadata <- build.spectronaut.metadata(dat, protein.col, get.spectronaut.protein.ids(dat, protein.col), rownames(intens), pepcount)
          ov_qs_save(spec_metadata, "spectronaut_metadata.qs")
        }

        #msg('[Spectronaut] MSstatsConvert successful: ', nrow(intens), ' proteins, ', ncol(intens), ' runs')
        return(list(
          data = intens,
          data_orig = intens,
          type = 'prot',
          format = 'spectronaut-msstats',
          idType = 'uniprot',
          pepcount = pepcount,
          organism = 'ecoli',
          meta.info = list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx)
        ))
      }
    }

    #msg('[Spectronaut] MSstats pipeline failed; falling back to manual parser')
  }

  # Fallback manual parser

  # Identify annotation columns (typically at the start)
  annot.cols <- c('PG.ProteinGroups', 'PG.ProteinAccessions', 'PG.features', 'PG.ProteinNames',
                  'PG.ProteinDescriptions', 'PG.Organisms', 'PG.FastaFiles',
                  'EG.ModifiedSequence', 'EG.Cscore', 'EG.Qvalue', 'FG.Quantity',
                  'PG.Quantity', 'PG.NrOfStrippedSequencesIdentified',
                  'Experiment', 'Run', 'Accession', 'ModifiedSequence', 'Sequence', 'Precursor',
                  'PrecursorCharge', 'Protein.Group', 'ProteinName')

  # Per-run quantity columns, with Spectronaut's "Filtered"/"NaN" read as missing
  intens <- .specIntensityMatrix(dat, annot.cols, levels = c("PG", "PEP", "EG", "FG"))
  if (is.null(intens)) {
    #msg('[Spectronaut][ERROR] No intensity columns found')
    return(NULL)
  }

  #msg('[Spectronaut] Found ', length(intensity.cols), ' intensity columns')

  # Use protein identifier column (try multiple common Spectronaut column names)
  if ('PG.ProteinAccessions' %in% colnames(dat)) {
    protein.col <- 'PG.ProteinAccessions'
  } else if ('PG.ProteinGroups' %in% colnames(dat)) {
    protein.col <- 'PG.ProteinGroups'
  } else if ('PG.features' %in% colnames(dat)) {
    protein.col <- 'PG.features'
  } else if ('Accession' %in% colnames(dat)) {
    protein.col <- 'Accession'
  } else if ('Protein.Group' %in% colnames(dat)) {
    protein.col <- 'Protein.Group'
  } else if ('ProteinName' %in% colnames(dat)) {
    protein.col <- 'ProteinName'
  } else if ('PG.UniProtIds' %in% colnames(dat)) {
    protein.col <- 'PG.UniProtIds'
  } else {
    #msg('[Spectronaut][ERROR] No protein identifier column found. Available columns: ', paste(colnames(dat)[1:min(10, ncol(dat))], collapse=', '))
    return(NULL)
  }

  # Set row names from protein identifiers, handle semicolon-separated lists
  proteins <- get.spectronaut.protein.ids(dat, protein.col)
  raw.protein.ids <- proteins

  # Remove rows with missing protein IDs
  valid.rows <- !is.na(proteins) & proteins != ""
  if (sum(valid.rows) == 0) {
    #msg('[Spectronaut][ERROR] No valid protein IDs found')
    return(NULL)
  }

  intens <- intens[valid.rows, , drop = FALSE]
  proteins <- proteins[valid.rows]
  raw.protein.ids <- raw.protein.ids[valid.rows]

  # Handle duplicate protein IDs by taking the maximum intensity
  if (any(duplicated(proteins))) {
    #msg('[Spectronaut] Aggregating ', sum(duplicated(proteins)), ' duplicate protein IDs')
    intens <- as.data.frame(intens)
    intens$Protein <- proteins
    # na.pass keeps rows with any NA (na.omit dropped them); an all-NA group stays NA
    intens <- stats::aggregate(. ~ Protein, data = intens, na.action = na.pass,
                               FUN = function(x) if (all(is.na(x))) x[NA_integer_] else max(x, na.rm = TRUE))
    proteins <- intens$Protein
    intens$Protein <- NULL
    intens <- as.matrix(intens)
  }

  rownames(intens) <- proteins

  # Infer metadata from sample names
  runs <- colnames(intens)
  #msg('[Spectronaut] Creating metadata for ', length(runs), ' samples')

  # Try to extract condition from sample names (e.g., HEof_n600_DIA_1 -> HEof_n600)
  conditions <- gsub("_[0-9]+$", "", runs)  # Remove trailing numbers
  conditions <- gsub("_DIA.*$", "", conditions, ignore.case = TRUE)  # Remove DIA suffix
  conditions <- factor(conditions)

  meta.df <- data.frame(Condition = conditions, stringsAsFactors = FALSE)
  rownames(meta.df) <- runs

  disc.inx <- setNames(rep(TRUE, ncol(meta.df)), colnames(meta.df))
  cont.inx <- setNames(rep(FALSE, ncol(meta.df)), colnames(meta.df))

  # Save Spectronaut metadata for later filtering during normalization
  spec_metadata <- build.spectronaut.metadata(dat[valid.rows, , drop = FALSE], protein.col, raw.protein.ids, rownames(intens), pepcount)
  ov_qs_save(spec_metadata, "spectronaut_metadata.qs")
  #msg("[Spectronaut] Saved metadata with ", nrow(spec_metadata), " proteins for later filtering")

  return(list(
    data = intens,
    data_orig = intens,
    type = 'prot',
    format = 'spectronaut',
    idType = 'uniprot',
    organism = 'ecoli',
    pepcount = pepcount,
    meta.info = list(meta.info = meta.df, disc.inx = disc.inx, cont.inx = cont.inx)
  ))
}


# Record Phospho options from UI (stored in R options + paramSet)
SetPhosphoOptions <- function(format = "diann_report", ptm = "phospho", locProb = 0.75, residues = c("S","T","Y")) {
  paramSet <- readSet(paramSet, "paramSet")
  opts <- list(
    format = format,
    ptm = ptm,
    locProb = suppressWarnings(as.numeric(locProb)),
    residues = residues
  )
  options(pa.phospho.opts = opts)
  paramSet$phospho <- opts
  saveSet(paramSet, "paramSet")
  #msg("[Phospho] options set: format=", opts$format,
  #        " ptm=", opts$ptm,
  #        " locProb=", opts$locProb,
  #        " residues=", paste(residues, collapse=","))
  return(1L)
}

# Helper: read FragPipe combined_peptide.tsv + experiment annotation
.readFragpipePeptide <- function(data.file, meta.file, opts = list(quantType = "intensity", removeContaminants = TRUE)) {
  
  if (!file.exists(data.file)) {
    #msg("[FragPipe] data file not found: ", data.file)
    return(NULL)
  }
  
  # 1. Read Data
  # check.names=FALSE is crucial to keep "Sample Intensity" headers intact
  dat <- tryCatch(read.delim(data.file, check.names = FALSE, stringsAsFactors = FALSE, comment.char = ""), error = function(e) NULL)
  if (is.null(dat)) return(NULL)
  
  # 2. Read Metadata
  if (is.null(meta.file) || meta.file == "" || !file.exists(meta.file)) {
    #msg("[FragPipe][ERROR] metadata file is required.")
    return(NULL)
  }
  meta <- tryCatch(read.delim(meta.file, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(meta)) return(NULL)

  # 3. Handle Metadata Columns (Run, Condition, BioRep)
  # (Kept identical to your logic for consistency)
  run.col.cands <- c("Run", "Filename", "Raw.file", "Raw", "Experiment", "experiment", "sample_name", "Sample.Name", "Sample", "#NAME", "NAME")
  run.col <- run.col.cands[run.col.cands %in% colnames(meta)][1]
  runs <- as.character(meta[[run.col]])

  cond.col.cands <- c("Condition", "Group", "BioGroup", "condition", "group")
  cond.col <- cond.col.cands[cond.col.cands %in% colnames(meta)][1]
  condition <- if (!is.na(cond.col)) meta[[cond.col]] else rep("Group1", length(runs))
  
  biorep.col.cands <- c("BioReplicate", "BioRep", "Replicate", "replicate")
  biorep.col <- biorep.col.cands[biorep.col.cands %in% colnames(meta)][1]
  if (length(biorep.col) == 0 || is.na(biorep.col)) {
    biorep <- seq_along(runs)
  } else {
    biorep <- meta[[biorep.col]]
  }

  meta.df <- data.frame(Condition = factor(condition), BioReplicate = factor(biorep), stringsAsFactors = FALSE)
  rownames(meta.df) <- runs
  
  # 4. Filter Contaminants
  # FragPipe peptide files usually mark contaminants in "Protein" column (e.g. contam_sp|...) 
  # or "Mapped Proteins".
  if (isTRUE(opts$removeContaminants)) {
    # Check Protein column for "CONT_" or "contam"
    prot_col <- grep("Protein", colnames(dat), value = TRUE)[1]
    if (!is.na(prot_col)) {
        # Common FragPipe contaminant flags
        is_contam <- grepl("CONT_|REV_|contam", dat[[prot_col]])
        dat <- dat[!is_contam, , drop = FALSE]
    }
  }

  # 5. Map Run Names to Data Columns
  # FragPipe combined_peptide.tsv columns usually look like: "Experiment1 Intensity" or "Experiment1 MaxLFQ Intensity"
  
  # Normalize function for matching
  norm <- function(x) gsub("[^A-Za-z0-9]", "", tolower(x))
  cols <- colnames(dat)
  cols.norm <- norm(cols)
  runs.norm <- norm(runs)
  
  pick_col_for_run <- function(rn) {
    # Find columns containing the run name
    idx <- which(grepl(rn, cols.norm, fixed = TRUE))
    if (length(idx) == 0) return(NA_character_)
    
    # Filter for Intensity columns
    # We look for "intensity" string in the column name
    int_idx <- idx[grepl("intensity", cols.norm[idx])]
    
    if (length(int_idx) == 0) return(NA_character_)
    
    cand_cols <- cols[int_idx]
    
    # Specific Logic for LFQ vs Intensity
    # If user wants MaxLFQ, prioritize columns with "MaxLFQ"
    if (!is.null(opts$quantType) && opts$quantType == "maxlfq") {
        lfq_match <- grep("maxlfq", tolower(cand_cols), value = TRUE)
        if (length(lfq_match) > 0) return(lfq_match[1])
    }
    
    # Default: Return the shortest match containing "Intensity" (usually "Exp1 Intensity")
    # or just the first one found
    return(cand_cols[1])
  }

  match.cols <- vapply(runs.norm, pick_col_for_run, character(1))
  
  # Error handling for missing columns
  missing <- is.na(match.cols) | match.cols == ""
  if (any(missing)) {
    #msg("[FragPipe][WARN] Missing columns for runs: ", paste(runs[missing], collapse = ", "))
    # Filter metadata to match available data
    match.cols <- match.cols[!missing]
    runs <- runs[!missing]
    meta.df <- meta.df[!missing, , drop=FALSE]
  }
  if (length(match.cols) == 0) {
    #msg("[FragPipe][ERROR] No intensity columns matched any run names. Please verify run naming in the FragPipe report vs metadata.")
    return(NULL)
  }

  # 6. Extract Intensity Matrix
  run_cols <- setNames(match.cols, runs)
  intens <- dat[, unname(run_cols), drop = FALSE]
  
  # Ensure numeric
  intens <- .safe_numeric_matrix(intens)
  
  # 7. Set Row IDs (Peptide Sequence)
  # Prefer "Modified Sequence" if available to distinguish PTMs, otherwise "Peptide Sequence"
  if ("Modified Sequence" %in% colnames(dat)) {
    id.col <- dat[["Modified Sequence"]]
  } else if ("Peptide Sequence" %in% colnames(dat)) {
    id.col <- dat[["Peptide Sequence"]]
  } else {
    id.col <- rownames(dat)
  }
  
  # Handle duplicate peptides (if any remain, though combined_peptide should be unique)
  if (any(duplicated(id.col))) {
    #msg("[FragPipe] Warning: Duplicate peptide sequences found. Making IDs unique.")
    id.col <- make.unique(as.character(id.col))
  }
  
  rownames(intens) <- id.col
  colnames(intens) <- names(run_cols)

  # 8. Create Peptide-to-Protein Map (Vital for your new modular step)
  # We extract this so you can use it in the 'Summarization' step later
  first_existing <- function(cands) {
    hit <- cands[cands %in% colnames(dat)]
    if (length(hit) > 0) hit[1] else NA_character_
  }
  first_grep <- function(pattern) {
    hit <- grep(pattern, colnames(dat), value = TRUE)
    if (length(hit) > 0) hit[1] else NA_character_
  }
  clean_fragpipe_protein <- function(x) {
    x <- trimws(as.character(x))
    sub("\\|TX=.*$", "", x)
  }
  extract_fragpipe_tag <- function(x, tag) {
    x <- as.character(x)
    has.tag <- grepl(paste0("\\b", tag, "="), x)
    out <- rep(NA_character_, length(x))
    out[has.tag] <- sub(paste0(".*\\b", tag, "=([^ ]+).*"), "\\1", x[has.tag])
    out
  }

  prot.col.name <- first_existing(c("Protein"))
  if (is.na(prot.col.name)) prot.col.name <- first_grep("^Protein($|[[:space:]]|\\.)")
  protein.id.col <- first_existing(c("Protein ID", "Protein.ID", "Protein IDs", "Protein.IDs", "Protein.Ids"))
  if (is.na(protein.id.col)) protein.id.col <- prot.col.name
  mapped.prot.col <- first_existing(c("Mapped Proteins", "Mapped.Proteins"))
  gene.col <- first_existing(c("Gene", "Genes", "Mapped Genes", "Mapped.Genes"))
  desc.col <- first_existing(c("Protein Description", "Protein.Description", "Description"))

  primary.prot.raw <- if (!is.na(prot.col.name)) dat[[prot.col.name]] else rep(NA_character_, nrow(dat))
  primary.prot <- clean_fragpipe_protein(primary.prot.raw)
  protein.id.raw <- if (!is.na(protein.id.col)) dat[[protein.id.col]] else primary.prot.raw
  mapped.prot.raw <- if (!is.na(mapped.prot.col)) dat[[mapped.prot.col]] else rep("", nrow(dat))
  gene.raw <- if (!is.na(gene.col)) as.character(dat[[gene.col]]) else rep(NA_character_, nrow(dat))
  desc.raw <- if (!is.na(desc.col)) as.character(dat[[desc.col]]) else primary.prot
  gn <- extract_fragpipe_tag(protein.id.raw, "GN")
  ta <- extract_fragpipe_tag(protein.id.raw, "TA")
  pa <- extract_fragpipe_tag(protein.id.raw, "PA")
  gene.out <- ifelse(is.na(gene.raw) | trimws(gene.raw) == "", gn, gene.raw)
  proteotypic <- as.integer(
    !(is.na(primary.prot) | primary.prot == "") &
      (is.na(mapped.prot.raw) | trimws(as.character(mapped.prot.raw)) == "")
  )

  prot_map <- NULL
  if (!is.na(prot.col.name)) {
      prot_map <- data.frame(
          Peptide = id.col,
          Protein = primary.prot,
          stringsAsFactors = FALSE
      )
  }

  fragpipe_iso_meta <- data.frame(
    Protein.IDs = as.character(id.col),
    Protein.Group = primary.prot,
    Protein.Ids = as.character(protein.id.raw),
    Protein.Names = desc.raw,
    Gene = gene.out,
    Genes = gene.out,
    GN = gn,
    TA = ta,
    PA = pa,
    Proteotypic = proteotypic,
    Stripped.Sequence = if ("Peptide Sequence" %in% colnames(dat)) as.character(dat[["Peptide Sequence"]]) else as.character(id.col),
    Modified.Sequence = if ("Modified Sequence" %in% colnames(dat)) as.character(dat[["Modified Sequence"]]) else as.character(id.col),
    stringsAsFactors = FALSE
  )
  ov_qs_save(fragpipe_iso_meta, "diann_metadata.qs")

  # Return compatible list structure
  list(
    data = intens,             # Wide Matrix (Peptide x Sample)
    data_orig = intens,
    type = "peptide",          # Flag as peptide
    format = "fragpipe-peptide",
    meta.info = list(meta.info = meta.df, disc.inx = c(Condition=TRUE, BioReplicate=TRUE), cont.inx = c(Condition=FALSE, BioReplicate=FALSE)),
    prot.map = prot_map        # New field: Peptide-Protein Mapping
  )
}

# Reader for Skyline's "MSstats Input" report template (Export Report in
# Skyline; CSV or TSV). Expected columns (dots or spaces depending on export):
# Protein Name, Peptide Modified Sequence, Precursor Charge, Fragment Ion,
# Product Charge, Isotope Label Type, Condition, BioReplicate, File Name,
# Area, Standard Type, Truncated. Rows are transition-level (one per fragment
# ion or precursor isotope peak); they are summed per precursor x run to give
# a peptide-level matrix (Skyline's TotalArea convention), which then flows
# through the standard normalization -> summarization -> DE pipeline.
# Condition/BioReplicate are read from the report itself, so no separate
# metadata file is required (an uploaded one still takes precedence).
.readSkylineReport <- function(filePath, opts = list(removeStandards = TRUE,
                                                     censorTruncated = TRUE)) {
  if (!file.exists(filePath) || !requireNamespace("reshape2", quietly = TRUE)) return(NULL)
  dat <- try(data.table::fread(filePath, header = TRUE, check.names = FALSE,
                               data.table = FALSE), silent = TRUE)
  if (inherits(dat, "try-error") || nrow(dat) == 0) return(NULL)

  # normalize header names: "Peptide Modified Sequence" / "Peptide.Modified.Sequence" -> peptidemodifiedsequence
  key <- gsub("[^a-z0-9]", "", tolower(colnames(dat)))
  col <- function(nm) { i <- match(nm, key); if (is.na(i)) NULL else dat[[i]] }

  protein  <- col("proteinname")
  peptide  <- col("peptidemodifiedsequence")
  if (is.null(peptide)) peptide <- col("peptidesequence")
  charge   <- col("precursorcharge")
  run      <- col("filename")
  if (is.null(run)) run <- col("replicatename")
  area     <- col("area")
  if (is.null(area)) area <- col("totalarea")
  if (is.null(protein) || is.null(peptide) || is.null(run) || is.null(area)) return(NULL)

  label    <- col("isotopelabeltype")
  std.type <- col("standardtype")
  trunc    <- col("truncated")
  cond     <- col("condition")
  biorep   <- col("bioreplicate")

  keep <- rep(TRUE, nrow(dat))
  # quantify the endogenous (light) label only; heavy rows are internal standards
  if (!is.null(label)) keep <- keep & tolower(trimws(as.character(label))) %in% c("light", "l", "none", "")
  # drop iRT / normalization standards
  if (isTRUE(opts$removeStandards) && !is.null(std.type)) {
    st <- tolower(trimws(as.character(std.type)))
    keep <- keep & (is.na(st) | st %in% c("", "na", "none", "false"))
  }
  area <- suppressWarnings(as.numeric(area))
  # truncated peaks are unreliable partial integrations; censor to missing
  if (isTRUE(opts$censorTruncated) && !is.null(trunc)) {
    tr <- toupper(trimws(as.character(trunc))) %in% c("TRUE", "1", "+")
    area[tr] <- NA_real_
  }
  keep <- keep & !is.na(peptide) & nzchar(as.character(peptide)) &
    !is.na(protein) & nzchar(as.character(protein)) &
    !is.na(run) & nzchar(as.character(run)) &
    is.finite(area) & area > 0
  if (!any(keep)) return(NULL)

  protein.first <- vapply(strsplit(as.character(protein[keep]), ";", fixed = TRUE),
                          function(x) trimws(x[1]), character(1))
  charge.chr <- if (is.null(charge)) "NA" else as.character(charge[keep])
  long <- data.frame(
    FeatureKey = paste(as.character(peptide[keep]), charge.chr, protein.first, sep = "\u241f"),
    Peptide    = as.character(peptide[keep]),
    Protein    = protein.first,
    Charge     = charge.chr,
    Run        = trimws(as.character(run[keep])),
    Intensity  = area[keep],
    Condition  = if (is.null(cond)) NA_character_ else trimws(as.character(cond[keep])),
    BioReplicate = if (is.null(biorep)) NA_character_ else trimws(as.character(biorep[keep])),
    stringsAsFactors = FALSE
  )

  # sum transition/isotope areas per precursor x run (TotalArea convention)
  wide <- reshape2::dcast(long, FeatureKey ~ Run, value.var = "Intensity",
                          fun.aggregate = function(x) sum(x, na.rm = TRUE),
                          fill = NA_real_)
  int.mat <- as.matrix(wide[, -1, drop = FALSE])
  storage.mode(int.mat) <- "numeric"
  if (isTRUE(getOption("pa.zeros.missing", TRUE))) int.mat[int.mat == 0] <- NA_real_   # zeros are not detected unless the person said a zero is a value (WfSetPaLoadChoices)
  key.map <- unique(long[, c("FeatureKey", "Peptide", "Protein", "Charge")])
  key.map <- key.map[match(wide$FeatureKey, key.map$FeatureKey), , drop = FALSE]
  feature.ids <- make.unique(paste0(key.map$Peptide, "_z", key.map$Charge))
  rownames(int.mat) <- feature.ids

  prot.map <- data.frame(Peptide = feature.ids, Protein = key.map$Protein,
                         Shared = grepl(";", as.character(protein[keep])[match(wide$FeatureKey, long$FeatureKey)], fixed = TRUE),
                         stringsAsFactors = FALSE)

  # per-run metadata from the report's own Condition/BioReplicate columns
  runs <- colnames(int.mat)
  run.meta <- unique(long[, c("Run", "Condition", "BioReplicate")])
  run.meta <- run.meta[match(runs, run.meta$Run), , drop = FALSE]
  if (all(!is.na(run.meta$Condition)) && length(unique(run.meta$Condition)) > 1) {
    meta.df <- data.frame(Condition = factor(run.meta$Condition), row.names = runs,
                          stringsAsFactors = FALSE)
    disc <- c(Condition = TRUE); cont <- c(Condition = FALSE)
    if (all(!is.na(run.meta$BioReplicate))) {
      meta.df$BioReplicate <- factor(run.meta$BioReplicate)
      disc <- c(disc, BioReplicate = TRUE); cont <- c(cont, BioReplicate = FALSE)
    }
  } else {
    meta.df <- data.frame(Condition = factor(runs), row.names = runs, stringsAsFactors = FALSE)
    disc <- c(Condition = TRUE); cont <- c(Condition = FALSE)
  }

  list(
    data = int.mat,
    data_orig = int.mat,
    type = "peptide",
    format = "skyline",
    meta.info = list(meta.info = meta.df, disc.inx = disc, cont.inx = cont),
    prot.map = prot.map,
    aggregation = "sum of transition/isotope areas per precursor and run"
  )
}

## The values of a table that the analysis reads as missing: NA, and a zero of a table of intensities unless the person said a zero is a value
## (pa.zeros.missing, the rule the readers and the imputation step apply). A table with negative values holds ratios or centred logs, where a
## zero is a value (the floor below reads it the same way).
.paMissingCount <- function(m) {
  zeros <- isTRUE(getOption("pa.zeros.missing", TRUE)) && !any(m < 0, na.rm = TRUE)
  sum(is.na(m)) + if (zeros) sum(m == 0, na.rm = TRUE) else 0L
}

# THE LOAD-TIME FLOOR FOR MISSING VALUES: half the smallest value, which means "below detection" only for POSITIVE intensities.
# A table with zero or negative values (log2 ratios to a reference, centred log values) has no detection floor: half its minimum
# is not a low value (on log ratios it is a ratio above the minimum), and filling it here took away the imputation step's choice
# (log ratios: missing values left for limma; CPTAC-GBM, 1 Nov 2026). NA = keep the missing values. PA_NO_LOAD_FILL keeps them too.
.load_fill_floor <- function(minVal) {
  if (nzchar(Sys.getenv("PA_NO_LOAD_FILL")) || !is.finite(minVal) || minVal <= 0) return(NA_real_)
  minVal / 2
}
