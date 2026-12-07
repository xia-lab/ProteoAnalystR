##################################################
## R script for ProteoAnalyst
## Description: functions for DE analysis
##
## Authors: 
## Jeff Xia, jeff.xia@mcgill.ca
## Guangyan Zhou, guangyan.zhou@mail.mcgill.ca
###################################################

#' Select Metadata Factors for DE Analysis
#'
#' This function is used to select metadata factors for a Differential Expression (DE) analysis.
#'
#' @param dataName A character string specifying the name of the dataset.
#' @param meta0 The primary metadata factor
#' @param meta1 The secondary metadata factor
#' @param block1 The blocking factor for
#'
#' @author Guangyan Zhou, \email{guangyan.zhou@mail.mcgill.ca}
#' @details Additional details about the function, if needed.
#'
#' @export
#'
SetSelectedMetaInfo <- function(dataName="", meta0, meta1, block1){
  dataSet <- readDataset(dataName);
  if(meta0 == "NA"){
    RegisterData(dataSet, 0);
  }else{
    rmidx <- which(dataSet$meta.info[, meta0]=="NA")
    if(meta1 != "NA"){
        rmidx <- c(rmidx,which(dataSet$meta.info[, meta1]=="NA"))
    }
    if(length(rmidx)>0){
       meta<- dataSet$meta.info[-rmidx,]
     #print(meta);
       for(col in 1:ncol(meta)){
        meta[,col]<- droplevels(meta[,col])
       }
       dataSet$rmidx <- rmidx
    }else{
        meta<- dataSet$meta.info
    }
    cls <- meta[, meta0];
    dataSet$fst.cls <- cls; # for PCA plotting
    block <- NULL;
    dataSet$sec.cls <- "NA";
    if(meta1 != "NA"){
      if(block1){
        block <- meta[, meta1];
      }else{ # two factor
        cls <- interaction(meta[, c(meta0, meta1)], sep = "_", lex.order = TRUE);
      }
      dataSet$sec.cls <- meta[, meta1]; # for pca coloring
    }
    dataSet$analysisVar <- meta0 
    dataSet$secondVar <- meta1
    dataSet$cls <- cls; # record main cls;
    dataSet$block <- block;
    RegisterData(dataSet, levels(cls)[levels(cls)!="NA"]);
  }
}

#' Perform Differential Analysis
#'
#' This function performs differential analysis based on different types of comparisons.
#'
#' @param dataName A character string specifying the name of the dataset.
#' @param anal.type The type of analysis to perform. Options: "default", "custom", "time", "reference", "nested".
#' @param par1 Parameter 1, depending on the analysis type.
#' @param par2 Parameter 2, depending on the analysis type.
#' @param nested.opt Option for nested analysis. Options: "intonly" (default), "all".
#' @param robustTrend Logical. If TRUE, use robust trend test.
#'
#' @return Results of the differential analysis.
#' @details default: all pair-wise comparison (A-B) + (B-C) + (A-C), custom: only compare two groups (A-C), time: compare consecutive groups (B-A) + (C-B), reference: all others against common reference (A-C) + (B-C), nested: (A-B)+(C-D) 
#' @author Guangyan Zhou, \email{guangyan.zhou@mail.mcgill.ca}
#' @export
#' @license MIT
#'
PerformDEAnal<-function (dataName="", anal.type = "default", par1 = NULL, par2 = NULL, nested.opt = "intonly", robustTrend=F){

  dataSet <- readDataset(dataName);
  dataSet$de.adj <- NULL;  # no covariates in this model; a covariate run before it set them
  paramSet <- readSet(paramSet, "paramSet");

  #msg("[DE] PerformDEAnal entry: data=", dataName, " anal.type=", anal.type, " par1=", par1, " par2=", par2)
  #msg("[DE] dataSet dims: data.norm=", nrow(dataSet$data.norm), "x", ncol(dataSet$data.norm), " method=", dataSet$de.method)
  #msg("[DE] data.norm rownames (first 10): ", paste(utils::head(rownames(dataSet$data.norm), 10), collapse=", "))
  #print(head(dataSet$meta.info));

  # Check for duplicate rownames before annotation
  if (any(duplicated(rownames(dataSet$data.norm)))) {
    dup_ids <- rownames(dataSet$data.norm)[duplicated(rownames(dataSet$data.norm))]
    #msg("[DE] WARNING: Found ", length(dup_ids), " duplicate rownames BEFORE annotation remapping")
    #msg("[DE] Duplicate IDs: ", paste(utils::head(dup_ids, 20), collapse=", "))
  }

  # Ensure DE uses annotated IDs if available
  if (file.exists("annotation.qs")) {
    anot.id <- ov_qs_read("annotation.qs")
    #msg("[DE] Found annotation.qs with ", length(anot.id), " entries")
    if (!is.null(anot.id)) {
      if (!is.null(names(anot.id))) {
        mapped <- anot.id[rownames(dataSet$data.norm)]
      } else {
        mapped <- anot.id
      }
      hit <- !is.na(mapped)
      #msg("[DE] Annotation mapping: ", sum(hit), " hits out of ", length(hit), " rows")
      if (any(hit)) {
        old_names <- rownames(dataSet$data.norm)[hit]
        new_names <- mapped[hit]
        #msg("[DE] Remapping examples (old -> new):")
        for (i in 1:min(5, sum(hit))) {
          idx <- which(hit)[i]
          #msg("  ", old_names[i], " -> ", new_names[i])
        }

        # Check for duplicates in mapped IDs BEFORE assignment
        if (any(duplicated(new_names))) {
          dup_ids <- unique(new_names[duplicated(new_names)])
          #msg("[DE] WARNING: Mapped IDs contain ", length(dup_ids), " duplicates")
          #msg("[DE] Duplicate IDs: ", paste(utils::head(dup_ids, 20), collapse=", "))
          #msg("[DE] This means multiple protein IDs map to the same gene ID")
          #msg("[DE] Aggregating duplicates by mean BEFORE remapping...")

          # Build a dataframe with protein IDs as a column (to avoid duplicate rowname error)
          df <- as.data.frame(dataSet$data.norm)
          # Create new ID column with mapped and unmapped IDs
          new_id_vector <- rownames(dataSet$data.norm)
          new_id_vector[hit] <- new_names  # Replace only the mapped ones
          df$Protein <- new_id_vector

          # Aggregate duplicates by mean
          df <- stats::aggregate(. ~ Protein, data = df, na.action = na.pass,
                                  FUN = function(x) if (all(is.na(x))) x[NA_integer_] else mean(x, na.rm = TRUE))
          rownames(df) <- df$Protein
          df$Protein <- NULL
          dataSet$data.norm <- as.matrix(df)
          #msg("[DE] After aggregation: ", nrow(dataSet$data.norm), "x", ncol(dataSet$data.norm))
          #msg("[DE] Aggregated data head IDs: ", paste(utils::head(rownames(dataSet$data.norm), 10), collapse=", "))
        } else {
          # No duplicates, safe to assign
          rownames(dataSet$data.norm)[hit] <- new_names
          #msg("[DE] data.norm remapped to annotated IDs (no duplicates); head now: ", paste(utils::head(rownames(dataSet$data.norm), 5), collapse=", "))
        }
      }
    }
  }

  #msg("[DE] PerformDEAnal start data=", dataName, " method=", dataSet$de.method, " annotated=", dataSet$annotated, " id.current=", dataSet$id.current,
  #        " norm.opt=", paramSet$norm.opt)
  #msg("[DE] data.norm head IDs=", paste(utils::head(rownames(dataSet$data.norm), 5), collapse=", "),
  #        " cols=", paste(utils::head(colnames(dataSet$data.norm), 5), collapse=", "))
  # (A debug-only read of data.anot.qs used to sit here; its result fed only
  # commented-out msg() calls, so the read was removed.)
  if (dataSet$de.method == "deseq2") {
    dataSet <- prepareContrast(dataSet, anal.type, par1, par2, nested.opt);
    dataSet <- .run.deseq(dataSet, anal.type, par1, par2, nested.opt);
  }else if (dataSet$de.method == "limma"){
    dataSet <- prepareContrast(dataSet, anal.type, par1, par2, nested.opt);
    if (identical(dataSet, 0)) return(0);
    dataSet <- .perform_limma_edger(dataSet, robustTrend);
    if (identical(dataSet, 0)) return(0);
  }else if (dataSet$de.method == "deqms"){
    dataSet <- prepareContrast(dataSet, anal.type, par1, par2, nested.opt);
    if (identical(dataSet, 0)) return(0);
    dataSet <- .perform_deqms(dataSet, robustTrend);
    if (identical(dataSet, 0)) return(0);
  }else if (dataSet$de.method == "msstats"){
    dataSet <- prepareContrast(dataSet, anal.type, par1, par2, nested.opt);
    if (identical(dataSet, 0)) return(0);
    dataSet <- .perform_msstats_de(dataSet);
    if (identical(dataSet, 0)) return(0);
  }else if (dataSet$de.method == "msqrob2"){
    dataSet <- prepareContrast(dataSet, anal.type, par1, par2, nested.opt);
    if (identical(dataSet, 0)) return(0);
    dataSet <- .perform_msqrob2_de(dataSet);
    if (identical(dataSet, 0)) return(0);
  }else if (dataSet$de.method == "edger"){
    dataSet <- prepareEdgeRContrast(dataSet, anal.type, par1, par2, nested.opt);
    if (identical(dataSet, 0)) return(0);
    dataSet <- .perform_limma_edger(dataSet, robustTrend);
    if (identical(dataSet, 0)) return(0);
  }else{ #dataSet$de.method == "wtt"
    dataSet <- prepareContrast(dataSet, anal.type, par1, par2, nested.opt);
    if (identical(dataSet, 0)) return(0);
    dataSet <- .perform_williams_trend(dataSet, robustTrend);
    if (identical(dataSet, 0)) return(0);
  }

  # If a DE helper failed, it may return 0 after storing the real message in msgSet.
  # Do not call RegisterData() on a scalar, or the original error will be masked.
  if (!is.list(dataSet)) {
    return(dataSet)
  }

  # Initialize active.comp.nm so peptide DE uses the same contrast as proteins
  if (!is.null(dataSet$comp.res.list) && length(dataSet$comp.res.list) > 0) {
    dataSet$active.comp.nm <- names(dataSet$comp.res.list)[1]
  }

  dataSet <- RegisterData(dataSet)

  # Perform peptide-level DE analysis after saving protein-level dataset
  if (file.exists("peptide_level_data.qs")) {
    PerformPeptideLevelDEAnal(dataName)
  }

  return(dataSet);
}

.run.deseq <- function(dataSet, anal.type, par1, par2, nested.opt) {

  # Read annotated data in parent (not available in child)
  data.anot <- ov_qs_read("data.anot.qs")

  bridge_in <- paste0(tempdir(), "/bridge_", paste0(sample(letters,6,replace=TRUE), collapse=""), "_in.qs")
  bridge_out <- sub("_in.qs", "_out.qs", bridge_in)
  ov_qs_save(list(
    data.anot = data.anot,
    rmidx = dataSet$rmidx,
    fst.cls = dataSet$fst.cls,
    analysisVar = dataSet$analysisVar,
    block = dataSet$block,
    adj.frame = dataSet$adj.frame,
    anal.type = anal.type,
    par1 = par1
  ), bridge_in, preset = "fast")
  on.exit(unlink(c(bridge_in, bridge_out)), add = TRUE)

  run_func_via_microservice(
    func = function(wd, bridge_in, bridge_out) {
      setwd(wd)
      require(DESeq2)
      input <- ov_qs_read(bridge_in)

      rmidx <- input$rmidx
      fst.cls <- input$fst.cls
      analysisVar <- input$analysisVar
      block <- input$block
      adj.frame <- input$adj.frame
      anal.type <- input$anal.type
      par1 <- input$par1
      data.anot <- input$data.anot

      formatLevel <- function(x) {
        if (grepl("^[0-9]", x)) paste0(analysisVar, "_", x) else x
      }
      parse_contrast_groups <- function(cstr) {
        comps <- strsplit(cstr, " vs\\.?\\s*")[[1]]
        if (length(comps) != 2) stop(paste("Invalid contrast format:", cstr))
        return(comps)
      }

      if (length(rmidx) > 0) {
        data.anot <- data.anot[, -rmidx]
      }

      if (any(grepl("(^[0-9]+).*", fst.cls))) {
        fst.cls <- paste0(analysisVar, "_", fst.cls)
      }
      fst.cls <- as.character(fst.cls)

      all_conditions <- unique(fst.cls)
      contrast_list <- list()

      colData <- data.frame(condition = factor(fst.cls, levels = all_conditions))

      # Covariates first, then block, then condition -- condition stays LAST so every
      # results(dds, contrast = c("condition", ...)) call below keeps working untouched.
      adj.nms <- character(0)
      if (!is.null(adj.frame) && ncol(adj.frame) > 0) {
        adj.nms <- make.names(colnames(adj.frame))
        for (i in seq_along(adj.nms)) colData[[adj.nms[i]]] <- adj.frame[[i]]
      }
      if (!is.null(block)) colData$block <- factor(block)
      rhs <- c(adj.nms, if (!is.null(block)) "block", "condition")
      design <- stats::as.formula(paste("~", paste(rhs, collapse = " + ")))

      if (anal.type == "default") {
        n_conditions <- length(all_conditions)
        for (i in 1:(n_conditions - 1))
          for (j in (i + 1):n_conditions) {
            contrast_name <- paste0(all_conditions[i], " vs ", all_conditions[j])
            contrast_list[[contrast_name]] <-
              c("condition", all_conditions[j], all_conditions[i])
          }
      } else if (anal.type == "reference") {
        ref <- formatLevel(par1)
        if (!(ref %in% all_conditions)) stop("Reference level not found: ", ref)
        for (cond in setdiff(all_conditions, ref)) {
          contrast_name <- paste0(ref, " vs ", cond)
          contrast_list[[contrast_name]] <- c("condition", cond, ref)
        }
      } else if (anal.type == "custom") {
        comps <- parse_contrast_groups(par1)
        comps <- vapply(comps, formatLevel, "")
        if (!all(comps %in% all_conditions)) stop("Invalid custom contrast: ", par1)
        contrast_name <- paste0(comps[1], " vs ", comps[2])
        contrast_list[[contrast_name]] <- c("condition", comps[2], comps[1])
      }

      count_mat <- data.anot
      if (any(!is.finite(count_mat))) count_mat[!is.finite(count_mat)] <- 0
      dds <- DESeqDataSetFromMatrix(countData = round(count_mat),
                                    colData = colData, design = design)
      set.seed(123)
      dds <- DESeq(dds, betaPrior = FALSE)
      ov_qs_save(dds, "deseq.res.obj.rds")

      results_list <- list()
      if (length(contrast_list) > 0) {
        for (contrast_name in names(contrast_list)) {
          res <- results(dds, contrast = contrast_list[[contrast_name]],
                         independentFiltering = FALSE, cooksCutoff = Inf)
          topFeatures <- data.frame(res@listData)
          rownames(topFeatures) <- rownames(res)
          colnames(topFeatures) <- sub("padj", "adj.P.Val", colnames(topFeatures))
          colnames(topFeatures) <- sub("pvalue", "P.Value", colnames(topFeatures))
          colnames(topFeatures) <- sub("log2FoldChange", "logFC", colnames(topFeatures))
          topFeatures <- topFeatures[c("logFC","baseMean","lfcSE","stat","P.Value","adj.P.Val")]
          topFeatures <- topFeatures[order(topFeatures$P.Value), ]
          results_list[[contrast_name]] <- topFeatures
        }
      } else {
        # Inline .get.interaction.results() -- not available in child
        interaction_name <- grep("factorA.*factorB.*", resultsNames(dds), value = TRUE)
        if (length(interaction_name) == 0) {
          stop("No interaction term found in model.")
        }
        res <- results(dds, name = interaction_name[1], independentFiltering = FALSE, cooksCutoff = Inf)
        topFeatures <- data.frame(res@listData)
        rownames(topFeatures) <- rownames(res)
        colnames(topFeatures) <- sub("padj", "adj.P.Val", colnames(topFeatures))
        colnames(topFeatures) <- sub("pvalue", "P.Value", colnames(topFeatures))
        colnames(topFeatures) <- sub("log2FoldChange", "logFC", colnames(topFeatures))
        topFeatures <- topFeatures[c("logFC", "baseMean", "lfcSE", "stat", "P.Value", "adj.P.Val")]
        topFeatures <- topFeatures[order(topFeatures$P.Value), ]
        results_list[[1]] <- topFeatures
      }

      # Multi-group overall test: likelihood-ratio test of the full model vs the
      # intercept-only (or block-only) reduced model -- "does any group differ".
      omni.res <- NULL
      if (length(contrast_list) > 1) {
        # Reduced model = full model minus condition. Hardcoding ~ block dropped any
        # covariate from the null, which makes the LRT test condition AND the covariates
        # jointly rather than condition alone.
        red.terms <- setdiff(all.vars(design), "condition")
        reduced.fml <- if (length(red.terms) > 0)
                         stats::as.formula(paste("~", paste(red.terms, collapse = " + ")))
                       else ~ 1
        dds.lrt <- tryCatch(DESeq(dds, test = "LRT", reduced = reduced.fml),
                            error = function(e) NULL)
        if (!is.null(dds.lrt)) {
          ro <- results(dds.lrt, independentFiltering = FALSE, cooksCutoff = Inf)
          omni.res <- data.frame(ro@listData); rownames(omni.res) <- rownames(ro)
          colnames(omni.res) <- sub("padj", "adj.P.Val", colnames(omni.res))
          colnames(omni.res) <- sub("pvalue", "P.Value", colnames(omni.res))
          colnames(omni.res) <- sub("log2FoldChange", "logFC", colnames(omni.res))
          keep <- intersect(c("logFC","baseMean","lfcSE","stat","P.Value","adj.P.Val"), colnames(omni.res))
          omni.res <- omni.res[keep]
          omni.res <- omni.res[order(omni.res$P.Value), ]
        }
      }

      ov_qs_save(list(contrasts = results_list, omnibus = omni.res), bridge_out, preset = "fast")
    },
    args = list(wd = getwd(), bridge_in = bridge_in, bridge_out = bridge_out),
    timeout_sec = 300
  )

  bundle <- if (file.exists(bridge_out)) ov_qs_read(bridge_out) else NULL
  results_list <- bundle$contrasts
  deseq.omni   <- bundle$omnibus

  dataSet$comp.res.list <- results_list
  dataSet$comp.res.omnibus <- NULL
  if (!is.null(deseq.omni) && length(results_list) > 1) {
    dataSet$comp.res.omnibus <- deseq.omni
    if (identical(anal.type, "default")) {
      dataSet$comp.res <- deseq.omni
      dataSet$filename <- "sig_proteins_multigroup_ANOVA_deseq2"
    } else {
      dataSet$comp.res <- results_list[[1]]
    }
  } else {
    dataSet$comp.res <- results_list[[1]]
  }
  ov_qs_save(results_list, file = "dat.comp.res.qs")
  return(dataSet)
}


prepareContrast <-function(dataSet, anal.type = "reference", par1 = NULL, par2 = NULL, nested.opt = "intonly"){
  
  msgSet <- readSet(msgSet, "msgSet");
  cat(anal.type, par1, par2, nested.opt, "\n")
  set.seed(1337);
  myargs <- list();
  cls <- dataSet$cls;
  dataSet$comp.type <- anal.type;
  grp.nms <- levels(cls);
  analysisVar <- dataSet$analysisVar
  if(dataSet$cont.inx[analysisVar] |  any(grepl("(^[0-9]+).*", grp.nms))){
    if(grepl( "vs",par1)){
      par1 <- strsplit(par1, " vs. ")[[1]]
      par1 <- paste0(analysisVar,"_",par1[1]," vs. ",analysisVar,"_",par1[2])
    }else{
      par1<- paste0(analysisVar,"_",par1)
    }
    if(par2 != "NA"){
      if(grepl( "vs",par2)){
        par2 <- strsplit(par2, " vs. ")[[1]]
        par2 <- paste0(analysisVar,"_",par2[1]," vs. ",analysisVar,"_",par2[2])
      }else{
        par2<- paste0(analysisVar,"_",par2)
      }
    }

    if(any(grepl("(^[0-9]+).*",  colnames(dataSet$design)))){
      colnames(dataSet$design) = as.character(sapply( colnames(dataSet$design),function(x) paste0(analysisVar,"_",x)))
    }
    grp.nms <- paste0(analysisVar,"_",grp.nms)
    
  }

  dataSet$par1 <- par1;
  
  if (anal.type == "default") {
    inx <- 0
    for (m in 1:(length(grp.nms) - 1)) {
      for (n in (m + 1):length(grp.nms)) {
        inx <- inx + 1
        myargs[[inx]] <- paste(grp.nms[m], "-", grp.nms[n], sep = "");
      }
    }
    filename <- "sig_features_pairwise";
  } else if (anal.type == "time") {
    for (i in 2:length(grp.nms)) {
      myargs[[i - 1]] <- paste(grp.nms[i], "-", grp.nms[i-1], sep = "")
    }
    filename <- "sig_features_time_series";
  } else if (anal.type == "custom") {
    grp.nms <- strsplit(par1, " vs. ")[[1]]
    myargs[[1]] <- paste(grp.nms, collapse = "-")
    dataSet$grp.nms <- grp.nms;
    filename <- paste("sig_features_", paste(grp.nms, collapse = "_vs_"), sep = "")
    dataSet$contrast <- paste(grp.nms, collapse = "_vs_");
  } else if (anal.type == "reference") {
    ref <- par1;
    cntr.cls <- grp.nms[grp.nms != ref]
    myargs <- as.list(paste(cntr.cls, "-", ref, sep = ""));
    dataSet$ref <- ref; 
    filename <- paste("sig_features_reference_", ref, sep = "");
  } else if (anal.type == "nested") {
    grp.nms1 <- strsplit(par1, " vs. ")[[1]]
    grp.nms2 <- strsplit(par2, " vs. ")[[1]]
    if (all(grp.nms1 == grp.nms2)) {
      msgSet$current.msg <-"The two nested groups are the same. Please choose two different groups."
      saveSet(msgSet, "msgSet");      
      return(0)
    }
    grp.nms <- unique(c(grp.nms1, grp.nms2))
    if (nested.opt == "intonly") {
      dataSet$nested.int.opt <- "True";
      myargs[[1]] <- paste("(", paste(grp.nms1, collapse = "-"), ")-(", paste(grp.nms2, collapse = "-"), ")", sep = "")
    } else {
      dataSet$nested.int.opt <- "False";
      myargs[[1]] <- paste(grp.nms1, collapse = "-")
      myargs[[2]] <- paste(grp.nms2, collapse = "-")
      myargs[[3]] <- paste("(", paste(grp.nms1, collapse = "-"), ")-(", paste(grp.nms2, collapse = "-"), ")", sep = "")
    }
    dataSet$contrast <- paste(paste(paste(grp.nms1, collapse = "_vs_"), "_", paste(grp.nms2, collapse = "_vs_"), sep = ""), sep = "")
    filename <- paste("sig_features_nested_", paste(paste(grp.nms1, collapse = "_vs_"), "_", paste(grp.nms2, collapse = "_vs_"), sep = ""), sep = "")
  } else {
    print(paste("Not supported: ", anal.type))
  }
    
  dataSet$filename <- paste0(filename, "_", dataSet$de.method);
  require(limma);
  design <- dataSet$design;
  myargs[["levels"]] <- design;
  dataSet$contrast.type <- anal.type;
  contrast.matrix <- tryCatch({
    do.call(makeContrasts, myargs)
  }, error = function(e) {
    msgSet <- readSet(msgSet, "msgSet")
    msgSet$current.msg <- paste("Failed to create contrasts:", e$message)
    saveSet(msgSet, "msgSet")
    return(NULL)
  })
  if (is.null(contrast.matrix)) return(0)
  dataSet$contrast.matrix <- contrast.matrix;
  RegisterData(dataSet);
  return(dataSet);
}

# Attach the multi-group overall F-test (limma moderated F via topTable(coef=NULL))
# and surface it as comp.res for "default" designs. Shared by the limma and DEqMS
# paths (both build a limma-style fit2 over all pairwise contrasts). The per-
# pairwise tables in result.list stay available as the primary-comparison
# drill-down. Single-contrast designs keep the first pairwise result.
.ov_attach_limma_omnibus <- function(dataSet, fit2, result.list, contrast.matrix, method.tag) {
  dataSet$comp.res.omnibus <- NULL
  if (ncol(contrast.matrix) > 1) {
    omnibus <- tryCatch(
      limma::topTable(fit2, coef = NULL, number = Inf, sort.by = "F", adjust.method = "fdr"),
      error = function(e) { message("[", method.tag, " omnibus] topTable(coef=NULL) failed: ",
                                    conditionMessage(e)); NULL })
    if (!is.null(omnibus)) {
      if (!is.null(omnibus$ID)) { rownames(omnibus) <- omnibus$ID; omnibus$ID <- NULL }
      colnames(omnibus)[colnames(omnibus) == "FDR"] <- "adj.P.Val"
      dataSet$comp.res.omnibus <- omnibus
      if (identical(dataSet$comp.type, "default")) {
        dataSet$comp.res <- omnibus
        dataSet$filename <- paste0("sig_proteins_multigroup_ANOVA_", method.tag)
        return(dataSet)
      }
    }
  }
  dataSet$comp.res <- result.list[[1]]
  dataSet
}

.perform_limma_edger <- function(dataSet, robustTrend = FALSE) {
  ## ------------------------------------------------------------------ ##
  ## 1 - Input checks & dependencies                                    ##
  ## ------------------------------------------------------------------ ##
  require(limma)

  if (is.null(dataSet$design) || is.null(dataSet$contrast.matrix)) {
    AddErrMsg("design and/or contrast.matrix missing in dataSet. Run prepareEdgeRContrast() first.");
    return(0);
  }

  design           <- dataSet$design
  contrast.matrix  <- dataSet$contrast.matrix
  contrast.names   <- colnames(contrast.matrix)

  paramSet <- readSet(paramSet, "paramSet")
  msgSet   <- readSet(msgSet,   "msgSet")

  data.norm <- if (length(dataSet$rmidx) > 0) {
    dataSet$data.norm[, -dataSet$rmidx, drop = FALSE]
  } else {
    dataSet$data.norm
  }

  if (dataSet$de.method == "limma") {
    ## experiment hook (benchmarks only): PA_ARRAY_WEIGHTS=1 estimates
    ## per-sample quality weights (limma::arrayWeights) before the fit.
    aw <- NULL
    if (nzchar(Sys.getenv("PA_ARRAY_WEIGHTS"))) {
      aw <- tryCatch(limma::arrayWeights(data.norm, design), error = function(e) NULL)
    }
    fit <- tryCatch({
      if (is.null(dataSet$block)) {
        lmFit(data.norm, design, weights = aw)
      } else {
        corfit <- duplicateCorrelation(data.norm, design, block = dataSet$block)
        lmFit(data.norm, design, block = dataSet$block, correlation = corfit$consensus,
              weights = aw)
      }
    }, error = function(e) {
      msgSet$current.msg <- paste("Linear model fitting failed:", e$message)
      saveSet(msgSet, "msgSet")
      return(NULL)
    })
    if (is.null(fit)) return(0)

    if (!is.fullrank(design)) {
      msgSet$current.msg <- "This metadata combination is not full rank! Please use other combination."
      saveSet(msgSet, "msgSet")
      return(0)
    }

    df.residual <- fit$df.residual
    if (all(df.residual == 0)) {
      msgSet$current.msg <- "All residuals equal 0. There is not enough replicates in each group (no residual degrees of freedom)!"
      saveSet(msgSet, "msgSet")
      return(0)
    }

    fit2 <- tryCatch({
      f2 <- contrasts.fit(fit, contrast.matrix)
      eBayes(f2, trend = robustTrend, robust = robustTrend)
    }, error = function(e) {
      msgSet$current.msg <- paste("Contrast fitting failed:", e$message)
      saveSet(msgSet, "msgSet")
      return(NULL)
    })
    if (is.null(fit2)) return(0)
    # A fold-change threshold (option ProteoAnalystR.lfc.threshold, log2) is TESTED with treat (H0: |log2FC| <= lfc), so the FDR
    # holds for it, rather than filtered after the test (McCarthy & Smyth 2009). The omnibus F-test keeps the eBayes fit.
    lfc <- as.numeric(getOption("ProteoAnalystR.lfc.threshold", 0))
    fit.c <- if (isTRUE(lfc > 0)) treat(contrasts.fit(fit, contrast.matrix), lfc = lfc, trend = robustTrend, robust = robustTrend) else fit2

    result.list <- list()
    for (nm in colnames(contrast.matrix)) {
      tbl <- if (isTRUE(lfc > 0)) topTable(fit.c, coef = nm, number = Inf, adjust.method = "fdr", sort.by = "P")
             else topTable(fit.c, coef = nm, number = Inf, adjust.method = "fdr")
      if (!is.null(tbl$ID)) { rownames(tbl) <- tbl$ID; tbl$ID <- NULL; }
      colnames(tbl)[colnames(tbl) == "FDR"] <- "adj.P.Val"
      result.list[[nm]] <- tbl
    }

    dataSet$comp.res.list <- result.list
    dataSet <- .ov_attach_limma_omnibus(dataSet, fit2, result.list, contrast.matrix, "limma")

  } else if (dataSet$de.method == "edger") {

    # Data prep (lightweight -- always in Master)
    set.seed(1)
    cnt.mat <- .get.annotated.data()
    if (length(dataSet$rmidx) > 0)
      cnt.mat <- cnt.mat[, -dataSet$rmidx, drop = FALSE]

    grp.fac <- factor(dataSet$cls)

    if (is.null(attr(design, "assign")))
      edger.design <- model.matrix(~ 0 + grp.fac)
    else
      edger.design <- design

    if (!is.null(dataSet$block)) {
      # Append the blocking factor to the design that is ALREADY column-aligned with
      # contrast.matrix, rather than rebuilding an intercept design from scratch. The old
      # ~ grp.fac + blk.fac rebuild produced 1 + (g-1) + (b-1) columns while contrast.matrix
      # (built by prepareEdgeRContrast over ~ 0 + cls_syn) has g rows, so for any real blocking
      # factor glmLRT was handed a contrast whose length did not match ncol(design) and stopped.
      # A blocked proteomics run could therefore never complete in edgeR.
      blk.fac <- factor(dataSet$block)
      if (nlevels(blk.fac) > 1) {
        blk.mm <- stats::model.matrix(~ blk.fac)[, -1, drop = FALSE]   # drop intercept => b-1 cols
        edger.design <- cbind(edger.design, blk.mm)
        # The block coefficients are nuisance: they belong in the FIT but carry zero weight in
        # every group contrast, so pad rather than rebuild. Keeps the leading columns -- and hence
        # every existing contrast row -- exactly as the unblocked path leaves them.
        pad <- matrix(0, nrow = ncol(blk.mm), ncol = ncol(contrast.matrix),
                      dimnames = list(colnames(blk.mm), colnames(contrast.matrix)))
        contrast.matrix <- rbind(contrast.matrix, pad)
      }
    }

    # edgeR pipeline -- isolate in subprocess
    result.list <- tryCatch({
      .res. <- rsclient_isolated_exec(
        func_body = function(input_data) {
          require(edgeR)
          cnt.mat <- input_data$cnt.mat
          grp.fac <- input_data$grp.fac
          design <- input_data$design
          contrast.matrix <- input_data$contrast.matrix
          contrast.names <- input_data$contrast.names

          y <- edgeR::DGEList(counts = cnt.mat, group = grp.fac)
          y <- edgeR::calcNormFactors(y)
          y <- edgeR::estimateGLMCommonDisp(y, design, verbose = FALSE)
          y <- edgeR::estimateGLMTrendedDisp(y, design)
          y <- edgeR::estimateGLMTagwiseDisp(y, design)
          fit <- edgeR::glmFit(y, design)

          res <- vector("list", length(contrast.names))
          names(res) <- contrast.names
          for (nm in contrast.names) {
            lrt <- edgeR::glmLRT(fit, contrast = contrast.matrix[, nm])
            tbl <- edgeR::topTags(lrt, n = Inf)$table
            colnames(tbl)[colnames(tbl) == "FDR"]    <- "adj.P.Val"
            colnames(tbl)[colnames(tbl) == "PValue"] <- "P.Value"
            if ("P.Value" %in% colnames(tbl)) tbl <- tbl[order(tbl$P.Value), ]
            res[[nm]] <- tbl
          }
          # Multi-group overall test: joint LRT over all pairwise contrasts
          # (any group differs). Reduce to a full-rank contrast subset first so
          # edgeR doesn't choke on the rank-deficient pairwise matrix.
          omni <- NULL
          if (ncol(contrast.matrix) > 1) {
            qrc <- qr(contrast.matrix)
            ind <- qrc$pivot[seq_len(qrc$rank)]
            lrt.o <- edgeR::glmLRT(fit, contrast = contrast.matrix[, ind, drop = FALSE])
            omni  <- edgeR::topTags(lrt.o, n = Inf)$table
            colnames(omni)[colnames(omni) == "FDR"]    <- "adj.P.Val"
            colnames(omni)[colnames(omni) == "PValue"] <- "P.Value"
          }
          list(contrasts = res, omnibus = omni)
        },
        input_data = list(
          cnt.mat = cnt.mat, grp.fac = grp.fac, design = edger.design,
          contrast.matrix = contrast.matrix, contrast.names = contrast.names
        ),
        packages = c("edgeR", "qs2"),
        timeout = 300,
        output_type = "qs"
      )
      if (is.list(.res.) && isFALSE(.res.$success)) stop(.res.$message)
      .res.
    }, error = function(e) {
      msgSet$current.msg <- paste("EdgeR analysis failed:", e$message)
      saveSet(msgSet, "msgSet")
      return(NULL)
    })
    if (is.null(result.list)) return(0)

    edger.omni  <- result.list$omnibus
    result.list <- result.list$contrasts
    dataSet$comp.res.list  <- result.list
    dataSet$comp.res.omnibus <- NULL
    if (!is.null(edger.omni) && length(result.list) > 1) {
      dataSet$comp.res.omnibus <- edger.omni
      if (identical(dataSet$comp.type, "default")) {
        dataSet$comp.res <- edger.omni
        dataSet$filename <- "sig_proteins_multigroup_ANOVA_edger"
      } else {
        dataSet$comp.res <- result.list[[1]]
      }
    } else {
      dataSet$comp.res <- result.list[[1]]
    }

  }

  return(dataSet);

}

# MSstats statistical engine: per-protein linear models via
# MSstats::groupComparison on the dataProcess output saved by the
# "MSstats TMP + MBimpute" summarization route. Only valid when that
# summarization ran (it produces msstats_proc.qs); other summarization
# methods have no dataProcess object to model.
.perform_msstats_de <- function(dataSet) {
  msgSet   <- readSet(msgSet, "msgSet")
  paramSet <- readSet(paramSet, "paramSet")

  if (!identical(paramSet$summ.method, "msstats") || !file.exists("msstats_proc.qs")) {
    msgSet$current.msg <- paste0(
      "The MSstats statistical engine requires the 'MSstats TMP + MBimpute' ",
      "summarization method: rerun peptide summarization with that option first.")
    saveSet(msgSet, "msgSet")
    return(0)
  }
  if (!requireNamespace("MSstats", quietly = TRUE)) {
    msgSet$current.msg <- "MSstats package is not installed."
    saveSet(msgSet, "msgSet")
    return(0)
  }

  proc <- tryCatch(ov_qs_read("msstats_proc.qs"), error = function(e) NULL)
  if (is.null(proc) || is.null(proc$ProteinLevelData)) {
    msgSet$current.msg <- "Saved MSstats dataProcess object could not be read; rerun summarization."
    saveSet(msgSet, "msgSet")
    return(0)
  }

  # limma-style contrast matrix (rows = design levels, cols = contrasts) ->
  # MSstats comparison matrix (rows = contrasts, cols = GROUP levels).
  cm  <- dataSet$contrast.matrix
  grp <- levels(factor(proc$ProteinLevelData$GROUP))
  M   <- t(cm)
  idx <- match(colnames(M), grp)
  if (any(is.na(idx))) idx <- match(make.names(colnames(M)), make.names(grp))
  if (any(is.na(idx))) {
    msgSet$current.msg <- paste0(
      "MSstats engine: contrast groups (", paste(colnames(M), collapse = ", "),
      ") do not match the summarized conditions (", paste(grp, collapse = ", "), ").")
    saveSet(msgSet, "msgSet")
    return(0)
  }
  M2 <- matrix(0, nrow = nrow(M), ncol = length(grp),
               dimnames = list(rownames(M), grp))
  M2[, idx] <- M

  res <- tryCatch(
    MSstats::groupComparison(contrast.matrix = M2, data = proc,
                             use_log_file = FALSE)$ComparisonResult,
    error = function(e) { msgSet$current.msg <<- paste("MSstats groupComparison failed:", e$message); NULL })
  if (is.null(res) || nrow(res) == 0) {
    saveSet(msgSet, "msgSet")
    return(0)
  }

  # clean protein IDs the same way as the summarized matrix rownames
  clean_acc <- function(x) {
    first <- trimws(strsplit(as.character(x), ";")[[1]][1])
    if (grepl("\\|", first)) {
      parts <- strsplit(first, "\\|")[[1]]
      if (length(parts) >= 2 && nzchar(parts[2])) return(parts[2])
    }
    sub("-\\d+$", "", sub("_.*", "", first))
  }

  result.list <- list()
  n.issue <- 0
  for (lbl in unique(as.character(res$Label))) {
    r <- res[res$Label == lbl, , drop = FALSE]
    tbl <- data.frame(
      logFC     = r$log2FC,
      AveExpr   = NA_real_,
      t         = r$Tvalue,
      P.Value   = r$pvalue,
      adj.P.Val = r$adj.pvalue,
      row.names = make.unique(vapply(as.character(r$Protein), clean_acc, character(1))),
      stringsAsFactors = FALSE
    )
    # MSstats flags proteins observed in only one condition (issue =
    # oneConditionMissing / completeMissing) and reports them with infinite
    # log2FC and p = 0 "by design". Treat them as exploratory, not as tested
    # hypotheses: keep the fold change, blank the p-values.
    if ("issue" %in% colnames(r)) {
      flagged <- !is.na(r$issue) & nzchar(as.character(r$issue))
      n.issue <- n.issue + sum(flagged)
      tbl$P.Value[flagged]   <- NA_real_
      tbl$adj.P.Val[flagged] <- NA_real_
    }
    tbl <- tbl[order(tbl$P.Value), , drop = FALSE]
    result.list[[lbl]] <- tbl
  }

  dataSet$comp.res.list <- result.list
  dataSet$comp.res <- result.list[[1]]
  dataSet$de.method.requested <- "msstats"
  dataSet$de.method.effective <- "msstats"
  msgSet$current.msg <- paste0(
    "MSstats groupComparison completed for ", length(result.list), " contrast(s), ",
    nrow(result.list[[1]]), " proteins (per-protein linear models on the MBimpute-",
    "summarized data). ", n.issue, " protein-contrast result(s) observed in only one ",
    "condition are reported with fold change but no p-value (exploratory). ",
    "Benchmark note: on controlled-mixture ground truth, limma on the same ",
    "summarized data showed stronger error control; choose this engine when exact ",
    "MSstats comparability is required.")
  saveSet(msgSet, "msgSet")
  dataSet
}

# msqrob2 (Sticker/Clement, Bioconductor): robust ridge regression for
# protein-level differential expression. Fits a robust M-estimator per protein
# on the normalized (log) abundance matrix and moderates the residual variance
# via empirical Bayes, giving calibrated error control without imputation. On
# our LFQbench DIA benchmark protein-mode msqrob2 was the strongest protein-level
# engine tested (beating the limma default on sensitivity, specificity and
# empirical FDR); on DDA/Skyline it is the more conservative choice. Protein-mode
# only (the peptide-level ridge model is intentionally not exposed here). Mirrors
# the benchmarked pa_msqrob2_results(mode="protein") configuration.
.perform_msqrob2_de <- function(dataSet) {
  msgSet   <- readSet(msgSet, "msgSet")
  paramSet <- readSet(paramSet, "paramSet")

  for (p in c("msqrob2", "QFeatures", "SummarizedExperiment")) {
    if (!requireNamespace(p, quietly = TRUE)) {
      msgSet$current.msg <- paste0("The msqrob2 engine requires the '", p,
        "' package. Install with: BiocManager::install('", p, "')")
      saveSet(msgSet, "msgSet")
      return(0)
    }
  }
  if (is.null(dataSet$design) || is.null(dataSet$contrast.matrix)) {
    AddErrMsg("design and/or contrast.matrix missing in dataSet. Run prepareContrast() first.")
    return(0)
  }

  # Align the abundance matrix and the group factor to the samples actually used
  # in the design (drop rmidx-excluded columns), matching the limma/DEqMS paths.
  mat <- if (length(dataSet$rmidx) > 0) {
    as.matrix(dataSet$data.norm[, -dataSet$rmidx, drop = FALSE])
  } else {
    as.matrix(dataSet$data.norm)
  }
  mat[!is.finite(mat)] <- NA
  cond <- factor(as.character(dataSet$cls))
  if (ncol(mat) != length(cond)) {
    msgSet$current.msg <- paste0("msqrob2 engine: abundance matrix has ", ncol(mat),
      " samples but the group factor has ", length(cond), "; cannot align.")
    saveSet(msgSet, "msgSet")
    return(0)
  }
  if (nlevels(cond) < 2) {
    msgSet$current.msg <- "msqrob2 engine: at least two groups are required."
    saveSet(msgSet, "msgSet")
    return(0)
  }
  samples <- colnames(mat)
  if (is.null(samples)) samples <- paste0("S", seq_len(ncol(mat)))

  se <- SummarizedExperiment::SummarizedExperiment(assays = list(intensity = mat))
  pe <- QFeatures::QFeatures(list(protein = se))
  # msqrob() reads the model variables from the QFeatures-level colData, not the
  # assay's, so set condition there (matches the benchmarked runner).
  SummarizedExperiment::colData(pe)$condition <- cond
  SummarizedExperiment::colData(pe)$sample <- samples

  pe <- tryCatch(
    msqrob2::msqrob(object = pe, i = "protein", formula = ~condition,
                    robust = TRUE, overwrite = TRUE),
    error = function(e) { msgSet$current.msg <<- paste("msqrob2 model fitting failed:", e$message); NULL })
  if (is.null(pe)) { saveSet(msgSet, "msgSet"); return(0) }

  # Discover coefficient names from the first successfully fitted model and map
  # each group level to its coefficient (msqrob2 naming varies with the fit).
  models <- SummarizedExperiment::rowData(pe[["protein"]])$msqrobModels
  coef.nms <- NULL
  for (m in models) {
    cf <- try(msqrob2::getCoef(m), silent = TRUE)
    if (!inherits(cf, "try-error") && !is.null(cf)) { coef.nms <- names(cf); break }
  }
  if (is.null(coef.nms)) {
    msgSet$current.msg <- "msqrob2 engine: no proteins could be fitted (insufficient observations)."
    saveSet(msgSet, "msgSet")
    return(0)
  }
  cond.coefs <- grep("condition", coef.nms, value = TRUE)
  lvl.coef <- vapply(levels(cond), function(lv) {
    hit <- cond.coefs[grepl(lv, cond.coefs, fixed = TRUE)]
    if (!length(hit)) hit <- cond.coefs[endsWith(cond.coefs, sub("^condition", "", lv))]
    if (length(hit) == 1) hit else NA_character_
  }, character(1))
  ref <- levels(cond)[1]   # baseline level: coefficient is 0

  # Translate each limma-style contrast column (weights over design rows) into a
  # msqrob2 linear-combination expression over the condition coefficients. The
  # reference level contributes 0, so a contrast whose numerator IS the reference
  # collapses to "0 - <coef>" (the ref-level-numerator case).
  cm  <- dataSet$contrast.matrix
  grp <- levels(cond)
  contrast.names <- colnames(cm)
  exprs <- character(0)
  for (nm in contrast.names) {
    w <- cm[, nm]
    terms <- character(0)
    ok <- TRUE
    for (g in grp) {
      wg <- if (g %in% rownames(cm)) w[[g]] else 0
      if (is.na(wg) || wg == 0) next
      if (g == ref) next                       # reference coefficient is 0
      if (is.na(lvl.coef[[g]])) { ok <- FALSE; break }
      terms <- c(terms, sprintf("%+g*%s", wg, lvl.coef[[g]]))
    }
    if (!ok || !length(terms)) next
    exprs[nm] <- paste0(paste(terms, collapse = " "), " = 0")
  }
  if (!length(exprs)) {
    msgSet$current.msg <- "msqrob2 engine: no contrast could be resolved to condition coefficients."
    saveSet(msgSet, "msgSet")
    return(0)
  }

  L  <- msqrob2::makeContrast(unname(exprs), parameterNames = cond.coefs)
  pe <- tryCatch(
    msqrob2::hypothesisTest(object = pe, i = "protein", contrast = L, overwrite = TRUE),
    error = function(e) { msgSet$current.msg <<- paste("msqrob2 hypothesisTest failed:", e$message); NULL })
  if (is.null(pe)) { saveSet(msgSet, "msgSet"); return(0) }

  rd <- SummarizedExperiment::rowData(pe[["protein"]])
  result.list <- list()
  for (k in seq_along(exprs)) {
    lbl <- names(exprs)[k]
    res <- rd[[colnames(L)[k]]]
    keep <- !is.na(res$pval)
    tbl <- data.frame(
      logFC     = res$logFC[keep],
      AveExpr   = NA_real_,
      t         = if (!is.null(res$t)) res$t[keep] else NA_real_,
      P.Value   = res$pval[keep],
      adj.P.Val = res$adjPval[keep],
      row.names = rownames(rd)[keep],
      stringsAsFactors = FALSE)
    tbl <- tbl[order(tbl$P.Value), , drop = FALSE]
    result.list[[lbl]] <- tbl
  }

  dataSet$comp.res.list <- result.list
  dataSet$comp.res <- result.list[[1]]
  dataSet$de.method.requested <- "msqrob2"
  dataSet$de.method.effective <- "msqrob2"
  message("[msqrob2] DE complete: ", length(result.list), " contrast(s); comp.res=",
          paste(dim(dataSet$comp.res), collapse="x"), " cols=",
          paste(colnames(dataSet$comp.res), collapse=","))
  msgSet$current.msg <- paste0(
    "msqrob2 robust ridge regression completed for ", length(result.list),
    " contrast(s), ", nrow(result.list[[1]]), " proteins tested (imputation-free, ",
    "empirical-Bayes moderated). Benchmark note: on controlled-mixture DIA ground ",
    "truth msqrob2 was the strongest protein-level engine tested; on DDA it is the ",
    "more conservative choice, so compare against the limma default.")
  saveSet(msgSet, "msgSet")
  dataSet
}

.perform_deqms <- function(dataSet, robustTrend = FALSE) {
  ## ------------------------------------------------------------------ ##
  ## DEqMS: proteomics-aware differential expression using PSM counts   ##
  ## ------------------------------------------------------------------ ##
  require(limma)

  if (!requireNamespace("DEqMS", quietly = TRUE)) {
    AddErrMsg("DEqMS requires the 'DEqMS' package. Install with: BiocManager::install('DEqMS')");
    return(0);
  }

  if (is.null(dataSet$design) || is.null(dataSet$contrast.matrix)) {
    AddErrMsg("design and/or contrast.matrix missing in dataSet. Run prepareContrast() first.");
    return(0);
  }

  design          <- dataSet$design
  contrast.matrix <- dataSet$contrast.matrix
  contrast.names  <- colnames(contrast.matrix)

  paramSet <- readSet(paramSet, "paramSet")
  msgSet   <- readSet(msgSet,   "msgSet")

  # Advisory for DIA inputs: DEqMS is fully supported for DIA and uses the
  # per-protein precursor/peptide count for its variance model. On both of our
  # DIA spike-in benchmarks (LFQbench HYE124 and the DEqMS UPS1 spike-in) it was
  # more anti-conservative (higher empirical FDR) than limma and msqrob2, so
  # msqrob2 is the DIA default; see REPORT_de_method_experiments.md.
  fmt <- tolower(paste0(paramSet$data.format, ""))
  if (grepl("spectronaut|diann", fmt)) {
    msgSet$current.msg <- c(msgSet$current.msg,
      paste0("Note: this dataset comes from a DIA workflow (", paramSet$data.format,
             "). DEqMS is fully supported for DIA; on our two DIA spike-in benchmarks ",
             "it was more anti-conservative (higher empirical FDR) than limma and ",
             "msqrob2, so msqrob2 is the DIA default. Any method can be selected."))
    saveSet(msgSet, "msgSet")
  }

  # Keep the requested method distinct from the method actually used.  DEqMS
  # can legitimately fall back to the already-computed limma/eBayes fit when
  # usable count information is absent or spectraCounteBayes fails; downstream
  # reports must disclose that fallback rather than continuing to label the run
  # simply as "deqms".
  dataSet$de.method.requested <- "deqms"
  dataSet$de.method.effective <- "pending"
  dataSet$de.fallback.reason <- NA_character_
  dataSet$deqms.count.source <- NA_character_

  data.norm <- if (length(dataSet$rmidx) > 0) {
    dataSet$data.norm[, -dataSet$rmidx, drop = FALSE]
  } else {
    dataSet$data.norm
  }

  ## ------------------------------------------------------------------ ##
  ## 1 - Standard limma workflow                                        ##
  ## ------------------------------------------------------------------ ##
  fit <- tryCatch({
    if (is.null(dataSet$block)) {
      lmFit(data.norm, design)
    } else {
      corfit <- duplicateCorrelation(data.norm, design, block = dataSet$block)
      lmFit(data.norm, design, block = dataSet$block, correlation = corfit$consensus)
    }
  }, error = function(e) {
    msgSet$current.msg <- paste("DEqMS: Linear model fitting failed:", e$message)
    saveSet(msgSet, "msgSet")
    return(NULL)
  })
  if (is.null(fit)) return(0)

  if (!is.fullrank(design)) {
    msgSet$current.msg <- "This metadata combination is not full rank! Please use other combination."
    saveSet(msgSet, "msgSet")
    return(0)
  }

  df.residual <- fit$df.residual
  if (all(df.residual == 0)) {
    msgSet$current.msg <- "All residuals equal 0. There is not enough replicates in each group (no residual degrees of freedom)!"
    saveSet(msgSet, "msgSet")
    return(0)
  }

  fit2 <- tryCatch({
    f2 <- contrasts.fit(fit, contrast.matrix)
    eBayes(f2, trend = robustTrend, robust = robustTrend)
  }, error = function(e) {
    msgSet$current.msg <- paste("DEqMS: Contrast fitting failed:", e$message)
    saveSet(msgSet, "msgSet")
    return(NULL)
  })
  if (is.null(fit2)) return(0)

  ## ------------------------------------------------------------------ ##
  ## 2 - Extract PSM/peptide/spectra count information                  ##
  ## ------------------------------------------------------------------ ##
  # Try to find PSM count column from original data or annotations
  psm.count <- NULL
  count.col.name <- NULL

  # Check if pepcount was saved during data loading (from MaxQuant, DIA-NN, etc.)
  # First try to load from file if not in memory
  if (is.null(dataSet$pepcount) && file.exists("pepcount.qs")) {
    #msg("[DEqMS] Loading pepcount from pepcount.qs file")
    dataSet$pepcount <- ov_qs_read("pepcount.qs")
    #msg("[DEqMS] DEBUG: Loaded pepcount length=", length(dataSet$pepcount))
    #msg("[DEqMS] DEBUG: Loaded pepcount range: ", min(dataSet$pepcount, na.rm=TRUE), " - ", max(dataSet$pepcount, na.rm=TRUE))
  }

  if (!is.null(dataSet$pepcount)) {
    #msg("[DEqMS] Aligning pepcount with fit2 rownames")
    #msg("[DEqMS] DEBUG: fit2 rownames (first 10): ", paste(head(rownames(fit2), 10), collapse=", "))
    #msg("[DEqMS] DEBUG: pepcount names (first 10): ", paste(head(names(dataSet$pepcount), 10), collapse=", "))
    psm.count <- dataSet$pepcount[rownames(fit2)]
    na_before <- sum(is.na(psm.count))
    #msg("[DEqMS] DEBUG: Aligned psm.count length=", length(psm.count))
    #msg("[DEqMS] DEBUG: NAs in aligned psm.count: ", na_before)

    # If the data were re-annotated (e.g., UniProt -> Entrez), try to remap
    # pepcount to the annotated IDs so DEqMS sees the correct PSM counts.
    if (na_before > 0 && file.exists("annotation.qs")) {
      anot.id <- ov_qs_read("annotation.qs")
      if (!is.null(names(anot.id))) {
        lvl.opt <- if (!is.null(dataSet$lvl.opt)) dataSet$lvl.opt else if (!is.null(paramSet$lvl.opt)) paramSet$lvl.opt else "sum"
        lvl.opt <- tolower(lvl.opt)
        agg.fun <- switch(lvl.opt,
                          mean = function(x) mean(x, na.rm = TRUE),
                          median = function(x) stats::median(x, na.rm = TRUE),
                          max = function(x) max(x, na.rm = TRUE),
                          sum = function(x) sum(x, na.rm = TRUE),
                          function(x) sum(x, na.rm = TRUE))

        pep.df <- data.frame(
          orig = names(dataSet$pepcount),
          mapped = anot.id[names(dataSet$pepcount)],
          count = as.numeric(dataSet$pepcount),
          stringsAsFactors = FALSE
        )
        pep.df <- pep.df[!is.na(pep.df$mapped), , drop = FALSE]

        if (nrow(pep.df) > 0) {
          remapped <- tapply(pep.df$count, pep.df$mapped, agg.fun)
          remapped <- remapped[rownames(fit2)]
          na_after <- sum(is.na(remapped))
          #msg("[DEqMS] DEBUG: Remapped pepcount via annotation (lvl.opt=", lvl.opt,
          #        "); NAs after remap: ", na_after)
          if (na_after < na_before) {
            psm.count <- remapped
            count.col.name <- paste0("pepcount (", lvl.opt, " via annotation)")
            #msg("[DEqMS] Using pepcount remapped to annotated IDs")
          }
        }
      }
    }

    if (is.null(count.col.name)) {
      count.col.name <- "pepcount (from reader)"
      #msg("[DEqMS] Using pepcount from data reader")
    }
  }

  # Check various possible column names for PSM/peptide counts
  count.col.candidates <- c("PSM.count", "PSMs", "Peptides", "Unique.Peptides",
                            "PeptideCount", "SpectrumCount", "MS.MS.Count",
                            "count", "psm_count", "peptide_count")

  # Try to get from data annotations first
  if (is.null(psm.count)) {
    data.annotated <- tryCatch({
      readDataQs("data.annotated.qs", paramSet$anal.type, dataSet$name)
    }, error = function(e) NULL)

    if (!is.null(data.annotated)) {
      # Check if there's a count attribute
      if (!is.null(attr(data.annotated, "psm.count"))) {
        psm.count <- attr(data.annotated, "psm.count")[rownames(fit2)]
        count.col.name <- "PSM.count"
      } else {
        # Try to find count column in annotations
        for (col.name in count.col.candidates) {
          if (col.name %in% colnames(data.annotated)) {
            psm.count <- data.annotated[[col.name]][rownames(fit2)]
            count.col.name <- col.name
            break
          }
        }
      }
    }
  }

  # If not found in annotations, try original data structure
  if (is.null(psm.count) && !is.null(dataSet$data_orig_full)) {
    for (col.name in count.col.candidates) {
      if (col.name %in% colnames(dataSet$data_orig_full)) {
        psm.count <- dataSet$data_orig_full[[col.name]][rownames(fit2)]
        count.col.name <- col.name
        break
      }
    }
  }

  # Do not substitute the number of non-missing samples for a peptide/PSM
  # count.  Detection count is not the quantity modeled by DEqMS and can encode
  # missingness rather than measurement precision.  Missing genuine counts are
  # therefore handled by the explicit limma fallback below.
  if (is.null(psm.count)) {
    psm.count <- rep(NA_real_, nrow(fit2))
    names(psm.count) <- rownames(fit2)
    count.col.name <- "unavailable"
  }

  # Ensure the count vector matches the fitted rows and evaluate sufficiency on
  # the observed positive counts before filling isolated missing entries.
  psm.count <- suppressWarnings(as.numeric(psm.count))
  names(psm.count) <- rownames(fit2)
  usable.count <- is.finite(psm.count) & psm.count > 0

  #msg("[DEqMS] Using ", count.col.name, " for variance modeling (range: ",
  #        min(psm.count), " - ", max(psm.count), ")")

  # Check if PSM counts have sufficient variation for DEqMS
  observed.count <- psm.count[usable.count]
  count.range <- if (length(observed.count)) diff(range(observed.count)) else 0
  count.unique <- length(unique(observed.count))

  if (sum(usable.count) < 3 || count.range == 0 || count.unique < 3) {
    msg <- paste0("[DEqMS] WARNING: Usable PSM/peptide counts are absent or insufficient ",
                  "(source=", count.col.name, ", finite positive=", sum(usable.count),
                  ", range=", signif(count.range, 5), ", unique=", count.unique,
                  "). Falling back to standard limma.")
    #msg(msg)
    msgSet$current.msg <- c(msgSet$current.msg, msg)
    saveSet(msgSet, "msgSet")

    # Fall back to standard limma results (already computed in fit2)
    result.list <- list()
    contrast.names <- colnames(contrast.matrix)

    for (i in seq_along(contrast.names)) {
      nm <- contrast.names[i]
      tbl <- topTable(fit2, coef = i, number = Inf, adjust.method = "BH", sort.by = "none")
      if (!is.null(tbl$ID)) { rownames(tbl) <- tbl$ID; tbl$ID <- NULL; }

      # Ensure all required columns are present and properly formatted
      if ("P.Value" %in% colnames(tbl)) {
        tbl$P.Value <- as.numeric(as.character(tbl$P.Value))
      }
      if ("adj.P.Val" %in% colnames(tbl)) {
        tbl$adj.P.Val <- as.numeric(as.character(tbl$adj.P.Val))
      }
      if ("logFC" %in% colnames(tbl)) {
        tbl$logFC <- as.numeric(as.character(tbl$logFC))
      }

      # Keep row order/names synchronized with the model matrix
      rownames(tbl) <- rownames(fit2)
      result.list[[nm]] <- tbl
    }

    dataSet$comp.res.list <- result.list
    dataSet$comp.res <- result.list[[1]]
    dataSet$de.method.effective <- "limma"
    dataSet$de.fallback.reason <- msg
    dataSet$deqms.count.source <- count.col.name
    return(dataSet)
  }

  # DEqMS requires one positive count per fitted feature.  Once the genuine
  # vector has passed the sufficiency check, replace any isolated missing or
  # non-positive entries with one, matching DEqMS's minimum-count convention.
  psm.count[!usable.count] <- 1

  ## ------------------------------------------------------------------ ##
  ## 3 - Apply DEqMS variance adjustment                                ##
  ## ------------------------------------------------------------------ ##
  fit2$count <- psm.count

  # spectraCounteBayes is the only DEqMS call -- isolate in subprocess
  fit2 <- tryCatch({
    .res. <- rsclient_isolated_exec(
      func_body = function(input_data) {
        require(DEqMS)
        DEqMS::spectraCounteBayes(input_data$fit2)
      },
      input_data = list(fit2 = fit2),
      packages = c("DEqMS", "limma", "qs2"),
      timeout = 120,
      output_type = "qs"
    )
    if (is.list(.res.) && isFALSE(.res.$success)) stop(.res.$message)
    .res.
  }, error = function(e) {
    msg <- paste0("[DEqMS] spectraCounteBayes failed: ", e$message,
                  ". This often happens when PSM counts lack sufficient variation. Falling back to standard limma.")
    #msg(msg)
    msgSet$current.msg <- c(msgSet$current.msg, msg)
    saveSet(msgSet, "msgSet")
    return(NULL)
  })

  # If DEqMS failed, fall back to limma
  if (is.null(fit2)) {
    # Re-run standard eBayes (fit2 was overwritten above)
    fit2 <- contrasts.fit(fit, contrast.matrix)
    fit2 <- eBayes(fit2, trend = robustTrend, robust = robustTrend)

    result.list <- list()
    contrast.names <- colnames(contrast.matrix)

    for (i in seq_along(contrast.names)) {
      nm <- contrast.names[i]
      tbl <- topTable(fit2, coef = i, number = Inf, adjust.method = "BH", sort.by = "none")
      if (!is.null(tbl$ID)) { rownames(tbl) <- tbl$ID; tbl$ID <- NULL; }

      if ("P.Value" %in% colnames(tbl)) {
        tbl$P.Value <- as.numeric(as.character(tbl$P.Value))
      }
      if ("adj.P.Val" %in% colnames(tbl)) {
        tbl$adj.P.Val <- as.numeric(as.character(tbl$adj.P.Val))
      }
      if ("logFC" %in% colnames(tbl)) {
        tbl$logFC <- as.numeric(as.character(tbl$logFC))
      }

      result.list[[nm]] <- tbl
    }

    dataSet$comp.res.list <- result.list
    dataSet <- .ov_attach_limma_omnibus(dataSet, fit2, result.list, contrast.matrix, "deqms")
    dataSet$de.method.effective <- "limma"
    dataSet$de.fallback.reason <- msg
    dataSet$deqms.count.source <- count.col.name
    return(dataSet)
  }

  ## ------------------------------------------------------------------ ##
  ## 4 - Extract adjusted results                                       ##
  ## ------------------------------------------------------------------ ##
  result.list <- list()
  contrast.names <- colnames(contrast.matrix)

  for (i in seq_along(contrast.names)) {
    nm <- contrast.names[i]

    # 1. Get the standard Limma table first (for structure, logFC, AveExpr, etc.)
    tbl <- topTable(fit2, coef = i, number = Inf, adjust.method = "BH", sort.by = "none")
    if (!is.null(tbl$ID)) { rownames(tbl) <- tbl$ID; tbl$ID <- NULL; }

    # 2. CRITICAL FIX: Overwrite t, P.Value and adj.P.Val with DEqMS adjusted values
    # DEqMS stores results in $sca.t and $sca.p matrices
    if (!is.null(fit2$sca.t) && !is.null(fit2$sca.p)) {
        # Extract specific column for this contrast
        # Note: sca.t/p are matrices aligned with the contrasts
        tbl$t <- fit2$sca.t[, i] 
        tbl$P.Value <- fit2$sca.p[, i]
        
        # Recalculate FDR based on the new P-values
        tbl$adj.P.Val <- p.adjust(tbl$P.Value, method = "BH")
    }

    # Ensure all required columns are present and properly formatted
    required_cols <- c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")

    # Check for missing required columns
    missing_cols <- setdiff(required_cols, colnames(tbl))
    if (length(missing_cols) > 0) {
      #msg("[DEqMS] Warning: Missing columns: ", paste(missing_cols, collapse = ", "))
    }

    # Ensure numeric types
    if ("P.Value" %in% colnames(tbl)) {
      tbl$P.Value <- as.numeric(as.character(tbl$P.Value))
    }
    if ("adj.P.Val" %in% colnames(tbl)) {
      tbl$adj.P.Val <- as.numeric(as.character(tbl$adj.P.Val))
    }
    if ("logFC" %in% colnames(tbl)) {
      tbl$logFC <- as.numeric(as.character(tbl$logFC))
    }

    # Add count information to results
    tbl[[count.col.name]] <- psm.count[rownames(tbl)]

    # Keep row order/names synchronized with the model matrix
    rownames(tbl) <- rownames(fit2)

    # Order tbl by P.Value (This will now sort by the DEqMS P-value)
    if ("P.Value" %in% colnames(tbl)) {
      tbl <- tbl[order(tbl$P.Value), ]
    }
    
    result.list[[nm]] <- tbl
  }

  dataSet$comp.res.list <- result.list
  dataSet <- .ov_attach_limma_omnibus(dataSet, fit2, result.list, contrast.matrix, "deqms")
  dataSet$de.method.effective <- "deqms"
  dataSet$de.fallback.reason <- NA_character_
  dataSet$deqms.count.source <- count.col.name
  print(head(dataSet$comp.res));

  msgSet$current.msg <- c(msgSet$current.msg,
                          paste0("[DEqMS] Variance adjusted using ", count.col.name,
                                 ". Mean-variance trend fitted successfully."))
  saveSet(msgSet, "msgSet")

  return(dataSet)
}

.perform_williams_trend <- function(dataSet,
                                    robustTrend = FALSE,
                                    verbose     = TRUE)
{

  expr <- if (length(dataSet$rmidx) > 0)
    dataSet$data.norm[, -dataSet$rmidx, drop = FALSE] else
      dataSet$data.norm

  # dataSet$cls is stored ALREADY without the rmidx samples (SetSelectedMetaInfo / SetCovariateVars /
  # SanityCheckMeta), so it pairs with expr as it is; removing rmidx again shifted every later
  # sample onto its neighbour's dose and left the last sample out.
  cls_vals <- dataSet$cls

  unique_cls <- unique(cls_vals)
  dose_order <- suppressWarnings(as.numeric(as.character(unique_cls)))

  if (all(!is.na(dose_order))) {
    ord_levels <- unique_cls[order(dose_order)]
  } else {
    ord_levels <- sort(unique_cls)
  }

  grp <- factor(cls_vals, levels = ord_levels, ordered = TRUE)
  grp <- droplevels(grp)

  if (nlevels(grp) < 3L) {
    AddErrMsg("Williams trend test requires at least 3 ordered doses.");
    return(0);
  }

  grp_levels <- levels(grp)
  grp_index  <- lapply(grp_levels, function(lv) which(grp == lv))
  n_per_grp  <- vapply(grp_index, length, integer(1))

  total_n  <- sum(n_per_grp)
  df_resid <- total_n - length(grp_levels)
  if (df_resid <= 0) {
    AddErrMsg("Williams trend test requires replication (df <= 0).");
    return(0);
  }

  gene_ids   <- rownames(expr)
  gene_count <- nrow(expr)

  group_means <- matrix(NA_real_, nrow = gene_count,
                        ncol = length(grp_levels),
                        dimnames = list(gene_ids, grp_levels))
  SSE <- numeric(gene_count)

  for (i in seq_along(grp_levels)) {
    idx <- grp_index[[i]]
    mat <- expr[, idx, drop = FALSE]
    gm  <- rowMeans(mat)
    group_means[, i] <- gm

    if (length(idx) > 1L) {
      centered <- sweep(mat, 1, gm, "-", check.margin = FALSE)
      SSE <- SSE + rowSums(centered^2)
    }
  }

  MSE <- SSE / df_resid

  control_mean <- group_means[, 1, drop = TRUE]
  dose_means   <- group_means[, -1, drop = FALSE]
  pair_logFC   <- sweep(dose_means, 1, control_mean, "-")
  colnames(pair_logFC) <- paste0("Dose_", grp_levels[1],
                                 ".Dose_", grp_levels[-1])

  ave_expr <- rowMeans(expr)

  combo_idx <- lapply(seq_len(length(grp_levels) - 1L),
                      function(k) seq(from = length(grp_levels) - k + 1L,
                                      to   = length(grp_levels)))
  combo_n  <- vapply(combo_idx, function(idx) sum(n_per_grp[idx]), numeric(1))

  diff_mat <- matrix(NA_real_, nrow = gene_count,
                     ncol = length(combo_idx))
  for (j in seq_along(combo_idx)) {
    idx      <- combo_idx[[j]]
    weights  <- n_per_grp[idx] / sum(n_per_grp[idx])
    submeans <- group_means[, idx, drop = FALSE]
    weighted <- sweep(submeans, 2, weights, `*`)
    diff_mat[, j] <- rowSums(weighted) - control_mean
  }

  sqrt_terms <- sqrt(1 / n_per_grp[1] + 1 / combo_n)
  denom_mat  <- outer(sqrt(MSE), sqrt_terms, `*`)
  t_mat      <- diff_mat / denom_mat

  zero_mask <- denom_mat == 0
  if (any(zero_mask, na.rm = TRUE)) {
    t_mat[zero_mask & diff_mat > 0]  <- Inf
    t_mat[zero_mask & diff_mat < 0]  <- -Inf
    t_mat[zero_mask & diff_mat == 0] <- 0
  }

  t_pos <- apply(t_mat, 1, max, na.rm = TRUE)
  t_neg <- apply(t_mat, 1, min, na.rm = TRUE)
  t_pos[is.infinite(t_pos) & t_pos < 0] <- NA_real_
  t_neg[is.infinite(t_neg) & t_neg > 0] <- NA_real_

  both_na <- is.na(t_pos) & is.na(t_neg)
  abs_pos <- abs(t_pos); abs_pos[is.na(abs_pos)] <- -Inf
  abs_neg <- abs(t_neg); abs_neg[is.na(abs_neg)] <- -Inf
  use_pos <- abs_pos >= abs_neg
  t_stat  <- ifelse(use_pos, t_pos, t_neg)
  t_stat[both_na] <- NA_real_

  P.Value   <- 2 * pt(-abs(t_stat), df = df_resid)
  adj.P.Val <- p.adjust(P.Value, "fdr")

  topFeatures <- data.frame(
    pair_logFC,
    AveExpr   = ave_expr,
    t         = t_stat,
    P.Value   = P.Value,
    adj.P.Val = adj.P.Val,
    check.names = FALSE)

  ord <- order(topFeatures$adj.P.Val, na.last = TRUE)
  topFeatures <- topFeatures[ord, , drop = FALSE]

  dataSet$comp.res <- topFeatures
  dataSet$comp.res.list <- make_comp_res_list(
    topFeatures,
    stat.cols = c("AveExpr", "t", "P.Value", "adj.P.Val"))
  dataSet$de.method <- "wtt"

  if (verbose) {
    cat("Williams trend test (BMDExpress-style):",
        nrow(topFeatures), "features processed;",
        "df =", df_resid, "\n")
  }

  return(dataSet)
}



# Stamp the primary factor and the covariate frame onto the dataset, so that every DE engine
# below fits an additive ~ primary + cov1 + cov2 + ... model. Mirrors ExpressAnalystR's
# SetCovariateVars, under a distinct name for the same shared-global-environment reason as above.
SetProteoCovariateVars <- function(dataName = "", primaryVar = "", adjVarsCsv = "") {
  dataSet <- readDataset(dataName);
  dataSet$adj.frame <- NULL; dataSet$adj.vars <- NULL; dataSet$rmidx <- NULL;
  # Covariates live IN the design, so the separate blocking machinery must be off: the caller
  # folds an assigned block into the covariate set, and leaving dataSet$block set would model
  # that same variable a second time (limma duplicateCorrelation / the edgeR blk.mm columns /
  # DESeq2's ~ block term). Express clears it here for exactly this reason.
  dataSet$block <- NULL;
  # Sample selection and covariate typing come from the shared resolver, so proteo and express
  # cannot drift apart on which samples are modelled or how a continuous covariate is treated.
  setup <- ov_covariate_setup(dataSet$meta.info, primaryVar,
                              trimws(unlist(strsplit(adjVarsCsv, ","))), dataSet$cont.inx);
  if (is.null(setup)) return(character(0));
  dataSet$cls <- setup$cls; dataSet$fst.cls <- setup$cls;
  dataSet$analysisVar <- primaryVar;
  dataSet$rmidx <- setup$rmidx;
  if (!is.null(setup$adj.frame)) {
    dataSet$adj.frame <- setup$adj.frame; dataSet$adj.vars <- setup$adj.vars;
  }
  RegisterData(dataSet, setup$levels);
  return(setup$levels);
}

# Build the differential-expression design matrix. Base is the no-intercept group
# design `model.matrix(~ 0 + cls)` with columns named by the class levels (so
# makeContrasts() in prepareContrast can reference "GroupB-GroupA"). When an additive
# covariate frame is supplied (SetProteoCovariateVars -> dataSet$adj.frame), its columns
# are folded in additively for covariate-adjusted DE. With adj.frame NULL/empty this is
# byte-identical to the historical `model.matrix(~ 0 + cls); colnames <- levels(cls)`.
ov_design_matrix <- function(cls, adj.frame = NULL) {
  cls <- factor(cls)
  design <- stats::model.matrix(~ 0 + cls)
  colnames(design) <- levels(cls)
  if (is.null(adj.frame) || !is.data.frame(adj.frame) || ncol(adj.frame) == 0) {
    return(design)                       # no covariates: exactly the old behaviour
  }
  # Fold additive covariates (numeric or factor) into the design.
  adj <- as.data.frame(adj.frame, stringsAsFactors = FALSE)
  colnames(adj) <- make.names(colnames(adj), unique = TRUE)
  cov.mm <- tryCatch(
    stats::model.matrix(
      stats::as.formula(paste("~", paste(colnames(adj), collapse = " + "))),
      data = adj, na.action = stats::na.pass),
    error = function(e) NULL)
  if (is.null(cov.mm)) return(design)
  cov.mm <- cov.mm[, colnames(cov.mm) != "(Intercept)", drop = FALSE]
  # Only append when rows stay aligned with the group design (guard against NA-dropped rows).
  if (nrow(cov.mm) == nrow(design) && ncol(cov.mm) > 0 && !anyNA(cov.mm)) {
    design <- cbind(design, cov.mm)
  }
  design
}

SetupDesignMatrix<-function(dataName="", deMethod){
  dataSet <- readDataset(dataName);
  paramSet <- readSet(paramSet, "paramSet");
  cls <- dataSet$cls;
  # Additive covariate adjustment when SetProteoCovariateVars stamped an adj.frame; identical
  # to the old ~ 0 + cls when it did not. prepareContrast consumes dataSet$design unchanged,
  # so this one line carries the adjustment into both limma and DEqMS.
  design <- ov_design_matrix(cls, dataSet$adj.frame)
  dataSet$design <- design;
  dataSet$de.method <- deMethod;
  dataSet$pval <- 0.05;
  dataSet$fc.val <- 1;

  saveSet(paramSet, "paramSet");
  return(RegisterData(dataSet));
}


# perform limma on given two groups selected 
# used by integarative analysis

#'Perform differential analysis using Limma method (meta-analysis)
#'@description Detect number of DE features in individual data set for quality checking purposes 
#'@param dataName File name of data set.
#'@param grps Selected two groups for comparison
#'@param p.lvl P-value threshold
#'@param fc.lvl Fold-change threshold
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
PerformLimmaDE<-function(dataName="", grps, p.lvl, fc.lvl=NULL){
  #save.image("limma.RDAta");
  dataSet <- readDataset(dataName);
  dataSet$pval <- p.lvl;
    dataSet$fc.lvl <- 0;

  if(length(levels(dataSet$cls))>2){ 
    grp.nms <- strsplit(grps, " vs. ")[[1]];
    sel.inx <- as.character(dataSet$cls) %in% grp.nms;
  }else{
    sel.inx <- rep(T, ncol(dataSet$data.norm));
  }
  
  group <- factor(dataSet$cls[sel.inx]); # note regenerate factor to drop levels 
  data <- dataSet$data.norm[, sel.inx];
  
  res.limma <- PerformLimma(data, group);
  res.all <- GetLimmaResTable(res.limma$fit.obj);
  
  if(!is.null(fc.lvl)){
    hit.inx <- abs(res.all$logFC)>= fc.lvl & res.all$adj.P.Val <= p.lvl
    dataSet$fc.lvl <- fc.lvl;

  }else{
    hit.inx <- res.all$adj.P.Val <= p.lvl
    dataSet$fc.lvl <- 0;

  }
  if(sum(hit.inx) == 0){
    return (c(1, 0, nrow(res.all)));
  }
  # note, hit.inx can contain NA, not T/F
  hit.inx <- which(hit.inx);
  res <- res.all[hit.inx, , drop=F];
  
  # rm .txt suffix for new names
  shortNm <- substring(dataName, 0, nchar(dataName)-4);
  fast.write(signif(res[,-1],5), file=paste("Sigfeatures_", shortNm, ".csv",sep=""));
  
  sig.count <- nrow(res);
  de.features <- rownames(res);
  non.sig.count <- nrow(data)-sig.count;
  rm(res.all);
  
  gc();
  
  # record the sig gene vec
  output <- c(1, sig.count, non.sig.count);
  return(RegisterData(dataSet, output));
}

# perfor differential analysis for array/RNA seq data
# for two groups only (used for meta-analysis)
# With a study, the study is a term of the model (group + study), for data merged from several studies.
PerformLimma<-function(data, group, study = NULL){
  #print(identical(colnames(data), group))
  #print(colnames(data))
  #print(group)

  #print("limma");
  require(limma);
  if(is.null(study) || nlevels(factor(study)) < 2){
    design <- model.matrix(~-1 + group);
  }else{
    study <- factor(study);
    levels(study) <- paste0("s", seq_len(nlevels(study)));   # a study is named as its file is (E-GEOD-1.txt): not a name makeContrasts reads
    design <- model.matrix(~-1 + group + study);
  }
  fit <- lmFit(data, design);
  
  grps.cmp <- paste("group", levels(group)[2], " - ", "group", levels(group)[1], sep="");
  myargs <- list(grps.cmp, levels = design);
  contrast.matrix <- do.call(makeContrasts, myargs);
  fit <- contrasts.fit(fit, contrast.matrix);
  fit <- eBayes(fit);
  gc();
  return (list(fit.obj=fit));
}

# get result table from eBayes fit object
GetLimmaResTable<-function(fit.obj){
  require(limma);
  resTable <- topTable(fit.obj, number=Inf, adjust.method="BH");
  if(!is.null(resTable$ID)){ # for older version
    rownames(resTable) <- resTable$ID;
    resTable$ID <- NULL;
  }
  return (resTable);
}

MultiCovariateRegression <- function(fileName,
                                     analysis.var, # metadata variable name
                                     ref = NULL, # reference class from analysis.var metadata (only if categorical)
                                     contrast = "anova",  # comparison class from analysis.var (only if categorical)
                                     blocking.factor = NULL, 
                                     robustTrend = F, 
                                     internal=F,
                                     useBatchCorrected=TRUE){ # whether returns 0/1 or dataset object

  dataSet <- readDataset(fileName);
  if(!exists('adj.vec')){ ## covariate to adjust for
    adj.vec <- "NA";
  }else{
    if(length(adj.vec) > 0){

    }else{
      adj.vec <- "NA"
    }
  }
  interim <- .multiCovariateRegression(dataSet, analysis.var, ref, contrast, blocking.factor, adj.vec, robustTrend, F, useBatchCorrected)
  if(is.list(interim)){
    res <- 1;
  }else{
    res <- interim;
  }
  return(res);
}

.multiCovariateRegression <- function(dataSet,
                                     analysis.var, # metadata variable name
                                     ref = NULL, # reference class from analysis.var metadata (only if categorical)
                                     contrast = "anova",  # comparison class from analysis.var (only if categorical)
                                     # fixed.effects = NULL,
                                     blocking.factor = NULL,
                                     adj.factors="NA",# metadata variables to adjust for
                                     robustTrend = F,
                                     internal=F, # whether returns 0/1 or dataset object, T for metaanal covariate
                                     useBatchCorrected=TRUE){
  cat("DEBUG [.multiCovariateRegression]: ENTRY - class(dataSet) =", class(dataSet), "\n");
  cat("DEBUG [.multiCovariateRegression]: analysis.var =", analysis.var, "\n");
  cat("DEBUG [.multiCovariateRegression]: ref =", ref, "\n");
  cat("DEBUG [.multiCovariateRegression]: is.null(ref) =", is.null(ref), "\n");
  cat("DEBUG [.multiCovariateRegression]: is.na(ref) =", is.na(ref), "\n");
  cat("DEBUG [.multiCovariateRegression]: contrast =", contrast, "\n");
  cat("DEBUG [.multiCovariateRegression]: useBatchCorrected =", useBatchCorrected, "\n");
  flush.console();

  # load libraries
  library(limma);
  library(dplyr);
  
  # need a line for read dataSet
  msgSet <- readSet(msgSet, "msgSet");
  dataSet$rmidx <- NULL;

  # for embedded inside tools (ProteoAnalyst etc)
  if(internal){
    # a study is tested on its own values, not on the table ComBat corrected: the groups in ComBat's model pull every study's
    # group difference toward the common one, so the studies' p-values would depend on each other
    inmex.meta <- ov_qs_read(if(file.exists("inmex.meta.orig.qs")) "inmex.meta.orig.qs" else "inmex_meta.qs");
    feature_table <- inmex.meta$data[, colnames(inmex.meta$data) %in% colnames(dataSet$data.norm)];
  }else{
    # Use covariate-adjusted data if available and useBatchCorrected=TRUE
    if(useBatchCorrected && !is.null(dataSet$data.adjusted)) {
      feature_table <- dataSet$data.adjusted;
    } else {
      feature_table <- dataSet$data.norm;
    }
  }
  covariates <- dataSet$meta.info;

  matched_indices <- match(colnames(feature_table), rownames(covariates));
  covariates <- covariates[matched_indices, ,drop=F ];
  dataSet$meta.info <- covariates;
  #fixed.effects <- adj.vec
  # process covariates
  var.types <- lapply(covariates, class) %>% unlist();
  covariates[,c(var.types == "character")] <- lapply(covariates[,c(var.types == "character")], factor);

  # aggregate vars
  all.vars <- c(analysis.var);
  vars <- c(analysis.var);

  # If using covariate-adjusted data, don't include adjustment factors in the model again
  # The effects have already been removed via removeBatchEffect
  if(useBatchCorrected && !is.null(dataSet$covariate.adjusted) && dataSet$covariate.adjusted) {
    # Using adjusted data - only include analysis variable, NOT the adjustment covariates
    if(all(adj.factors != "NA")){
      # Log that we're skipping the adjustment factors since data is already adjusted
      cat("Note: Using covariate-adjusted data. Adjustment factors already removed.\n");
    }
  } else {
    # Not using adjusted data - include adjustment factors in the model
    if(all(adj.factors != "NA")){
      vars = c(vars, adj.factors);
    }
  }
  
  if(!is.null(blocking.factor) && !is.na(blocking.factor) && blocking.factor!="NA" && blocking.factor!="" ){
    all.vars = c(all.vars, blocking.factor);
  }

  all.vars<- unique(all.vars);
    
  covariates <- covariates[,unique(c(vars, all.vars)),drop=F];
  rmidx <-which(apply(covariates, 1, function(x) "NA" %in% x))
  
  if(length(rmidx)>0){
    covariates <- droplevels(covariates[-rmidx,,drop=F]);  # an "NA" level left empty would be a zero column in the design
    dataSet$rmidx <- rmidx;
  }
  feature_table <- feature_table[,colnames(feature_table) %in% rownames(covariates)];
  
  if(!identical(colnames(feature_table), rownames(covariates))){
    msgSet$current.msg <- "Error - order of samples got mixed up between tables";
    saveSet(msgSet, "msgSet");
    cat("DEBUG [.multiCovariateRegression]: RETURNING 0 - sample order mismatch\n");
    return(0)
  }

  dataSet$block <- NULL
  if(!is.null(blocking.factor) && !is.na(blocking.factor) &&
     blocking.factor!="NA" && blocking.factor!="" &&
     blocking.factor %in% colnames(covariates)){
    dataSet$block <- covariates[, blocking.factor]
  }
  
  
  # get analysis type
  analysis.type = ifelse(dataSet$disc.inx[analysis.var],"disc","cont")
  if(is.na(analysis.type)){
    msgSet$current.msg <- "Analysis var not found in our database!";
    saveSet(msgSet, "msgSet");
    cat("DEBUG [.multiCovariateRegression]: RETURNING 0 - analysis var not found\n");
    return(0)
  }
  
  if(analysis.type == "disc"){
    cat("DEBUG: Discrete analysis type\n");
    cat("DEBUG: analysis.var =", analysis.var, "\n");
    cat("DEBUG: ref =", ref, "\n");
    cat("DEBUG: contrast =", contrast, "\n");
    cat("DEBUG: vars =", paste(vars, collapse=", "), "\n");
    flush.console();

    # build design and contrast matrix
    #  covariates[, analysis.var] <- covariates[, analysis.var] %>% make.names() %>% factor();
    #str(covariates)
    grp.nms <- levels(covariates[, analysis.var]);
    cat("DEBUG: Original grp.nms from levels:", paste(grp.nms, collapse=", "), "\n");
    cat("DEBUG: Number of samples per group:\n");
    print(table(covariates[, analysis.var]));
    flush.console();

    if(any(grepl("(^[0-9]+).*", grp.nms))){
      grp.nms <- paste0(analysis.var,"_",grp.nms);
      if(!(is.null(ref))& ref!="NA"){
        ref <- paste0(analysis.var,"_", ref)
      }
      if(contrast!="anova"){
        contrast <- paste0(analysis.var,"_", contrast)
      }
      cat("DEBUG: Modified grp.nms (starts with number):", paste(grp.nms, collapse=", "), "\n");
      cat("DEBUG: Modified ref:", ref, "\n");
      cat("DEBUG: Modified contrast:", contrast, "\n");
    }
    flush.console();

    for(col in 1:ncol(covariates)){
      if(dataSet$cont.inx[colnames(covariates)[col]]){
        covariates[,col] <- as.numeric(as.character(covariates[,col]))
      }
    }

    cat("DEBUG: Building design matrix with formula: ~ 0", paste0(" + ", vars, collapse = ""), "\n");
    flush.console();
    design <- model.matrix(formula(paste0("~ 0", paste0(" + ", vars, collapse = ""))), data = covariates);
    cat("DEBUG: Design matrix created, dimensions:", nrow(design), "x", ncol(design), "\n");
    cat("DEBUG: Original design colnames:", paste(colnames(design), collapse=", "), "\n");
    flush.console();

    colnames(design)[1:length(grp.nms)] <- grp.nms;
    cat("DEBUG: After renaming first", length(grp.nms), "columns to grp.nms\n");
    cat("DEBUG: New design colnames:", paste(colnames(design), collapse=", "), "\n");
    flush.console();

    # Check for NA values in design matrix
    if(any(is.na(design))) {
      na.cols <- which(colSums(is.na(design)) > 0);
      msgSet$current.msg <- paste0("Error: Design matrix contains NA values in columns: ",
                                   paste(colnames(design)[na.cols], collapse=", "),
                                   ". Please check your covariate data.");
      saveSet(msgSet, "msgSet");
      cat("DEBUG [.multiCovariateRegression]: RETURNING 0 - design matrix has NA values\n");
      return(0)
    }

    # A covariate that repeats another term (a per-sample number read as categories, a batch inside the
    # primary groups) leaves coefficients that cannot be estimated: say which one, and the fix.
    ne <- limma::nonEstimable(design);
    if (!is.null(ne)) {
      hit <- Filter(function(v) any(startsWith(ne, v)), setdiff(vars, analysis.var));
      num <- Filter(function(v) is.factor(covariates[[v]]) && !anyNA(suppressWarnings(as.numeric(as.character(covariates[[v]])))), hit);
      msgSet$current.msg <- paste0("Error: the model cannot be estimated: ",
        if (length(hit)) paste0(paste(hit, collapse = ", "), " repeats information already in the other terms") else "the design is not of full rank",
        " (", length(ne), " coefficient(s) not estimable). ",
        if (length(num)) paste0(paste(num, collapse = ", "), " holds numbers but is used as categories: set its type to continuous in the metadata table on the Data Quality Check page, then run again.")
        else "Remove that covariate, or keep it only as the blocking factor.");
      saveSet(msgSet, "msgSet");
      return(0)
    }

    cat("DEBUG: Building contrast matrix\n");
    cat("DEBUG: contrast =", contrast, "\n");
    cat("DEBUG: ref =", ref, "\n");
    cat("DEBUG: is.null(ref):", is.null(ref), "\n");
    cat("DEBUG: is.na(ref):", is.na(ref), "\n");
    cat("DEBUG: grp.nms =", paste(grp.nms, collapse=", "), "\n");
    cat("DEBUG: design matrix dimensions:", nrow(design), "x", ncol(design), "\n");
    cat("DEBUG: design colnames:", paste(colnames(design), collapse=", "), "\n");
    flush.console();

    # Handle missing or invalid ref value
    if(is.null(ref) || length(ref) == 0 || is.na(ref) || ref == "NA" || ref == ""){
      cat("DEBUG: ref is NULL/NA/empty, using first group as reference\n");
      ref <- grp.nms[1];
      cat("DEBUG: Set ref to:", ref, "\n");
      flush.console();
    }

    myargs <- list();
    if(contrast == "anova"){
      contrasts <- grp.nms[grp.nms != ref];
      myargs <- as.list(paste(contrasts, "-", ref, sep = ""));
      cat("DEBUG: ANOVA mode - contrasts:", paste(unlist(myargs), collapse=", "), "\n");
    } else {
      myargs <- as.list(paste(contrast, "-", ref, sep = ""));
      cat("DEBUG: T-test mode - contrast:", paste(unlist(myargs), collapse=", "), "\n");
    }
    flush.console();

    myargs[["levels"]] <- design;
    cat("DEBUG: Calling makeContrasts with myargs:\n");
    print(str(myargs, max.level = 1));
    flush.console();

    contrast.matrix <- do.call(makeContrasts, myargs);

    cat("DEBUG: contrast.matrix created, dimensions:", nrow(contrast.matrix), "x", ncol(contrast.matrix), "\n");
    cat("DEBUG: contrast.matrix:\n");
    print(contrast.matrix);
    cat("DEBUG: any NA in contrast.matrix:", any(is.na(contrast.matrix)), "\n");
    flush.console();

    # Check for NA values in contrast matrix
    if(any(is.na(contrast.matrix))) {
      msgSet$current.msg <- "Error: Contrast matrix contains NA values. This may occur when groups have insufficient samples after covariate adjustment.";
      saveSet(msgSet, "msgSet");
      cat("DEBUG [.multiCovariateRegression]: RETURNING 0 - contrast matrix has NA values\n");
      flush.console();
      return(0)
    }

    # handle blocking factor
    if (is.null(blocking.factor) | is.na(blocking.factor) | blocking.factor=="NA" | blocking.factor == "") {
      fit <- lmFit(feature_table, design);
    } else {
      block.vec <- covariates[,blocking.factor];
      corfit <- duplicateCorrelation(feature_table, design, block = block.vec);
      fit <- lmFit(feature_table, design, block = block.vec, correlation = corfit$consensus);
    }

    # Check for NA values in fit coefficients before contrasts.fit
    if(any(is.na(fit$coefficients))) {
      na.features <- rowSums(is.na(fit$coefficients));
      msgSet$current.msg <- paste0("Error: Linear model fit contains ", sum(na.features > 0),
                                   " features with NA coefficients. This indicates numerical issues with the model.");
      saveSet(msgSet, "msgSet");
      cat("DEBUG [.multiCovariateRegression]: RETURNING 0 - fit coefficients have NA values\n");
      return(0)
    }

    # get results
    fit <- contrasts.fit(fit, contrast.matrix);
    fit <- eBayes(fit, trend=robustTrend, robust=robustTrend);
    rest <- topTable(fit, number = Inf);
    # Strip the "ID" column newer limma topTable prepends when rownames(fit)
    # is non-null. Otherwise the rename below targets the wrong column and
    # downstream abs(logfc.mat) blows up with "non-numeric-alike variable(s)
    # in data frame: ID". Same defensive pattern is in GetLimmaResTable.
    if (!is.null(rest$ID)) { rownames(rest) <- rest$ID; rest$ID <- NULL; }

    if(contrast != "anova"){
      colnames(rest)[1] <- myargs[[1]];
      grp.nms<-c(ref,contrast)

    } else if(ncol(contrast.matrix) == 1){
      colnames(rest)[1] <- myargs[[1]];  # two groups: topTable names the one contrast just "logFC"
    }
    #for meta-anal or when using covariate-adjusted data
    if(internal || (useBatchCorrected && !is.null(dataSet$covariate.adjusted) && dataSet$covariate.adjusted)){
        ### get results with no adjustment using original unadjusted data
        design.noadj <- model.matrix(formula(paste0("~ 0", paste0(" + ", analysis.var, collapse = ""))), data = covariates);
        colnames(design.noadj)[1:length(grp.nms)] <- grp.nms;
        myargs.noadj <- myargs;
        myargs.noadj[["levels"]] <- design.noadj;
        contrast.matrix.noadj <- do.call(makeContrasts, myargs.noadj);

        # Use original unadjusted data for comparison
        feature_table.noadj <- dataSet$data.norm[, rownames(covariates), drop = FALSE];  # the samples in the design

        fit.noadj <- lmFit(feature_table.noadj, design.noadj)
        fit.noadj <- contrasts.fit(fit.noadj, contrast.matrix.noadj);
        fit.noadj <- eBayes(fit.noadj, trend=robustTrend, robust=robustTrend);
        res.noadj <- topTable(fit.noadj, number = Inf);
        dataSet$res.noadj <- res.noadj;
    }

    dataSet$contrast.matrix <- contrast.matrix;
    dataSet$par1 <-  myargs[[1]];
    dataSet$grp.nms <- ifelse(any(grepl("(^[0-9]+).*", grp.nms)), paste0(analysis.var,"_",grp.nms),grp.nms);
  } else { 
    
    # build design matrix
    types <- dataSet$cont.inx[vars];
    contIdx <- as.numeric(which(types))
    covariates[,contIdx] <- unlist(lapply(covariates[,contIdx], function(x) as.numeric(as.character((x)))));
    
    if (all(types)) {
      design <- model.matrix(formula(paste0("~", paste0(" + ", vars, collapse = ""))), data = covariates);
    } else {
      design <- model.matrix(formula(paste0("~ 0", paste0(" + ", vars, collapse = ""))), data = covariates);
    }
    
    # handle blocking factor
    if (is.null(blocking.factor) | is.na(blocking.factor) | blocking.factor=="NA") {
      fit <- lmFit(feature_table, design);
    } else {
      block.vec <- covariates[, blocking.factor];
      corfit <- duplicateCorrelation(feature_table, design, block = block.vec);
      fit <- lmFit(feature_table, design, block = block.vec, correlation = corfit$consensus);
    }
    
    # get results
    fit <- eBayes(fit, trend=robustTrend, robust=robustTrend);
    rest <- topTable(fit, number = Inf, coef = analysis.var);
    # See note above: strip ID column from newer limma topTable so the
    # rename below targets the real logFC column.
    if (!is.null(rest$ID)) { rownames(rest) <- rest$ID; rest$ID <- NULL; }
    colnames(rest)[1] <- dataSet$par1 <- analysis.var;
    
    ### get results with no adjustment
    if(internal || (useBatchCorrected && !is.null(dataSet$covariate.adjusted) && dataSet$covariate.adjusted)){
    # Use original unadjusted data for comparison
    feature_table.noadj <- dataSet$data.norm;

    design.noadj <- model.matrix(formula(paste0("~", analysis.var)), data = covariates);
    fit.noadj <- eBayes(lmFit(feature_table.noadj, design.noadj), trend=robustTrend, robust=robustTrend);
    res.noadj <- topTable(fit.noadj, number = Inf);
    dataSet$res.noadj <- res.noadj;
    }
  }
  
  cat("DEBUG [.multiCovariateRegression]: Setting up dataSet before return\n");
  cat("DEBUG [.multiCovariateRegression]: nrow(rest) =", nrow(rest), "\n");
  cat("DEBUG [.multiCovariateRegression]: class(rest) =", class(rest), "\n");

  dataSet$design <- design;
  dataSet$contrast.type <- analysis.type;
  dataSet$comp.res <- rest;
  cat("DEBUG [.multiCovariateRegression]: dataSet$comp.res assigned, nrow =", nrow(dataSet$comp.res), "\n");

  dataSet$comp.res.list <- make_comp_res_list(rest)
  dataSet$de.method <- "limma"
  dataSet$comp.type <- "default"
  dataSet$fit.obj <- fit;

  dataSet$pval <- 0.05;
  dataSet$fc.val <- 1;
  dataSet$analysis.var <- analysis.var;
  dataSet$de.adj <- setdiff(adj.factors, c("NA", analysis.var));  # the covariates in the model, for the report

  cat("DEBUG [.multiCovariateRegression]: About to RegisterData\n");
  RegisterData(dataSet);
  cat("DEBUG [.multiCovariateRegression]: RegisterData complete, returning dataSet\n");
  cat("DEBUG [.multiCovariateRegression]: class(dataSet) =", class(dataSet), "\n");
  return(dataSet);
}
make_comp_res_list <- function(resTab,
                               stat.cols = c("AveExpr", "F", "t",
                                             "P.Value", "adj.P.Val",
                                             "B", "FDR"))
{
  ## detect logFC columns automatically -------------------------------
  lfc.cand <- setdiff(colnames(resTab), stat.cols)

  ## strip common suffix/prefix for the test
  strip_logfc <- function(x)
      sub("\\.logFC$","",
      sub("^logFC\\.","", x, ignore.case = TRUE), ignore.case = TRUE)

  uniq.core <- unique(strip_logfc(lfc.cand))

  if (length(uniq.core) == 0L) {
      AddErrMsg("Could not detect any log-fold-change columns automatically. Pass lfc.cols explicitly.");
      return(0);
  }

  ## build list --------------------------------------------------------
  out <- lapply(uniq.core, function(core) {

            ## match any of the naming patterns for this contrast
            pat <- paste0("^(", core,
                          "|logFC\\.", core,
                          "|", core, "\\.logFC)$")
            this.lfc <- grep(pat, colnames(resTab), value = TRUE)

            if (length(this.lfc) == 0L)
                stop("Unexpected: no column matched for contrast ", core)

            df <- resTab[ , c(this.lfc[1], stat.cols[stat.cols %in% colnames(resTab)]),
                          drop = FALSE]
            colnames(df)[1] <- "logFC"
            df
         })
  names(out) <- uniq.core
  out
}

parse_contrast_groups <- function(contrast_str) {
  comps <- strsplit(contrast_str, " vs\\.?\\s*")[[1]]
  if (length(comps) != 2) { AddErrMsg(paste("Invalid contrast format:", contrast_str)); return(0); }
  return(comps)
}

.get.interaction.results <- function(dds.path = "deseq.res.obj.rds") {
  dds <- ov_qs_read(dds.path)
  cat("Available result names:\n")
  
  # Automatically detect the interaction term
  interaction_name <- grep("factorA.*factorB.*", resultsNames(dds), value = TRUE)
  if (length(interaction_name) == 0) {
    AddErrMsg("No interaction term found in model.");
    return(0);
  }

  cat("Extracting interaction term:", interaction_name, "\n")
  res <- results(dds, name = interaction_name[1], independentFiltering = FALSE, cooksCutoff = Inf)

  # Format results
  topFeatures <- data.frame(res@listData)
  rownames(topFeatures) <- rownames(res)
  colnames(topFeatures) <- sub("padj", "adj.P.Val", colnames(topFeatures))
  colnames(topFeatures) <- sub("pvalue", "P.Value", colnames(topFeatures))
  colnames(topFeatures) <- sub("log2FoldChange", "logFC", colnames(topFeatures))
  topFeatures <- topFeatures[c("logFC", "baseMean", "lfcSE", "stat", "P.Value", "adj.P.Val")]
  topFeatures <- topFeatures[order(topFeatures$P.Value), ]

  return(topFeatures)
}

prepareEdgeRContrast <- function(dataSet,
                                 anal.type  = "reference",
                                 par1       = NULL,
                                 par2       = NULL,
                                 nested.opt = "intonly") {
  msgSet <- readSet(msgSet, "msgSet")
  set.seed(1337)
  require(limma)

  cls_raw      <- factor(dataSet$cls)
  raw_levels   <- levels(cls_raw)
  syn_levels   <- make.names(raw_levels)

  cls_syn      <- factor(cls_raw, levels = raw_levels, labels = syn_levels)

  dataSet$cls_raw   <- cls_raw
  dataSet$cls       <- cls_syn               # <- modeling uses sanitized
  dataSet$grp.nms   <- syn_levels
  dataSet$grp.nms_raw <- raw_levels
  dataSet$comp.type <- anal.type
  dataSet$par1      <- par1

  # Same additive covariate columns as the limma/DEqMS design above, so the winner compares
  # three engines fitted to the SAME model rather than one adjusted and two not.
  design <- ov_design_matrix(cls_syn, dataSet$adj.frame)

  # helper: map a UI label (raw or syn) into sanitized
  to_syn <- function(x) {
    if (is.null(x)) return(NULL)
    x <- trimws(as.character(x))
    if (!nzchar(x)) return(NULL)
    if (x %in% raw_levels) return(make.names(x))
    x
  }

  # parse "A vs. B" (accept raw or syn on either side)
  parse_vs <- function(x) {
    if (is.null(x)) return(c(NA_character_, NA_character_))
    parts <- strsplit(x, "\\s*vs\\.?\\s*", perl = TRUE)[[1]]
    if (length(parts) != 2) return(c(NA_character_, NA_character_))
    c(to_syn(parts[1]), to_syn(parts[2]))
  }

  ## build contrasts using sanitized tokens
  if (anal.type == "reference") {
    ref_syn <- to_syn(par1)
    if (is.null(ref_syn) || !(ref_syn %in% syn_levels)) {
      AddErrMsg(paste0("`par1` must specify a valid reference level. You gave '",
           if (is.null(par1)) "NULL" else par1,
           "'. Valid (raw): ", paste(raw_levels, collapse = ", ")));
      return(0);
    }
    others <- setdiff(syn_levels, ref_syn)
    conts  <- setNames(lapply(others, \(g) paste0(g, " - ", ref_syn)),
                       paste0(others, "_vs_", ref_syn))

  } else if (anal.type == "default") {
    combs <- combn(syn_levels, 2, simplify = FALSE)
    conts <- setNames(lapply(combs, \(x) paste0(x[1], " - ", x[2])),
                      sapply(combs, \(x) paste0(x[1], "_vs_", x[2])))

  } else if (anal.type == "time") {
    tm <- syn_levels
    conts <- setNames(lapply(seq_len(length(tm) - 1L),
                             \(i) paste0(tm[i + 1L], " - ", tm[i])),
                      paste0(tm[-1], "_vs_", tm[-length(tm)]))

  } else if (anal.type == "custom") {
    grp <- parse_vs(par1)
    if (anyNA(grp) || !all(grp %in% syn_levels)) {
      AddErrMsg(paste0("`par1` must be 'A vs. B'. Valid (raw): ",
           paste(raw_levels, collapse = ", ")));
      return(0);
    }
    conts <- setNames(list(paste0(grp[2], " - ", grp[1])),
                      paste0(grp[2], "_vs_", grp[1]))

  } else if (anal.type == "nested") {
    g1 <- parse_vs(par1); g2 <- parse_vs(par2)
    if (anyNA(g1) || anyNA(g2) || !all(c(g1, g2) %in% syn_levels)) {
      AddErrMsg(paste0("`par1` and `par2` must be 'A vs. B'. Valid (raw): ",
           paste(raw_levels, collapse = ", ")));
      return(0);
    }
    if (identical(nested.opt, "intonly")) {
      expr  <- paste0("(", g1[1], " - ", g1[2], ") - (", g2[1], " - ", g2[2], ")")
      nm    <- paste0(g1[1], g1[2], "_vs_", g2[1], g2[2], "_interaction")
      conts <- setNames(list(expr), nm)
    } else {
      expr1 <- paste0(g1[2], " - ", g1[1])
      expr2 <- paste0(g2[2], " - ", g2[1])
      expr3 <- paste0("(", g1[2], " - ", g1[1], ") - (", g2[2], " - ", g2[1], ")")
      conts <- c(setNames(list(expr1), paste0(g1[2], "_vs_", g1[1])),
                 setNames(list(expr2), paste0(g2[2], "_vs_", g2[1])),
                 setNames(list(expr3), paste0("int_", g1[2], g1[1], "_vs_", g2[2], g2[1])))
    }

  } else {
    AddErrMsg(paste0("Unsupported `anal.type`: ", anal.type));
    return(0);
  }

  contrast.matrix <- do.call(makeContrasts, c(conts, list(levels = design)))

  dataSet$design          <- design
  dataSet$contrast.matrix <- contrast.matrix
  dataSet$contrast.names  <- colnames(contrast.matrix)
  dataSet$contrast.type   <- anal.type
  dataSet$filename        <- paste0("edgeR_", anal.type, "_", dataSet$de.method)

  RegisterData(dataSet)
  dataSet
}

###################################################
## Peptide-level differential analysis functions
###################################################

#' Check if peptide-level data exists
#' @description Checks if peptide-level data and results are available
#' @export
HasPeptideLevelData <- function() {
  return(file.exists("peptide_level_data.qs"))
}

# Thin limma wrapper for peptide matrices -- bypasses strict df.residual==0 guard
# and guarantees positional alignment of data columns to design rows.
.perform_limma_peptide <- function(dataSet) {
  require(limma)
  design          <- dataSet$design
  contrast.matrix <- dataSet$contrast.matrix
  data.norm       <- dataSet$data.norm

  if (is.null(design) || is.null(contrast.matrix)) return(0)
  if (!is.fullrank(design)) return(0)

  # Align design rows to data columns so lmFit group assignments match the
  # protein-level fit. Protein-level designs are frequently keyed positionally
  # (rownames "1".."n") while the data columns carry sample names, so a pure
  # name intersect would wrongly drop every column. Only subset by name when the
  # two actually share names; otherwise, if the dimensions match, trust the
  # positional convention already used at the protein level.
  design.rn <- rownames(design)
  data.cn   <- colnames(data.norm)
  if (!is.null(design.rn) && !is.null(data.cn) && !identical(design.rn, data.cn)) {
    shared <- intersect(design.rn, data.cn)
    if (length(shared) > 0) {
      data.norm <- data.norm[, shared, drop = FALSE]
      design    <- design[shared, , drop = FALSE]
    } else if (nrow(design) != ncol(data.norm)) {
      return(0)
    }
    # else: no shared names but conformable -> positional alignment
  }

  fit <- tryCatch(lmFit(data.norm, design), error = function(e) NULL)
  if (is.null(fit)) return(0)

  fit2 <- tryCatch({
    f2 <- contrasts.fit(fit, contrast.matrix)
    eBayes(f2, trend = FALSE, robust = FALSE)
  }, error = function(e) NULL)
  if (is.null(fit2)) return(0)

  result.list <- setNames(
    lapply(colnames(contrast.matrix), function(nm) {
      tbl <- topTable(fit2, coef = nm, number = Inf, adjust.method = "fdr")
      if (!is.null(tbl$ID)) { rownames(tbl) <- tbl$ID; tbl$ID <- NULL }
      colnames(tbl)[colnames(tbl) == "FDR"] <- "adj.P.Val"
      tbl
    }),
    colnames(contrast.matrix)
  )

  dataSet$data.norm       <- data.norm
  dataSet$design          <- design
  dataSet$comp.res.list   <- result.list
  dataSet$comp.res        <- result.list[[1]]
  dataSet$sig.mat         <- NULL
  dataSet
}

#' Perform peptide-level differential analysis
#' @description Performs DE analysis on peptide-level data after protein-level analysis is complete
#' @param dataName Dataset name
#' @export
PerformPeptideLevelDEAnal <- function(dataName = "") {
  dataSet <- readDataset(dataName)
  paramSet <- readSet(paramSet, "paramSet")
  msgSet <- readSet(msgSet, "msgSet")

  if (!file.exists("peptide_level_data.qs")) {
    msgSet$current.msg <- "Peptide-level DE analysis skipped: peptide_level_data.qs not found."
    saveSet(msgSet, "msgSet")
    return(0)
  }
  if (!file.exists("peptide_to_protein_map.qs")) {
    msgSet$current.msg <- "Peptide-level DE analysis skipped: peptide_to_protein_map.qs not found."
    saveSet(msgSet, "msgSet")
    return(0)
  }

  pep.mat <- ov_qs_read("peptide_level_data.qs")
  pep.map <- ov_qs_read("peptide_to_protein_map.qs")

  # The design/contrast were built for the protein matrix; its column order is
  # the ground truth the (often positional) design rows line up with. Put the
  # peptide matrix columns into that same order so the peptide fit assigns
  # samples to groups identically. If the peptide matrix lacks some protein
  # samples, fall back to its own order (the DE helper then aligns/guards).
  prot.cols <- colnames(dataSet$data.norm)
  if (!is.null(prot.cols) && all(prot.cols %in% colnames(pep.mat))) {
    pep.mat <- pep.mat[, prot.cols, drop = FALSE]
  }

  peptide.dataSet <- dataSet
  peptide.dataSet$data.norm <- pep.mat

  if (dataSet$de.method == "deqms") {
    peptide.dataSet <- .perform_deqms(peptide.dataSet, robustTrend = FALSE)
  } else {
    # limma / edger and, as a fallback, every other protein-level method
    # (msqrob2, msstats, deseq2, wtt, ...). Those engines have no native
    # peptide-level equivalent here, so we annotate peptides with a moderated
    # limma fit on the peptide matrix using the same design/contrast the
    # protein-level analysis already built. .perform_limma_peptide bypasses the
    # strict df.residual guard and aligns columns positionally, so it is safe
    # for peptide matrices regardless of the protein engine.
    peptide.dataSet <- .perform_limma_peptide(peptide.dataSet)
  }

  if (!is.list(peptide.dataSet)) {
    msgSet$current.msg <- "Peptide-level DE analysis failed."
    saveSet(msgSet, "msgSet")
    return(0)
  }

  shadow_save(peptide.dataSet$comp.res, "peptide_de_results.qs")
  shadow_save(peptide.dataSet$sig.mat, "peptide_sig_mat.qs")

  msgSet$current.msg <- paste0("Peptide-level DE analysis completed: ", nrow(peptide.dataSet$comp.res), " peptides analyzed.")
  saveSet(msgSet, "msgSet")

  return(1)
}

#' Get protein-peptide mapping with DE results
#' @description Returns a data frame with protein and associated peptides with DE stats
#' @param dataName Dataset name
#' @param proteinID Protein ID to get peptides for
#' @export
.paNormalizeProteinId <- function(x) {
  if (is.null(x) || length(x) == 0) return(NA_character_)
  x <- as.character(x)
  x <- trimws(x)
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(NA_character_)
  first <- strsplit(x[1], ";", fixed = TRUE)[[1]][1]
  first <- trimws(first)
  if (grepl("\\|", first)) {
    parts <- strsplit(first, "\\|")[[1]]
    if (length(parts) >= 2 && nzchar(parts[2])) {
      first <- parts[2]
    }
  }
  first <- sub("_.*$", "", first)
  first <- sub("-\\d+$", "", first)
  first
}

.paPeptideFileStamp <- function(file) {
  if (!file.exists(file)) return("missing")
  info <- file.info(file)
  paste(normalizePath(file, winslash = "/", mustWork = FALSE),
        as.numeric(info$mtime),
        info$size,
        sep = "|")
}

.paGetPeptideFeatureCache <- function(dataName = "") {
  dataSet <- readDataset(dataName)
  if (is.null(dataSet)) {
    return(NULL)
  }
  if (!exists(".paPeptideFeatureCacheEnv", envir = .GlobalEnv, inherits = FALSE)) {
    assign(".paPeptideFeatureCacheEnv", new.env(parent = emptyenv()), envir = .GlobalEnv)
  }
  cache.env <- get(".paPeptideFeatureCacheEnv", envir = .GlobalEnv)
  active.nm <- dataSet$active.comp.nm
  key <- paste(
    normalizePath(getwd(), winslash = "/", mustWork = FALSE),
    dataName,
    ifelse(is.null(active.nm), "", active.nm),
    .paPeptideFileStamp("peptide_de_results.qs"),
    .paPeptideFileStamp("peptide_to_protein_map.qs"),
    sep = "||"
  )
  if (exists(key, envir = cache.env, inherits = FALSE)) {
    cached <- get(key, envir = cache.env)
    cached$dataSet <- dataSet
    return(cached)
  }

  if (!file.exists("peptide_to_protein_map.qs")) {
    msg("[R DEBUG] peptide_to_protein_map.qs does not exist")
    return(NULL)
  }

  pep.map <- try(ov_qs_read("peptide_to_protein_map.qs"), silent = TRUE)
  if (inherits(pep.map, "try-error") || is.null(pep.map)) {
    msg("[R DEBUG] Error reading peptide_to_protein_map.qs")
    return(NULL)
  }
  pep.col <- if ("Peptide" %in% colnames(pep.map)) "Peptide" else colnames(pep.map)[1]
  prot.col <- if ("Protein" %in% colnames(pep.map)) "Protein" else colnames(pep.map)[2]
  pep.map$Peptide <- as.character(pep.map[[pep.col]])
  pep.map$Protein <- as.character(pep.map[[prot.col]])
  pep.map$Protein.norm <- vapply(pep.map$Protein, .paNormalizeProteinId, character(1))

  # Peptide stats live in a separate file that is only written when DE runs.
  # Sessions analysed before peptide-level DE existed (or with an engine that
  # historically skipped it) have the peptide matrix but no results file, which
  # surfaces as "N/A" in the peptide table and neutral-coloured expanded nodes.
  # Generate it lazily, once, so those sessions recover without re-running DE.
  if (!file.exists("peptide_de_results.qs") &&
      file.exists("peptide_level_data.qs") &&
      exists("PerformPeptideLevelDEAnal", mode = "function")) {
    try(PerformPeptideLevelDEAnal(dataName), silent = TRUE)
  }

  pep.res <- NULL
  if (file.exists("peptide_de_results.qs")) {
    pep.all <- try(ov_qs_read("peptide_de_results.qs"), silent = TRUE)
    if (!inherits(pep.all, "try-error")) {
      if (is.list(pep.all) && !is.data.frame(pep.all)) {
        pep.res <- if (!is.null(active.nm) && active.nm %in% names(pep.all)) pep.all[[active.nm]] else pep.all[[1]]
      } else {
        pep.res <- pep.all
      }
      msg("[R DEBUG] Cached peptide_de_results.qs with ", nrow(pep.res), " rows")
    } else {
      msg("[R DEBUG] Error reading peptide_de_results.qs")
    }
  } else {
    msg("[R DEBUG] peptide_de_results.qs does not exist \u2014 will show NA for peptide stats")
  }

  cached <- list(
    dataSet = dataSet,
    pep.map = pep.map,
    pep.res = pep.res,
    exact.index = split(pep.map$Peptide, pep.map$Protein),
    norm.index = split(pep.map$Peptide, pep.map$Protein.norm),
    protein.by.norm = split(pep.map$Protein, pep.map$Protein.norm)
  )
  # Evict superseded entries for this same session dir/dataset/comparison
  # (their file stamps changed, so they are never hit again); otherwise every
  # DE re-run left another full peptide map in memory. Keys stamped "missing"
  # are kept: a file could in principle go missing again and re-hit them.
  key.prefix <- paste(
    normalizePath(getwd(), winslash = "/", mustWork = FALSE),
    dataName,
    ifelse(is.null(active.nm), "", active.nm),
    "",
    sep = "||"
  )
  old.keys <- ls(cache.env, all.names = TRUE)
  old.keys <- old.keys[startsWith(old.keys, key.prefix) & old.keys != key &
                       !grepl("||missing", old.keys, fixed = TRUE)]
  if (length(old.keys) > 0) rm(list = old.keys, envir = cache.env)
  assign(key, cached, envir = cache.env)
  msg("[R DEBUG] Cached peptide_to_protein_map.qs with ", nrow(pep.map), " rows")
  msg("[R DEBUG] Peptide map column names: ", paste(colnames(pep.map), collapse=", "))
  msg("[R DEBUG] First few unique protein IDs in map: ", paste(head(unique(pep.map$Protein), 10), collapse=", "))
  cached
}

# Resolve the set of peptide IDs belonging to a protein.
#
# This is the single source of truth shared by the peptide table
# (GetProteinPeptideMapping) and the network expansion
# (GetProteinPeptideMappingBatch), so both agree on which peptides a protein
# has. It resolves through the precomputed cache indices only -- exact.index
# (keyed by raw protein id), norm.index (keyed by normalized id) and the
# Entrez<->UniProt cross-map -- all O(1) hash lookups. It takes the UNION of
# every match (earlier the table stopped at a first-hit fuzzy substring, so it
# showed far fewer peptides than the box plot).
#
# NOTE: this deliberately does NOT resolve against the protein matrix row names
# (e.g. ResolveFeatureRowId): network viewers request by Entrez while the map is
# keyed by UniProt, so every id would miss and force an O(nrow) normalization of
# the whole protein matrix -- per protein. On a 200+ node network that made the
# peptide preload batch take minutes and the viewer appear to hang. The cross-map
# already bridges Entrez<->UniProt without that cost.
.paPeptidesForProtein <- function(cache, proteinID, org = NULL) {
  if (is.null(cache$pep.map) || nrow(cache$pep.map) == 0) return(character(0))
  lookup.id <- .paStripCompartmentSuffix(proteinID)
  if (is.null(lookup.id) || !nzchar(lookup.id)) return(character(0))

  gather <- function(id) {
    hits <- cache$exact.index[[id]]
    id.norm <- .paNormalizeProteinId(id)
    if (!is.na(id.norm)) hits <- c(hits, cache$norm.index[[id.norm]])
    hits
  }

  peptides <- gather(lookup.id)
  # Cross-ID fallback (Entrez <-> UniProt): network viewers request by Entrez
  # while the map is keyed by the dataset's protein ids (often UniProt).
  for (aid in tryCatch(.paCrossMapFeatureIds(lookup.id, org = org),
                       error = function(e) character(0))) {
    peptides <- c(peptides, gather(aid))
  }
  peptides <- unique(as.character(peptides))
  peptides <- peptides[!is.na(peptides) & nzchar(peptides)]

  # When peptide DE results exist, prefer peptides that actually carry stats
  # (this is the same data-bearing set the overview box plot draws), so the
  # table shows real numbers instead of NA rows. Fall back to the full mapped
  # set if that intersection is empty (e.g. ID-format drift between the map and
  # the results), so we never regress to showing nothing.
  pep.res <- cache$pep.res
  if (!is.null(pep.res) && !is.null(rownames(pep.res))) {
    keep <- peptides[peptides %in% rownames(pep.res)]
    if (length(keep) > 0) peptides <- keep
  }
  peptides
}

GetProteinPeptideMapping <- function(dataName = "", proteinID = "") {
  proteinID <- .paStripCompartmentSuffix(proteinID)
  msg("[R DEBUG] GetProteinPeptideMapping called with proteinID: ", proteinID)

  # Load protein-level DE results from dataset
  cache <- .paGetPeptideFeatureCache(dataName)
  if (is.null(cache) || is.null(cache$dataSet)) {
    msg("[R DEBUG] Failed to load dataset: ", dataName)
    return(NULL)
  }
  dataSet <- cache$dataSet
  paramSet <- readSet(paramSet, "paramSet")

  if (is.null(dataSet$comp.res)) {
    msg("[R DEBUG] dataSet$comp.res is NULL - DE analysis may not have been run")
    return(NULL)
  }

  prot.res <- dataSet$comp.res
  msg("[R DEBUG] Loaded protein DE results from dataSet with ", nrow(prot.res), " rows")

  # Get peptides for this protein
  original.protein.id <- proteinID
  protein.id.norm <- .paNormalizeProteinId(proteinID)
  pep.map <- cache$pep.map
  pep.res <- cache$pep.res

  matched.protein.id <- proteinID
  peptides <- .paPeptidesForProtein(cache, proteinID)
  msg("[R DEBUG] Found ", length(peptides), " peptides for protein ", proteinID)
  if (length(peptides) == 0) {
    msg("[R DEBUG] No peptides mapped to protein ", proteinID)
    return(NULL)
  }

  # Extract protein DE stats. Network viewers pass Entrez while comp.res is keyed
  # by the dataset's own protein ids (often UniProt), so resolve the id into the
  # DE rowname space via exact / normalized / Entrez<->UniProt cross-map before
  # the lookup -- otherwise the protein row shows NA even though stats exist.
  prot.lookup.id <- original.protein.id
  if (!(prot.lookup.id %in% rownames(prot.res)) &&
      exists("ResolveFeatureRowId", mode = "function")) {
    resolved <- tryCatch(ResolveFeatureRowId(prot.res, original.protein.id),
                         error = function(e) original.protein.id)
    if (length(resolved) == 1 && !is.na(resolved) && nzchar(resolved)) {
      prot.lookup.id <- resolved
    }
  }

  if (prot.lookup.id %in% rownames(prot.res)) {
    prot.fc <- prot.res[prot.lookup.id, "logFC"]
    prot.pval <- prot.res[prot.lookup.id, "P.Value"]
    msg("[R DEBUG] Protein DE stats: FC=", prot.fc, " P=", prot.pval)
  } else {
    prot.fc <- NA
    prot.pval <- NA
    msg("[R DEBUG] Protein ", original.protein.id, " not found in DE results")
  }

  # Display the gene symbol rather than the raw (Entrez) id so the summary row
  # matches the overview box-plot label. Map the resolved id through the dataset's
  # own id type; fall back to the raw id if mapping is unavailable.
  protein.display <- original.protein.id
  sym <- tryCatch({
    id.type <- paramSet$data.idType
    m <- if (identical(id.type, "uniprot")) {
      doUniprot2SymbolMapping(prot.lookup.id, paramSet$data.org, id.type)
    } else {
      doEntrez2SymbolMapping(prot.lookup.id, paramSet$data.org, id.type)
    }
    as.character(m)[1]
  }, error = function(e) NA_character_)
  if (!is.null(sym) && !is.na(sym) && nzchar(sym) && sym != "NA") {
    protein.display <- sym
  }

  # Extract peptide DE stats -- include all peptides; use NA when pep.res is absent
  if (!is.null(pep.res) && length(peptides) > 0) {
    idx <- match(peptides, rownames(pep.res))
    pep.fc  <- ifelse(is.na(idx), NA_real_, pep.res[idx, "logFC"])
    pep.pv  <- ifelse(is.na(idx), NA_real_, pep.res[idx, "P.Value"])
  } else {
    pep.fc <- rep(NA_real_, length(peptides))
    pep.pv <- rep(NA_real_, length(peptides))
  }
  pep.stats <- data.frame(
    type   = rep("Peptide", length(peptides)),
    id     = peptides,
    name   = peptides,
    logFC  = pep.fc,
    pValue = pep.pv,
    stringsAsFactors = FALSE
  )
  msg("[R DEBUG] Found DE stats for ", sum(!is.na(pep.stats$logFC)), " peptides")

  # Create combined data frame with protein first, then peptides
  result <- data.frame(
    type = c("Protein", rep("Peptide", nrow(pep.stats))),
    id = c(prot.lookup.id, pep.stats$id),  # plotting looks the protein up by this id; the symbol is only for display
    name = c(protein.display, pep.stats$name),
    logFC = c(prot.fc, pep.stats$logFC),
    pValue = c(prot.pval, pep.stats$pValue),
    stringsAsFactors = FALSE
  )
  msg("[R DEBUG] Returning result with ", nrow(result), " rows")

  return(result)
}

#' Get peptide mappings for multiple proteins in a single pass
#' @description Returns a named list keyed by protein ID, each containing peptide rows
#' @param dataName Dataset name
#' @param proteinIDs Character vector of protein IDs
#' @export
GetProteinPeptideMappingBatch <- function(dataName = "", proteinIDs = character(0)) {
  if (length(proteinIDs) == 0) {
    return(list())
  }

  cache <- .paGetPeptideFeatureCache(dataName)
  if (is.null(cache) || is.null(cache$dataSet) || is.null(cache$dataSet$comp.res)) {
    return(setNames(vector("list", length(proteinIDs)), as.character(proteinIDs)))
  }
  pep.res <- cache$pep.res
  pep.rownms <- rownames(pep.res)

  # Resolve org once so the cross-map fallback below is an O(1) index lookup
  # per ID rather than a paramSet read plus full-table scan per ID.
  cross.org <- tryCatch({
    ps <- readSet(paramSet, "paramSet")
    ps$data.org
  }, error = function(e) NULL)

  out <- setNames(vector("list", length(proteinIDs)), as.character(proteinIDs))

  for (pid in as.character(proteinIDs)) {
    # data lookups use the bare protein id; the response stays keyed by the
    # requested id so split-view clients (suffixed ids) resolve their entries.
    # Shared resolver keeps this in lock-step with the peptide table and the
    # overview box plot (see .paPeptidesForProtein).
    peptides <- .paPeptidesForProtein(cache, pid, org = cross.org)

    if (length(peptides) == 0) {
      out[[pid]] <- data.frame(
        type = character(0),
        id = character(0),
        name = character(0),
        logFC = numeric(0),
        pValue = numeric(0),
        stringsAsFactors = FALSE
      )
      next
    }

    pep.fc <- rep(NA_real_, length(peptides))
    pep.p <- rep(NA_real_, length(peptides))

    if (!is.null(pep.res) && length(pep.rownms) > 0) {
      idx <- match(peptides, pep.rownms)
      valid <- !is.na(idx)
      if (any(valid)) {
        pep.fc[valid] <- pep.res[idx[valid], "logFC"]
        pep.p[valid] <- pep.res[idx[valid], "P.Value"]
      }
    }

    out[[pid]] <- data.frame(
      type = rep("Peptide", length(peptides)),
      id = peptides,
      name = peptides,
      logFC = pep.fc,
      pValue = pep.p,
      stringsAsFactors = FALSE
    )
  }

  out
}
