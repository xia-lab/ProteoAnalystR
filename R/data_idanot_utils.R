##################################################
## R script for ProteoAnalyst
## Description: functions for id annotation onedata and metadata
##
## Authors: 
## Jeff Xia, jeff.xia@mcgill.ca
## Guangyan Zhou, guangyan.zhou@mail.mcgill.ca
###################################################

# read in the data and perform
# gene ID mapping using built in libraries
# matchMin is minimal matched probe (%)
# idType: INVEX supported ID types
# lvlOpt: "NA" to keep original, other values will merge original ID to entrez gene IDs

# return the total matched gene number
# note: unmapped IDs will be retained as 
# original label (i.e. intergenic regions) in further analysis
#'Perform data annotation
#'@description Read data and perform gene ID mapping using built in databases
#'@param dataSetObj Input the name of the created datasetObj (see Init.Data).
#'@param org three letters annotation of organism (i.e hsa, mmu)
#'@param dataType Either "array" (microarray) or "count" (rna-seq)
#'@param idType original id type of features
#'@param lvlOpt merging original ID to entrez gene IDs. "NA" to keep original IDs without merging
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
PerformDataAnnot <- function(dataName="", org="hsa", dataType="array", idType="entrez", lvlOpt="mean"){
  try(RecordRCommand(paste0("PerformDataAnnot(\"", dataName, "\")")), silent = TRUE)
  dataSet <- readDataset(dataName);
  dataSet <- PerformDataAnnotInternal(dataSet, dataName, org, dataType, idType, lvlOpt);
  return(RegisterData(dataSet));   

}
# The groups of the comparison column, by name: the primary factor is the FIRST column of the sample sheet (the proposal and UpdatePrimaryMeta move it
# there). The Quality Check page and the Report show this as "Group names"; it was the sheet's COLUMN names ("Diagnosis; Age; OGTT"), which are counted as
# "experimental factors". A continuous first column has no groups, and says so.
.paPrimaryGroupNames <- function(meta.info, disc.inx = NULL){
  if(is.null(meta.info) || ncol(meta.info) == 0){
    return("");
  }
  prim.nm <- names(meta.info)[1];
  prim.disc <- if(!is.null(disc.inx) && prim.nm %in% names(disc.inx)){
    isTRUE(disc.inx[[prim.nm]]);
  }else{
    !is.numeric(meta.info[, 1]);
  }
  if(prim.disc){
    return(paste(levels(droplevels(factor(meta.info[, 1]))), collapse = "; "));
  }
  return(paste0("none (", prim.nm, " is continuous)"));
}

PerformDataAnnotInternal <- function(dataSet, dataName=NULL, org="hsa", dataType="array", idType="entrez", lvlOpt="mean"){

  paramSet <- readSet(paramSet, "paramSet");
  msgSet <- readSet(msgSet, "msgSet");
  current.msg <- "";
  
  if(org == "custom"){
    idType <- "custom";
  }
  paramSet$data.org <- org;
  paramSet$data.idType <- idType;
  annotation.attempted <- org != "NA" && idType != "NA";
  
  dataSet$type <- dataType;
  dataSet$id.orig <- dataSet$id.current <- idType;
  dataSet$annotated <- F;
  did.level.collapse <- FALSE;
  # Use legacy-friendly matrix produced at ingestion
  if(dataType=="prot"){
    data.proc <- ov_qs_read("int.mat.qs");
  }else{
    data.proc <- ov_qs_read("data.raw.qs");
  }
  #msg("[Annot] Loaded data matrix: ", nrow(data.proc), " features x ", ncol(data.proc), " samples")
  data.anot <- data.proc;
  # print(head(data.anot));
  # Save intensity matrix for downstream steps (ensures presence even after MSstats)
  ov_qs_save(data.proc, "int.mat.qs");
  
  if (org != 'NA' & idType != 'NA'){
    feature.vec <- rownames(data.proc);
    #msg("[Annot] Attempting ID mapping for ", length(feature.vec), " features; head IDs: ", paste(utils::head(feature.vec, 5), collapse=", "))
    
    # PROTEOMICS: Convert TO UniProt as central ID (not Entrez)
    anot.id <- .doProteomicsAnnotation(feature.vec, idType, paramSet);
    # Preserve names so downstream lookup (e.g., comp.res export) can align by original IDs
    if (is.null(names(anot.id))) {
      names(anot.id) <- feature.vec
    }

    # Get symbol mapping for UniProt IDs
    if(idType %in% c("s2f", "generic", "ko")){
      symbol.map <- .doGeneIDMapping(anot.id, idType, paramSet, "matrix");
    }else{
      # anot.id now contains UniProt IDs; get their symbols
      symbol.map <- .getUniprotSymbolMap(anot.id, paramSet);
    }
    # Filter to only mapped IDs
    if ("uniprot" %in% colnames(symbol.map)) {
      symbol.map <- symbol.map[which(symbol.map$uniprot %in% anot.id),];
    } else {
      symbol.map <- symbol.map[which(symbol.map$gene_id %in% anot.id),];
    }

    # PROTEOMICS: symbol.map already has uniprot column from .getUniprotSymbolMap()
    # Only add if missing (for special ID types like s2f, ko)
    if (!("uniprot" %in% colnames(symbol.map))) {
      #cat(sprintf("[PerformDataAnnot] DEBUG: Adding uniprot column for special ID type\n"))
      symbol.map <- .addUniprotColumn(symbol.map, idType, feature.vec, anot.id, paramSet);
    }

    #cat(sprintf("[PerformDataAnnot] DEBUG: symbol.map columns: %s\n",
    #            paste(colnames(symbol.map), collapse=", ")))
    #cat(sprintf("[PerformDataAnnot] DEBUG: symbol.map rows: %d\n", nrow(symbol.map)))
    if ("uniprot" %in% colnames(symbol.map)) {
      #cat(sprintf("[PerformDataAnnot] DEBUG: Sample uniprot IDs: %s\n",
      #            paste(head(symbol.map$uniprot, 5), collapse=", ")))
      #cat(sprintf("[PerformDataAnnot] DEBUG: Non-NA uniprot count: %d/%d\n",
      #            sum(!is.na(symbol.map$uniprot)), nrow(symbol.map)))
    }

    saveDataQs(symbol.map, "symbol.map.qs", paramSet$anal.type, dataName);
    #cat(sprintf("[PerformDataAnnot] DEBUG: Saved symbol.map.qs to: %s\n", getwd()))
    
    ov_qs_save(anot.id, "annotation.qs");
    
    hit.inx <- !is.na(anot.id);
    #msg("[Annot] Mapping hits: ", sum(hit.inx), "/", length(anot.id), " (", round(sum(hit.inx)/length(anot.id)*100, 2), "%); first mapped IDs: ", paste(utils::head(anot.id[hit.inx], 5), collapse=", "))
    matched.len <- sum(hit.inx);
    perct <- round(matched.len/length(feature.vec),3)*100;
    thresh <- 0.1 # previous value of 0.25 is causing challenges 
    #for datasets like Ppromelas with low annotation quality
    if (matched.len < length(feature.vec)*thresh){
      current.msg <- paste('Only ', perct, '% ID were matched. You may want to choose another ID type or use default.', sep=""); 
    } else {
      current.msg <- paste("ID annotation: ", "Total [", length(anot.id),
                           "] Matched [", matched.len, "] Unmatched [", sum(!hit.inx),"]", collapse="\n");

      # PROTEOMICS: All data types use UniProt as central ID
      # Phosphosites keep their site-specific IDs, others summarize to protein level
      is_phospho <- (!is.null(paramSet$data.type) && paramSet$data.type == "phospho")

      if (lvlOpt != 'NA' && !is_phospho){
        # Summarize to UniProt protein level (not Entrez gene level)
        matched.uniprot <- anot.id[hit.inx];
        data.anot <- data.proc[hit.inx,];
        rownames(data.anot) <- matched.uniprot;
        current.msg <- paste(current.msg, "Data is now mapped to UniProt ID.");
        paramSet$lvl.opt <- lvlOpt;
        res <- RemoveDuplicates(data.anot, lvlOpt, quiet=F, paramSet, msgSet);
        data.anot <- res[[1]];
        msgSet <- res[[2]];
        if (!is.null(dataSet$lod)) {
          # Limits follow the rows and are merged like the values, so a merged row whose
          # assays all sat on their limit still sits on the merged limit.
          lod <- if (identical(rownames(dataSet$lod), rownames(data.proc))) dataSet$lod else dataSet$lod[rownames(data.proc), , drop = FALSE];
          lod <- lod[hit.inx, , drop = FALSE];
          rownames(lod) <- matched.uniprot;
          dataSet$lod <- RemoveDuplicates(lod, lvlOpt, quiet=T, paramSet, msgSet)[[1]];
        }
        dataSet$id.current <- "uniprot";
        # data.idType must describe the IDs now in use, not the upload format.
        # The rows are UniProt accessions from here on; dataSet$id.orig keeps the
        # original type. Leaving it as the input type (e.g. "symbol") makes every
        # downstream ID-space decision read a non-unique, no-longer-current ID.
        paramSet$data.idType <- "uniprot";
        dataSet$annotated <- T;
        did.level.collapse <- TRUE;
        #msg("[Annot] Summarized to ", nrow(data.anot), " unique UniProt IDs after duplicate handling (lvlOpt=", lvlOpt, ")")
      } else if (is_phospho) {
        # Keep phosphosite IDs as-is, do NOT summarize to protein level
        dataSet$annotated <- FALSE
        #msg("[Annot] PHOSPHO DATA: Keeping phosphosite IDs (not summarizing to protein)")
        current.msg <- paste(current.msg, "Phosphosite IDs preserved (not mapped to protein level).")
      } else {
        #current.msg <- paste(current.msg, "No protein level summarization was performed.");
      }
    }
  } else { # no conversion will be performed
    feature.vec <- rownames(data.proc);
    anot.id <- feature.vec
    perct <- 100;
    hit.inx <- !is.na(anot.id);
    matched.len <- length(feature.vec); # dummies
    minLvl <- 1;
    current.msg <- ""; # skipping annotation (no organism / ID type) is the person's choice, not news
    #msg("[Annot] Skipping annotation (org/idType is NA) - keeping ", length(feature.vec), " original IDs")
  }

  # Export a row-level identifier audit before the quantitative matrix loses
  # its original feature labels.  This makes first-match mapping, unmapped-row
  # handling and duplicate aggregation inspectable rather than implicit state.
  retained.in.quant <- if (did.level.collapse) hit.inx else rep(TRUE, length(feature.vec));
  analysis.id <- if (did.level.collapse) as.character(anot.id) else as.character(feature.vec);
  analysis.id[!retained.in.quant] <- NA_character_;
  retained.ids <- analysis.id[retained.in.quant & !is.na(analysis.id)];
  group.sizes <- table(retained.ids);
  duplicate.group.size <- rep(NA_integer_, length(analysis.id));
  has.output.id <- retained.in.quant & !is.na(analysis.id);
  duplicate.group.size[has.output.id] <- as.integer(group.sizes[analysis.id[has.output.id]]);

  mapping.audit <- data.frame(
    input_id = as.character(feature.vec),
    selected_annotation_id = as.character(anot.id),
    mapping_status = if (!annotation.attempted) {
      rep("not_attempted", length(feature.vec))
    } else if (identical(idType, "uniprot")) {
      rep("input_accession_preserved", length(feature.vec))
    } else {
      ifelse(hit.inx, "mapped", "unmapped")
    },
    retained_in_quantitative_matrix = retained.in.quant,
    analysis_id = analysis.id,
    duplicate_group_size = duplicate.group.size,
    duplicate_aggregation = ifelse(
      has.output.id & duplicate.group.size > 1L,
      as.character(lvlOpt), "none"
    ),
    stringsAsFactors = FALSE
  );
  fast.write(mapping.audit, file = "identifier_mapping.csv", row.names = FALSE);

  paramSet$id.mapping.audit.file <- "identifier_mapping.csv";
  paramSet$id.mapping.one.to.many <- if (!annotation.attempted) "not applicable" else
    if (identical(idType, "uniprot")) "input accession preserved" else
      "first matching row in the organism-specific mapping table";
  paramSet$id.mapping.unmapped <- if (did.level.collapse)
    "removed before quantitative duplicate aggregation" else
    "retained because protein-level identifier aggregation was not applied";
  paramSet$id.mapping.duplicate <- if (did.level.collapse)
    paste0("duplicate analysis IDs aggregated sample-wise by ", lvlOpt) else "not applied";
  paramSet$id.mapping.lookup.normalization <- paste(
    "isoform (-digits) and phosphosite (_Residue_Position) suffixes are removed only",
    "for gene-level lookup/enrichment; primary quantitative UniProt row labels are preserved"
  );

  # need to save the ids (mixed gene annotation and original id) 
  # in case, users needs to keep unannotated features
  # this need to be updated to gether with data from now on
  dataSet$data.norm <- data.anot;
  
  ov_qs_save(data.anot, file="orig.data.anot.qs"); # immutable baseline after annotation
  ov_qs_save(data.anot, file="norm.input.anot.qs"); # current normalization input, reset on re-annotation
  col.sum <- colSums(dataSet$data.norm);
  totalCount <-  sum(col.sum);
  avgCount <- totalCount / ncol(dataSet$data.norm);
  minCount <- min(col.sum);
  maxCount <- max(col.sum);

  grp_names = .paPrimaryGroupNames(dataSet$meta.info, dataSet$disc.inx.orig);

  # Build metadata factors info (for reference, if needed)
  lvls = "";
  if(any(dataSet$disc.inx.orig)){
    disc = paste(names(dataSet$disc.inx.orig)[which(dataSet$disc.inx.orig)],collapse = ", ")
    lvls = paste0(lvls,length(which(dataSet$disc.inx.orig))," discrete factors: ",disc,"; ")
  }
  if(any(dataSet$cont.inx.orig)){
    cont = paste(names(dataSet$cont.inx.orig)[which(dataSet$cont.inx.orig)],collapse = ", ")
    lvls = paste0(lvls,length(which(dataSet$cont.inx.orig))," continuous factors: ",cont,".")
  }

  # Use the original missing value count stored BEFORE imputation
  # (stored in paramSet by ReadTabExpressData before replacing NAs with minVal/2)
  if(!is.null(paramSet$original.missing.count)){
    missNum_count <- paramSet$original.missing.count;
  } else {
    # Fallback for older data (shouldn't happen with new code)
    missNum <- which(is.na(dataSet$data.norm)|dataSet$data.norm=="NA"|dataSet$data.norm=="");
    missNum_count <- length(missNum);
  }

  msgSet$current.msg <- current.msg;
  msgSet$summaryVec <- c(matched.len, perct, length(anot.id), sum(!hit.inx), ncol(dataSet$data.norm), ncol(dataSet$meta.info), sprintf("%4.2e", signif(totalCount ,3)), sprintf("%4.2e",signif(avgCount, 3)), sprintf("%4.2e",signif(minCount, 3)), sprintf("%4.2e",signif(maxCount,3)), grp_names, missNum_count)  
  #if(length(missNum)>0){
  #  RemoveMissingPercent(dataSet$name, 0.5)
  ##  ImputeMissingVar(dataSet$name, method="min")
  #}else{
    ov_qs_save(data.anot, file="data.missed.qs");
  #}
  data.anot <- sanitizeSmallNumbers(data.anot);
  fast.write(sanitizeSmallNumbers(data.anot), file="data_annotated.csv");
  .save.annotated.data(data.anot);
  saveSet(paramSet, "paramSet");
  saveSet(msgSet, "msgSet");
  return(dataSet);
}


# Annotating features to internal database
AnnotateGeneData <- function(dataName, org, lvlOpt, idtype){
  paramSet <- readSet(paramSet, "paramSet");
  msgSet <- readSet(msgSet, "msgSet");
  dataSet <- readDataset(dataName);
  
  if(org == "NA"){
    msgSet$current.msg <- "Invalid organism!"
    saveSet(msgSet, "msgSet");
    return(1)
  }
  
  data.raw <- readDataQs("data.raw.qs", paramSet$anal.type, dataName);
  gene.vec <- rownames(data.raw);
  
  #record the info
  paramSet$data.org <- org
  dataSet$q.type.gene <- idtype;
  
  dataSet$gene.org <- org;
  dataSet$gene <- gene.vec;
  if(idtype == "NA"){
    enIDs <- gene.vec;
    symbol.map <- data.frame(gene_id=enIDs, symbol=enIDs, name=enIDs);
  }else{
    if(idtype %in% c("entrez", "symbol", "refseq", "gb", "embl_gene","embl_protein", "embl_transcript", "orf", "tair", "wormbase", "ko", "custom", "s2f")){
      enIDs <- .doGeneIDMapping(gene.vec, idtype, paramSet, "vec");
    }else{
      enIDs <- .doProbeMapping(gene.vec, idtype, paramSet);
      names(enIDs) <- gene.vec;
    }
  
  
  tblNm <- getEntrezTableName(org, "entrez");
  symbol.map <- queryGeneDB(tblNm, org);
  symbol.map <- symbol.map[which(symbol.map$gene_id %in% enIDs),];
  }

  # Add uniprot column
  symbol.map <- .addUniprotColumn(symbol.map, idtype, gene.vec, enIDs, paramSet);

  saveDataQs(symbol.map, "symbol.map.qs", paramSet$anal.type, dataName);

  
  if(idtype == "kos"){
    kos <- enIDs$kos;
    enIDs <- enIDs$entrezs;
    dataSet$kos.name.map <- kos
  }
  
  # Handle case when only KOs are mapped with no corresponding entrez id
  na.inx <- is.na(enIDs);
  
  if(sum(!na.inx) == 0 && idtype == "kos"){
    na.inx <- is.na(kos);
  }
  
  dataSet$gene.name.map <- list(
    hit.values=enIDs,
    match.state = ifelse(is.na(enIDs), 0, 1)
  );
  
  hit.inx <- which(!is.na(enIDs));
  matched.len <- length(hit.inx);
  if(matched.len > 1){
    data.norm <- data.raw[hit.inx,];
    matched.entrez <- enIDs[hit.inx];
    
    
    # now, deal with duplicated entrez id
    # first, average duplicate rows
    dataSet$lvl.opt <- lvlOpt;
    res <- RemoveDuplicates(data.norm, lvlOpt, quiet=F, paramSet, msgSet);
    int.mat <- res[[1]];
    msgSet <- res[[2]];
    # update
    
    data.annotated <-int.mat;
    rownames(int.mat) <- matched.entrez
    if(idtype %in% c("mir_id", "mir_acc", "mirnet")){
      rownames(data.annotated) <- rownames(int.mat);
    }else{
      rownames(data.annotated) <- matched.entrez
    }
    dataSet$enrich_ids = rownames(int.mat);
    names(dataSet$enrich_ids) = doEntrez2SymbolMapping(rownames(int.mat), paramSet$data.org, paramSet$data.idType)
    
    dataSet$id.type <- "entrez";
    
  }else{
    data.annotated <- data.raw;
    dataSet$enrich_ids = rownames(data.annotated)
    dataSet$id.type <- "none";
  }

  if(idtype != "NA"){
    # OPTIMIZED: Calculate mapping ratio once instead of twice
    mapping_ratio <- length(unique(enIDs))/length(gene.vec)
    if(mapping_ratio < 0.3){
      msg <- paste("Less than ", round(mapping_ratio * 100, 2), "% features were mapped");
      msgSet$current.msg <- msg;
      saveSet(msgSet, "msgSet");
      return(0)
    }else{
      msg <- paste("A total of ", length(unique(enIDs)), "unique features were mapped");
    }
  }else{
    msg <- paste("There is a total of ", length(unique(gene.vec)), "unique features.");
  }
  
  saveDataQs(data.annotated, "data.annotated.qs", paramSet$anal.type, dataName);
  msgSet$current.msg <- msg;
  saveSet(msgSet, "msgSet");
  saveSet(paramSet, "paramSet");
  return(RegisterData(dataSet));
}

# PROTEOMICS: Convert a vector of IDs to UniProt IDs (central ID for proteomics)
.doProteomicsAnnotation <- function(feature.vec, idType, paramSet){
  org <- paramSet$data.org;

  # If already UniProt, keep as-is
  if (idType == "uniprot") {
    anot.id <- feature.vec
    names(anot.id) <- feature.vec
    return(anot.id)
  }

  # For other ID types, convert to Entrez first, then Entrez to UniProt
  if(idType %in% c("entrez", "symbol", "refseq", "gb", "embl_gene","embl_protein", "embl_transcript", "orf", "tair", "wormbase", "ko", "custom", "cds", "s2f", "string", "transcript")){
    # Step 1: Convert to Entrez
    entrez.ids <- .doGeneIDMapping(feature.vec, idType, paramSet, "vec");

    # Step 2: Convert Entrez to UniProt
    anot.id <- .convertEntrezToUniprot(entrez.ids, org);

    # Preserve original names
    names(anot.id) <- feature.vec
  }else{
    # Probe IDs: convert to Entrez first
    entrez.ids <- .doProbeMapping(feature.vec, idType, paramSet);

    # Then Entrez to UniProt
    anot.id <- .convertEntrezToUniprot(entrez.ids, org);
    names(anot.id) <- feature.vec;
  }
  return(anot.id);
}

# Helper: Convert Entrez IDs to UniProt IDs
.convertEntrezToUniprot <- function(entrez.vec, org){
  # Query the entrez_uniprot mapping table
  db.map <- queryGeneDB("entrez_uniprot", org);

  if (is.null(db.map) || !is.data.frame(db.map) || nrow(db.map) == 0) {
    warning("[Annot] UniProt mapping table not available for ", org, "; keeping Entrez IDs")
    return(entrez.vec)
  }

  # Resolve to a canonical accession per gene (entrez->uniprot is one-to-many;
  # a plain match() would return an arbitrary, often TrEMBL, accession).
  uniprot.ids <- .paEntrez2UniprotCanonical(entrez.vec, org, db.map = db.map);

  # For unmapped Entrez IDs, keep them as-is
  na.inx <- is.na(uniprot.ids);
  uniprot.ids[na.inx] <- entrez.vec[na.inx];

  return(uniprot.ids)
}

# Helper: Get symbol mapping for UniProt IDs
.getUniprotSymbolMap <- function(uniprot.vec, paramSet){
  org <- paramSet$data.org;

  # Step 1: UniProt -> Entrez (via entrez_uniprot table)
  uniprot.map <- queryGeneDB("entrez_uniprot", org);
  .paProteinDiagLog("[UniProtFallback] symbol map requested for ", length(uniprot.vec),
                    " accession(s); org=", org, "; entrez_uniprot available=",
                    is.data.frame(uniprot.map), "; rows=",
                    ifelse(is.data.frame(uniprot.map), nrow(uniprot.map), 0))

  if (is.null(uniprot.map) || !is.data.frame(uniprot.map) || nrow(uniprot.map) == 0) {
    # Return minimal map if table not available
    result <- data.frame(
      uniprot = uniprot.vec,
      gene_id = uniprot.vec,
      symbol = uniprot.vec,
      name = rep("NA", length(uniprot.vec)),
      stringsAsFactors = FALSE
    )
    return(.augmentUniprotSymbolMapFromUniProt(result, uniprot.vec, org))
  }

  # Match UniProt to get Entrez IDs
  hit.inx <- match(uniprot.vec, uniprot.map[, "accession"]);
  entrez.ids <- uniprot.map[hit.inx, "gene_id"];

  # Step 2: Entrez -> Symbol/Name (via entrez table)
  entrez.db <- queryGeneDB("entrez", org);
  entrez.hit <- match(entrez.ids, entrez.db[, "gene_id"]);

  # Build result dataframe
  result <- data.frame(
    uniprot = uniprot.vec,
    gene_id = entrez.ids,
    symbol = entrez.db[entrez.hit, "symbol"],
    name = entrez.db[entrez.hit, "name"],
    stringsAsFactors = FALSE
  )

  # Fill NAs with UniProt ID
  na.inx <- is.na(result$symbol);
  result$symbol[na.inx] <- uniprot.vec[na.inx];
  na.inx <- is.na(result$gene_id);
  result$gene_id[na.inx] <- uniprot.vec[na.inx];
  na.inx <- is.na(result$name);
  result$name[na.inx] <- "NA";

  result <- .augmentUniprotSymbolMapFromUniProt(result, uniprot.vec, org)

  return(result)
}

.normalizeUniProtAccessionsForLookup <- function(ids) {
  if (length(ids) == 0) return(ids)
  cleaned <- trimws(as.character(ids))
  cleaned <- sub("^.*\\|([^|]+)\\|.*$", "\\1", cleaned)
  cleaned <- sub("^([^;]+);.*$", "\\1", cleaned)
  cleaned <- sub("^([^,]+),.*$", "\\1", cleaned)
  cleaned <- sub("-\\d+$", "", cleaned)
  cleaned <- sub("_[A-Z]_\\d+$", "", cleaned)
  cleaned
}

.looksLikeUniProtAccessionsForLookup <- function(ids) {
  ids <- .normalizeUniProtAccessionsForLookup(ids)
  grepl("^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9]|A0A[A-Z0-9]{7})$", ids)
}

.paProteinDiagLog <- function(...) {
  txt <- paste0(...)
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", txt)
  try(cat(line, "\n", file = "protein_localization_diagnostics.log", append = TRUE), silent = TRUE)
}

.fetchUniprotPrimarySymbols <- function(uniprot.vec, chunk.size = 20) {
  ids <- unique(.normalizeUniProtAccessionsForLookup(uniprot.vec))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  invalid.ids <- ids[!.looksLikeUniProtAccessionsForLookup(ids)]
  ids <- ids[.looksLikeUniProtAccessionsForLookup(ids)]
  if (length(invalid.ids) > 0) {
    .paProteinDiagLog("[UniProtFallback] skipped non-UniProt-like IDs: ",
                      length(invalid.ids), "; sample=", paste(head(invalid.ids, 5), collapse = ","))
  }
  if (length(ids) == 0) return(character(0))

  .paProteinDiagLog("[UniProtFallback] querying UniProt primary symbols for ",
                    length(ids), " accession(s); sample=", paste(head(ids, 5), collapse = ","))

  result <- rep(NA_character_, length(ids))
  names(result) <- ids

  # Deterministic / offline mode: skip the online UniProt REST lookup entirely.
  # It only fills display gene symbols; unmapped accessions fall back to the
  # UniProt ID, so results (and protein counts) are unchanged. Enables
  # network-independent, reproducible benchmarking. Toggle via the
  # PROTEOANALYST_OFFLINE environment variable or a global `pa.offline` flag.
  if (nzchar(Sys.getenv("PROTEOANALYST_OFFLINE")) ||
      (exists("pa.offline", envir = .GlobalEnv) && isTRUE(get("pa.offline", envir = .GlobalEnv)))) {
    .paProteinDiagLog("[UniProtFallback] offline mode: skipping online UniProt symbol lookup");
    return(result);
  }

  old.timeout <- getOption("timeout")
  options(timeout = max(10, old.timeout))
  on.exit(options(timeout = old.timeout), add = TRUE)

  for (start in seq(1, length(ids), by = chunk.size)) {
    chunk <- ids[start:min(start + chunk.size - 1, length(ids))]
    query <- paste0("(", paste(paste0("accession:", chunk), collapse = " OR "), ")")
    url <- paste0(
      "https://rest.uniprot.org/uniprotkb/search?query=",
      utils::URLencode(query, reserved = TRUE),
      "&fields=accession,gene_primary&format=tsv&size=",
      length(chunk)
    )

    tab <- try(
      utils::read.delim(url, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                        quote = "", comment.char = "", check.names = TRUE),
      silent = TRUE
    )
    if (inherits(tab, "try-error") || is.null(tab) || nrow(tab) == 0) {
      err.txt <- if (inherits(tab, "try-error")) {
        conditionMessage(attr(tab, "condition"))
      } else {
        "empty"
      }
      .paProteinDiagLog("[UniProtFallback] UniProt query failed or returned no rows for chunk sample=",
                        paste(head(chunk, 5), collapse = ","),
                        "; error=", substr(err.txt, 1, 240))
      next
    }

    entry.col <- which(colnames(tab) == "Entry")
    gene.col <- grep("Gene.*primary", colnames(tab), ignore.case = TRUE)
    if (length(entry.col) == 0 || length(gene.col) == 0) {
      .paProteinDiagLog("[UniProtFallback] UniProt response missing expected columns; columns=",
                        paste(colnames(tab), collapse = ","))
      next
    }

    entries <- as.character(tab[[entry.col[1]]])
    genes <- trimws(as.character(tab[[gene.col[1]]]))
    genes[is.na(genes) | !nzchar(genes)] <- NA_character_
    result[entries] <- genes
    .paProteinDiagLog("[UniProtFallback] UniProt chunk returned ", nrow(tab),
                      " row(s); mapped primary symbols=",
                      sum(!is.na(genes) & nzchar(genes)))
  }

  .paProteinDiagLog("[UniProtFallback] UniProt primary-symbol lookup complete; mapped ",
                    sum(!is.na(result) & nzchar(result)), "/", length(result))
  result
}

.augmentUniprotSymbolMapFromUniProt <- function(symbol.map, uniprot.vec, org) {
  max.rest.fallback <- if (exists("pa.uniprot.rest.max.ids", envir = .GlobalEnv)) {
    get("pa.uniprot.rest.max.ids", envir = .GlobalEnv)
  } else {
    50
  }

  if (is.null(org) || org %in% c("NA", "na", "custom") || nrow(symbol.map) == 0) {
    return(symbol.map)
  }

  symbols <- as.character(symbol.map$symbol)
  gene.ids <- as.character(symbol.map$gene_id)
  uniprot.ids <- .normalizeUniProtAccessionsForLookup(uniprot.vec)
  missing.inx <- which(is.na(symbols) | !nzchar(symbols) | symbols == uniprot.vec |
                         is.na(gene.ids) | !nzchar(gene.ids) | gene.ids == uniprot.vec)
  if (length(missing.inx) == 0) return(symbol.map)

  # Only IDs that are actually queryable count toward the REST budget. An
  # unresolved ROW is usually NA (the feature never mapped to an accession) or a
  # non-UniProt ID; .fetchUniprotPrimarySymbols discards both, so counting rows
  # here skipped the fallback over entries it was never going to send.
  lookupable <- .normalizeUniProtAccessionsForLookup(uniprot.vec[missing.inx])
  lookupable <- lookupable[!is.na(lookupable) & nzchar(lookupable)]
  lookupable <- unique(lookupable[.looksLikeUniProtAccessionsForLookup(lookupable)])

  .paProteinDiagLog("[UniProtFallback] unresolved symbol/gene rows before UniProt fallback: ",
                    length(missing.inx), "/", nrow(symbol.map),
                    "; queryable UniProt accession(s)=", length(lookupable),
                    "; sample=", paste(head(lookupable, 5), collapse = ","))

  if (length(lookupable) == 0) {
    .paProteinDiagLog("[UniProtFallback] no queryable UniProt accessions among the ",
                      length(missing.inx), " unresolved row(s); nothing to look up. ",
                      "These features carry no accession -- this is upstream ID-mapping coverage, ",
                      "not a REST failure.")
    return(symbol.map)
  }

  if (length(lookupable) > max.rest.fallback) {
    .paProteinDiagLog("[UniProtFallback] skipped REST fallback because the queryable batch is too large: ",
                      length(lookupable), " > ", max.rest.fallback,
                      ". Refresh entrez_uniprot SQLite instead.")
    return(symbol.map)
  }

  fetched.symbols <- .fetchUniprotPrimarySymbols(uniprot.ids[missing.inx])
  if (length(fetched.symbols) == 0) return(symbol.map)

  entrez.db <- try(queryGeneDB("entrez", org), silent = TRUE)
  if (!inherits(entrez.db, "try-error") && is.data.frame(entrez.db) &&
      all(c("gene_id", "symbol") %in% colnames(entrez.db))) {
    valid <- !is.na(entrez.db$symbol) & nzchar(as.character(entrez.db$symbol))
    entrez.db <- entrez.db[valid, , drop = FALSE]
    sym.key <- toupper(as.character(entrez.db$symbol))
    sym2gene <- setNames(as.character(entrez.db$gene_id), sym.key)
    sym2name <- if ("name" %in% colnames(entrez.db)) {
      setNames(as.character(entrez.db$name), sym.key)
    } else {
      character(0)
    }
  } else {
    sym2gene <- character(0)
    sym2name <- character(0)
  }

  for (i in missing.inx) {
    fetched <- fetched.symbols[uniprot.ids[i]]
    if (is.na(fetched) || !nzchar(fetched)) next
    symbol.map$symbol[i] <- fetched
    entrez <- sym2gene[toupper(fetched)]
    if (!is.na(entrez) && nzchar(entrez)) {
      symbol.map$gene_id[i] <- entrez
      nm <- sym2name[toupper(fetched)]
      if (!is.na(nm) && nzchar(nm)) symbol.map$name[i] <- nm
    }
  }

  resolved <- sum(!is.na(symbol.map$gene_id[missing.inx]) &
                    nzchar(as.character(symbol.map$gene_id[missing.inx])) &
                    as.character(symbol.map$gene_id[missing.inx]) != as.character(uniprot.vec[missing.inx]))
  .paProteinDiagLog("[UniProtFallback] unresolved rows recovered to local Entrez after fallback: ",
                    resolved, "/", length(missing.inx))

  symbol.map
}

#Convert a vector of ids to vector of entrez ids (LEGACY - kept for backward compatibility)
.doAnnotation <- function(feature.vec, idType, paramSet){
  if(idType %in% c("entrez", "symbol", "refseq", "gb", "embl_gene","embl_protein","uniprot", "embl_transcript", "orf", "tair", "wormbase", "ko", "custom", "cds", "s2f", "string", "transcript")){
    anot.id <- .doGeneIDMapping(feature.vec, idType, paramSet, "vec");
  }else{
    anot.id <- .doProbeMapping(feature.vec, idType, paramSet);
    names(anot.id) <- feature.vec;
  }
  return(anot.id);
}

.doGeneIDMapping <- function(feature.vec, idType, paramSet, outputType = "vec", keepNA = F) {
  org <- paramSet$data.org;
  
  if (is.null(feature.vec)) {
    db.map <- queryGeneDB("entrez", org);
    feature.vec <- db.map[, "gene_id"];
    idType <- "entrez";
    # print(".doGeneIDMapping, empty feature.vec, get whole table");
  }
  
  col.nm <- "";
  db.nm <- "";
  
  if (org == "zhangshugang" || org == "cro" || org == "dimmitis"|| org == "hpolygyrus") {
      q.mat <- do.call(rbind, strsplit(feature.vec, "\\."));
      feature.vec <- q.mat[, 1];
  }

  if (idType %in% c("s2f", "ko") || paramSet$data.idType %in% c("s2f", "ko")) {
    col.nm <- "gene_id";
    db.nm <- paste0("entrez_", idType);
  } else if (idType == "symbol") {
    col.nm <- "symbol";
    db.nm <- "entrez";
  } else if (idType == "entrez") {
    col.nm <- "gene_id";
    db.nm <- "entrez";
  } else if (idType == "custom") {
    db.nm <- "custom";
    col.nm <- "gene_id";
  } else if (idType == "cds") {
    col.nm <- "accession";
    db.nm <- "entrez_cds";
  } else if (idType == "uniprot") {
    # For UniProt IDs, keep them as-is (no conversion to Entrez)
    # This ensures compatibility with UniProt-based PPI databases (Rolland, HuRI, IntAct, IRefIndex)
    col.nm <- "accession";
    db.nm <- "uniprot"; # Use UniProt validation table (if available) or keep as-is
    # No strsplit on feature.vec as UniProt primary accessions generally don't have dots.
    # If isoforms with dots are present, they should be handled by the mapping table itself.
  } else {
    if (!(idType == "refseq" && org == "fcd") && !(idType == "string" && org == "cel")) {
      q.mat <- do.call(rbind, strsplit(feature.vec, "\\."));
      feature.vec <- q.mat[, 1];
    }
    col.nm <- "accession";
    if (idType == "tair") {
      db.nm <- "tair";
    } else {
      db.nm <- paste0("entrez_", idType);
    }
  }
  
  # Special handling for UniProt IDs - keep them as-is without conversion
  if (idType == "uniprot") {
    # Normalize UniProt IDs (remove isoforms, phosphosites, etc.)
    normalized_ids <- sub("-\\d+$", "", feature.vec)  # Remove isoform suffixes
    normalized_ids <- sub("_[A-Z]_\\d+$", "", normalized_ids)  # Remove phosphosite annotations
    normalized_ids <- trimws(normalized_ids)

    if (outputType == "vec") {
      # Return normalized UniProt IDs
      return(normalized_ids)
    } else {
      # Return table format with UniProt IDs in both accession and gene_id columns
      return(data.frame(
        accession = normalized_ids,
        gene_id   = normalized_ids,  # Keep as UniProt (not Entrez)
        orig      = feature.vec,
        unmapped  = FALSE,  # All valid UniProt IDs are considered "mapped"
        stringsAsFactors = FALSE
      ))
    }
  }

  db.map <- queryGeneDB(db.nm, org);
  # Gracefully handle missing or malformed mapping tables (avoid match() dimension errors)
  if (is.null(db.map) || !is.data.frame(db.map) || nrow(db.map) == 0) {
    warning("[Annot] Mapping table not available for ", db.nm, " (", org, "); returning NA mappings.")
    if (outputType == "vec") {
      na.vec <- rep(NA_character_, length(feature.vec))
      names(na.vec) <- feature.vec
      return(na.vec)
    } else {
      return(data.frame(
        accession = feature.vec,
        gene_id   = NA_character_,
        orig      = feature.vec,
        unmapped  = TRUE,
        stringsAsFactors = FALSE
      ))
    }
  }
  if (org == "smm" && idType == "symbol") {
    q.mat <- do.call(rbind, strsplit(feature.vec, "\\."));
    feature.vec <- q.mat[, 1];
    q.mat <- do.call(rbind, strsplit(db.map[, col.nm], "\\."));
    db.map[, col.nm] <- q.mat[, 1];
  }
  
  if (!col.nm %in% colnames(db.map)) {
    warning("[Annot] Column ", col.nm, " missing from mapping table ", db.nm, "; returning NA mappings.")
    if (outputType == "vec") {
      na.vec <- rep(NA_character_, length(feature.vec))
      names(na.vec) <- feature.vec
      return(na.vec)
    } else {
      return(data.frame(
        accession = feature.vec,
        gene_id   = NA_character_,
        orig      = feature.vec,
        unmapped  = TRUE,
        stringsAsFactors = FALSE
      ))
    }
  }

  hit.inx <- match(feature.vec, db.map[, col.nm]);

  # Fallback for ids in a namespace the primary table does not carry. KEGG keys
  # fly and worm genes by locus tag (Dmel_CG10160, CELE_C01B4.6), and a list in
  # that form matches nothing here: the run then continues with an empty gene
  # set and reports no enrichment rather than an error. When most of the input
  # failed to map, retry only the unmatched ids against entrez_locustag.
  # queryGeneDB returns 0 when the table is absent, so an installation without
  # it simply keeps the original result.
  if (length(hit.inx) > 0 && sum(is.na(hit.inx)) > 0.5 * length(hit.inx)) {
    # Self-contained: the map ships beside the gene-set libraries so a deployment
    # needs nothing but resources/data. The sqlite table is only a legacy source.
    lt <- NULL;
    lib.root <- if (exists("api.lib.path")) api.lib.path else paramSet$lib.path;
    lt.file  <- .get.pa.org.lib.path(lib.root, org, "locustag.rds");
    if (file.exists(lt.file)) {
      lt <- tryCatch(readRDS(lt.file), error = function(e) NULL);
    }
    if (is.null(lt)) {
      tb <- tryCatch(queryGeneDB("entrez_locustag", org), error = function(e) NULL);
      if (!is.null(dim(tb)) && all(c("gene_id", "accession") %in% colnames(tb)))
        lt <- setNames(as.character(tb[, "gene_id"]), tb[, "accession"]);
    }
    if (!is.null(lt) && length(lt)) {
      na.inx <- which(is.na(hit.inx));
      alt.gene <- unname(lt[feature.vec[na.inx]]);
      # hit.inx indexes db.map rows, so resolve the recovered entrez ids back to
      # their row there rather than substituting the id itself.
      recovered <- match(alt.gene, db.map[, "gene_id"]);
      n.rec <- sum(!is.na(recovered));
      if (n.rec > 0) {
        hit.inx[na.inx] <- recovered;
        message("[id-map] ", n.rec, " of ", length(na.inx),
                " unmatched ids resolved via locus tag (", org, ")");
      }
    }
  }

  
  if(outputType == "vec"){
    entrezs <- db.map[hit.inx, "gene_id"];
    
    mode(entrezs) <- "character";
    rm(db.map, feature.vec); gc();
    return(entrezs);
  } else {
    entrezs <- db.map[hit.inx, ];
    
    entrezs <- entrezs[,c(2,1)];
    unmapped_flag <- is.na(entrezs[, 1]) | is.na(entrezs[, 2]);  # Flag unmapped entries
    
    if (!keepNA) {
      na.inx <- is.na(entrezs[, 1]);
      entrezs[, 1][na.inx] <- feature.vec[na.inx];
      na.inx <- is.na(entrezs[, 2]);
      entrezs[, 2][na.inx] <- feature.vec[na.inx];
    } else {
      unmapped.inx <- is.na(entrezs$gene_id);
      if (any(unmapped.inx)) {
        entrezs$accession[unmapped.inx] <- feature.vec[unmapped.inx];
      }
    }
    
    colnames(entrezs) <- c("accession", "gene_id");
    entrezs <- cbind( entrezs,orig = feature.vec, unmapped = unmapped_flag);  # Add orig and unmapped columns
    return(entrezs);
  }
}


# from probe ID to entrez ID 
.doProbeMapping <- function(probe.vec, platform, paramSet){
  org <- paramSet$data.org;

  if(exists("api.lib.path")){
    lib.path <- api.lib.path;
  }else{
    lib.path <- paramSet$lib.path;
  }
  platform.path <- .get.pa.org.lib.path(lib.path, org, paste0(platform, ".rds"));

  if(!paramSet$on.public.web && !file.exists(platform.path)){
    nmdb <- basename(platform.path);
    download.file(platform.path, destfile = nmdb, method="libcurl", mode = "wb");
    platform.path <- nmdb;
  }
  

  probe.map <- readRDS(platform.path);
  if(is.null(probe.vec)){
    entrez <- probe.map[, "entrez"];
  }else{
    hit.inx <- match(probe.vec, probe.map[, "probe"]);
    entrez <- probe.map[hit.inx, "entrez"];
  }
  return(entrez);
}


# Helper function to add uniprot column to symbol.map
# If original idType is "uniprot", preserves the original uniprot IDs
.addUniprotColumn <- function(symbol.map, idType, feature.vec, mapped.ids, paramSet) {
  # cat(sprintf("[.addUniprotColumn] DEBUG: Called with idType=%s\n", idType))
  # Check if symbol.map has gene_id column
  if (is.null(symbol.map) || !is.data.frame(symbol.map) || !"gene_id" %in% colnames(symbol.map)) {
    # cat(sprintf("[.addUniprotColumn] DEBUG: Invalid symbol.map structure, returning as-is\n"))
    # Return as-is if invalid structure
    return(symbol.map);
  }

  org <- paramSet$data.org;
  # cat(sprintf("[.addUniprotColumn] DEBUG: Organism=%s\n", org))

  # If original ID type is uniprot, preserve the original uniprot IDs
  if (!is.null(idType) && idType == "uniprot") {
    # cat(sprintf("[.addUniprotColumn] DEBUG: Input type is uniprot, preserving original IDs\n"))
    # Check if symbol.map already has accession column (from .doGeneIDMapping with matrix output)
    if ("accession" %in% colnames(symbol.map)) {
      # cat(sprintf("[.addUniprotColumn] DEBUG: Using accession column for uniprot\n"))
      # Use the accession column which contains the original uniprot IDs
      symbol.map$uniprot <- symbol.map$accession;
    } else {
      # cat(sprintf("[.addUniprotColumn] DEBUG: Creating uniprot mapping from named vector\n"))
      # Create mapping from entrez IDs back to original uniprot IDs
      # mapped.ids contains the entrez IDs (named vector with original IDs as names)
      if (!is.null(names(mapped.ids))) {
        # Create a lookup: entrez -> original uniprot
        entrez_to_uniprot <- data.frame(
          gene_id = as.character(mapped.ids),
          uniprot = names(mapped.ids),
          stringsAsFactors = FALSE
        );
        # Remove duplicates, keeping first occurrence
        entrez_to_uniprot <- entrez_to_uniprot[!duplicated(entrez_to_uniprot$gene_id), ];

        # Match symbol.map gene_ids to get uniprot
        hit.inx <- match(as.character(symbol.map$gene_id), entrez_to_uniprot$gene_id);
        symbol.map$uniprot <- entrez_to_uniprot$uniprot[hit.inx];
      } else {
        # Fallback: query database
        symbol.map <- .queryUniprotFromDB(symbol.map, org);
      }
    }
    return(symbol.map);
  }

  # For other ID types, query the uniprot mapping database
  # cat(sprintf("[.addUniprotColumn] DEBUG: Querying database for uniprot mapping\n"))
  # Skip if organism is NA, custom, or uniprot mapping not applicable
  if (is.null(org) || org %in% c("NA", "na", "custom")) {
   # cat(sprintf("[.addUniprotColumn] DEBUG: Organism is NA/custom, setting uniprot to NA\n"))
    symbol.map$uniprot <- NA_character_;
    return(symbol.map);
  }

  symbol.map <- .queryUniprotFromDB(symbol.map, org);
  # cat(sprintf("[.addUniprotColumn] DEBUG: Finished querying database\n"))
  return(symbol.map);
}

# Helper to query uniprot from database
.queryUniprotFromDB <- function(symbol.map, org) {
  # cat(sprintf("[.queryUniprotFromDB] DEBUG: Querying entrez_uniprot table for org=%s\n", org))
  # Query uniprot mapping table
  uniprot.map <- tryCatch({
    queryGeneDB("entrez_uniprot", org);
  }, error = function(e) {
    cat(sprintf("[.queryUniprotFromDB] DEBUG: Error querying database: %s\n", e$message))
    NULL;
  });

  # If uniprot table exists and has required columns, do the mapping
  if (!is.null(uniprot.map) && is.data.frame(uniprot.map) &&
      "gene_id" %in% colnames(uniprot.map) && "accession" %in% colnames(uniprot.map)) {
    # cat(sprintf("[.queryUniprotFromDB] DEBUG: Found uniprot mapping table with %d rows\n", nrow(uniprot.map)))

    # Flatten vectors to avoid dimension errors
    gene_ids <- as.vector(symbol.map$gene_id);
    dim(gene_ids) <- NULL;
    uniprot_gene_ids <- as.vector(uniprot.map$gene_id);
    dim(uniprot_gene_ids) <- NULL;

    # Match gene_id to get uniprot accessions
    hit.inx <- match(gene_ids, uniprot_gene_ids);
    symbol.map$uniprot <- uniprot.map$accession[hit.inx];
    # cat(sprintf("[.queryUniprotFromDB] DEBUG: Mapped %d/%d genes to uniprot\n",
    #            sum(!is.na(symbol.map$uniprot)), nrow(symbol.map)))
  } else {
    # cat(sprintf("[.queryUniprotFromDB] DEBUG: Uniprot mapping table not found or invalid\n"))
    # If table doesn't exist or doesn't have required columns, add NA column
    symbol.map$uniprot <- NA_character_;
  }

  return(symbol.map);
}

queryGeneDB <- function(db.nm, org){
  if(org == "na"){
      print("Not available when organism is not specified");
      return(0);
  }
  # Session-level cache: SQLite gene tables are constant within a session
  cache.key <- paste0(".genedb_cache_", db.nm, "_", org);
  if (exists(cache.key, envir = .GlobalEnv)) {
    return(get(cache.key, envir = .GlobalEnv));
  }
  paramSet <- readSet(paramSet, "paramSet");
  if(db.nm == "custom" || org == "custom"){
    db.map <- ov_qs_read("anot_table.qs");
  }else{
    require('RSQLite');

    db.path <- paste(paramSet$sqlite.path, org, "_genes.sqlite", sep="")
    if (exists("ov_require_ref_sqlite", mode = "function")) ov_require_ref_sqlite(db.path);
    if(!PrepareSqliteDB(db.path, paramSet$on.public.web)){
      AddErrMsg("Sqlite database is missing, please check your internet connection!");
      return(0);
    }
    conv.db <- dbConnect(SQLite(), db.path);
    tbls <- dbListTables(conv.db)
    if(!db.nm %in% tbls){
        return(0);
    }
    db.map <- dbReadTable(conv.db, db.nm);
    dbDisconnect(conv.db); cleanMem();
  }
  # Don't cache custom tables (user-specific) or failed lookups
  if (!identical(db.map, 0) && db.nm != "custom" && org != "custom") {
    assign(cache.key, db.map, envir = .GlobalEnv);
  }
  return(db.map)
}

## ------------------------------------------------------------------
## Canonical Entrez -> UniProt resolution (one-to-many aware)
##
## The entrez_uniprot table is one gene_id -> MANY accessions (canonical
## Swiss-Prot + TrEMBL); it carries no "reviewed" flag. A plain match()/setNames
## returns whatever row sorts first, which is frequently a TrEMBL accession
## (e.g. TP53 7157 -> A0A087WT22 instead of P04637). These helpers pick a stable,
## canonical accession, optionally honouring accessions the user actually uploaded.
## ------------------------------------------------------------------

# Pick the best single accession for ONE gene from its accession vector.
# Priority: (1) an accession present in `prefer` (the user's dataset ids) wins;
# (2) classic 6-character Swiss-Prot-era accessions over 10-char TrEMBL ids;
# (3) O/P/Q prefixes (classic reviewed) then alphabetical, for determinism.
.paPickCanonicalUniprot <- function(accs, prefer = NULL) {
  accs <- accs[!is.na(accs) & nzchar(accs)]
  if (length(accs) == 0) {
    return(NA_character_)
  }
  if (!is.null(prefer) && length(prefer) > 0) {
    inpref <- accs[accs %in% prefer]
    if (length(inpref) > 0) {
      accs <- inpref
    }
  }
  if (length(accs) == 1) {
    return(accs)
  }
  six <- accs[nchar(accs) == 6]
  cand <- if (length(six) > 0) six else accs
  ord <- order(!grepl("^[OPQ]", cand), cand)
  cand[ord[1]]
}

# Vectorized canonical Entrez -> UniProt. Returns one accession per input entrez
# (NA where the gene is absent). `prefer` is an optional character vector of
# accessions to favour (typically the accessions in the user's uploaded data).
.paEntrez2UniprotCanonical <- function(entrez.vec, org, db.map = NULL, prefer = NULL) {
  if (is.null(db.map)) {
    db.map <- queryGeneDB("entrez_uniprot", org)
  }
  if (is.null(db.map) || !is.data.frame(db.map) || nrow(db.map) == 0 ||
      !all(c("gene_id", "accession") %in% colnames(db.map))) {
    return(rep(NA_character_, length(entrez.vec)))
  }
  by.gene <- split(as.character(db.map$accession), as.character(db.map$gene_id))
  # Reviewed (Swiss-Prot) accessions win over the length/prefix heuristic:
  # entrez_uniprot mixes reviewed and TrEMBL rows with no flag, and 6-char TrEMBL
  # ids can sort ahead of the reviewed entry (e.g. PLIN2: Q5SYF3 < Q99541).
  # entrez_swissprot carries the reviewed set; absent (non-human orgs) it is
  # skipped and the heuristic alone applies. User-uploaded ids (prefer) still win.
  sp.map <- queryGeneDB("entrez_swissprot", org)
  by.gene.sp <- if (is.data.frame(sp.map) && nrow(sp.map) > 0 &&
                    all(c("gene_id", "accession") %in% colnames(sp.map))) {
    split(as.character(sp.map$accession), as.character(sp.map$gene_id))
  } else NULL
  # Name lookups via match() instead of per-ID list[[name]] scans; "" never
  # matches a name with [[ (returns NULL), so it is excluded here too.
  ent <- as.character(entrez.vec)
  no.name <- !is.na(ent) & ent == ""
  gi <- match(ent, names(by.gene)); gi[no.name] <- NA_integer_
  si <- if (!is.null(by.gene.sp)) match(ent, names(by.gene.sp)) else rep(NA_integer_, length(ent))
  si[no.name] <- NA_integer_
  vapply(seq_along(ent), function(k) {
    if (is.na(gi[k])) return(NA_character_)
    a <- by.gene[[gi[k]]]
    if (!is.null(prefer) && any(a %in% prefer)) {
      a <- a[a %in% prefer]
    } else if (!is.null(by.gene.sp)) {
      sp <- a[a %in% (if (is.na(si[k])) NULL else by.gene.sp[[si[k]]])]
      if (length(sp) > 0) a <- sp
    }
    .paPickCanonicalUniprot(a, prefer)
  }, character(1), USE.NAMES = FALSE)
}

getEntrezTableName <- function(data.org, data.idType){
    if(data.org == "generic"){
        tblNm <- paste0("entrez_", data.idType);
    }else{
        tblNm <- "entrez";
    }
    return(tblNm);
}


doEntrez2SymbolMapping <- function(entrez.vec,data.org="NA", data.idType="NA"){

  if(data.idType == "symbol"){
    return(entrez.vec);
  }

  if(data.org == "NA"){
    paramSet <- readSet(paramSet, "paramSet");
    data.org <- paramSet$data.org;
    if(data.idType == "NA"){
      data.idType <- paramSet$data.idType;
    }
    if(!is.null(data.idType) && data.idType == "symbol"){
      return(entrez.vec);
    }
  }

  if(is.null(data.org) || data.org == "NA" || data.org == "na"){
    return(entrez.vec); # org unresolved - nothing to map against
  }

  # Map Entrez IDs to symbols via entrez database
  entrez.db <- queryGeneDB("entrez", data.org);
  entrez.db[] <- lapply(entrez.db, as.character)

  hit.inx <- match(entrez.vec, entrez.db[, "gene_id"]);
  symbols <- entrez.db[hit.inx, "symbol"];

  # If no symbol found, use Entrez ID itself
  na.inx <- is.na(symbols);
  symbols[na.inx] <- entrez.vec[na.inx];

  return(symbols);
}

# PROTEOMICS: UniProt-centric ID mapping
doUniprot2SymbolMapping <- function(uniprot.vec, data.org="NA", data.idType="NA"){

  if(data.idType == "symbol"){
    return(uniprot.vec); # nothing to do
  }

  if(data.org == "NA" && data.idType=="NA"){
    paramSet <- readSet(paramSet, "paramSet");
    data.org <- paramSet$data.org;
    data.idType <- paramSet$data.idType;

    # Check if phospho data - strip site info before mapping
    is_phospho <- (!is.null(paramSet$data.type) && paramSet$data.type == "phospho")
    if (is_phospho) {
      # For phospho data, strip site information to get base UniProt ID
      original.ids <- uniprot.vec
      uniprot.vec <- sapply(strsplit(as.character(uniprot.vec), "_"), function(x) x[1])
    }
  }

  # no organism (none confirmed, or none in the session: data.org NULL, NA or "NA") - there is no table to map with
  if(is.null(data.org) || length(data.org) == 0 || is.na(data.org[1]) || tolower(data.org[1]) %in% c("na", "")){
    return(uniprot.vec); # nothing to do
  }

  # Step 1: UniProt -> Entrez (via entrez_uniprot table)
  uniprot.map <- queryGeneDB("entrez_uniprot", data.org);
  uniprot.map[] <- lapply(uniprot.map, as.character)

  hit.inx <- match(uniprot.vec, uniprot.map[, "accession"]);
  entrez.ids <- uniprot.map[hit.inx, "gene_id"];

  # Step 2: Entrez -> Symbol (via entrez table)
  entrez.db <- queryGeneDB("entrez", data.org);
  entrez.db[] <- lapply(entrez.db, as.character)

  entrez.hit <- match(entrez.ids, entrez.db[, "gene_id"]);
  symbols <- entrez.db[entrez.hit, "symbol"];

  # If no symbol found, use UniProt ID itself
  na.inx <- is.na(symbols);
  symbols[na.inx] <- uniprot.vec[na.inx];
  return(symbols);
}
# note, entrez.vec could contain NA / NULL - cannot rely on rownames
doEntrezIDAnot <- function(entrez.vec,
                           data.org   = "NA",
                           data.idType = "NA") {
  # NOTE: Despite the name, this now handles UniProt IDs (central ID for proteomics)
  # Kept function name for backward compatibility
  return(doUniprotIDAnot(entrez.vec, data.org, data.idType));
}

# PROTEOMICS: UniProt-centric ID annotation
doUniprotIDAnot <- function(uniprot.vec,
                            data.org   = "NA",
                            data.idType = "NA") {

  # Store original IDs for phospho data
  original.ids <- uniprot.vec

  if (data.org == "NA" && data.idType == "NA") {
    paramSet  <- readSet(paramSet, "paramSet")
    data.org  <- paramSet$data.org
    data.idType <- paramSet$data.idType

    # Check if phospho data - strip site info before annotation
    is_phospho <- (!is.null(paramSet$data.type) && paramSet$data.type == "phospho")
    if (is_phospho) {
      # For phospho data, strip site information to get base UniProt ID
      uniprot.vec <- sapply(strsplit(as.character(uniprot.vec), "_"), function(x) x[1])
    }
  }

  if (tolower(data.org) == "na") {
    # No organism context - fall back to a dummy annotation frame
    return(data.frame(
      gene_id = original.ids,
      symbol  = original.ids,
      name    = rep("NA", length(original.ids)),
      stringsAsFactors = FALSE
    ))
  }

  ## -- 2 - database lookup ---------------------------------------------------
  # Flatten vectors to avoid dimension errors in match()
  uniprot.vec <- as.vector(uniprot.vec)
  dim(uniprot.vec) <- NULL

  # Step 1: UniProt -> Entrez (via entrez_uniprot table)
  uniprot.map <- queryGeneDB("entrez_uniprot", data.org)
  uniprot.map[] <- lapply(uniprot.map, as.character)

  accession_col <- as.vector(uniprot.map[, "accession"])
  dim(accession_col) <- NULL

  hit.inx   <- match(uniprot.vec, accession_col)
  entrez.ids <- uniprot.map[hit.inx, "gene_id"]

  # Step 2: Entrez -> Symbol/Name (via entrez table)
  entrez.db <- queryGeneDB("entrez", data.org)
  entrez.db[] <- lapply(entrez.db, as.character)

  entrez.hit <- match(entrez.ids, entrez.db[, "gene_id"])

  # Build annotation matrix
  anot.mat <- data.frame(
    gene_id = uniprot.vec,  # Use UniProt as gene_id (central ID)
    symbol = entrez.db[entrez.hit, "symbol"],
    name = entrez.db[entrez.hit, "name"],
    stringsAsFactors = FALSE
  )

  # Fill NAs with UniProt ID
  na.inx <- is.na(anot.mat$symbol)
  anot.mat$symbol[na.inx] <- uniprot.vec[na.inx]
  na.inx <- is.na(anot.mat$name)
  anot.mat$name[na.inx] <- "NA"

  ## -- 3 - fill NAs with original IDs ---------------------------------------
  na.inx <- is.na(hit.inx)
  anot.mat[na.inx, "gene_id"] <- original.ids[na.inx]
  anot.mat[na.inx, "symbol"]  <- original.ids[na.inx]
  anot.mat[na.inx, "name"]    <- "NA"

  # Use original IDs (including site info) as gene_id for phospho data
  # This ensures visual analytics can highlight the correct phosphosite nodes
  anot.mat$gene_id <- original.ids

  rownames(anot.mat) <- NULL
  return(anot.mat)
}


doIdMappingGeneric <- function(orig.vec, gene.map, colNm1, colNm2, type="vec"){

  # Flatten vectors to avoid dimension errors in match()
  orig.vec <- as.vector(orig.vec)
  dim(orig.vec) <- NULL
  col_vec <- as.vector(gene.map[, colNm1])
  dim(col_vec) <- NULL

  hit.inx <- match(orig.vec, col_vec);
  if(colNm2 =="symbol"){
    if(!colNm2 %in% colnames(gene.map)){
        colnames(gene.map)[which(colnames(gene.map) == "accession")] <- "symbol";
    }
  }
  if(type == "vec"){
  result.vec <- gene.map[hit.inx, colNm2];
  
  # if not gene symbol, use id by itself
  na.inx <- is.na(result.vec);
  result.vec[na.inx] <- orig.vec[na.inx];
  return(result.vec);
  }else{
  na.inx <- is.na(hit.inx);
  anot.mat <- gene.map[hit.inx,];
  anot.mat[na.inx, "symbol"] <- orig.vec[na.inx];
  anot.mat[na.inx, "name"] <- orig.vec[na.inx];
  return(anot.mat);
  }
}

##########################################
############# private utility methods #### 
##########################################

firstup <- function(x) {
  substr(x, 1, 1) <- toupper(substr(x, 1, 1))
  x
}
