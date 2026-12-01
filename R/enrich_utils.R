# Open a device that matches the requested format.
#
# The filename already honoured `format` (paste0(imgName, ".", format)) while the device was
# always png(), so asking for a PDF produced a PNG carrying a .pdf name. The export control
# reads formals() to decide what to offer, so it advertised PDF and delivered a broken file.
#
# dpi is deliberately dropped to 72 for vector formats: Cairo treats dpi on a vector device as
# a scale against 72, so passing 300 there renders an 8x6in page at 1.92x1.44in and the plot
# dies with "figure margins too large".
.ov_open_fig_dev <- function(file, width, height, dpi = 150, format = "png") {
  fmt <- if (is.null(format) || !nzchar(format[1])) "png" else tolower(format[1])
  if (fmt == "png") {
    png(file, width = width, height = height, units = "in", res = dpi,
        type = "cairo", bg = "white")
    return(invisible(NULL))
  }
  vec <- fmt %in% c("pdf", "svg", "ps", "eps", "postscript")
  Cairo::Cairo(file = file, width = width, height = height, unit = "in",
               dpi = if (vec) 72 else dpi, type = fmt, bg = "white")
  invisible(NULL)
}

##################################################
## R script for ProteoAnalyst
## Description: Functions for enrichment analysis (GSEA and ORA)
## Authors:
## G. Zhou, guangyan.zhou@mail.mcgill.ca
## Jeff Xia, jeff.xia@mcgill.ca
###################################################

# Convert a vector of UniProt accessions (or Entrez IDs) to gene symbols.
# Used by every consumer of an enrichment hit list (network, heatmap viewer,
# ridgeline) so the user sees readable symbols instead of accessions. Handles
# phosphosite (`_S_123`) and isoform (`-2`) suffixes by stripping them before
# the UniProt -> Entrez lookup. Falls through to direct Entrez mapping when
# the input vector is mostly numeric (already-Entrez).
# Original copy lived inside utils_enrichnet.R::my.enrich.net; pulled to
# top-level so heatmap + ridgeline can share the same mapping.
convert.uniprot.to.symbols <- function(uniprot.ids, org) {
  if (length(uniprot.ids) == 0) return(character(0))
  is.entrez.like <- mean(grepl("^[0-9]+$", uniprot.ids)) > 0.9
  if (is.entrez.like) {
    return(doEntrez2SymbolMapping(uniprot.ids, org, "entrez"))
  }
  normalized.ids <- sub("_[A-Z]_\\d+$", "", uniprot.ids)  # phosphosite suffix
  normalized.ids <- sub("-\\d+$", "", normalized.ids)     # isoform suffix
  normalized.ids <- trimws(normalized.ids)
  uniprot.map <- queryGeneDB("entrez_uniprot", org)
  hit.inx <- match(normalized.ids, uniprot.map[, "accession"])
  entrez.ids <- uniprot.map[hit.inx, "gene_id"]
  doEntrez2SymbolMapping(entrez.ids, org, "entrez")
}

.performEnrichAnalysis <- function(dataSet, file.nm, fun.type, ora.vec, vis.type){

  dataSet <<- dataSet;

  msgSet <- readSet(msgSet, "msgSet");
  paramSet <- readSet(paramSet, "paramSet");
  require(dplyr)

  # prepare lib
  setres <- .loadEnrichLib(fun.type, paramSet)
  current.featureset <- setres$current.featureset;
  current.setids <<- setres$current.setids

  # prepare query
  ora.nms <- names(ora.vec);

  if(is.null(ora.nms)){
    ora.nms <- ora.vec;
    names(ora.vec) <- ora.vec;
  }

  # Check if ora.vec already contains Entrez IDs (all numeric).
  # When the JS sends node.entrez directly, no conversion is needed at all.
  non_na_vec <- ora.vec[!is.na(ora.vec)]
  is.entrez.like <- length(non_na_vec) > 0 && mean(grepl("^[0-9]+$", non_na_vec)) >= 0.8

  if (is.entrez.like) {
    # Already Entrez -- resolve symbols for display; no UniProt round-trip needed.
    ora.nms <- doEntrez2SymbolMapping(ora.vec, paramSet$data.org, "entrez");
    na.inx <- is.na(ora.vec);
    ora.vec <- ora.vec[!na.inx];
    ora.nms <- ora.nms[!na.inx];
  } else {
    # IDs are UniProt -- convert to Entrez for pathway matching.
    # Normalize: strip phosphosite suffixes (Q9D1F4_T_247 -> Q9D1F4) and isoforms.
    normalized.ora.vec <- sub("_[A-Z]_\\d+$", "", trimws(ora.vec));
    normalized.ora.vec <- sub("-\\d+$", "", normalized.ora.vec);

    uniprot.map <- queryGeneDB("entrez_uniprot", paramSet$data.org);
    hit.inx <- match(normalized.ora.vec, uniprot.map[, "accession"]);
    entrez.vec <- uniprot.map[hit.inx, "gene_id"];
    sym.vec    <- doEntrez2SymbolMapping(entrez.vec, paramSet$data.org, "entrez");

    na.inx <- is.na(entrez.vec);
    ora.vec <- entrez.vec[!na.inx];
    ora.nms <- sym.vec[!na.inx];
  }
  
  # A protein LIST is tested as the user said it is (SetListEnrichInput): a complete ranked list against
  # the whole list, a significant list against the proteins tested in the study when they were given
  # (ReadUniverseFile), else against the library.
  list.bg <- NULL;
  if(identical(paramSet$anal.type, "proteinlist")){
    list.bg <- .paListBackground(paramSet, ora.vec);
    if(isTRUE(list.bg$refused)){
      .paListRefuse(list.bg$msg);
      return(0);
    }
    q.input <- length(unique(ora.vec[!is.na(ora.vec)]));
    q.untested <- 0L;
    if(!is.null(list.bg$universe)){
      # query proteins that are not among the proteins tested (a protein in no library set is not "untested")
      q.untested <- sum(!unique(ora.vec[!is.na(ora.vec)]) %in% list.bg$universe);
      # the universe is the tested proteins that are in the library; a set counts only its tested members,
      # and so does the query
      current.featureset <- lapply(current.featureset, function(x){x[x %in% list.bg$universe]});
      current.universe <- unique(unlist(current.featureset, use.names=FALSE));
      keep.inx <- !is.na(ora.vec) & !duplicated(ora.vec) & ora.vec %in% current.universe;
      ora.vec <- ora.vec[keep.inx];
      ora.nms <- ora.nms[keep.inx];
    }else{
      current.universe <- unique(unlist(current.featureset));
    }
  }else if(paramSet$universe.opt == "library"){
    current.universe <- unique(unlist(current.featureset));
  }else{
    # cut to the universe to uploaded features
    if(paramSet$anal.type == "onedata"){
      data.anot <- .get.annotated.data();
      current.universe <- rownames(data.anot);
    }else if(paramSet$anal.type == "metadata"){
      inmex <- ov_qs_read("inmex_meta.qs");
      current.universe <- rownames(inmex$data);
    }else{
      if(!is.null(paramSet$backgroundUniverse)){
        current.universe <- paramSet$backgroundUniverse;
      }else{
        current.universe <- unique(unlist(current.featureset));
      }
    }
  }
  
  # The uploaded-data universe can be in the platform ID space (e.g. UniProt
  # accessions for proteomics) while the pathway sets are Entrez. Convert it
  # so the pathway/universe intersection below compares like with like --
  # otherwise every pathway empties out and phyper() gets a NULL hit count.
  univ.non.na <- current.universe[!is.na(current.universe)]
  univ.entrez.like <- length(univ.non.na) > 0 && mean(grepl("^[0-9]+$", univ.non.na)) >= 0.8
  if (!univ.entrez.like && is.null(list.bg)) {
    norm.univ <- sub("_[A-Z]_\\d+$", "", trimws(current.universe))
    norm.univ <- sub("-\\d+$", "", norm.univ)
    uniprot.map <- queryGeneDB("entrez_uniprot", paramSet$data.org)
    univ.entrez <- uniprot.map[match(norm.univ, uniprot.map[, "accession"]), "gene_id"]
    univ.entrez <- unique(univ.entrez[!is.na(univ.entrez)])
    if (length(univ.entrez) > 0) {
      current.universe <- univ.entrez
    }
  }

  # The draws are the query proteins inside the universe. With the library as background a query protein that is in
  # no set of the library can never be a hit, and counting it as a draw inflated every Expected count and deflated
  # every p-value (a KEGG test of 129 proteins, 45 of them in no KEGG pathway, had its Expected 1.5 times too large);
  # the universe is the library's proteins, so the query is its proteins among them, as the measured background above
  # and MetaboAnalyst and OmicsNet count. With the measured proteins as background the query is already among them.
  in.univ <- !is.na(ora.vec) & ora.vec %in% current.universe;
  ora.vec <- ora.vec[in.univ];
  ora.nms <- ora.nms[in.univ];

  # Persist the actual post-mapping universe used by the test.  The analysis
  # summary previously knew the universe choice but could report its size as NA
  # for ordinary one-dataset ORA runs because this local vector was never saved.
  if (!is.null(list.bg)) {
    # backgroundUniverse stays what the user uploaded (ReadUniverseFile); what this run used is recorded beside it
    paramSet <- .paListRecordRun(paramSet, list.bg, "ora", q.input, length(ora.vec), length(current.universe),
                                 query.untested = q.untested)
  } else {
    paramSet$backgroundUniverse <- unique(current.universe)
    paramSet$universe.opt.readable <- if (identical(paramSet$universe.opt, "library")) {
      "Gene Set Library"
    } else {
      "Uploaded Data (measured features)"
    }
  }
  saveSet(paramSet, "paramSet")

  # also make sure pathways only contain features measured in experiment
  #if(!is.null(dataSet$data.anot)){
   if(file.exists("data.anot.qs")){
    current.featureset <- lapply(current.featureset, function(x){x[x %in% current.universe]})
  }
  # A pathway of fewer than two (measured) members is not tested: one protein cannot be "enriched". Filtered by size
  # alone, before any test, so the family the p-values are adjusted over never depends on the hits (the same family
  # as the KEGG pathway-maps table, CalculateEnzymePathwayOra).
  current.featureset <- current.featureset[lengths(current.featureset) >= 2]
  if (!is.null(list.bg)) {
    paramSet$enrich.used$sets.tested <- length(current.featureset)
    saveSet(paramSet, "paramSet")
  }

  if (length(current.featureset) == 0) {
    msgSet$current.msg <- "No pathway overlaps with the measured features; unable to compute enrichment.";
    saveSet(msgSet, "msgSet");
    return(0);
  }
  if (length(ora.vec) == 0) {
    msgSet$current.msg <- "None of the query proteins is in a set of the enrichment library; unable to compute enrichment.";
    saveSet(msgSet, "msgSet");
    return(0);
  }

  # prepare for the result table
  set.size<-length(current.featureset);
  res.mat<-matrix(0, nrow=set.size, ncol=5);
  rownames(res.mat)<-names(current.featureset);
  colnames(res.mat)<-c("Total", "Expected", "Hits", "Pval", "FDR");

  q.size<-length(ora.vec);

  # get the matched query for each pathway
  hits.query <- lapply(current.featureset,
                       function(x) {
                         ora.nms[ora.vec%in%unlist(x)];
                       }
  );

  # hits.query already contains gene symbols -- no reverse mapping needed.

  ov_qs_save(hits.query, "hits_query.qs");

  names(hits.query) <- names(current.featureset);
  hit.num<-unlist(lapply(hits.query, function(x){length(unique(x))}), use.names=FALSE);
  
  gene.vec <- current.universe;
  sym.vec <- doEntrez2SymbolMapping(gene.vec, paramSet$data.org, paramSet$data.idType);
  # Build a named lookup once (entrez -> symbol) so each pathway query is O(k)
  # where k = pathway size, not O(universe_size).
  univ.sym.map <- setNames(sym.vec, gene.vec);
  current.featureset.symb <- lapply(current.featureset, function(x) {
    hits <- intersect(as.character(x), gene.vec);
    univ.sym.map[hits];
  });

  # total unique gene number
  uniq.count <- length(current.universe);
  
  # unique gene count in each pathway
  set.size <- unlist(lapply(current.featureset, length));
  
  res.mat[,1]<-set.size;
  res.mat[,2]<-q.size*(set.size/uniq.count);
  res.mat[,3]<-hit.num;
  
  # use lower.tail = F for P(X>x)
  raw.pvals <- phyper(hit.num-1, set.size, uniq.count-set.size, q.size, lower.tail=F);
  # Replace NaN values with 1
  raw.pvals[is.nan(raw.pvals)] <- 1
  
  res.mat[,4]<- raw.pvals;
  res.mat[,5] <- p.adjust(raw.pvals, "fdr");
  
  # now, clean up result, synchronize with hit.query
  # Drop pathways with too few query hits. The threshold mirrors the
  # RIDGE_MIN_HITS=3L convention in utils_ridgeline.R so EVERY enrichment
  # surface (enr.mat, hits_query, enrichment_<lib>.csv/.json, ridgeline)
  # shows the same pathway set. This is applied AFTER p.adjust() above, so
  # FDR is still computed over all tested gene sets (multiple-testing
  # correction is unchanged) -- we only filter the DISPLAYED/exported set.
  min.hits <- 3L;
  keep.inx <- hit.num >= min.hits;
  if(sum(keep.inx) == 0){
    # Filtering to >=min.hits would empty the result; fall back to the
    # previous (hits>0) behaviour so the step does not blow up / blank.
    message("[performEnrichAnalysis] no pathway has >= ", min.hits,
            " query hits; keeping all pathways with >=1 hit.");
    keep.inx <- hit.num > 0;
  }
  res.mat <- res.mat[keep.inx,,drop = F];
  hits.query <- hits.query[keep.inx];
  # Re-save the >=min.hits filtered hit list so hits_query.qs on disk matches
  # the exported enr.mat/csv/json (the earlier save held the unfiltered list).
  ov_qs_save(hits.query, "hits_query.qs");

  # one set left is a result too: it was treated as no result and no table was written
  if(nrow(res.mat)> 0){
    # order by p value
    ord.inx<-order(res.mat[,4]);
    res.mat <- signif(res.mat[ord.inx,,drop=FALSE],3);
    hits.query <- hits.query[ord.inx];
    
    res.mat.all <- as.data.frame(res.mat);
    res.mat.all$Pathway <- rownames(res.mat);
    res.mat.all$features <- rep("NA",nrow(res.mat))
    # Add comma-separated values to the data frame (vectorized form of the
    # per-name loop: each matching row gets hits.query[[name]], i.e. the first
    # list element with that name; "" never matches by name so it gives "").
    feat.pw <- res.mat.all$Pathway
    feat.rows <- which(!is.na(feat.pw) & feat.pw %in% names(hits.query))
    feat.pos <- match(feat.pw[feat.rows], names(hits.query))
    feat.pos[feat.pw[feat.rows] == ""] <- NA
    res.mat.all[feat.rows, "features"] <- vapply(feat.pos, function(k) {
      if (is.na(k)) "" else paste(hits.query[[k]], collapse = ",")
    }, character(1))
    
    res.mat.all <- res.mat.all[which(res.mat.all$features != "NA"), ];
    res.mat.all$Pathway <- NULL;
    pws <- rownames(res.mat[which(res.mat.all$features != "NA"), , drop=FALSE]) 
    fun.ids2 <- as.vector(setres$current.setids[pws]) 
    resTable.all <- data.frame(Pathway = pws, ID = fun.ids2, res.mat.all)

    csv.nm <- paste(file.nm, ".csv", sep="");
    #print(paste(csv.nm, "=====", "enrichAnalysis"));
    write.csv(resTable.all, file=csv.nm, row.names=F);

    imp.inx <- res.mat[,4] <= 0.05;
    imp.inx[is.na(imp.inx)] <- F

    if(sum(imp.inx) < 20){ # too little left, give the top ones
      topn <- ifelse(nrow(res.mat) > 20, 20, nrow(res.mat));
      res.mat <- res.mat[1:topn,,drop=FALSE];
      hits.query <- hits.query[1:topn];
      fdr.listed <- as.numeric(res.mat[, "FDR"]);
    }else{
      res.mat <- res.mat[imp.inx,,drop=FALSE];
      hits.query <- hits.query[imp.inx];
      # the adjusted p-value of every set of the listing, kept before the cap below: enr.mat.qs holds what the page shows, and a figure that says how many sets pass reads this
      fdr.listed <- as.numeric(res.mat[, "FDR"]);
      if(sum(imp.inx) > 120){
        # now, clean up result, synchronize with hit.query
        res.mat <- res.mat[1:120,,drop=FALSE];
        hits.query <- hits.query[1:120];
      }
    }
  }else{
    # msgSet$current.msg <- "No overlap between queried features and pathway library!"
    saveSet(msgSet, "msgSet");
    return(0);
  }
  
  # Check for and handle duplicate row names in enr.mat
  if(any(duplicated(rownames(res.mat)))) {
    res.mat <- res.mat[!duplicated(rownames(res.mat)), ]
    hits.query <- hits.query[match(rownames(res.mat), names(hits.query))]
  } else {
    res.mat <- res.mat
  }

  resTable <- data.frame(Pathway=rownames(res.mat), res.mat);

  # msg("[EnrichAnalysis] Saving enr.mat.qs to: ", getwd())
  # msg("[EnrichAnalysis] res.mat dimensions: ", nrow(res.mat), " x ", ncol(res.mat))
  res.saved <- res.mat; attr(res.saved, "fdr.listed") <- fdr.listed;   # the matrix is the page's sets; the attribute is the whole listing's FDRs (WfPlotOraBubble says how many pass from it)
  ov_qs_save(res.saved, "enr.mat.qs");

  # Verify file was written
  if (file.exists("enr.mat.qs")) {
  } else {
  }


  # write json
  # hits.query was converted to UniProt accessions upstream (for the
  # enrichment-network's reverse-mapping flow). The heatmap + ridgeline
  # viewers display these per-pathway hit lists directly, so accessions
  # like P12345 are not human-readable. Map them back to gene symbols for
  # the JSON payload; keep the original ID when the lookup misses (rare
  # for canonical UniProts but possible for obsolete/private IDs).
  # hits.query already holds gene symbols -- use them directly.
  fun.anot <- lapply(hits.query, function(syms) unname(syms));
  total <- resTable$Total; if(length(total) ==1) { total <- matrix(total) };
  fun.pval <- resTable$Pval; if(length(fun.pval) ==1) { fun.pval <- matrix(fun.pval) };
  fun.padj <- resTable$FDR; if(length(fun.padj) ==1) { fun.padj <- matrix(fun.padj) };
  #print(resTable$Hits);
  hit.num <- paste0(resTable$Hits,"/",resTable$Total); if(length(hit.num) ==1) { hit.num <- matrix(hit.num) };
  fun.ids <- as.vector(setres$current.setids[resTable$Pathway]); 
  
  resTable$IDs <- fun.ids;
  if(length(fun.ids) ==1) { fun.ids <- matrix(fun.ids) };
  json.res <- list(
    fun.link = setres$current.setlink[1],
    fun.anot = fun.anot,
    fun.ids = fun.ids,
    fun.pval = fun.pval,
    fun.padj = fun.padj,
    hit.num = hit.num,
    total= total
  );
  json.mat <- rjson::toJSON(json.res);
  json.nm <- paste(file.nm, ".json", sep="");
  
  sink(json.nm)
  cat(json.mat);
  sink();
  
  # write csv
  fun.hits <<- hits.query;
  fun.pval <<- fun.pval;
  hit.num <<- resTable$Hits;
  #csv.nm <- paste(file.nm, ".csv", sep="");  
  #print(csv.nm)  
  #fast.write(resTable, file=csv.nm, row.names=F);
  paramSet$partialToBeSaved <- c(paramSet$partialToBeSaved, c(json.nm))
  
  imgSet <- readSet(imgSet, "imgSet");
  rownames(resTable) <- NULL;
  imgSet$enrTables[[vis.type]] <- list()
  imgSet$enrTables[[vis.type]]$table <- resTable;
  imgSet$enrTables[[vis.type]]$library <- fun.type
  imgSet$enrTables[[vis.type]]$algo <- "Overrepresentation Analysis"

    imgSet$enrTables[[vis.type]]$current.featureset <- current.featureset;
    imgSet$enrTables[[vis.type]]$hits.query <- hits.query;
    imgSet$enrTables[[vis.type]]$current.setids <- current.setids;
    imgSet$enrTables[[vis.type]]$res.mat<- res.mat;
    imgSet$enrTables[[vis.type]]$current.featureset.symb <- current.featureset.symb;
  
    saveSet(imgSet, "imgSet");
  saveSet(paramSet, "paramSet");
  
  saveSet(msgSet, "msgSet");
  return(1);
}

.loadEnrichLib <- function(fun.type, paramSet){
  #if custom return here.
  if(fun.type == "custom"){
    return(.loadCustomEnrichLib(fun.type, paramSet));
  }

  # Build compartment library dynamically from localization data
  if(fun.type == "compartment"){
    return(.loadCompartmentEnrichLib(paramSet));
  }

  if(paramSet$data.org == "generic"){
    folderNm <- paramSet$data.idType;
  }else{
    folderNm <- paramSet$data.org;
  }

  # For KEGG, prefer the jointpa genetic library from MetaboAnalyst when available
  if(fun.type == "kegg" && !is.null(paramSet$jointpa.lib.path)){
    jointpa.file <- paste0(paramSet$jointpa.lib.path, folderNm, ".qs");
    if(file.exists(jointpa.file)){
      cache.key <- paste0(".enrichlib_cache_jointpa_", folderNm);
      if (exists(cache.key, envir = .GlobalEnv)) {
        return(get(cache.key, envir = .GlobalEnv));
      }
      res <- .loadJointpaGeneticLib(jointpa.file);
      assign(cache.key, res, envir = .GlobalEnv);
      return(res);
    }
  }

  # Check session-level in-memory cache before hitting disk
  cache.key <- paste0(".enrichlib_cache_", fun.type, "_", folderNm);
  if (exists(cache.key, envir = .GlobalEnv)) {
    return(get(cache.key, envir = .GlobalEnv));
  }

  if(exists("api.lib.path")){
    lib.path <- api.lib.path;
  }else{
    lib.path <- paramSet$lib.path;
  }

  my.path <- .get.pa.org.lib.path(lib.path, folderNm, paste0(fun.type, ".rds"));
  if(!paramSet$on.public.web && !file.exists(platform.path)){
    nmdb <- basename(my.path);
    download.file(my.path, destfile = nmdb, method="libcurl", mode = "wb");
    my.path <- nmdb;
  }

  if (!file.exists(my.path)) {
    AddErrMsg(paste0("[EnrichLib] Library file not found: ", my.path));
    return(0);
  }

  # Session cache keyed by the resolved .rds path. The same library is loaded
  # several times per pass (ORA + ridgeline, and once per re-run), and large
  # libraries like GO:BP are slow to readRDS + post-process. Caching the fully
  # processed result avoids the redundant disk read. Stored in an option (NOT
  # .GlobalEnv) so it is never serialized by save.image()/Rload.RData -- keeps
  # the project save small and survives Rserve reconnect cleanly (empty after
  # a fresh session, repopulated on demand).
  .lib.cache <- getOption("ov.enrichlib.cache");
  if (is.null(.lib.cache)) {
    .lib.cache <- new.env(parent = emptyenv());
    options(ov.enrichlib.cache = .lib.cache);
  }
  if (!is.null(.lib.cache[[my.path]])) {
    res <- .lib.cache[[my.path]];
    # Preserve the on-disk side-effect downstream consumers read.
    ov_qs_save(res$current.featureset, "current_featureset.qs");
    return(res);
  }

  my.lib <- tryCatch(
    readRDS(my.path),
    error = function(e) {
      stop("[EnrichLib] Failed to read library file: ", my.path, " | ", conditionMessage(e))
    }
  );

  if(substr(fun.type, 0, 2)=="go"){
    if(is.null(names(my.lib))){ # some go lib does not give names
      names(my.lib) <- c("link", "term", "sets");
    }
  }

  current.featureset <- my.lib$sets;
  # A library whose members are locus tags (the KEGG sets of fly and worm: "Dmel_CG10160", "CELE_C01B4.6") cannot meet a query in Entrez
  # ids, which every query here is: no set overlapped the query and the enrichment returned nothing. The members are translated to
  # Entrez ids through the organism's locus-tag table, the one the id mapping of an uploaded list already uses.
  current.featureset <- .entrezFromLocusTags(current.featureset, lib.path, folderNm);
  #remove empty pathways
  keep.inx <- lapply(current.featureset,length)>0
  current.featureset <- current.featureset[keep.inx]
  my.lib$term <- my.lib$term[keep.inx]
  set.ids<- names(current.featureset);
  names(set.ids) <- names(current.featureset) <- my.lib$term;

  if(substr(fun.type, 0, 2)=="go"){
    names(current.featureset) = firstup(names(current.featureset))
    names(current.featureset) = gsub("-", "_", names(current.featureset))
    names(set.ids) = firstup(names(set.ids));
    names(set.ids) = gsub("-", "_", names(set.ids));
  }
  set.nms <- .uniqueSetNames(names(current.featureset), set.ids);
  names(current.featureset) <- names(set.ids) <- set.nms;
  ov_qs_save(current.featureset, "current_featureset.qs");
  res <- list();
  res$current.setlink <- my.lib$link;
  res$current.setids <- set.ids;
  res$current.featureset <- current.featureset;

  assign(cache.key, res, envir = .GlobalEnv);
  return(res);
}

# A gene-set library's names, each one unique, so that a set is one set wherever it is looked up by name (its hits, its id, its row,
# the GSEA results). The KEGG library repeats 9 names (the subtitles of "Autophagy - animal" and "Autophagy - other" are cut off) and
# Reactome 6: the second set of a name took the first one's id and member list in the table, or was dropped. A repeated name is
# followed by the set's id.
.uniqueSetNames <- function(nms, ids){
  dup <- duplicated(nms) | duplicated(nms, fromLast = TRUE);
  nms[dup] <- paste0(nms[dup], " (", unname(ids[dup]), ")");
  nms;
}

# The members of a gene-set library as Entrez ids. A library already in Entrez ids (any member is a plain number) is returned as it
# is, and so is one for an organism with no locus-tag table (data/<org>/locustag.rds: names are locus tags, values Entrez ids) or
# whose members the table does not hold. A tag the table does not hold is left out of its set; the set names are kept.
.entrezFromLocusTags <- function(sets, lib.root, org){
  ids <- unique(unlist(sets, use.names = FALSE));
  if (length(ids) == 0 || any(grepl("^[0-9]+$", ids))) return(sets);
  lt.file <- .get.pa.org.lib.path(lib.root, org, "locustag.rds");
  if (!file.exists(lt.file)) return(sets);
  lt <- tryCatch(readRDS(lt.file), error = function(e) NULL);
  if (is.null(lt) || length(lt) == 0 || !any(ids %in% names(lt))) return(sets);
  message("[EnrichLib] ", org, ": ", sum(ids %in% names(lt)), " of ", length(ids), " locus tags of the library translated to Entrez ids");
  lapply(sets, function(s){
    e <- unname(lt[as.character(s)]);
    unique(as.character(e[!is.na(e)]));
  });
}

# Load MetaboAnalyst jointpa genetic .qs file and return the same structure as .loadEnrichLib()
# jointpa mset.list: keyed by pathway IDs, values = space-separated "hsa:1234" gene ID strings
# jointpa path.ids: named by pathway names, values = pathway IDs
.loadJointpaGeneticLib <- function(file.path) {
  jlib <- tryCatch(
    ov_qs_read(file.path),
    error = function(e) {
      stop("[JointpaLib] Failed to read: ", file.path, " | ", conditionMessage(e))
    }
  );

  # Reverse path.ids: pathway_ID -> pathway_name
  rev.ids <- setNames(names(jlib$path.ids), jlib$path.ids);

  # Parse mset.list: each entry is a character vector of space-separated KEGG ID groups
  # Strip "org:" prefix, filter out "cpd:" entries and NAs, deduplicate
  sets <- lapply(jlib$mset.list, function(x) {
    ids <- unlist(strsplit(x, " ", fixed = TRUE));
    ids <- ids[!is.na(ids)];
    ids <- ids[!grepl("^cpd:", ids, perl = TRUE)];
    ids <- unique(gsub("^[a-z]+:", "", ids, perl = TRUE));
    ids[nchar(ids) > 0]
  });
  # sets is keyed by pathway IDs; term = pathway names (parallel)
  term <- rev.ids[names(sets)];

  keep.inx <- sapply(sets, length) > 0;
  sets <- sets[keep.inx];
  term <- term[keep.inx];

  set.ids <- names(sets);  # pathway IDs
  names(set.ids) <- names(sets) <- term;  # re-key by pathway names

  ov_qs_save(sets, "current_featureset.qs");
  res <- list();
  res$current.setlink <- "https://www.genome.jp/dbget-bin/www_bget?pathway+";
  res$current.setids <- set.ids;
  res$current.featureset <- sets;
  return(res);
}

GetRidgePlot <- function(dataName, imgNm = "abc", dpi=96, format="png", fun.type = "kegg", ridgeType = "ora", ridgeColor = "teal", gseaRankOpt="", sigLevel = 0.05, pwNum=20, inx = 1){
    dataSet <- readDataset(dataName);
    return(compute.ridgeline(dataSet, imgNm, dpi, format, fun.type, ridgeType, ridgeColor,gseaRankOpt, sigLevel, pwNum, inx));
}

PerformUpsetORA <- function(dataName="", file.nm, fun.type, IDs){
  paramSet <- readSet(paramSet, "paramSet");
  dataSet <- readDataset(dataName);
  gene.vec <- unlist(strsplit(IDs, "; "));


  # No feature passed the cutoffs: there is nothing to test, and naming an empty set stopped with "attempt to set an attribute on NULL".
  if (length(gene.vec) == 0) {
    AddErrMsg("No significant features to test for enrichment at the current cutoffs.");
    return(0);
  }

  # Check if phospho data and use appropriate functions
  is_phospho <- (!is.null(paramSet$data.type) && paramSet$data.type == "phospho")

  if (is_phospho) {
    # For phospho data, gene.vec contains phosphosite IDs (uniprot+site)
    res <- .performEnrichAnalysisPhospho(dataSet, file.nm, fun.type, gene.vec, "upset");
  } else {
    # Regular data - use standard enrichment
    sym.vec <- doEntrez2SymbolMapping(gene.vec, paramSet$data.org, paramSet$data.idType);
    if (sum(!is.na(sym.vec)) > 0) {
    }
    names(gene.vec) <- sym.vec;
    res <- .performEnrichAnalysis(dataSet, file.nm, fun.type, gene.vec, "upset");
  }

  return(res);
}

PerformGSEA<- function(dataName, file.nm, fun.type, netNm, mType, selectedFactorInx=1, mode = "multi",rankOpt=""){
    return(my.perform.gsea(dataName, file.nm, fun.type, netNm, mType, selectedFactorInx, mode,rankOpt));
}

ComputeRankedVec <- function(data, opt, inx = 1){
   return(my.compute.ranked.vec(data, opt, inx));
}

PlotGSView <-function(cmpdNm, format="png", dpi=96, width=NA){
   return(plot.gs.view(cmpdNm, format, dpi, width));

}

PlotGSViewNew <-function(cmpdNm, format="png", dpi=96, imgName){
   return(plot.gs.view(cmpdNm, format, dpi, NA, imgName));

}


.loadCompartmentEnrichLib <- function(paramSet) {
  org <- paramSet$data.org
  if (is.null(org) || !nzchar(org)) org <- "hsa"

  cache.key <- paste0(".enrichlib_cache_compartment_", org)
  if (exists(cache.key, envir = .GlobalEnv))
    return(get(cache.key, envir = .GlobalEnv))

  lib.path <- if (exists("api.lib.path")) api.lib.path else paramSet$lib.path
  loc.path <- .get.pa.org.lib.path(lib.path, org, paste0(org, "_localization.qs"))
  if (!file.exists(loc.path)) {
    AddErrMsg(paste0("[CompartmentLib] Localization file not found: ", loc.path))
    return(0)
  }

  loc <- tryCatch(ov_qs_read(loc.path), error = function(e) NULL)
  if (is.null(loc) || !all(c("EntrezID", "Broad.category") %in% colnames(loc)))
    return(0)

  loc$Broad.category[is.na(loc$Broad.category) | loc$Broad.category == ""] <- "Unknown"
  if (!"Main.location" %in% colnames(loc)) {
    loc$Main.location <- "Unknown"
  }
  loc$Primary.category <- .paResolveCompartmentAnnotations(loc$Broad.category, loc$Main.location)$primary
  loc <- loc[!is.na(loc$Primary.category) & loc$Primary.category != "Unknown", ]
  comps <- sort(unique(as.character(loc$Primary.category)))

  sets <- lapply(setNames(comps, comps), function(comp) {
    unique(as.character(loc$EntrezID[loc$Primary.category == comp]))
  })
  sets <- sets[sapply(sets, length) > 0]
  term <- setNames(names(sets), names(sets))

  current.featureset <- sets
  set.ids <- names(sets); names(set.ids) <- names(sets)
  ov_qs_save(current.featureset, "current_featureset.qs")

  res <- list(
    current.setlink    = "",
    current.setids     = set.ids,
    current.featureset = current.featureset
  )
  assign(cache.key, res, envir = .GlobalEnv)
  return(res)
}

.loadCustomEnrichLib <- function(fun.type, paramSet){
  
  # Determine folder name based on paramSet information
  if(paramSet$data.org == "generic"){
    folderNm <- paramSet$data.idType;
  }else{
    folderNm <- paramSet$data.org;
  }

  
  # Load the custom gene set library
  my.lib <- ov_qs_read("custom_lib.qs")

  # Extract the specific gene set based on the function type (e.g., cell line)
  current.featureset <- my.lib
  
  # Remove any empty pathways (or cell lines with no features)
  keep.inx <- lapply(current.featureset, length) > 0
  current.featureset <- current.featureset[keep.inx]

  # Get the names of the gene sets (e.g., cell line names)
  set.ids <- names(current.featureset)
  names(set.ids) <- names(current.featureset)

  # If the function type pertains to GO terms (or similar), normalize the names
  if(substr(fun.type, 0, 2) == "go") {
    names(current.featureset) <- firstup(names(current.featureset)) # Capitalize first letter
    names(current.featureset) <- gsub("-", "_", names(current.featureset)) # Replace hyphen with underscore
    names(set.ids) <- firstup(names(set.ids))
    names(set.ids) <- gsub("-", "_", names(set.ids))
  }

  # Save the processed gene set to a new file
  ov_qs_save(current.featureset, "current_featureset.qs")
  
  # Create the result object to return
  res <- list()
  res$current.setlink <- "" # Empty placeholder for set link
  res$current.setids <- set.ids # Names (IDs) of the gene sets (cell lines)
  res$current.featureset <- current.featureset # The actual gene set data

  return(res)
}

PerformDefaultEnrichment <- function(dataName="", file.nm, fun.type){
  paramSet <- readSet(paramSet, "paramSet");
  analSet <- readSet(analSet, "analSet");
  #save.image("defaultenr.RData");
  anal.type <- paramSet$anal.type;
    if(anal.type=="onedata"){
      dataSet <- readDataset(dataName); #instead of function parameter
      if(nrow(dataSet$sig.mat) == 0){
        print("No DE features were identified, can not perform ORA analysis!");
        return(0);
      }

      gene.vec <- rownames(dataSet$sig.mat);
    }else if(anal.type=="metadata"){
      gene.vec <- rownames(analSet$meta.mat);
    }else{
      gene.vec <- rownames(paramSet$all.ent.mat);
      # a complete ranked list tests its top hits against the whole list, not every protein of it
      gene.vec <- .paListQueryIds(paramSet, gene.vec);
      if(is.null(gene.vec)){
        return(0);
      }
    }

  # No feature passed the cutoffs: there is nothing to test, and naming an empty set stopped with "attempt to set an attribute on NULL".
  if (length(gene.vec) == 0) {
    AddErrMsg("No significant features to test for enrichment at the current cutoffs.");
    return(0);
  }

  # Check if phospho data and use appropriate functions
  is_phospho <- (!is.null(paramSet$data.type) && paramSet$data.type == "phospho")

  if (is_phospho) {
    # For phospho data, gene.vec contains phosphosite IDs (uniprot+site)
    res <- .performEnrichAnalysisPhospho(dataSet, file.nm, fun.type, gene.vec, "default");
  } else {
    # Regular data - use standard enrichment
    sym.vec <- doEntrez2SymbolMapping(gene.vec, paramSet$data.org, paramSet$data.idType);
    names(gene.vec) <- sym.vec;
    res <- .performEnrichAnalysis(dataSet, file.nm, fun.type, gene.vec, "default");
  }


  return(1);
}

# ---------------------------------------------------------------------------- #
# ORA on proteins carrying nominally-changed PTM-occupancy sites, tested        #
# against the measured proteome. Mirrors PerformDefaultEnrichment but takes the #
# query from the PTM-occupancy result (RMF.Pvalue < cutoff) instead of the      #
# DE-significant set, and appends a HitIDs column (data feature ids per term)   #
# so the results table can open the protein-set intensity heatmap per term.     #
# ---------------------------------------------------------------------------- #
PerformOccupancyEnrichment <- function(dataName="", file.nm, fun.type, pval.cutoff=0.05, mod.type=""){
  paramSet <- readSet(paramSet, "paramSet");
  dataSet  <- readDataset(dataName);

  occ <- tryCatch(ov_qs_read("ptm_rmf_results.qs"), error=function(e) NULL);
  if (is.null(occ) && file.exists("ptm_rmf_results.csv"))
    occ <- utils::read.csv("ptm_rmf_results.csv", check.names=FALSE, stringsAsFactors=FALSE);
  if (is.null(occ) || nrow(occ) == 0) {
    AddErrMsg("No relative modification fraction results found. Run the relative modification fraction analysis first.");
    return(0);
  }
  if (!all(c("Gene","RMF.Pvalue") %in% colnames(occ))) {
    AddErrMsg("Relative modification fraction result is missing the Gene / RMF.Pvalue columns.");
    return(0);
  }

  sel <- suppressWarnings(as.numeric(occ$RMF.Pvalue)) < as.numeric(pval.cutoff);
  sel[is.na(sel)] <- FALSE;
  if (nzchar(mod.type) && "Modification" %in% colnames(occ))
    sel <- sel & (occ$Modification == mod.type);
  genes <- unique(as.character(occ$Gene[sel]));
  genes <- genes[!is.na(genes) & nzchar(genes)];
  if (length(genes) == 0) {
    AddErrMsg(paste0("No proteins with nominally changed modification fractions (p < ", pval.cutoff,
                     if (nzchar(mod.type)) paste0(", ", mod.type) else "", ") were found to enrich."));
    return(0);
  }

  # The occupancy result carries only gene symbols, and the dataset may be
  # peptide-level (data.norm rownames are peptides, not proteins). Map the
  # symbols directly to Entrez, the id space .performEnrichAnalysis expects.
  entrez.db <- queryGeneDB("entrez", paramSet$data.org);
  entrez.db[] <- lapply(entrez.db, as.character);
  ent <- entrez.db[match(genes, entrez.db[, "symbol"]), "gene_id"];
  ok  <- !is.na(ent) & nzchar(ent);
  gene.vec <- ent[ok];
  names(gene.vec) <- genes[ok];
  if (length(gene.vec) == 0) {
    AddErrMsg("None of the genes with changed modification fractions could be mapped to Entrez IDs for enrichment.");
    return(0);
  }

  # The occupancy page bypasses the normal enrichment setup; ensure a background
  # is defined so .performEnrichAnalysis uses the measured proteome (any value
  # other than "library"), and never dereferences a NULL universe.opt.
  if (is.null(paramSet$universe.opt) || is.na(paramSet$universe.opt)) {
    paramSet$universe.opt <- "data";
    saveSet(paramSet, "paramSet");
  }

  .performEnrichAnalysis(dataSet, file.nm, fun.type, gene.vec, "occupancy");

  # Append per-term member gene symbols (HitIDs) for the protein-set heatmap
  # link; GetVolcanoPathwayHeatmapJSON resolves symbols against the data.
  csv.nm <- paste0(file.nm, ".csv");
  if (file.exists(csv.nm)) {
    res <- utils::read.csv(csv.nm, check.names=FALSE, stringsAsFactors=FALSE);
    if ("features" %in% colnames(res)) {
      res$HitIDs <- vapply(res$features, function(f){
        syms <- trimws(unlist(strsplit(as.character(f), ",", fixed=TRUE)));
        paste(syms[nzchar(syms)], collapse=";");
      }, character(1));
      utils::write.csv(res, csv.nm, row.names=FALSE);
    }
  }
  return(1);
}

# Server-side PNG heatmap of a term's member proteins across samples (Fig-4B
# style), for the occupancy-enrichment results table. IDs are data feature ids
# (the HitIDs stored by PerformOccupancyEnrichment). Writes to the getNewImage
# naming so SessionBean1.getCurrentImage() can serve it.
PlotOccEnrichHeatmap <- function(dataName="", imgName, IDs, format="png", dpi=150){
  paramSet <- readSet(paramSet, "paramSet");
  dataSet  <- readDataset(dataName);
  ids <- trimws(unlist(strsplit(as.character(IDs), ";", fixed=TRUE)));
  ids <- ids[ids != "" & !is.na(ids)];
  dat <- dataSet$data.norm;
  if (is.null(dat) || nrow(dat) == 0 || length(ids) == 0) return(0);

  # HitIDs from the occupancy-enrichment table are gene symbols, whereas the
  # expression matrix is keyed by feature ids (e.g. UniProt accessions for a
  # protein-level dataset). Map every row to its symbol and match on either the
  # symbol or the raw feature id, so a term's proteins are found regardless of
  # the dataset's id space.
  row.symbols <- doEntrez2SymbolMapping(rownames(dat), paramSet$data.org, paramSet$data.idType);
  sel <- (rownames(dat) %in% ids) | (row.symbols %in% ids);
  if (!any(sel)) return(0);
  mat  <- as.matrix(dat[sel, , drop=FALSE]);
  labs <- row.symbols[sel];
  bad  <- is.na(labs) | labs == "" | labs == "NA";
  labs[bad] <- rownames(mat)[bad];
  rownames(mat) <- make.unique(labs);

  # Row z-scores for visual contrast; drop rows with no variance.
  matz <- t(scale(t(mat)));
  keep <- apply(matz, 1, function(r) any(is.finite(r)));
  matz <- matz[keep, , drop=FALSE];
  matz[!is.finite(matz)] <- 0;
  if (nrow(matz) == 0) return(0);

  df <- data.frame(
    gene   = factor(rep(rownames(matz), times=ncol(matz)), levels=rev(rownames(matz))),
    sample = factor(rep(colnames(matz), each=nrow(matz)), levels=colnames(matz)),
    value  = as.vector(matz),
    stringsAsFactors = FALSE);

  suppressMessages(require(ggplot2));
  p <- ggplot2::ggplot(df, ggplot2::aes(x=sample, y=gene, fill=value)) +
    ggplot2::geom_tile(color="white", linewidth=0.15) +
    ggplot2::scale_fill_gradient2(low="#2c7bb6", mid="#f7f7f7", high="#d7191c",
                                  midpoint=0, name="Row z-score") +
    ggplot2::theme_minimal(base_size=11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle=45, hjust=1),
                   axis.title  = ggplot2::element_blank(),
                   panel.grid  = ggplot2::element_blank());
  h <- max(3, 0.22 * nrow(matz) + 1.6);
  ggplot2::ggsave(paste0(imgName, "dpi", dpi, ".", format), plot=p,
                  dpi=as.numeric(dpi), width=7, height=h, limitsize=FALSE, bg="white");
  return(1);
}

GetSigSetCount <- function(enrType, type, pval=0.05){
  pval <- as.numeric(pval);
  imgSet <- readSet(imgSet, "imgSet");
    
  tbl <- imgSet$enrTables[[enrType]]$table
  count <- 0;
  if(type == "raw"){
   count<-sum(tbl$Pval<pval);
  }else{
    count<-sum(tbl$FDR<pval);
  }
  return(count);
}


GetSetIDLinks <- function(type=""){
  imgSet <- readSet(imgSet, "imgSet");
  fun.type <- imgSet$enrTables[[type]]$library;

  paramSet <- readSet(paramSet, "paramSet");
  ids <- imgSet$enrTables[[type]]$table$IDs
  pathways <- imgSet$enrTables[[type]]$table$Pathway
    if(fun.type %in% c("go_bp", "go_mf", "go_cc")){
        annots <- paste("<a href='https://www.ebi.ac.uk/QuickGO/term/", ids, "' target='_blank'>", pathways, "</a>", sep="");
    }else if(fun.type %in% c("go_panthbp", "go_panthmf", "go_panthcc")){
        annots <- paste("<a href='https://www.pantherdb.org/panther/categoryList.do?searchType=basic&fieldName=all&organism=all&fieldValue=", ids, "&listType=5' target='_blank'>", pathways, "</a>", sep="");
    }else if(fun.type == "kegg"){
        annots <- paste("<a href='https://www.genome.jp/dbget-bin/www_bget?pathway+", ids, "' target='_blank'>", pathways, "</a>", sep="");
    }else if(fun.type == "reactome"){
        annots <- paste("<a href='https://reactome.org/content/query?q=", ids, "' target='_blank'>", pathways, "</a>", sep="");
    }else{
        annots <- ids;
    }
  
  return(annots);
}

GetHTMLPathSet <- function(type, setNm){
  imgSet <- readSet(imgSet, "imgSet");
  current.featureset <- imgSet$enrTables[[type]]$current.featureset.symb;
  hits.query <- imgSet$enrTables[[type]]$hits.query;
  set <- current.featureset[[setNm]]; 
  
  #set <- cur.setids[[setNm]];
  
  hits <- hits.query
  
  # highlighting with different colors
  red.inx <- which(set %in% hits[[setNm]]);
  
  # use actual cmpd names
  #nms <- names(set);
  nms <- doEntrez2SymbolMapping(set);
  nms[red.inx] <- paste("<font color=\"red\">", "<b>", nms[red.inx], "</b>", "</font>",sep="");

  return(cbind(setNm, paste(unique(nms), collapse="; ")));
}


GetEnrResultMatrix <-function(type){
  imgSet <- readSet(imgSet, "imgSet");
  #print(names(imgSet$enrTables[[type]]));
  res <- imgSet$enrTables[[type]]$res.mat
  return(signif(as.matrix(res), 5));
}

GetEnrResultColNames<-function(type){
  imgSet <- readSet(imgSet, "imgSet");
  res <- imgSet$enrTables[[type]]$res.mat
  colnames(res);
}

GetEnrResSetIDs<-function(type){
  imgSet <- readSet(imgSet, "imgSet");
  res <- imgSet$enrTables[[type]]$table;
  return(res$IDs);
}

GetEnrResSetNames<-function(type){
  imgSet <- readSet(imgSet, "imgSet");
  res <- imgSet$enrTables[[type]]$table;
  return(res$Pathway);
}


GetGseaSetCount <- function(type, pval=0.05){
  pval <- as.numeric(pval);
  imgSet <- readSet(imgSet, "imgSet");
    
  tbl <- imgSet$enrTables[["gsea"]]$table
  count <- 0;
  if(type == "raw"){
   count<-sum(tbl$Pval<pval);
  }else{
    count<-sum(tbl$Padj<pval);
  }
  return(count);
}


GetGseaIDLinks <- function(dataName=""){
  dataSet <- readDataset(dataName);
  imgSet <- readSet(imgSet, "imgSet");
  fun.type <- imgSet$enrTables[["gsea"]]$library;

  paramSet <- readSet(paramSet, "paramSet");
  ids <- imgSet$enrTables[["gsea"]]$table$IDs
  pathways <- imgSet$enrTables[["gsea"]]$table$Name

    if(fun.type %in% c("go_bp", "go_mf", "go_cc")){
        annots <- paste("<a href='https://www.ebi.ac.uk/QuickGO/term/", ids, "' target='_blank'>", pathways, "</a>", sep="");
    }else if(fun.type %in% c("go_panthbp", "go_panthmf", "go_panthcc")){
        annots <- paste("<a href='https://www.pantherdb.org/panther/categoryList.do?searchType=basic&fieldName=all&organism=all&fieldValue=", ids, "&listType=5' target='_blank'>", pathways, "</a>", sep="");
    }else if(fun.type == "kegg"){
        annots <- paste("<a href='https://www.genome.jp/dbget-bin/www_bget?pathway+", ids, "' target='_blank'>", pathways, "</a>", sep="");
    }else if(fun.type == "reactome"){
        annots <- paste("<a href='https://reactome.org/content/query?q=", ids, "' target='_blank'>", pathways, "</a>", sep="");
    }else{
        annots <- ids;
    }
  
  return(annots);
}

GetGseaHTMLPathSet <- function(setNm){
  imgSet <- readSet(imgSet, "imgSet");
  current.featureset <- imgSet$enrTables[["gsea"]]$current.featureset.symb;
  hits.query <- imgSet$enrTables[["gsea"]]$hits.query;
  set <- current.featureset[[setNm]]; 
    
  hits <- hits.query
  
  # highlighting with different colors
  red.inx <- which(set %in% hits[[setNm]]);
  
  # use actual cmpd names
  #nms <- names(set);
  nms <- set;
  nms[red.inx] <- paste("<font color=\"red\">", "<b>", nms[red.inx], "</b>", "</font>",sep="");

  return(cbind(setNm, paste(unique(nms), collapse="; ")));
}


GetGseaResultMatrix <-function(){
  imgSet <- readSet(imgSet, "imgSet");
  res <- imgSet$enrTables[["gsea"]]$res.mat

  return(signif(as.matrix(res), 5));
}

GetGseaResultColNames <-function(){
  imgSet <- readSet(imgSet, "imgSet");
  res <- imgSet$enrTables[["gsea"]]$res.mat
  colnames(res);
}

GetGseaResSetIDs <-function(){
  imgSet <- readSet(imgSet, "imgSet");
  res <- imgSet$enrTables[["gsea"]]$table;

  return(res$IDs);
}

GetGseaResSetNames<-function(){
  imgSet <- readSet(imgSet, "imgSet");
  res <- imgSet$enrTables[["gsea"]]$table;
  return(res$Name);
}

GetEnrResTypes<-function(){
  imgSet <- readSet(imgSet, "imgSet");
  nms <- names(imgSet$enrTables);
  nms <- setdiff(nms, "default");
  nms <- setdiff(nms, "gsea")
  return(nms);
}

GetEnrResLibrary<-function(type){
  imgSet <- readSet(imgSet, "imgSet");
  summary <- imgSet$enrTables[[type]];
  res <- summary$library
  return(res);
}


PerformNetEnrichment <- function(dataName="", file.nm, fun.type, IDs){
  cat("[PerformNetEnrichment] dataName=", dataName, "| file.nm=", file.nm, "| fun.type=", fun.type, "\n");
  cat("[PerformNetEnrichment] IDs (first 200 chars):", substr(IDs, 1, 200), "\n");
  dataSet <- readDataset(dataName);
  paramSet <- readSet(paramSet, "paramSet");
  data.org <- paramSet$data.org;
  cat("[PerformNetEnrichment] data.org=", data.org, "\n");
  # prepare query
  ora.vec <- NULL;
  idtype <- "entrez";

    ora.vec <- unlist(strsplit(IDs, ";\\s*"));
    names(ora.vec) <- as.character(ora.vec);
    cat("[PerformNetEnrichment] ora.vec length=", length(ora.vec), "| sample:", paste(head(ora.vec, 5), collapse=", "), "\n");


  if(fun.type %in% c("trrust", "encode", "jaspar", "mirnet", "met", "drugbank", "disease")){
    cat("[PerformNetEnrichment] branch: reg enrichment\n");
    res <- PerformRegEnrichAnalysis(dataSet, file.nm, fun.type, ora.vec, "inverse");
  }else{
    # Check if phospho data and use appropriate functions
    is_phospho <- (!is.null(paramSet$data.type) && paramSet$data.type == "phospho")
    cat("[PerformNetEnrichment] branch: standard enrichment | is_phospho=", is_phospho, "\n");
    if (is_phospho) {
      res <- .performEnrichAnalysisPhospho(dataSet, file.nm, fun.type, ora.vec, "coexp");
    } else {
      res <- .performEnrichAnalysis(dataSet, file.nm, fun.type, ora.vec, "coexp");
    }
  }

  cat("[PerformNetEnrichment] result code=", res, "\n");
  return(res);
}

PerformRegEnrichAnalysis <- function(dataSet, file.nm, fun.type, ora.vec, netInv){
    return(my.reg.enrich(dataSet, file.nm, fun.type, ora.vec, netInv));
}


FindCommunities <- function(method = "walktrap",
                            use.weight = FALSE,
                            component = "largest",#c("largest", "all", "seed"),
                            min_features = 5,
                            require_query_hit = TRUE) {
  # save.image("find.Rdata");
  paramSet    <- readSet(paramSet, "paramSet")
  analSet    <- readSet(analSet, "analSet")

  seed.expr   <- paramSet$seed.expr
  ppi.comps <- analSet$ppi.comps
  # Resolve the current network from the PERSISTED paramSet, not the loose
  # `current.net.nm` global. On an AI result-view / project-restore the network
  # JSON renders from disk but the network-drawing function never re-runs, so the
  # global is absent and `ppi.comps[[current.net.nm]]` errored with
  # "object 'current.net.nm' not found" -- the interactive Module Explorer then
  # returned NA for every algorithm. Mirror graph_utils_general.R, which already
  # reads paramSet$current.net.nm, with a fallback to the first component.
  cur.net.nm <- paramSet$current.net.nm
  if (is.null(cur.net.nm) || !(cur.net.nm %in% names(ppi.comps))) {
    if (exists("current.net.nm") && !is.null(current.net.nm) && current.net.nm %in% names(ppi.comps)) {
      cur.net.nm <- current.net.nm
    } else {
      cur.net.nm <- names(ppi.comps)[1]
    }
  }
  current.net <- if (!is.null(cur.net.nm)) ppi.comps[[cur.net.nm]] else NULL

  if (is.null(current.net) || igraph::vcount(current.net) < 2L) return("NA||Graph too small")

  # Symbol lookup table for community labels. `ppi.net` is a loose global set
  # only while the network is drawn in-session; after a restore it is absent, so
  # resolve it defensively and fall back to the graph's own vertex attributes.
  node.data.map <- if (exists("ppi.net") && !is.null(ppi.net[["node.data"]])) {
    ppi.net[["node.data"]]
  } else {
    nm <- igraph::V(current.net)$name
    lbl <- igraph::V(current.net)$Label
    if (is.null(nm)) nm <- as.character(seq_len(igraph::vcount(current.net)))
    if (is.null(lbl)) lbl <- nm
    data.frame(Id = as.character(nm), Label = as.character(lbl), stringsAsFactors = FALSE)
  }
  
  # ---- choose component(s) ----------------------------------------------------
  pick_largest <- function(g) {
    comp <- igraph::components(g)
    igraph::induced_subgraph(g, which(comp$membership == which.max(comp$csize)))
  }
  
  graph_list <- switch(
    component,
    "largest" = list(pick_largest(current.net)),
    "all" = {
      comp <- igraph::components(current.net)
      split(seq_len(igraph::vcount(current.net)), comp$membership) |>
        lapply(function(vs) igraph::induced_subgraph(current.net, vs))
    },
    "seed" = {
      seeds <- intersect(seed.proteins, igraph::V(current.net)$name)
      if (length(seeds) == 0) return("NA||No seeds in network!")
      comp <- igraph::components(current.net)
      # keep components that contain at least one seed
      keep_comp <- unique(comp$membership[match(seeds, igraph::V(current.net)$name)])
      vs <- which(comp$membership %in% keep_comp)
      list(igraph::induced_subgraph(current.net, vs))
    }
  )
  
  # ---- helper: run detection on one graph ------------------------------------
  run_one <- function(g) {
    if (!igraph::is_connected(g)) g <- pick_largest(g)
    if (igraph::vcount(g) < 2L) return(list(vec = character(0), tbl = NULL))
    
    # -- FIX 1: ensure vertex names exist; fallback to other attrs/indices -----
    vnames <- igraph::V(g)$name
    if (is.null(vnames)) vnames <- rep(NA_character_, igraph::vcount(g))
    if (all(is.na(vnames))) {
      alt <- NULL
      if (!is.null(igraph::V(g)$Id))    alt <- as.character(igraph::V(g)$Id)
      if (!is.null(igraph::V(g)$Label)) alt <- as.character(igraph::V(g)$Label)
      vnames <- if (!is.null(alt)) alt else as.character(seq_len(igraph::vcount(g)))
      igraph::V(g)$name <- vnames
    }
    
    # symbol mapping with fallback to name
    hit.x <- match(vnames, node.data.map[, 1])
    sybls <- node.data.map[hit.x, 2]
    sybls[is.na(sybls)] <- vnames[is.na(sybls)]
    names(sybls) <- vnames
    
    # -- FIX 2: robust weight assignment (no invalid indexing) -----------------
    weights <- igraph::E(g)$weight
    # community detection (weights used when supported)
    fc <- switch(
      method,
      "walktrap"  = igraph::cluster_walktrap(g, weights = weights),
      "infomap"   = igraph::cluster_infomap(g, e.weights = weights),
      "labelprop" = igraph::cluster_label_prop(g, weights = weights),
      { return(list(err = "NA||Unknown method!")) }
    )
    
    comm_list <- igraph::communities(fc)
    if (length(comm_list) == 0 || igraph::modularity(fc, weights = weights) == 0) {
      return(list(vec = character(0), tbl = NULL))
    }
    
    # iterate communities
    # OPTIMIZED: Use list to avoid rbind in loop
    community.vec  <- character(0)
    gene_community_list <- vector("list", length(comm_list))
    rowcount <- 0L

    for (i in seq_along(comm_list)) {
      vids       <- comm_list[[i]]     # vertex indices
      comm_size  <- length(vids)
      if (comm_size < min_features) next

      comm_names  <- vnames[vids]
      # ensure no NA names in printable path
      comm_names[is.na(comm_names)] <- as.character(vids[is.na(comm_names)])

      # label strings (symbols if available)
      comm_labels <- sybls[comm_names]
      comm_labels[is.na(comm_labels)] <- comm_names

      # query hits
      qnums <- comm_size

      if (require_query_hit && qnums == 0) next

      # in/out degree test
      subg    <- igraph::induced_subgraph(g, vids)
      in.deg  <- igraph::degree(subg)
      out.deg <- igraph::degree(g, vids) - in.deg
      ppval   <- suppressWarnings(
        wilcox.test(in.deg, out.deg, exact = FALSE, alternative = "two.sided")$p.value
      )
      ppval   <- signif(ppval, 3)

      # record
      rowcount <- rowcount + 1L
      pids     <- paste(comm_labels, collapse = "->")

      com.mat <- cbind(Id     = comm_names,
                       Label  = comm_labels,
                       Module = as.character(i))  # keep as before
      gene_community_list[[rowcount]] <- com.mat

      community.vec[rowcount] <- paste(c(comm_size, qnums, ppval, pids), collapse = ";")
    }

    # OPTIMIZED: Combine once at the end
    gene.community <- if(rowcount > 0) do.call(rbind, gene_community_list[1:rowcount]) else NULL
    
    if (length(community.vec) == 0) return(list(vec = character(0), tbl = NULL))
    
    # order: size desc, p-value asc (same as before)
    community_data <- do.call(rbind, lapply(community.vec, function(x) {
      parts <- strsplit(x, ";")[[1]]
      data.frame(size = as.numeric(parts[1]), p_value = as.numeric(parts[3]))
    }))
    ord <- with(community_data, order(-size, p_value))
    
    list(vec = community.vec[ord], tbl = gene.community)
  }
  # run and combine
  out_list <- lapply(graph_list, run_one)
  if (any(vapply(out_list, function(x) !is.null(x$err), logical(1)))) { 
    return(out_list[[which(vapply(out_list, function(x) !is.null(x$err), logical(1)))] ]$err)
  }
  
  vecs <- unlist(lapply(out_list, `[[`, "vec"), use.names = FALSE)
  tbls <- do.call(rbind, lapply(out_list, `[[`, "tbl"))
  
  if (length(vecs) == 0) return("NA||No communities were detected!")
  
  all.communities <- paste(vecs, collapse = "||")
  if (!is.null(tbls) && nrow(tbls) > 0) {
    colnames(tbls) <- c("Id", "Label", "Module")
    fast.write(tbls, file = "module_table.csv", row.names = FALSE)
    return(all.communities)
  } else {
    return("NA")
  }
}


community.significance.test <- function(graph, vs, ...) {
  subgraph <- induced_subgraph(graph, vs)
  in.degrees <- degree(subgraph)
  out.degrees <- degree(graph, vs) - in.degrees
  wilcox.test(in.degrees, out.degrees, ...)
}


# from to should be valid nodeIDs
GetShortestPaths <- function(from, to){
  current.net <- ppi.comps[[current.net.nm]];
  paths <- all_shortest_paths(current.net, from, to)$res;
  if(length(paths) == 0){
    return (paste("No connection between the two nodes!"));
  }
  
  path.vec <- vector(mode="character", length=length(paths));
  for(i in 1:length(paths)){
    path.inx <- paths[[i]]; 
    path.ids <- V(current.net)$name[path.inx];
    path.sybls <- path.ids;
    pids <- paste(path.ids, collapse="->");
    psbls <- paste(path.sybls, collapse="->");
    path.vec[i] <- paste(c(pids, psbls), collapse=";")
  }
  
  if(length(path.vec) > 50){
    path.vec <- path.vec[1:50];
  }
  
  all.paths <- paste(path.vec, collapse="||");
  return(all.paths);
}

DecomposeGraph <- function(gObj,analSet, minNodeNum = 3, jsonBool = F){
  # now decompose to individual connected subnetworks
    if(jsonBool == "netjson"){
        comps <-list(gObj)
    }else{
        comps <-igraph::decompose(gObj, min.vertices=minNodeNum);
    }
  if(length(comps) == 0){
    current.msg <<- paste("No subnetwork was identified with at least", minNodeNum, "nodes!");
    return(NULL);
  }
  
  # first compute subnet stats
  net.stats <- ComputeSubnetStats(comps);
  ord.inx <- order(net.stats[,1], decreasing=TRUE);
  net.stats <- net.stats[ord.inx,];
  comps <- comps[ord.inx];
  names(comps) <- rownames(net.stats) <- paste("subnetwork", 1:length(comps), sep="");
  
  # note, we report stats for all nets (at least 3 nodes);
  hit.inx <- net.stats$Node >= minNodeNum;
  comps <- comps[hit.inx];
  #overall <- list();
  #overall[["overall"]] <- g
  #ppi.comps <- append(overall, ppi.comps, after=1);
  
  # now record
  net.stats <<- net.stats;
  sub.stats <- unlist(lapply(comps, vcount)); 
  analSet$ppi.comps <- comps;
  analSet$net.stats <- net.stats;
  analSet$substats <- sub.stats;
  return(analSet);
}

regEnrichment <- function(dataName, file.nm, fun.type, IDs, netInv){

  regBool <<- "false";
  res <- PerformNetEnrichment(dataName, file.nm, fun.type, IDs);
}

# -- Server-side PNG: Enrichment Network (igraph) --
PlotEnrichNetworkPNG <- function(dataName, imgName, format="png", dpi=150, width=NA) {
  tryCatch({
    require(igraph); require(reshape)
    cat("[PlotEnrichNetworkPNG] wd=", getwd(), "\n")
    cat("[PlotEnrichNetworkPNG] enr.mat.qs exists:", file.exists("enr.mat.qs"), "\n")
    qs_files <- list.files(pattern = "\\.qs$")
    cat("[PlotEnrichNetworkPNG] qs files in wd:", paste(qs_files, collapse=", "), "\n")
    enr.mat <- ov_qs_read("enr.mat.qs")
    hits.query <- ov_qs_read("hits_query.qs")
    if (is.null(enr.mat) || nrow(enr.mat) == 0) return(0)
    if ("FDR" %in% colnames(enr.mat)) {
      ord.inx <- order(enr.mat[, "FDR"])
      enr.mat <- enr.mat[ord.inx[1:min(20, nrow(enr.mat))], , drop = FALSE]
    }
    hits <- as.numeric(enr.mat[, "Hits"]); id <- rownames(enr.mat)
    names(hits) <- id; hits.query <- hits.query[id]
    n <- nrow(enr.mat); w <- matrix(0, n, n); colnames(w) <- rownames(w) <- id
    for (i in 1:n) for (j in i:n) w[i,j] <- overlap_ratio(hits.query[id[i]], hits.query[id[j]], "mixed")
    w[lower.tri(w)] <- t(w)[lower.tri(w)]
    wd <- reshape::melt(w); wd <- wd[wd[,1]!=wd[,2] & !is.na(wd[,3]),]
    g <- graph_from_data_frame(wd[,-3], directed=FALSE)
    g <- enrich_net_keep_edges(g, hits.query)   # >= 2 shared and Jaccard >= 0.25 (utils_enrichnet.R)
    if (vcount(g) == 0) return(0)
    cnt2 <- hits[V(g)$name]
    V(g)$size <- if (all(cnt2==cnt2[1])) rep(12, length(cnt2)) else scales::rescale(log(cnt2+1,10), to=c(8,24))
    V(g)$color <- "orange"; V(g)$frame.color <- "white"
    V(g)$label <- V(g)$name; V(g)$label.cex <- 0.6; V(g)$label.color <- "black"
    E(g)$arrow.mode <- 0; E(g)$color <- "#cccccc"
    l <- layout_with_graphopt(g)
    imgPath <- paste0(imgName, ".", format)
    w.val <- if (is.na(width)) 8 else width/dpi
    .ov_open_fig_dev(imgPath, width=w.val, height=w.val*0.75, dpi=dpi, format=format)
    par(mar=c(1,1,2,1)); plot(g, layout=l, main="Enrichment Network (KEGG)"); dev.off()
    return(1)
  }, error = function(e) { message("PlotEnrichNetworkPNG error: ", e$message); return(0) })
}

# -- Server-side PNG: Gene-Pathway Enrichment Heatmap (ProteoAnalyst version) --
PlotEnrichHeatmapPNG <- function(dataName, imgName, format="png", dpi=150, width=NA) {
  tryCatch({
    enr.mat <- ov_qs_read("enr.mat.qs")
    current.geneset <- if (file.exists("current_featureset.qs")) ov_qs_read("current_featureset.qs") else NULL
    if (is.null(enr.mat) || nrow(enr.mat) < 2 || is.null(current.geneset)) return(0)

    # PA stores UniProt IDs in prot.mat; use analSet$uniprot_to_entrez_map for Entrez IDs
    user.entrez <- NULL
    analSet <- tryCatch(readSet(analSet, "analSet"), error = function(e) NULL)
    if (!is.null(analSet) && !is.null(analSet$uniprot_to_entrez_map)) {
      umap <- analSet$uniprot_to_entrez_map
      user.entrez <- unique(unname(umap[!is.na(umap)]))
    }
    if (is.null(user.entrez) || length(user.entrez) == 0) {
      dataSet <- readDataset(dataName)
      if (!is.null(dataSet) && !is.null(dataSet$prot.mat)) user.entrez <- rownames(dataSet$prot.mat)
    }
    if (is.null(user.entrez) || length(user.entrez) == 0) return(0)

    if ("FDR" %in% colnames(enr.mat)) {
      enr.mat <- enr.mat[order(as.numeric(enr.mat[,"FDR"]))[1:min(15,nrow(enr.mat))], , drop=FALSE]
    }
    matched.pw <- intersect(rownames(enr.mat), names(current.geneset))
    if (length(matched.pw) < 2) return(0)
    hit.genes.per.pw <- lapply(matched.pw, function(pw) intersect(user.entrez, current.geneset[[pw]]))
    names(hit.genes.per.pw) <- matched.pw
    all.hit.genes <- unique(unlist(hit.genes.per.pw))
    if (length(all.hit.genes) < 2) return(0)
    gp.mat <- matrix(0, length(all.hit.genes), length(matched.pw))
    rownames(gp.mat) <- all.hit.genes; colnames(gp.mat) <- matched.pw
    for (pw in matched.pw) { g <- hit.genes.per.pw[[pw]]; if (length(g)>0) gp.mat[g,pw] <- 1 }
    tryCatch({
      ps <- readSet(paramSet, "paramSet")
      syms <- doEntrez2SymbolMapping(rownames(gp.mat), ps$data.org, ps$data.idType)
      if (!is.null(syms) && length(syms)==nrow(gp.mat)) rownames(gp.mat) <- make.unique(syms)
    }, error=function(e) {})
    if (nrow(gp.mat) > 30) gp.mat <- gp.mat[order(rowSums(gp.mat), decreasing=TRUE)[1:30], , drop=FALSE]
    gp.mat <- gp.mat[rowSums(gp.mat)>0, colSums(gp.mat)>0, drop=FALSE]
    if (nrow(gp.mat)<2 || ncol(gp.mat)<2) return(0)
    colnames(gp.mat) <- make.unique(substr(colnames(gp.mat),1,40))
    imgPath <- paste0(imgName, ".", format)
    w.val <- if (is.na(width)) max(7, ncol(gp.mat)*0.6+3) else width/dpi
    h.val <- max(5, nrow(gp.mat)*0.25+2)
    .ov_open_fig_dev(imgPath, width=w.val, height=h.val, dpi=dpi, format=format)
    par(mar=c(1, 8, max(4, max(nchar(colnames(gp.mat)))*0.3), 1))
    nr <- nrow(gp.mat); nc <- ncol(gp.mat)
    plot(NA, xlim=c(0,nc), ylim=c(0,nr), xaxt="n", yaxt="n", xlab="", ylab="", bty="n", asp=NA)
    for (i in 1:nr) for (j in 1:nc) if (gp.mat[i,j]==1) rect(j-1,nr-i,j-0.05,nr-i+0.95, col="#F4837D", border="white", lwd=0.5)
    for (i in 0:nr) abline(h=i, col="#e0e0e0", lwd=0.3); for (j in 0:nc) abline(v=j, col="#e0e0e0", lwd=0.3)
    mtext(rownames(gp.mat), side=2, at=nr:1-0.5, las=1, line=0.5, cex=0.7, adj=1)
    text(x=1:nc-0.5, y=nr+0.3, labels=colnames(gp.mat), srt=45, adj=0, xpd=TRUE, cex=0.65)
    mtext("Input Genes", side=2, line=6.5, cex=0.9, font=2)
    mtext("Enriched Terms", side=3, line=max(2, max(nchar(colnames(gp.mat)))*0.15), cex=0.9, font=2)
    dev.off(); return(1)
  }, error = function(e) { message("PlotEnrichHeatmapPNG error: ", e$message); tryCatch(dev.off(), error=function(x){}); return(0) })
}
