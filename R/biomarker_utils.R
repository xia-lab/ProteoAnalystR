### Biomarker Analysis for ProteoAnalyst
### Adapted from MetaboAnalyst biomarker_utils.R
### Jeff Xia \email{jeff.xia@mcgill.ca}
### Adapted for ProteoAnalyst framework
### License: MIT

##############################################
## KEY ADAPTATIONS FOR PROTEOANALYST:
## 1. mSetObj -> separate dataSet, paramSet, analSet objects
## 2. .get.mSet() -> readDataset(dataName), readSet(analSet)
## 3. .set.mSet() -> RegisterData(dataSet), saveSet(analSet)
## 4. Data access: mSetObj$dataSet$norm -> dataSet$data.norm.transposed
## 5. Classes: mSetObj$dataSet$cls -> dataSet$cls
## 6. Analysis results: mSetObj$analSet -> analSet (separate global object)
## 7. File persistence using ov_qs_save() and ProteoAnalyst naming
##############################################

# ROCR::prediction treats the alphabetically-last label as the positive class, but
# Predict.class returns the probability of the SECOND factor level ([,2]). Those agree
# only when the levels happen to be in alphabetical order; when they are not, every AUC
# comes out as 1 - AUC. Pass the level order explicitly so the positive class is always
# the second level. For numeric labels this returns the sorted values, i.e. no change.
GetLabelOrdering <- function(labels){
  x <- if(is.list(labels)) labels[[1]] else labels;
  if(is.factor(x)){
    # Restricted to the labels actually present: ROCR rejects an ordering naming a
    # class the data does not contain, which a factor subset to two groups without
    # droplevels still carries. intersect keeps the LEVEL order, which is the point.
    intersect(levels(x), unique(as.character(unlist(labels))));
  }else{
    sort(unique(as.vector(unlist(labels))));
  }
}

##############################################
## Fold-contained column scaling (leakage-free CV) - shared with MetaboAnalystR
##############################################
## When the analysis matrix was column-scaled with statistics of all samples (mean
## centering, auto / Pareto / range scaling; dataSet$scale.norm), the scaling is re-fit on
## each training fold and the held-out fold is projected with the training statistics.
## Inert when dataSet$scale.norm is NULL / "NA" or dataSet$fold.scale.off is TRUE.
.fold.scale.type <- function(dataSet){
  sc <- dataSet$scale.norm;
  if(is.null(sc) || !(sc %in% c("MeanCenter", "AutoNorm", "ParetoNorm", "RangeNorm"))) return(NULL);
  if(isTRUE(dataSet$fold.scale.off)) return(NULL);
  sc;
}

.fold.scale <- function(x.train, x.test, type){
  if(is.null(type)) return(list(train = x.train, test = x.test));
  x.train <- as.matrix(x.train); x.test <- as.matrix(x.test);
  mu <- colMeans(x.train, na.rm = TRUE);
  den <- switch(type,
                MeanCenter = rep(1, ncol(x.train)),
                AutoNorm = apply(x.train, 2, stats::sd, na.rm = TRUE),
                ParetoNorm = sqrt(apply(x.train, 2, stats::sd, na.rm = TRUE)),
                RangeNorm = apply(x.train, 2, function(v) diff(range(v, na.rm = TRUE))));
  den[!is.finite(den) | den == 0] <- 1;
  tr <- sweep(sweep(x.train, 2, mu), 2, den, "/");
  te <- if(nrow(x.test)) sweep(sweep(x.test, 2, mu), 2, den, "/") else x.test;
  list(train = tr, test = te);
}

#'Numbers for subset selection
#'@description Return a series of number for subsets selection
#'@param feat.len Input the feature length
#'@export
GetFeatureNumbers <- function(feat.len){
  if(feat.len > 100){
    nFeatures <- c(5, 10, 15, 25, 50, 100);
  }else if(feat.len > 50){
    nFeatures <- c(3, 5, 10, 20, round(feat.len/2), feat.len);
  }else if(feat.len > 20){
    nFeatures <- c(2, 3, 5, 10, 20, feat.len);
  }else if(feat.len > 10){
    nFeatures <- c(2, 3, 5, 7, 10, feat.len);
  }else if(feat.len > 1){
    nFeatures <- sort(sample(2:feat.len));
  }else{
    print("Feature number is less than 2!")
    return();
  }
  nFeatures;
}

#'Make random partitions
#'@description Make random partitions, returns matrices indicating
#'whether the observation is in train/test for each run
#'note: try to get a balanced sampling for each group (classification)
#'or each quantile (regression). This is very useful for unbalanced data
#'@param y Input the data
#'@param propTraining By default set to 2/3
#'@param nRuns By default set to 30
#'@param rseed Input the random seed
GetTrainTestSplitMat <- function(y, propTraining = 2/3, nRuns = 30, rseed = 28051968){

  set.seed(rseed);

  nTotalSample <- length(y);

  smallestClass <- names(sort(table(y)))[1];
  nSmallest <- sum(y == smallestClass);

  nSmallestTrain <- round(propTraining * nSmallest);
  nBiggestTrain <- nSmallestTrain;

  nSmallestTest <- nSmallest - nSmallestTrain;
  nBiggestTest <- nTotalSample - (nSmallestTest + nSmallestTrain + nBiggestTrain);

  # sanity check for very large number of samples
  # for each run max 600 - 400 train, 200 test
  big.samples <- FALSE;
  if(nSmallestTrain > 400){
    big.samples <- TRUE;
    nSmallestTrain <- nBiggestTrain <- 400;
    nSmallestTest <- nBiggestTest <- 200;
  }

  # split up in smallest class indices and biggest class indices
  smallestIndices <- which(y == smallestClass)
  biggestIndices <- seq(along = y)[-smallestIndices]

  nTrainingSample <- nSmallestTrain + nBiggestTrain;
  nTestSample <- nSmallestTest + nBiggestTest;

  trainingSampleAllRuns <- matrix(0, nrow = nRuns, ncol = nTrainingSample)
  testSampleAllRuns  <- matrix(0, nrow = nRuns, ncol = nTestSample);

  for (irun in 1:nRuns) {
    sampleSmallestTrain <- sample(smallestIndices, nSmallestTrain);
    sampleBiggestTrain <- sample(biggestIndices, nBiggestTrain);
    trainingSampleRun <- c(sampleSmallestTrain, sampleBiggestTrain);
    indicesTrainingSample <- rep(FALSE, length = nTotalSample);
    indicesTrainingSample[trainingSampleRun] <- TRUE;
    trainingSampleAllRuns[irun, ] <- which(indicesTrainingSample);
    if(big.samples){
      testSampleAllRuns[irun, ] <- sample(which(!indicesTrainingSample), 200);
    }else{
      testSampleAllRuns[irun, ] <- which(!indicesTrainingSample);
    }
  }

  # return the results
  list(
    training.mat = trainingSampleAllRuns,
    testing.mat = testSampleAllRuns
  );
}

#'Choose two groups (when more than two groups uploaded)
#'@param dataName Input the dataset name
#'@param grps Group names to compare
#'@export
SetCurrentGroups <- function(dataName = "", grps){
  dataSet <- readDataset(dataName);
  paramSet <- readSet(paramSet, "paramSet");
  msgSet <- readSet(msgSet, "msgSet");

  if(length(grps) != 2){
    msgSet$current.msg <- "Biomarker analysis requires exactly two groups.";
    saveSet(msgSet, "msgSet");
    return(0);
  }

  cls <- dataSet$cls;
  sel.grps <- cls %in% grps;

  # subset data
  dataSet$data.norm.transposed <- dataSet$data.norm.transposed[sel.grps, , drop=FALSE];
  dataSet$cls <- factor(as.character(cls[sel.grps]));

  paramSet$biomarker.grps <- grps;
  msgSet$current.msg <- paste0("Selected groups: ", paste(grps, collapse = " vs "));

  saveSet(paramSet, "paramSet");
  saveSet(msgSet, "msgSet");
  return(RegisterData(dataSet));
}

#'Rank features using different methods
#'@param x.in Feature matrix (samples x features)
#'@param y.in Class labels
#'@param method Ranking method: "auroc", "ttest", "foldchange"
#'@param lvNum Number of latent variables for PLS
# Elastic-net fit that survives a small cross-validation fold.
#
# cv.glmnet needs enough members per class to hold folds out; inside MCCV the
# training subset is a fraction of the data, so it fails there and returned NULL.
# The caller then had no feature ranking, built no models, and the results page
# showed an empty "Best model (max AUC)". Fall back to a plain glmnet path and
# pick a mid-path lambda, which always yields coefficients.
# Returns list(fit, s) or NULL.
# Tie-free elastic-net importance: total |beta| across the whole lambda path.
#
# |beta| at a SINGLE lambda is mostly exact zeros, and GetImpFeatureMat ranks each
# CV run with rank(-imp), which AVERAGES ties -- so every zero-coefficient feature
# receives the same rank and "Selected Frequency" collapses to 1.0 for all of
# them. Used by BOTH RankFeatures and Predict.class: imp.cv (what the frequency
# plot actually ranks) is produced by Predict.class, so fixing only the former
# left the plot unchanged.
.ov_enet_imp <- function(x, y, feat.names) {
  fit <- try(glmnet::glmnet(as.matrix(x), as.factor(y), family = "binomial", alpha = 0.5), silent = TRUE);
  if (inherits(fit, "try-error")) {
    ef <- .ov_enet_fit(as.matrix(x), y);
    if (is.null(ef)) return(NULL);
    v <- abs(as.matrix(stats::coef(ef$fit, s = ef$s))[-1, 1]);
  } else {
    v <- rowSums(abs(as.matrix(stats::coef(fit))))[-1];
  }
  names(v) <- feat.names;
  v
}

.ov_enet_fit <- function(x, y) {
  if (!requireNamespace("glmnet", quietly = TRUE)) return(NULL);
  y <- as.factor(y);
  nfold <- max(3, min(5, min(table(y))));
  fit <- try(glmnet::cv.glmnet(x, y, family = "binomial", alpha = 0.5, nfolds = nfold), silent = TRUE);
  if (!inherits(fit, "try-error")) {
    return(list(fit = fit, s = "lambda.min"));
  }
  fit2 <- try(glmnet::glmnet(x, y, family = "binomial", alpha = 0.5), silent = TRUE);
  if (inherits(fit2, "try-error")) return(NULL);
  lam <- fit2$lambda[max(1L, ceiling(length(fit2$lambda) / 2L))];
  list(fit = fit2, s = lam);
}

RankFeatures <- function(x.in, y.in, method, lvNum){
  #msg("[RankFeatures] DEBUG: method=", method, " x.in dims=", nrow(x.in), "x", ncol(x.in), " y.in length=", length(y.in))
  #msg("[RankFeatures] DEBUG: y.in class=", class(y.in), " levels=", paste(levels(y.in), collapse=", "))
  #msg("[RankFeatures] DEBUG: Any NAs in x.in? ", any(is.na(x.in)), " Any NAs in y.in? ", any(is.na(y.in)))

  if(method == "rf"){ # use randomforest mean decrease accuracy
    #msg("[RankFeatures] DEBUG: Using randomForest method")
    rf <- randomForest::randomForest(x = x.in,y = y.in,importance=TRUE, keep.forest=F);
    return(randomForest::importance(rf)[ ,"MeanDecreaseAccuracy"]);
  }else if (method == "pls"){
    #msg("[RankFeatures] DEBUG: Using pls method with lvNum=", lvNum)
    ncls <- as.numeric(y.in)-1;
    datmat <- as.matrix(x.in);
    pls <- pls::plsr(ncls~datmat,method='oscorespls', ncomp=lvNum);
    return(Get.VIP(pls, lvNum));
  }else if(method == "svm"){
    #msg("[RankFeatures] DEBUG: Using svm method")
    svmres <- e1071::svm(x.in, y.in, type = 'C', kernel="linear");
    imp.vec <- (t(svmres$coefs) %*% svmres$SV)[1,]^2;
    names(imp.vec) <- colnames(x.in);
    return(imp.vec);
  }else if(method == "auroc"){ # univariate based ou area under ROC
    #msg("[RankFeatures] DEBUG: Using auroc method")
    imp.vec <- caTools::colAUC(x.in, y.in, plotROC=F)[1,];
    #msg("[RankFeatures] DEBUG: colAUC returned vector of length ", length(imp.vec))
    return(imp.vec);
  }else if(method == "tt"){ # univariate based ou area under ROC
    #msg("[RankFeatures] DEBUG: Using tt method")
    imp.vec <- Get.Fstat(x.in, as.factor(y.in)); # all f-stats
    names(imp.vec) <- colnames(x.in);
    return(imp.vec);
  }else if(method == "fisher"){ # univariate based ou area under ROC
    #msg("[RankFeatures] DEBUG: Using fisher method")
    imp.vec <- Get.Fisher(x.in, as.factor(y.in));
    names(imp.vec) <- colnames(x.in);
    return(imp.vec);
  }else if(method == "glmnet"){ # elastic net absolute coefficients
    if(!requireNamespace("glmnet", quietly=TRUE)){
      print("Package glmnet is not installed.");
      return(NULL);
    }
    # Importance = the feature's total |coefficient| ACROSS THE WHOLE LAMBDA PATH,
    # not |coefficient| at a single lambda.
    #
    # At one lambda, elastic net shrinks most coefficients to exactly 0, so the
    # importance vector is mostly ties at zero. GetImpFeatureMat ranks each CV run
    # with rank(-imp) -- which AVERAGES ties -- so every zero-coefficient feature
    # gets rank (n+1)/2, and any bestFeatNum above that counts EVERY feature as
    # selected in EVERY run. The "Selected Frequency" plot then collapses to a
    # flat 1.0 for all features, even for a 2-feature model. SVM / RF / PLS-DA
    # never show this because squared weights, MeanDecreaseAccuracy and VIP are
    # continuous.
    #
    # Summing |beta| over the regularisation path keeps elastic net's own notion
    # of importance (a feature entering early and staying large scores high, one
    # that never enters scores 0) while being effectively tie-free, so the
    # ranking machinery behaves as it does for the other learners.
    imp.vec <- .ov_enet_imp(x.in, y.in, colnames(x.in));
    if(is.null(imp.vec)){
      return(NULL);
    }
    return(imp.vec);
  }else{
    print(paste("Not supported method:", method));
    return(NULL);
  }
}

#'Calculate feature ranking for all features
#'@param dataName Dataset name
#'@param clust.num Number of clusters for k-means
#'@export
CalculateFeatureRanking <- function(dataName = "", clust.num=5){
  #save.image("feat.RData");
  dataSet <- readDataset(dataName);
  paramSet <- readSet(paramSet, "paramSet");
  msgSet <- readSet(msgSet, "msgSet");
  analSet <- readSet(analSet, "analSet");

  if(is.null(analSet)){
    analSet <- list();
  }
  if(is.null(analSet$LR)){
    analSet$LR <- list();
  }

  analSet$LR$LRConverged <- "FALSE";

  x  <- dataSet$data.norm.transposed;
  if (is.null(x)) {
    x <- t(dataSet$data.norm); # samples x features
  }
  y <- factor(dataSet$cls);
  if (length(y) == 0 || nlevels(y) < 2) {
    msgSet$current.msg <- "Not enough groups for ROC/feature ranking.";
    saveSet(msgSet, "msgSet");
    return(0)
  }
  if (nrow(x) != length(y)) {
    #msg("[CalculateFeatureRanking] WARNING: nrow(x) != length(y); attempting to realign.")
    if (ncol(x) == length(y)) {
      x <- t(x)
    }
    if (nrow(x) != length(y)) {
      msgSet$current.msg <- "Sample labels do not align with data for feature ranking.";
      saveSet(msgSet, "msgSet");
      return(0)
    }
  }

  # AUC
  auc <- caTools::colAUC(x, y, plotROC=F)[1,];

  # T-test p-values
  ttp <- GetROCTtestP(x, y);

  # Fold change - use data before normalization if available
  if(file.exists("data.raw.qs")){
    data <- ov_qs_read("data.raw.qs"); # expected samples x features
    sam.order <- if (!is.null(rownames(data))) intersect(rownames(x), rownames(data)) else rownames(x)
    feat.order <- if (!is.null(colnames(data))) intersect(colnames(x), colnames(data)) else colnames(x)
    if (length(sam.order) == 0 || length(feat.order) == 0) {
      data <- x;  # fallback if no overlap
    } else {
      data <- data[sam.order, feat.order, drop=FALSE];
      x <- x[match(sam.order, rownames(x)), feat.order, drop=FALSE]
      y <- y[match(sam.order, rownames(x))]
    }
  }else{
    data <- x;  # fallback to normalized
  }

  if (nlevels(y) < 2) {
    msgSet$current.msg <- "Not enough groups for ROC/feature ranking.";
    saveSet(msgSet, "msgSet");
    return(0)
  }
  if (length(y) != nrow(data)) {
    msgSet$current.msg <- "Sample labels do not align with data for feature ranking.";
    saveSet(msgSet, "msgSet");
    return(0)
  }

  idx1 <- which(y==levels(y)[1])
  idx2 <- which(y==levels(y)[2])
  if (length(idx1) == 0 || length(idx2) == 0) {
    msgSet$current.msg <- "Group labels do not match any samples for feature ranking.";
    saveSet(msgSet, "msgSet");
    return(0)
  }
  m1 <- colMeans(data[idx1, , drop=FALSE]);
  m2 <- colMeans(data[idx2, , drop=FALSE]);
  ratio <- m1/m2;
  ratio[ratio < 0] <- 0;
  fc <- signif(log2(ratio), 5);
  fc[is.infinite(fc) & fc < 0] <- -99;
  fc[is.infinite(fc) & fc > 0] <- 99;

  # K-means clustering
  if(ncol(x) > 1){
    kms <- ComputeKmeanClusters(t(x), clust.num);
    feat.rank.mat <- data.frame(AUC=auc, Pval=ttp, FC=fc, clusters = kms);
    rownames(feat.rank.mat) <- colnames(x);

    ord.inx <- order(feat.rank.mat$AUC, decreasing=T);
    feat.rank.mat  <- data.matrix(feat.rank.mat[ord.inx, , drop=FALSE]);
  }else{
    feat.rank.mat <- data.matrix(data.frame(AUC=auc, Pval=ttp, FC=fc, clusters=1))
  }

  # Format and save
  feat.rank.mat <- signif(feat.rank.mat, digits = 5);

  # Save to analSet
  analSet$feat.rank.mat <- feat.rank.mat;

  # Export to CSV
  if(!is.null(analSet$mode) && analSet$mode == "univ"){
    fast.write.csv(feat.rank.mat, file="biomarker_univ_ranking.csv");
  }else{
    fast.write.csv(feat.rank.mat, file="biomarker_feature_ranking.csv");
  }

  msgSet$current.msg <- paste0("Feature ranking calculated for ", nrow(feat.rank.mat), " features.");

  saveSet(analSet, "analSet");
  saveSet(msgSet, "msgSet");
  return(RegisterData(dataSet));
}

# K-means clustering helper
ComputeKmeanClusters <- function(data, clust.num){
  set.seed(28051968);
  km.out <- kmeans(data, clust.num, nstart=100);
  return(km.out$cluster);
}

#'Update k-means clustering
#'@param dataName Dataset name
#'@param clust.num Number of clusters
#'@export
UpdateKmeans <- function(dataName = "", clust.num=5){
  analSet <- readSet(analSet, "analSet");
  msgSet <- readSet(msgSet, "msgSet");

  if(is.null(analSet$feat.rank.mat)){
    msgSet$current.msg <- "Feature ranking must be calculated first.";
    saveSet(msgSet, "msgSet");
    return(0);
  }

  dataSet <- readDataset(dataName);
  x <- dataSet$data.norm.transposed;
  kms <- ComputeKmeanClusters(t(x), clust.num);

  analSet$feat.rank.mat[, "clusters"] <- kms[rownames(analSet$feat.rank.mat)];

  saveSet(analSet, "analSet");
  msgSet$current.msg <- paste0("K-means clustering updated with ", clust.num, " clusters.");
  saveSet(msgSet, "msgSet");

  return(1);
}

#'Set analysis mode
#'@param dataName Dataset name
#'@param mode Analysis mode: "univ" or "multivar"
#'@export
SetAnalysisMode <- function(dataName = "", mode){
  analSet <- readSet(analSet, "analSet");
  paramSet <- readSet(paramSet, "paramSet");
  msgSet <- readSet(msgSet, "msgSet");

  if(is.null(analSet)){
    analSet <- list();
  }

  analSet$mode <- mode;
  analSet$type <- "roc";

  paramSet$biomarker.mode <- mode;
  msgSet$current.msg <- paste0("Biomarker analysis mode set to: ", mode);

  saveSet(analSet, "analSet");
  saveSet(paramSet, "paramSet");
  saveSet(msgSet, "msgSet");

  return(1);
}

#'Perform cross-validation for biomarker exploration
#'@param dataName Dataset name
#'@param cls.method Classification method: "pls", "plsda", "rf", "svm"
#'@param rank.method Feature ranking method: "auroc", "ttest", "foldchange"
#'@param lvNum Number of latent variables
#'@param propTraining Proportion for training (default 2/3)
#'@export
PerformCV.explore <- function(dataName = "", cls.method, rank.method="auroc", lvNum=2, propTraining=2/3){

  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  paramSet <- readSet(paramSet, "paramSet");
  msgSet <- readSet(msgSet, "msgSet");

  if(is.null(analSet)){
    analSet <- list();
  }

  analSet$exp.method <- cls.method;
  analSet$rank.method <- rank.method;
  analSet$exp.lvNum <- lvNum;

  # Fold-wise covariate adjustment context (NULL when no adjustment was applied).
  # When active, CV runs on the UN-adjusted base data and re-fits the covariate
  # adjustment inside each training fold so held-out samples never influence the
  # adjustment (prevents over-optimistic AUC/accuracy from information leakage).
  adj.ctx <- .GetCVAdjustContext(dataSet);
  if(!is.null(adj.ctx)){
    data <- adj.ctx$base.data;
    cls <- adj.ctx$cls;
    msg("[PerformCV.explore] Covariate adjustment is re-fit within each CV training fold (leakage-free).");
  } else {
    data <- dataSet$data.norm.transposed;
    cls <- dataSet$cls;
  }

  # DEBUG: Check what we received
  #msg("[PerformCV.explore] DEBUG: data is.null? ", is.null(data))
  if (!is.null(data)) {
    #msg("[PerformCV.explore] DEBUG: data class: ", class(data))
    #msg("[PerformCV.explore] DEBUG: data dimensions: ", nrow(data), " x ", ncol(data))
    #msg("[PerformCV.explore] DEBUG: data has rownames? ", !is.null(rownames(data)))
    #msg("[PerformCV.explore] DEBUG: data has colnames? ", !is.null(colnames(data)))
    #msg("[PerformCV.explore] DEBUG: Any NAs in data? ", any(is.na(data)))
  }
  #msg("[PerformCV.explore] DEBUG: cls is.null? ", is.null(cls))
  if (!is.null(cls)) {
    #msg("[PerformCV.explore] DEBUG: cls class: ", class(cls))
    #msg("[PerformCV.explore] DEBUG: cls length: ", length(cls))
    #msg("[PerformCV.explore] DEBUG: cls levels: ", paste(levels(cls), collapse=", "))
    #msg("[PerformCV.explore] DEBUG: cls table: ", paste(names(table(cls)), "=", table(cls), collapse=", "))
    #msg("[PerformCV.explore] DEBUG: Any NAs in cls? ", any(is.na(cls)))
  }

  # number of subsampling to produce smooth curve
  if(nrow(data) > 500){
    nRuns <- 10;
  }else if(nrow(data) > 200){
    nRuns <- 20;
  }else if(nrow(data) > 100){
    nRuns <- 30;
  }else{
    nRuns <- 50;
  }

  nFeatures <- GetFeatureNumbers(ncol(data));
  fold.type <- .fold.scale.type(dataSet);
  analSet$fold.scaling <- if(is.null(fold.type)) "none" else fold.type;

  #msg("[PerformCV.explore] DEBUG: nFeatures = ", paste(nFeatures, collapse=", "))

  feat.outp <- actualCls <- vector(length = nRuns, mode = "list");

  perf.outp <- vector(length = length(nFeatures), mode = "list");
  perf.outp <- lapply(perf.outp, function(x){x <- vector(length = nRuns, mode = "list"); return(x)});
  auc.mat <- accu.mat <- matrix(nrow=nRuns, ncol=length(nFeatures));

  #msg("[PerformCV.explore] DEBUG: About to call GetTrainTestSplitMat with cls length=", length(cls), " propTraining=", propTraining, " nRuns=", nRuns)

  splitMat <- GetTrainTestSplitMat(cls, propTraining, nRuns);
  trainRuns <- splitMat$training.mat;
  testRuns <- splitMat$testing.mat;

  #msg("[PerformCV.explore] DEBUG: trainRuns dimensions: ", nrow(trainRuns), " x ", ncol(trainRuns))
  #msg("[PerformCV.explore] DEBUG: testRuns dimensions: ", nrow(testRuns), " x ", ncol(testRuns))

  #msg("[PerformCV.explore] Starting cross-validation with ", nRuns, " runs and ", length(nFeatures), " feature subsets");

  for (irun in 1:nRuns){
    if (irun == 1) {
      #msg("[PerformCV.explore] DEBUG: Starting iteration ", irun)
    }
    trainingSampleRun <- trainRuns[irun, ]
    testSampleRun <- testRuns[irun, ];

    if (irun == 1) {
      #msg("[PerformCV.explore] DEBUG: trainingSampleRun is logical? ", is.logical(trainingSampleRun))
      #msg("[PerformCV.explore] DEBUG: trainingSampleRun length: ", length(trainingSampleRun))
      #msg("[PerformCV.explore] DEBUG: trainingSampleRun sum: ", sum(trainingSampleRun))
      #msg("[PerformCV.explore] DEBUG: testSampleRun sum: ", sum(testSampleRun))
    }

    trainingSampleRun.raw <- data[trainingSampleRun, , drop=FALSE];
    testSampleRun.raw <- data[testSampleRun, , drop=FALSE];
    y.train <- cls[trainingSampleRun];
    actualCls[[irun]] <- y.test <- cls[testSampleRun];

    # Re-fit covariate adjustment on THIS fold's training samples only, then
    # apply the training-derived projection to the held-out samples. Held-out
    # expression/outcome is never used to fit the adjustment (only its known
    # covariate values), so the CV estimate is free of adjustment leakage.
    if(!is.null(adj.ctx) && !is.null(adj.ctx$covariate.design)){
      fold.adj <- .RemoveCovariateEffectFold(
        trainingSampleRun.raw, testSampleRun.raw,
        adj.ctx$primary.design[trainingSampleRun, , drop=FALSE],
        adj.ctx$covariate.design[trainingSampleRun, , drop=FALSE],
        adj.ctx$covariate.design[testSampleRun, , drop=FALSE]);
      train.fold <- fold.adj$train;
      test.fold <- fold.adj$test;
    } else {
      train.fold <- trainingSampleRun.raw;
      test.fold <- testSampleRun.raw;
    }
    # column scaling re-fit on the training fold only (leakage-free)
    fs <- .fold.scale(train.fold, test.fold, fold.type);
    train.fold <- fs$train; test.fold <- fs$test;
    x.in <- train.fold;

    if (irun == 1) {
      #msg("[PerformCV.explore] DEBUG: x.in dimensions: ", nrow(x.in), " x ", ncol(x.in))
      #msg("[PerformCV.explore] DEBUG: y.train length: ", length(y.train), " levels: ", paste(levels(y.train), collapse=", "))
      #msg("[PerformCV.explore] DEBUG: y.train table: ", paste(names(table(y.train)), "=", table(y.train), collapse=", "))
      #msg("[PerformCV.explore] DEBUG: Any NAs in x.in? ", any(is.na(x.in)))
      #msg("[PerformCV.explore] DEBUG: Any NAs in y.train? ", any(is.na(y.train)))
      #msg("[PerformCV.explore] DEBUG: About to call RankFeatures with method=", rank.method)
    }

    # Feature ranking using only training data
    imp.vec <- RankFeatures(x.in, y.train, rank.method, lvNum);

    if (irun == 1) {
      #msg("[PerformCV.explore] DEBUG: RankFeatures returned vector of length: ", length(imp.vec))
      #msg("[PerformCV.explore] DEBUG: Any NAs in imp.vec? ", any(is.na(imp.vec)))
      #msg("[PerformCV.explore] DEBUG: First 5 values: ", paste(head(imp.vec, 5), collapse=", "))
    }

    feat.outp[[irun]] <- imp.vec;
    ord.inx <- order(imp.vec, decreasing = TRUE);
    # rank features on the fold-adjusted training data; reorder both the adjusted
    # training and held-out matrices consistently for classifier building
    train.ord <- train.fold[, ord.inx, drop=FALSE];
    test.ord <- test.fold[, ord.inx, drop=FALSE];

    # building classifiers for each number of selected features and test on the test data
    for (inum in seq(along = nFeatures)){
      if (irun == 1 && inum == 1) {
        #msg("[PerformCV.explore] DEBUG: Inner loop - inum=", inum, " nFeatures[inum]=", nFeatures[inum])
      }

      x.train <- train.ord[, 1:nFeatures[inum], drop=FALSE];
      x.test <- test.ord[, 1:nFeatures[inum], drop=FALSE];

      if (irun == 1 && inum == 1) {
        #msg("[PerformCV.explore] DEBUG: x.train dimensions: ", nrow(x.train), " x ", ncol(x.train))
        #msg("[PerformCV.explore] DEBUG: x.test dimensions: ", nrow(x.test), " x ", ncol(x.test))
        #msg("[PerformCV.explore] DEBUG: About to call Predict.class with method=", cls.method)
      }

      prob.out <- Predict.class(x.train, y.train, x.test, cls.method, lvNum);

      if (irun == 1 && inum == 1) {
        #msg("[PerformCV.explore] DEBUG: prob.out class: ", class(prob.out))
        #msg("[PerformCV.explore] DEBUG: prob.out length: ", length(prob.out))
        #msg("[PerformCV.explore] DEBUG: Any NAs in prob.out? ", any(is.na(prob.out)))
        #msg("[PerformCV.explore] DEBUG: y.test length: ", length(y.test))
        #msg("[PerformCV.explore] DEBUG: About to create ROCR prediction object")
      }

      # calculate AUC for each
      pred <- ROCR::prediction(prob.out, y.test, label.ordering = GetLabelOrdering(y.test));
      auc.mat[irun, inum] <- slot(ROCR::performance(pred, "auc"), "y.values")[[1]];

      perf.outp[[inum]][[irun]] <- prob.out;
      pred.out <- as.factor(ifelse(prob.out > 0.5, 1, 0));
      accu.mat[irun, inum] <- Get.Accuracy(table(pred.out, y.test));

      if (irun == 1 && inum == 1) {
        #msg("[PerformCV.explore] DEBUG: Successfully completed iteration irun=1, inum=1")
      }
    }
  }

  #############################################################################
  ## prepare results for default plotting
  ## 1) get best model based on AUROC for prob.view and imp.feature calculation
  ## 2) calculate accuracy and roc for all models under comparison
  #############################################################################

  preds <- vector(length = length(nFeatures), mode = "list");
  act.vec <- unlist(actualCls); # same for all subsets
  for(m in 1:length(nFeatures)){
    prob.vec <- unlist(perf.outp[[m]]);
    pred <- ROCR::prediction(prob.vec, act.vec, label.ordering = GetLabelOrdering(act.vec));
    preds[[m]] <- pred; # prediction obj
  }

  # accu.mat and preds are for all models
  colnames(accu.mat) <- colnames(auc.mat) <- names(preds) <- paste(nFeatures, sep = "");
  auc.vec <- colMeans(auc.mat);

  auc.cis <- GetCIs(auc.mat);
  # get the best based on AUROC, preferring PARSIMONY among statistically
  # indistinguishable models (the 1-SE rule).
  #
  # Plain which.max breaks down when the AUC curve is flat across feature-subset
  # sizes, because the winner is then decided by noise. Elastic net makes this
  # routine: it performs its OWN internal selection, so restricting the input to
  # the top-N features and re-regularising barely moves the AUC, and the maximum
  # drifts to the FULL feature set. "Best Model" then means "all features", which
  # in turn makes Selected Frequency 1.0 for every feature by construction --
  # every feature is inside the subset in every run.
  #
  # Taking the smallest subset whose mean AUC is within one standard error of the
  # best gives the model a reader would actually choose, and matches what glmnet
  # itself does with lambda.1se. On a curve with a genuine peak (PLS-DA, SVM, RF)
  # this is the peak or one step inside it, so those methods are essentially
  # unchanged.
  # which.max returns integer(0) when EVERY auc is NA, which propagates as an
  # empty/NA model index: the "Best Model" dropdown renders blank and R indexes
  # test.feats with nothing. Guard it so a best model always exists.
  best.model.inx <- if(all(is.na(auc.vec))) 1L else which.max(auc.vec);
  if(length(best.model.inx) != 1L || is.na(best.model.inx)) best.model.inx <- 1L;
  best.se <- tryCatch(stats::sd(auc.mat[, best.model.inx], na.rm = TRUE) / sqrt(nrow(auc.mat)),
                      error = function(e) NA_real_);
  if(!is.na(best.se) && best.se > 0){
    within <- which(auc.vec >= (auc.vec[best.model.inx] - best.se));
    if(length(within) > 0){
      best.model.inx <- min(within);
    }
  }

  analSet$multiROC <- list(
    type = analSet$type,
    train.mat = trainRuns,

    # record raw output
    test.feats = nFeatures,
    pred.cv = perf.outp,
    true.cv = actualCls,
    imp.cv = feat.outp,

    # record processed output
    pred.list = preds,
    accu.mat = accu.mat,
    auc.vec = auc.vec,
    auc.mat = auc.mat,
    auc.ci = auc.cis,
    best.inx = best.model.inx
  );

  # Save results
  ov_qs_save(analSet$multiROC, "biomarker_cv_explore.qs");

  msgSet$current.msg <- paste0("Cross-validation completed. Best model: ", nFeatures[best.model.inx],
                               " features (AUC=", round(auc.vec[best.model.inx], 3), ")");

  saveSet(analSet, "analSet");
  saveSet(msgSet, "msgSet");

  return(RegisterData(dataSet));
}

#'Predict class probabilities
#'@param x.train Training features
#'@param y.train Training labels
#'@param x.test Test features
#'@param clsMethod Classification method
#'@param lvNum Number of components
#'@param imp.out Return feature importances?
Predict.class <- function(x.train, y.train, x.test, clsMethod="pls", lvNum, imp.out=F){

  #msg("[Predict.class] DEBUG: Called with clsMethod='", clsMethod, "', imp.out=", imp.out, ", lvNum=", lvNum);
  #msg("[Predict.class] DEBUG: x.train dim: ", nrow(x.train), " x ", ncol(x.train));
  #msg("[Predict.class] DEBUG: x.test dim: ", nrow(x.test), " x ", ncol(x.test));
  #msg("[Predict.class] DEBUG: y.train class: ", class(y.train), ", length: ", length(y.train));

  if(clsMethod == "rf"){
    #msg("[Predict.class] DEBUG: Entering RF branch");
    rf.obj <- randomForest::randomForest(x.train, y.train, importance=imp.out, ntree=100);
    prob.out <- predict(rf.obj, x.test, type="prob")[,2];
    if(imp.out){
      imp.vec <- randomForest::importance(rf.obj)[,1];
      #msg("[Predict.class] DEBUG: RF returning list with prob.out length=", length(prob.out), ", imp.vec length=", length(imp.vec));
      return(list(prob.out=prob.out, imp.vec=imp.vec));
    }
    #msg("[Predict.class] DEBUG: RF returning prob.out only, length=", length(prob.out));
  }else if(clsMethod == "svm"){
    #msg("[Predict.class] DEBUG: Entering SVM branch");
    svm.obj <- e1071::svm(x.train, y.train, probability=TRUE);
    prob.out <- attr(predict(svm.obj, x.test, probability=TRUE), "probabilities")[, levels(y.train)[2]]; # by name: e1071 orders columns by first appearance, not level
    if(imp.out){
      # SVM doesn't have direct feature importance, return empty vector
      imp.vec <- rep(0, ncol(x.train));
      names(imp.vec) <- colnames(x.train);
      #msg("[Predict.class] DEBUG: SVM returning list with prob.out length=", length(prob.out), ", imp.vec length=", length(imp.vec));
      return(list(prob.out=prob.out, imp.vec=imp.vec));
    }
    #msg("[Predict.class] DEBUG: SVM returning prob.out only, length=", length(prob.out));
  }else if(clsMethod == "lr"){
    #msg("[Predict.class] DEBUG: Entering LR branch");
    # Logistic regression with selected variables
    x <- x.train;
    y <- y.train;
    xx.test <- x.test;

    names.x.origin <- colnames(x);
    colnames(x) <- paste0("V", 1:ncol(x));
    colnames(xx.test) <- colnames(x);

    data.xy <- data.frame(y, x);
    #msg("[Predict.class] DEBUG: LR calling logisticReg with data.xy dim: ", nrow(data.xy), " x ", ncol(data.xy));
    model <- logisticReg(data.xy);
    #msg("[Predict.class] DEBUG: LR model coefficients: ", paste(names(model$coefficients), collapse=", "));
    prob.out <- predict(model, as.data.frame(xx.test), type="response");
    #msg("[Predict.class] DEBUG: LR prob.out class: ", class(prob.out), ", length: ", length(prob.out));
    if(imp.out){
      imp.vec <- names(model$coefficients)[-1];
      #msg("[Predict.class] DEBUG: LR imp.vec class: ", class(imp.vec), ", length: ", length(imp.vec));
      result <- list(prob.out=prob.out, imp.vec=imp.vec);
      #msg("[Predict.class] DEBUG: LR returning list with names: ", paste(names(result), collapse=", "));
      return(result);
    }
    #msg("[Predict.class] DEBUG: LR returning prob.out only, length=", length(prob.out));
  }else if(clsMethod == "glmnet"){ # elastic net
    if(!requireNamespace("glmnet", quietly=TRUE)){
      stop("Package glmnet is required for elastic net classification.");
    }
    x.tr <- as.matrix(x.train);
    x.te <- as.matrix(x.test);
    y.fac <- as.factor(y.train);
    ef <- .ov_enet_fit(x.tr, if (exists("y.fac", inherits=FALSE)) y.fac else y.train);
    if(is.null(ef)){
      stop("Elastic net could not be fitted on this training subset.");
    }
    prob.out <- as.numeric(stats::predict(ef$fit, newx=x.te, s=ef$s, type="response"));
    names(prob.out) <- rownames(x.test);
    if(imp.out){
      # Path-based, not single-lambda -- see .ov_enet_imp. This vector becomes
      # analSet$multiROC$imp.cv, which the Selected Frequency plot ranks.
      imp.vec <- .ov_enet_imp(x.tr, if (exists("y.fac", inherits=FALSE)) y.fac else y.train, colnames(x.train));
      if (is.null(imp.vec)) {
        imp.vec <- abs(as.matrix(stats::coef(ef$fit, s = ef$s))[-1, 1]);
        names(imp.vec) <- colnames(x.train);
      }
      return(list(prob.out=prob.out, imp.vec=imp.vec));
    }
  }else{ # pls or plsda
    #msg("[Predict.class] DEBUG: Entering PLS branch");
    # plsr() requires a NUMERIC response -- y.train arrives as a 2-level factor
    # (RF/SVM accept it, PLS does not), so map it to 0/1 the same way
    # RankFeatures() does for its PLS ranking. Without this the whole PLS-DA
    # method errors out and is silently dropped from the multivariate panel.
    y.num <- as.numeric(y.train) - 1;
    # Cap components at the number of features in this (possibly tiny) CV subset
    # -- plsr errors with "Invalid number of components" when ncomp > ncol, which
    # happens on the smallest feature-subset models of the explore sweep.
    ncomp.use <- max(1L, min(lvNum, ncol(x.train)));
    pls.obj <- pls::plsr(y.num ~ x.train, ncomp=ncomp.use, validation="none");
    # plsr predict() returns a 3-D array [obs x response x ncomp]; flatten to a
    # numeric vector so the downstream ROCR::prediction() (which builds the ROC)
    # accepts it -- an array trips "Format of predictions is invalid".
    score.out <- as.numeric(predict(pls.obj, x.test, ncomp=ncomp.use));
    # as.numeric() drops the sample names, which the Prob. View needs to place
    # each sample (unnamed scores left every sample at the 0.5 default).
    names(score.out) <- rownames(x.test);
    # The 0/1-coded response already puts the class boundary at 0.5, so clip
    # rather than min-max rescale per batch: rescaling gave NaN for a single
    # new sample and forced any two new/hold-out samples to opposite classes.
    prob.out <- pmin(pmax(score.out, 0), 1);
    if(imp.out){
      imp.vec <- Get.VIP(pls.obj, comp=ncomp.use);
      #msg("[Predict.class] DEBUG: PLS returning list with prob.out length=", length(prob.out), ", imp.vec length=", length(imp.vec));
      return(list(prob.out=prob.out, imp.vec=imp.vec));
    }
    #msg("[Predict.class] DEBUG: PLS returning prob.out only, length=", length(prob.out));
  }
  #msg("[Predict.class] DEBUG: Returning prob.out (fallthrough), class: ", class(prob.out));
  return(prob.out);
}

#'Build covariate/primary-condition design matrices for fold-wise adjustment
#'@description Construct the design matrices used to regress covariate/batch
#' effects out of biomarker data. Only covariate *values* (e.g. age, sex, batch)
#' are used here; the outcome/expression is never touched, so this is safe to
#' build once from all samples and subset per fold without leaking held-out
#' information. The intercept is dropped from the covariate design because
#' removeBatchEffect-style adjustment only subtracts covariate contributions
#' while preserving the primary condition (kept in \code{primary.design}).
#'@param meta.info Data frame of sample metadata (rows aligned to data rows)
#'@param primary.condition Name of the primary condition column (kept, not removed)
#'@param adj.vec Character vector of covariate/batch column names to remove
#'@return list(primary.design, covariate.design) or NULL covariate.design if none
.BuildCovariateDesign <- function(meta.info, primary.condition, adj.vec){
  var.types <- sapply(meta.info, class);
  chr.inx <- var.types == "character";
  if(any(chr.inx)){
    # single-bracket (no comma) indexes columns and preserves the data.frame
    meta.info[chr.inx] <- lapply(meta.info[chr.inx], factor);
  }

  primary.design <- model.matrix(as.formula(paste0("~ ", primary.condition)), data=meta.info);
  covariate.design <- model.matrix(as.formula(paste0("~ ", paste(adj.vec, collapse=" + "))), data=meta.info);

  # drop intercept from covariates; the primary-condition design keeps its own
  if(ncol(covariate.design) > 1){
    covariate.design <- covariate.design[, -1, drop=FALSE];
  } else {
    covariate.design <- NULL;
  }

  primary.design <- as.matrix(primary.design);
  storage.mode(primary.design) <- "double";
  if(!is.null(covariate.design)){
    covariate.design <- as.matrix(covariate.design);
    storage.mode(covariate.design) <- "double";
  }

  list(primary.design = primary.design, covariate.design = covariate.design);
}

#'Remove covariate effects fold-wise (leakage-free)
#'@description Estimate covariate-removal coefficients from TRAINING samples only
#' (limma::lmFit of expression on the primary condition + covariates), then
#' subtract the covariate contribution from both the training and the held-out
#' test samples. The held-out fold contributes only its covariate *values* (used
#' to build \code{cov.test}); its expression and outcome are never used to fit the
#' adjustment, so the resulting cross-validation performance is not inflated by
#' information leakage. This is the fold-wise analogue of limma::removeBatchEffect.
#'@param x.train Training expression, samples x features
#'@param x.test Held-out expression, samples x features
#'@param primary.train Primary-condition design for training rows (kept)
#'@param cov.train Covariate design (no intercept) for training rows (removed)
#'@param cov.test Covariate design (no intercept) for held-out rows (removed)
#'@return list(train, test) with covariate effects removed
.RemoveCovariateEffectFold <- function(x.train, x.test, primary.train, cov.train, cov.test){
  if(is.null(cov.train) || ncol(cov.train) == 0){
    return(list(train = x.train, test = x.test));
  }

  # Center covariates by their TRAINING means (mirrors limma::removeBatchEffect,
  # which preserves the overall data mean) and apply the SAME training means to
  # the held-out fold. Using training means -- not the held-out fold's own means
  # -- is what keeps the adjustment free of held-out information.
  cov.means <- colMeans(cov.train);
  cov.train.c <- sweep(cov.train, 2, cov.means, "-");
  cov.test.c  <- sweep(cov.test,  2, cov.means, "-");

  # linear-model fit on TRAINING samples only: expression ~ primary + covariates,
  # estimated with limma::lmFit (limma models features x samples, so the training
  # matrix is transposed for the fit and the coefficients transposed back)
  X <- cbind(primary.train, cov.train.c);         # n.train x (p.primary + p.cov)
  if(qr(X)$rank < ncol(X)){
    stop(paste0(
      "Fold-wise covariate adjustment is not estimable in this training split. ",
      "Ensure every categorical covariate level is represented in training and ",
      "is not perfectly confounded with the outcome, or reduce the adjustment model."
    ));
  }
  fit <- limma::lmFit(t(x.train), design = X);
  beta <- t(fit$coefficients);                    # (p.primary + p.cov) x features

  cov.cols <- (ncol(primary.train) + 1):(ncol(primary.train) + ncol(cov.train));
  beta.cov <- beta[cov.cols, , drop=FALSE];       # p.cov x features
  if(anyNA(beta.cov)){
    stop("Fold-wise covariate adjustment produced non-estimable coefficients.");
  }

  train.adj <- x.train - cov.train.c %*% beta.cov; # apply training-derived projection
  test.adj  <- x.test  - cov.test.c  %*% beta.cov; # to held-out fold (covariate values only)

  list(train = train.adj, test = test.adj);
}

#'Project new/held-out samples into the covariate-adjusted space used for training
#'@description When covariate/batch adjustment is active, the final biomarker model
#' is trained on the globally fitted linear-adjustment matrix
#' (\code{dataSet$data.norm.transposed}).
#' Genuinely new or unlabeled samples (rows whose class label is blank/Unknown) and
#' user hold-out samples are stored UN-adjusted, so predicting them directly applies
#' the model to inputs on a different feature scale -- a train/serve mismatch. This
#' maps those samples through the SAME covariate removal, estimated on the labeled
#' training samples only and applied via their covariate values (the leakage-free
#' linear projection also used inside cross-validation). ComBat, when requested,
#' is restricted to the exploratory whole-dataset display and is never the feature
#' space used to train or serve a biomarker model. Rows with missing covariate
#' metadata, or a batch/covariate level unseen in training, are rejected with a
#' warning (a new batch cannot be corrected from training data alone).
#'@param dataSet The dataset object (must carry $cv.adjust when adjustment is active)
#'@param new.mat Samples x features matrix of new/held-out samples to project
#'@return new.mat with covariate effects removed, unchanged if adjustment is not
#' active, or NULL when the required training-compatible metadata are unavailable
.AdjustNewSamplesForPrediction <- function(dataSet, new.mat){
  if(is.null(new.mat) || nrow(new.mat) == 0) return(new.mat);
  ctx <- dataSet$cv.adjust;
  if(!isTRUE(dataSet$covariate.adjusted) || is.null(ctx) ||
     is.null(ctx$base.data) || is.null(ctx$adj.vec) || length(ctx$adj.vec) == 0){
    return(new.mat);   # no covariate adjustment active -> nothing to match
  }

  meta.full <- dataSet$meta.info.original;
  if(is.null(meta.full)) meta.full <- dataSet$meta.info;
  rn <- rownames(new.mat);
  if(is.null(rn) || is.null(meta.full) || !all(rn %in% rownames(meta.full))){
    warning("Prediction skipped: covariate metadata are unavailable for adjusted inputs.");
    return(NULL);
  }

  prim <- ctx$primary.condition;
  train.meta <- ctx$meta.info;             # labeled training rows (aligned to base.data)
  new.meta   <- meta.full[rn, , drop=FALSE];

  # New rows have no valid primary condition; assign a dummy training level purely
  # so model.matrix builds. The primary block is never subtracted, so the dummy
  # value cannot affect the covariate removal applied to the new rows.
  prim.levels <- levels(factor(train.meta[[prim]]));
  new.meta[[prim]] <- factor(prim.levels[1], levels=prim.levels);

  # Align covariate factor levels to training; an unseen level cannot be corrected.
  for(v in ctx$adj.vec){
    if(anyNA(new.meta[[v]])){
      warning(paste0("Prediction skipped: covariate '", v,
                     "' is missing for one or more prediction samples."));
      return(NULL);
    }
    if(is.numeric(train.meta[[v]])) next;
    tl <- levels(factor(train.meta[[v]]));
    nv <- as.character(new.meta[[v]]);
    if(any(is.na(nv) | !(nv %in% tl))){
      warning(paste0("Prediction skipped: level of '", v,
                     "' was not observed in training and cannot be adjusted."));
      return(NULL);
    }
    new.meta[[v]]   <- factor(nv, levels=tl);
    train.meta[[v]] <- factor(as.character(train.meta[[v]]), levels=tl);
  }

  # Build train + new designs on a COMBINED frame so covariate columns line up.
  vars <- unique(c(prim, ctx$adj.vec));
  comb.meta <- rbind(train.meta[, vars, drop=FALSE], new.meta[, vars, drop=FALSE]);
  design.all <- .BuildCovariateDesign(comb.meta, prim, ctx$adj.vec);
  if(is.null(design.all$covariate.design)) {
    warning("Prediction skipped: no estimable covariate columns are available.")
    return(NULL)
  }

  n.tr   <- nrow(train.meta);
  tr.idx <- seq_len(n.tr);
  nw.idx <- (n.tr + 1):nrow(comb.meta);

  feats <- intersect(colnames(ctx$base.data), colnames(new.mat));
  if(length(feats) == 0) {
    warning("Prediction skipped: no adjusted training features match the prediction input.")
    return(NULL)
  }
  x.train <- ctx$base.data[, feats, drop=FALSE];
  x.new   <- new.mat[, feats, drop=FALSE];

  adj <- .RemoveCovariateEffectFold(
            x.train, x.new,
            design.all$primary.design[tr.idx, , drop=FALSE],
            design.all$covariate.design[tr.idx, , drop=FALSE],
            design.all$covariate.design[nw.idx, , drop=FALSE]);

  out <- new.mat;
  out[, feats] <- adj$test;
  out;
}

#'Assemble the fold-wise covariate-adjustment context for CV, if active
#'@description Returns NULL when no covariate adjustment was requested, in which
#' case cross-validation runs on \code{dataSet$data.norm.transposed} unchanged.
#' When adjustment is active it returns the UN-adjusted base data, aligned class
#' labels, and pre-built design matrices so the CV loop can re-fit the adjustment
#' inside every training fold instead of using the globally-adjusted data.
#'@param dataSet The dataset object
#'@return list(base.data, cls, primary.design, covariate.design) or NULL
.GetCVAdjustContext <- function(dataSet){
  if(!isTRUE(dataSet$covariate.adjusted) || is.null(dataSet$cv.adjust)){
    return(NULL);
  }
  spec <- dataSet$cv.adjust;
  # ComBat, when requested, is display-only. All biomarker modeling uses this
  # linear train-fit/test-apply projection consistently for CV, final fitting,
  # permutation testing and prediction; no ComBat predictive performance is claimed.
  if(is.null(spec$base.data) || is.null(spec$meta.info) || is.null(spec$cls)){
    return(NULL);
  }
  design <- .BuildCovariateDesign(spec$meta.info, spec$primary.condition, spec$adj.vec);
  list(
    base.data = spec$base.data,
    cls = spec$cls,
    primary.design = design$primary.design,
    covariate.design = design$covariate.design
  );
}

# Apply the covariate adjustment inside one permutation split. The protected
# primary-condition design is rebuilt from the PERMUTED labels; reusing the
# original outcome design would contaminate the permutation null.
.AdjustPermutationFold <- function(adj.ctx, x.train, x.test,
                                   train.idx, test.idx, permuted.cls) {
  if(is.null(adj.ctx) || is.null(adj.ctx$covariate.design)) {
    return(list(train = x.train, test = x.test))
  }
  perm.factor <- factor(permuted.cls,
                        levels = levels(factor(permuted.cls)))
  primary.perm <- model.matrix(~ perm.factor)
  .RemoveCovariateEffectFold(
    x.train, x.test,
    primary.perm[train.idx, , drop=FALSE],
    adj.ctx$covariate.design[train.idx, , drop=FALSE],
    adj.ctx$covariate.design[test.idx, , drop=FALSE])
}

#'Get VIP scores from PLS
#'@param pls.obj PLS model object
#'@param comp Number of components
Get.VIP <- function(pls.obj, comp=2){
  w <- pls.obj$loading.weights[, 1:comp, drop=FALSE];
  # Wold's VIP: a component's Y-variance is its squared Y loadings (summed over the responses: caret::plsda codes the classes as one column each)
  # times the sum of squares of its scores; the scores' part was left out, so components were weighted by their Y loadings alone.
  ss <- colSums(matrix(pls.obj$Yloadings, ncol = ncol(pls.obj$scores))^2)[1:comp] * colSums(pls.obj$scores[, 1:comp, drop=FALSE]^2);
  vip <- sqrt(nrow(w) * apply(sweep(w^2, 2, colSums(w^2), "/"), 1, function(r) sum(r * ss)) / sum(ss));
  return(vip);
}

#'Calculate confidence intervals
#'@param data Matrix of values (rows=runs, cols=models)
#'@param param Use parametric CI?
GetCIs <- function(data, param=F){

  # Per-column CI on the CV-run values. A column with zero variance (e.g. a
  # perfectly separable feature subset whose AUC is 1.0 in every CV run) is a
  # degenerate case: t.test errors and boot::boot.ci cannot form an interval
  # ("All values of t are equal to 1"), returning NULL. If ANY column returns
  # NULL, apply() drops back to a list instead of a 2 x n matrix, and the ROC
  # legend then shows "N/A" for EVERY model, not just the perfect ones. Return
  # the point value [v, v] for degenerate columns and always emit a matrix.
  ci <- apply(data, 2, function(x){
    x <- x[is.finite(x)];
    if(length(x) < 2 || stats::sd(x) == 0){
      v <- if(length(x) == 0) NA_real_ else x[1];
      return(c(v, v));
    }
    if(param){
      as.numeric(t.test(x)$conf.int);
    }else{
      boot.obj <- boot::boot(x, function(data, indices){mean(data[indices])}, R=1000);
      out <- tryCatch(boot::boot.ci(boot.obj, type="perc")$percent[4:5],
                      error=function(e) NULL);
      if(is.null(out) || length(out) != 2) out <- c(mean(x), mean(x));
      as.numeric(out);
    }
  });
  if(!is.matrix(ci)) ci <- matrix(unlist(ci), nrow=2, dimnames=list(NULL, colnames(data)));
  return(ci);
}

# The interval of model i as "0.869-0.945". GetCIs returns a 2 x n matrix (lower, upper), so indexing it as a vector gave one unrounded number, and for the second
# model on it was not even that model's.
AucCiText <- function(ci, i){
  if(is.null(ci) || length(i) != 1 || is.na(i)) return("N/A");
  if(is.matrix(ci) && nrow(ci) == 2){
    if(i > ncol(ci) || any(!is.finite(ci[, i]))) return("N/A");
    return(sprintf("%.3f-%.3f", ci[1, i], ci[2, i]));
  }
  if(i > length(ci)) "N/A" else as.character(ci[[i]]);
}

#'Calculate T-test p-values for ROC
#'@param data Feature matrix (samples x features)
#'@param cls Class labels
GetROCTtestP <- function(data, cls){

  inx1 <- which(cls == levels(cls)[1]);
  inx2 <- which(cls == levels(cls)[2]);

  ttp <- apply(data, 2, function(x){
    t.test(x[inx1], x[inx2])$p.value;
  });

  return(ttp);
}

#'Calculate accuracy from confusion matrix
#'@param cm Confusion matrix
Get.Accuracy <- function(cm) {
  if(class(cm) == "numeric"){
    return(1);
  }
  return(sum(diag(cm))/sum(cm));
}

### NOTE: Additional functions from the original biomarker_utils.R can be adapted
### following the same pattern shown above. Key changes:
### 1. Replace mSetObj <- .get.mSet(mSetObj) with readDataset(dataName) and readSet() calls
### 2. Replace mSetObj$analSet -> analSet (separate global object)
### 3. Replace .set.mSet(mSetObj) with saveSet(analSet) and RegisterData(dataSet)
### 4. Update data access paths (mSetObj$dataSet$norm -> dataSet$data.norm.transposed)
### 5. Add msgSet for user messaging
### 6. Use ProteoAnalyst file naming conventions

#msg("[biomarker_utils_adapted.R] Core biomarker functions loaded for ProteoAnalyst");

#'Perform MCCV for manually selected features
#'@description MCCV for manually selected features (no additional feature selection)
#'@param dataName Input the name of the dataset
#'@param method Select the classification method
#'@param lvNum Input the number of latent variables
#'@param propTraining Proportion of samples for training
#'@param nRuns Number of MCCV runs
#'@export
PerformCV.test <- function(dataName = "", method, lvNum, propTraining=2/3, nRuns=100){

  #msg("[PerformCV.test] ===== FUNCTION CALLED =====");
  #msg("[PerformCV.test] DEBUG: dataName='", dataName, "'");
  #msg("[PerformCV.test] DEBUG: method='", method, "'");
  #msg("[PerformCV.test] DEBUG: lvNum=", lvNum);
  #msg("[PerformCV.test] DEBUG: propTraining=", propTraining);
  #msg("[PerformCV.test] DEBUG: nRuns=", nRuns);

  # Load required objects
  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  paramSet <- readSet(paramSet, "paramSet");
  msgSet <- readSet(msgSet, "msgSet");

  if(is.null(analSet)){
    analSet <- list();
  }

  analSet$tester.method <- method;
  analSet$tester.lvNum <- lvNum;

  # `data` is the full-training LINEAR-adjusted matrix used for the final model,
  # hold-out and new-sample prediction -- fitting the deployed adjustment/model
  # on all labeled training data is legitimate. `cv.data` is the UN-adjusted base used inside
  # the CV loop, where the covariate adjustment is re-fit per training fold to
  # avoid the information leakage that inflates the reported CV AUC/accuracy.
  adj.ctx <- .GetCVAdjustContext(dataSet);
  data <- dataSet$data.norm.transposed;
  if(!is.null(adj.ctx)){
    cv.data <- adj.ctx$base.data;
    cls <- adj.ctx$cls;   # aligned to the filtered rows shared by data and cv.data
    msg("[PerformCV.test] Covariate adjustment is re-fit within each CV training fold (leakage-free).");
  } else {
    cv.data <- data;
    cls <- dataSet$cls;
  }

  #msg("[PerformCV.test] DEBUG: data dim: ", nrow(data), " x ", ncol(data));
  #msg("[PerformCV.test] DEBUG: cls length: ", length(cls));

  if(method == "lr") {
    if(is.null(analSet$LR)){
      analSet$LR <- list();
    }
    # check cls (response variable) whether it is number 0/1 or not
    if(length(levels(factor(cls))) == 2 ) {
      dataSet$cls.lbl <- levels(factor(cls));  # already sorted
      cls <- as.numeric(factor(cls))-1;
      dataSet$cls.lbl.new <- sort(unique(cls));
      dataSet$cls01 <- cls; # integer values for response of logistic regression
    } else {
      msgSet$current.msg <- "Level of response variable y/class has more than 2!";
      saveSet(msgSet, "msgSet");
      return(0);
    }
  } else {
    if(method == "pls"){# make sure the feature # > comp #
      if(lvNum > ncol(data)){
        msgSet$current.msg <- "PLS components cannot be more than total features selected!";
        saveSet(msgSet, "msgSet");
        return(0);
      }
    }
    # cls already resolved above (fold-aligned when covariate adjustment is active)
  }
  
  splitMat <- GetTrainTestSplitMat(cls, propTraining, nRuns);
  trainRuns <- splitMat$training.mat;
  testRuns <- splitMat$testing.mat;
  
  feat.outp <- actualCls <- perf.outp <- vector(length = nRuns, mode = "list");
  auc.vec <- accu.vec <- vector(mode="numeric", length=nRuns);
  fold.type <- .fold.scale.type(dataSet);
  analSet$fold.scaling <- if(is.null(fold.type)) "none" else fold.type;

  for (irun in 1:nRuns){
    if(irun == 1) msg("[PerformCV.test] DEBUG: Starting iteration 1 with method='", method, "'");
    trainingSampleRun <- trainRuns[irun, ]
    testSampleRun <- testRuns[irun, ];
    x.train.raw <- cv.data[trainingSampleRun, ,drop=F];
    x.test.raw <- cv.data[testSampleRun, ,drop=F];
    y.train <- cls[trainingSampleRun];
    actualCls[[irun]] <- y.test <- cls[testSampleRun];

    # Re-fit covariate adjustment on this fold's training samples only, then
    # apply the training-derived projection to the held-out samples.
    if(!is.null(adj.ctx) && !is.null(adj.ctx$covariate.design)){
      fold.adj <- .RemoveCovariateEffectFold(x.train.raw, x.test.raw,
        adj.ctx$primary.design[trainingSampleRun, , drop=FALSE],
        adj.ctx$covariate.design[trainingSampleRun, , drop=FALSE],
        adj.ctx$covariate.design[testSampleRun, , drop=FALSE]);
      x.train <- fold.adj$train;
      x.test <- fold.adj$test;
    } else {
      x.train <- x.train.raw;
      x.test <- x.test.raw;
    }
    fs <- .fold.scale(x.train, x.test, fold.type);      # training-fold scaling only
    x.train <- fs$train; x.test <- fs$test;

    if(irun == 1) msg("[PerformCV.test] DEBUG: About to call Predict.class");
    res <- Predict.class(x.train, y.train, x.test, method, lvNum, imp.out=T);
    if(irun == 1) {
      #msg("[PerformCV.test] DEBUG: res class: ", class(res));
      #msg("[PerformCV.test] DEBUG: res is.list: ", is.list(res));
      if(is.list(res)) {
        #msg("[PerformCV.test] DEBUG: res names: ", paste(names(res), collapse=", "));
      } else {
        #msg("[PerformCV.test] DEBUG: res is NOT a list! Type: ", typeof(res));
      }
    }
    feat.outp[[irun]] <- res$imp.vec;
    prob.out <- res$prob.out;
    
    # calculate AUC for each
    pred <- ROCR::prediction(prob.out, y.test, label.ordering = GetLabelOrdering(y.test));
    auc.vec[irun] <- slot(ROCR::performance(pred, "auc"), "y.values")[[1]];
    perf.outp[[irun]] <- prob.out;
    pred.out <- as.factor(ifelse(prob.out > 0.5, 1, 0));
    accu.vec[irun] <- Get.Accuracy(table(pred.out, y.test));
  }
  
  prob.vec <- unlist(perf.outp);
  act.vec <- unlist(actualCls);
  preds <- ROCR::prediction(prob.vec, act.vec, label.ordering = GetLabelOrdering(act.vec));
  auc <- mean(auc.vec);
  auc.ci <- GetCIs(as.matrix(auc.vec));

  # Preserve a user-visible reason when adjusted external inputs are rejected.
  # The CV result itself remains valid and is still saved.
  prediction.notes <- character();
  adjust.for.prediction <- function(input, label){
    adjust.warning <- NULL;
    adjusted <- withCallingHandlers(
      .AdjustNewSamplesForPrediction(dataSet, input),
      warning = function(w){
        adjust.warning <<- conditionMessage(w);
        invokeRestart("muffleWarning");
      });
    if(is.null(adjusted)){
      if(is.null(adjust.warning)) adjust.warning <- "required adjusted input could not be constructed";
      prediction.notes <<- c(prediction.notes, paste0(label, ": ", adjust.warning));
    }
    adjusted;
  }
  
  # if there is holdout sample, do prediction
  # Project hold-out/new samples through the same covariate adjustment used to
  # train `data`, so the model is applied on the matching feature scale (no-op
  # when covariate adjustment is inactive).
  if(!is.null(dataSet$test.data)){
    test.input <- adjust.for.prediction(dataSet$test.data, "Hold-out prediction skipped")
    test.res <- if(is.null(test.input)) NULL else
      { fs <- .fold.scale(data, test.input[, colnames(data), drop=FALSE], fold.type); Predict.class(fs$train, cls, fs$test, method, lvNum) }
  }else{
    test.res <- NULL;
  }

  # if there is new samples, do prediction
  if(!is.null(dataSet$new.data)){
    new.input <- adjust.for.prediction(dataSet$new.data, "New-sample prediction skipped")
    new.res <<- if(is.null(new.input)) NULL else
      { fs <- .fold.scale(data, new.input[, colnames(data), drop=FALSE], fold.type); Predict.class(fs$train, cls, fs$test, method, lvNum) }
  }else{
    new.res <- NULL;
  }
  
  # method = Logistic Regression
  # generate report tables for model with 10-fold Cross-Validation
  if( method == "lr") {
    x.train.all <- data;
    x.test.all  <- data;
    y.train.all <- as.character(cls);
    y.test.all  <- as.character(cls);
    
    tbl.cls <- table(cls);
    if( (tbl.cls[[1]] < 10) & (tbl.cls[[2]] < 10) ) {
      msgSet$current.msg <- "The sample size of each group should be more than 10!";
      saveSet(msgSet, "msgSet");
      return (0);
    } else {
      analSet$LR <- doLogisticRegMdl(dataName, x.train.all, y.train.all, x.test.all, y.test.all);
    }
  }
  
  if(!is.null(analSet$ROCtest$perm.res)){
    analSet$ROCtest <-  list(
      type = analSet$type,
      train.mat = trainRuns,
      pred.cv = perf.outp,
      true.cv = actualCls,
      imp.cv = feat.outp,
      perm.res = analSet$ROCtest$perm.res,
      pred.list = preds,
      accu.mat = t(as.matrix(accu.vec)),
      auc.ci = auc.ci,
      auc.vec = auc,
      test.res = test.res,
      new.res = new.res
    );
  } else {
    analSet$ROCtest <-  list(
      type = analSet$type,
      train.mat = trainRuns,
      pred.cv = perf.outp,
      true.cv = actualCls,
      imp.cv = feat.outp,
      pred.list = preds,
      accu.mat = t(as.matrix(accu.vec)),
      auc.ci = auc.ci,
      auc.vec = auc,
      test.res = test.res,
      new.res = new.res
    );
  }
  
  msgSet$current.msg <- if(length(prediction.notes) == 0){
    "CV test analysis completed successfully."
  } else {
    paste("CV test analysis completed;", paste(prediction.notes, collapse=" "))
  };
  
  # Save objects
  saveSet(analSet, "analSet");
  saveSet(paramSet, "paramSet");
  saveSet(msgSet, "msgSet");
  return(RegisterData(dataSet));
}


#'Perform permutation tests only for ROC Tester 
#'@description Perform permutation tests for biomarker model
#'@param dataName Input the name of the dataset
#'@param perf.measure Performance measure ("auroc" or "accu")
#'@param perm.num Number of permutations
#'@param propTraining Fraction of samples for training
#'@export
Perform.Permut <- function(dataName = "", perf.measure, perm.num, propTraining = 2/3){
  
  # Load required objects
  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  msgSet <- readSet(msgSet, "msgSet");
  
  cvRuns = perm.num;
  propTraining = propTraining;
  
  # Adjustment is part of the predictive pipeline and must therefore be re-fit
  # for every permutation and training split. Never permute labels downstream of
  # a globally adjusted matrix: that would retain information from the original
  # outcome and invalidate the permutation null.
  adj.ctx <- .GetCVAdjustContext(dataSet);
  if(!is.null(adj.ctx)){
    cls <- adj.ctx$cls;
    datmat <- adj.ctx$base.data;
  } else {
    cls <- dataSet$cls;
    datmat <- dataSet$data.norm.transposed;
  }
  original.cls <- cls;
  fold.type <- .fold.scale.type(dataSet);

  if(analSet$mode == "test"){
    clsMethod <- analSet$tester.method;
  }else{
    clsMethod <- analSet$exp.method;
  }
  
  splitMat <- GetTrainTestSplitMat(cls, propTraining, cvRuns);
  trainInx <- splitMat$training.mat;
  testInx <- splitMat$testing.mat;
  
  # now, do the permutation
  perf.outp <- actualCls <- vector(length = cvRuns, mode = "list");
  irun <- 1;
  while(irun <= cvRuns){
    cls <- sample(original.cls, length(original.cls), replace = FALSE);
    trainingSampleRun <- trainInx[irun, ]
    testSampleRun <- testInx[irun, ];
    y.in <- cls[trainingSampleRun];
    # make sure the y.in contain only one group
    if(length(unique(as.numeric(y.in))) > 1){
      y.out <- cls[testSampleRun];
      actualCls[[irun]] <- as.numeric(y.out);
      x.train <- datmat[trainingSampleRun, , drop=FALSE];
      x.test <- datmat[testSampleRun, , drop=FALSE];
      if(!is.null(adj.ctx) && !is.null(adj.ctx$covariate.design)){
        fold.adj <- .AdjustPermutationFold(
          adj.ctx, x.train, x.test, trainingSampleRun, testSampleRun, cls);
        x.train <- fold.adj$train;
        x.test <- fold.adj$test;
      }
      fs <- .fold.scale(x.train, x.test, fold.type);
      perf.outp[[irun]] <- Get.pred(fs$train, y.in, fs$test, y.out, clsMethod);
      irun <- irun + 1;
    }else{
      print("redo....");
    }
  }
  
  # get the AUROC for permuted data
  pred <- ROCR::prediction(perf.outp, actualCls, label.ordering = GetLabelOrdering(actualCls));
  aucs <- try(unlist(slot(ROCR::performance(pred, "auc"), "y.values")));
  if (class(aucs)=="try-error"){
    msgSet$current.msg <- "Not enough distinct predictions to compute area under the ROC curve. Increase sample size or reduce permutation number.";
    saveSet(msgSet, "msgSet");
    return(0);
  }
  accs <- unlist(slot(ROCR::performance(pred, "acc"), "y.values"));
  perf.obj <- try(ROCR::performance(pred, "tpr", "fpr"));
  if (class(perf.obj)=="try-error"){
    msgSet$current.msg <- "Something wrong with the task. Increase sample size or reduce permutation number.";
    saveSet(msgSet, "msgSet");
    return(0);
  }
  # now, insert the average value of the original performance
  accs <- c(mean(analSet$ROCtest$accu.mat[1,]), accs);
  aucs <- c(mean(analSet$ROCtest$auc.vec), aucs);
  analSet$ROCtest$perm.res <- list(perf.measure=perf.measure, perf.obj=perf.obj, auc.vec=aucs, acc.vec=accs);
  analSet$ROCtest$perm.adjustment <- if(is.null(adj.ctx)) "none" else
    "linear adjustment re-fit within each permuted training split";
  
  msgSet$current.msg <- paste0("Permutation test completed with ", perm.num, " runs.");
  
  # Save objects
  saveSet(analSet, "analSet");
  saveSet(msgSet, "msgSet");
  return(1);
}

#'Prepare report for permutation tests
#'@description Function to prepare a report for permutation tests
#'@param perm.vec Input permutation vector 
#'@export
PreparePermResult <- function(perm.vec){
  
  # check for infinite since with group variance could be zero for perfect classification
  inf.found = TRUE;
  if(sum(is.finite(perm.vec))==length(perm.vec)){
    inf.found = FALSE;
  }else {
    if(sum(is.finite(perm.vec))==0){ # all are infinite, give a random number 10
      perm.vec<-rep(10, length(perm.vec));
    }else{ # if not all inf, replace with the 10 fold of non-inf values
      perm.vec[!is.finite(perm.vec)]<-10*max(perm.vec[is.finite(perm.vec)]);
    }
  }
  
  better.hits <- sum(perm.vec[-1]>=perm.vec[1]);
  num <- length(perm.vec);
  if(better.hits == 0) {
    p <- paste("p <", 1/num);
  }else{
    p <- better.hits/num;
    p <- paste("p =", signif(p, digits=5));
  }
  
  list(permut.p = p,
       permut.inf = F,
       permut = perm.vec);
}


#'Logistic regression helper function
#'@description Build logistic regression model
#'@param d.xy Data frame with y and predictors
logisticReg <- function(d.xy) {
  fmla <- as.formula(paste("y ~", paste(names(d.xy)[-1], collapse="+")));
  model <- glm(fmla, data=d.xy, family=binomial(link="logit"), na.action="na.omit")
  return(model);
}

#'Generate LR equation
#'@description Generate equation string from LR coefficients
#'@param coef.mdl Model coefficients
genLREquation <- function(coef.mdl){
  coef.mdl <- round(coef.mdl, 3);
  
  eq <- coef.mdl[[1]];
  for(i in 2:length(coef.mdl)) {
    eq <- paste(eq, ifelse(sign(coef.mdl[[i]])==1,"+","-"), abs(round(coef.mdl[[i]],3)), names(coef.mdl)[i]);
  }
  return(eq);
}

#'Calculate ROC performance with CV for LR model
#'@description Internal function for LR cross-validation
#'@param data.in Input matrix of data
#'@param fmla.in Input for generalized linear model
#'@param kfold Numeric
#'@param run.stepwise Logistic Regression
.do.CVTest.LRmodel <- function(data.in, fmla.in, kfold=10, run.stepwise=FALSE){
  
  dw.case <- data.in[which(data.in$y == 1), ]; nrow(dw.case)
  dw.ctrl <- data.in[which(data.in$y == 0), ]; nrow(dw.ctrl)
  
  random.seed <- 10063927;
  grpIndice.case <- createCVset(nrow(dw.case), kfold, random.seed)
  grpIndice.ctrl <- createCVset(nrow(dw.ctrl), kfold, random.seed)
  
  all.trainning.y <- NULL
  all.trainning.fit <- NULL
  all.validation.y <- NULL
  all.validation.fit <- NULL
  
  for (i in 1:kfold) 
  {
    d.train.case <- dw.case[-grpIndice.case[[i]], ]; nrow(d.train.case)
    d.train.ctrl <- dw.ctrl[-grpIndice.ctrl[[i]], ]; nrow(d.train.ctrl)
    d.train <- rbind(d.train.case, d.train.ctrl); names(d.train)
    
    d.validation.case <- dw.case[grpIndice.case[[i]], ]; nrow(d.validation.case)
    d.validation.ctrl <- dw.ctrl[grpIndice.ctrl[[i]], ]; nrow(d.validation.ctrl)
    d.validation <- rbind(d.validation.case, d.validation.ctrl)  
    
    vnames <- names(d.train); 
    
    mdl <- glm(fmla.in, data=d.train, family=binomial(link="logit"))
    if(run.stepwise) { mdl <- step(mdl) }
    
    dval.pred <- predict(mdl, d.validation, type="response");  
    
    all.validation.y <- c(all.validation.y, d.validation$y)
    all.validation.fit <- c(all.validation.fit, dval.pred)
    all.trainning.y <- c(all.trainning.y, mdl$y)
    all.trainning.fit <- c(all.trainning.fit, mdl$fitted.values)
  }
  
  # 10-fold cross validation
  cv.r <- pROC::roc(all.validation.y ~ all.validation.fit, ci=T, ci.se=T, sp=seq(0,1,0.01))
  cv.threshold <- as.numeric(pROC::coords(cv.r, "best", ret=c("threshold"), best.method="closest.topleft", transpose=TRUE)); 
  cv.rstat <- multi.stat(all.validation.fit > cv.threshold, all.validation.y);
  if(length(cv.rstat) == 1 && cv.rstat == 0){
    return(0);
  }
  cv.tbl <- table(all.validation.fit > cv.threshold, all.validation.y);
  
  # training performance
  train.r <- pROC::roc(all.trainning.y ~  all.trainning.fit, ci=T, ci.se=T, sp=seq(0,1,0.01))
  train.threshold <- pROC::coords(train.r, "best", ret=c("threshold"), best.method="youden", transpose=TRUE); 
  train.rstat <- multi.stat(all.trainning.fit > cv.threshold, all.trainning.y) 
  if(length(train.rstat) == 1 && train.rstat == 0){
    return(0);
  } 
  return(list(
    train.r = train.r$ci,
    train.threshold = train.threshold,
    train.rstat = train.rstat,
    cv.robj = cv.r,
    cv.r = cv.r$ci,
    cv.threshold = cv.threshold,
    cv.rstat = cv.rstat,
    cv.tbl = cv.tbl,
    cv.y = all.validation.y,
    cv.pred = all.validation.fit,
    cv.threshold = cv.threshold
  ));
}

#'Develop a Logistic Regression Model with k-fold CV
#'@description Develop LR Model with CV
#'@param dataName Input dataset name
#'@param x.train Training X
#'@param y.train Training Y
#'@param x.test Test X
#'@param y.test Test Y
doLogisticRegMdl <- function(dataName = "", x.train, y.train, x.test, y.test){
  
  # Load required objects
  analSet <- readSet(analSet, "analSet");
  
  if(is.null(analSet$LR)){
    analSet$LR <- list();
  }
  
  # use 10-fold CV as default; or LOOCV if sample size < 10
  x <- x.train;
  y <- y.train;
  x.cv.test <- x.test;
  y.cv.test <- y.test;
  
  names.x.origin <- names(x);
  names(x) <- paste0("V", 1:(ncol(x)));
  names(x.cv.test) <- names(x);
  
  # glm can only take numeric + factor
  if(class(y) == "character"){
    y <- as.factor(y)
  }
  
  # LR Model generation
  data.xy <- data.frame(y, x);
  fmla <- as.formula(paste("y ~", paste(names(data.xy)[-1], collapse="+")));
  
  model <- glm(fmla, data=data.xy, family=binomial(link="logit"), na.action="na.omit");
  
  # if model with selected variables is failed, then use the stepwise variable selection
  n.selected <- ncol(x);
  stepwise <- FALSE;
  if((!model$converged) | (model$deviance < 1)){
    model <- step(model, trace=0);
    fmla <- model$formula;
    stepwise <- TRUE;
  }
  
  # The model's terms are named V1..Vn; they are given back their feature names BY NAME. Stepwise selection keeps only some terms, and
  # naming them by position labelled whatever term was kept with the FIRST selected feature's name.
  name.map <- setNames(names.x.origin, names(x));
  .lr.feature.names <- function(nms) { hit <- nms %in% names(name.map); nms[hit] <- name.map[nms[hit]]; nms };
  mdlSummary <- summary(model)$coefficients;
  rownames(mdlSummary) <- .lr.feature.names(rownames(mdlSummary));
  n.kept <- sum(names(coef(model)) %in% names(name.map) & !is.na(coef(model)));
  analSet$LR$LRnote <- if (stepwise && n.kept < n.selected) {
    paste0("Stepwise selection kept ", n.kept, " of the ", n.selected, " selected features: the model with all of them did not converge.");
  } else "";
  
  # The odds ratio of each term, in the rows of the coefficient table. confint(model) was computed only to be thrown away (column 1 is the
  # odds ratio itself), and its profiling throws on a model stepwise selection reduced to separating features ("need at least two non-NA
  # values to interpolate") - which aborted the fit and left the page showing the PREVIOUS selection's equation (owner, 12 Oct 2026).
  Odds <- round(exp(coef(model))[names(coef(model)) %in% c("(Intercept)", names(name.map)) & !is.na(coef(model))], 2);
  Odds[1] <- "-";
  LRmodel <- cbind(round(mdlSummary,3), Odds);
  LRmodel[,4] <- ifelse(LRmodel[,4] < 0.001, "< 0.001", LRmodel[,4]);
  
  # LR model's summary table as html format
  LRmodel.xtable <<- print(xtable::xtable(LRmodel, align="r|rrrcc"),
                           type = "html", print.results=F, xtable.width=600,
                           html.table.attributes="border=1 width=600" );
  
  coefTable <- coef(model);
  names(coefTable) <- .lr.feature.names(names(coefTable));
  if (model$converged & model$deviance > 1) {
    analSet$LR$LReq <- genLREquation(coefTable);
    analSet$LR$LRConverged <- "TRUE";
  } else {
    analSet$LR$LReq <- "(Error: Model was not converged)";
    analSet$LR$LRConverged <- "FALSE"; 
  }
  
  # ROC analysis with 10-fold CV test set   
  rStat <- .do.CVTest.LRmodel(data.xy, fmla.in=fmla, kfold=10, run.stepwise=FALSE)     
  
  analSet$LR$rStat <- rStat;
  
  # training/discovery; 10-fold CV
  auc  <- c( sprintf("%.3f (%.3f ~ %.3f)", rStat$train.r[2], rStat$train.r[1], rStat$train.r[3]),
             sprintf("%.3f (%.3f ~ %.3f)", round(rStat$cv.r[2],3), round(rStat$cv.r[1],3), round(rStat$cv.r[3],3)) );
  sens <- c( sprintf("%.3f (%.3f ~ %.3f)", rStat$train.rstat$sens, rStat$train.rstat$sensCI[1], rStat$train.rstat$sensCI[2]),
             sprintf("%.3f (%.3f ~ %.3f)", rStat$cv.rstat$sens, rStat$cv.rstat[1], rStat$cv.rstat$sensCI[2]) );
  spec <- c( sprintf("%.3f (%.3f ~ %.3f)", rStat$train.rstat$spec, rStat$train.rstat$specCI[1], rStat$train.rstat$specCI[2]),
             sprintf("%.3f (%.3f ~ %.3f)", rStat$cv.rstat$spec, rStat$cv.rstat$specCI[1], rStat$cv.rstat$specCI[2]) );
  
  LRperf <- cbind(auc, sens, spec);
  colnames(LRperf) <- c("AUC","Sensitivity","Specificity");
  rownames(LRperf) <- c("Training/Discovery","10-fold Cross-Validation");
  
  LRperf.xtable <<- print(xtable::xtable(LRperf, align="r|ccc"), include.rownames=TRUE, floating=FALSE,
                          type = "html", print.results=F, xtable.width=600,
                          html.table.attributes="border=1 width=600");
  
  # Save analSet
  saveSet(analSet, "analSet");
  
  # the caller holds its own copy of analSet and saves it afterwards: hand back the model's part
  return(analSet$LR);
}


#'Get multiple category statistics
#'@description Calculate sensitivity, specificity, PPV, NPV, etc.
#'@param pred Input predictions
#'@param resp Input responses
multi.stat <- function(pred, resp) {
  
  in.dat <- na.omit(cbind(pred,resp));
  
  if(nrow(in.dat) < length(pred)/2){ # abort if over half is invalid
    AddMsg("More than half of tests return NA! Insufficient sample size?");
    return(0);
  }
  
  pred <- in.dat[,1];
  resp <- in.dat[,2];
  
  ts <- table(pred, resp)
  
  TP <- ts[2,2]
  FP <- ts[2,1]
  FN <- ts[1,2]
  TN <- ts[1,1]
  
  sensitivity <- TP / (TP + FN)
  specificity <- TN / (FP + TN)
  ppv <- TP / (TP + FP)
  npv <- TN / (FN + TN)
  likelihood_ratio_pos <- sensitivity / (1 - specificity)
  likelihood_ratio_neg <- (1-sensitivity) / specificity
  accuracy <- (TP + TN) / sum(ts)
  fdr <- FP / (FP + TP)
  
  SEsens <- sqrt(sensitivity * (1-sensitivity) / (TP + FN) )
  SEspec <- sqrt(specificity * (1-specificity) / (FP + TN) )
  
  cise.u <- sensitivity + 1.96 * SEsens
  cisp.u <- specificity + 1.96 * SEspec
  CIsens <- c(sensitivity - 1.96 * SEsens, ifelse( cise.u > 1.0, 1.0, cise.u) )
  CIspec <- c(specificity - 1.96 * SEspec, ifelse( cisp.u > 1.0, 1.0, cisp.u) )
  
  return(list(sens=sensitivity, sensCI=CIsens, spec=specificity, specCI=CIspec) );
}

#'Get predicted class probability (utility version)
#'@description Get predicted class probability, used in higher functions
#'@param x.train Training X
#'@param y.train Training Y
#'@param x.test Test X
#'@param y.test Test Y
#'@param clsMethod Method to predict class
Get.pred <- function(x.train, y.train, x.test, y.test, clsMethod="pls"){
  
  # first convert class label to 0/1 so convert prob-> class will be easier
  y.train <- as.factor(as.numeric(y.train)-1);
  y.test <- as.factor(as.numeric(y.test)-1);
  
  # note, we only need prob for class 1, pred can be inferred
  if (clsMethod == "rf"){
    model <- randomForest::randomForest(x.train, y.train, ntree=100, importance=F);
    prob.out <- predict(model, x.test, type="prob")[,"1"];
    return(prob.out);
  }else if(clsMethod == "pls"){ # plsda
    model <- caret::plsda(x.train, y.train, method='oscorespls');
    prob.out <- predict(model, x.test, type="prob")[,"1",1];
    return(prob.out);
  }else{ # svm
    model <- e1071::svm(x.train, y.train, type = 'C', kernel="linear", probability=TRUE);
    prob.out <- attr(predict(model, x.test,  probability=TRUE), "probabilities")[,"1"];
    return(prob.out);
  }
}

#'Calculate partial area under ROC curve
#'@description Calculate partial AUC
#'@param x Input X
#'@param y Input Y
#'@param focus Method
#'@param cutoff Numeric
Get.pAUC <- function(x, y, focus, cutoff) {
  
  finite.bool <- is.finite(x) & is.finite(y);
  if(focus == "fpr"){
    x <- x[finite.bool];
    y <- y[finite.bool];
  }else{
    x <- rev(1-y[finite.bool]);
    y <- rev(1-x[finite.bool]);
    cutoff <- 1-cutoff;
  }
  if (length(x) < 2) {
    return (NA);
  }
  
  if (cutoff < 1) {
    ind <- max(which(x <= cutoff));
    stop <- try(approxfun(x[ind:(ind+1)], y[ind:(ind+1)])(cutoff));
    if(class(stop) == "try-error"){
      return(NA);
    }else{
      x <- c(x[1:ind], cutoff);
      y <- c(y[1:ind], stop);
    }
  }
  
  auc <- 0
  for (i in 2:length(x)) {
    auc <- auc + 0.5 * (x[i] - x[i-1]) * (y[i] + y[i-1])
  }
  return(round(auc,3));
}

#'Compute average ROC curve
#'@description Compute the average ROC curve
#'@param perf Input performance object
#'@param avg.method Method name
ComputeAverageCurve <- function(perf, avg.method){
  # now get the average curve
  perf.avg = perf;
  if(avg.method == "vertical"){
    x.values <- seq(min(unlist(perf@x.values)), max(unlist(perf@x.values)),
                    length=max( sapply(perf@x.values, length)))
    for (i in 1:length(perf@y.values)) {
      perf.avg@y.values[[i]] <-
        approxfun(perf@x.values[[i]], perf@y.values[[i]],
                  ties=mean, rule=2)(x.values)
    }
    perf.avg@y.values <- list(rowMeans(data.frame(perf.avg@y.values )))
    perf.avg@x.values <- list(x.values)
  }else if(avg.method == "horizontal"){
    y.values <- seq(min(unlist(perf@y.values)), max(unlist(perf@y.values)),
                    length=max(sapply(perf@y.values, length)))
    for (i in 1:length(perf@x.values)) {
      perf.avg@x.values[[i]] <- approxfun(perf@y.values[[i]],
                                          perf@x.values[[i]],
                                          ties=mean, rule=2)(y.values)
    }
    perf.avg@x.values <- list(rowMeans( data.frame( perf.avg@x.values )));
    perf.avg@y.values <- list(y.values);
  }else{ # threshold
    all.alphas <- unlist(perf@alpha.values);
    min.alpha <- min(all.alphas);
    if(min.alpha == -Inf){
      min.alpha <- 0;
    }
    max.alpha <- max(all.alphas);
    if(max.alpha == Inf){
      max.alpha <- 1.0;
    }
    
    alpha.values <- rev(seq(min.alpha, max.alpha,length=max(sapply(perf@alpha.values, length))));
    perf.sampled <- perf;
    for (i in 1:length(perf.sampled@y.values)) {
      perf.sampled@x.values[[i]] <-
        approxfun(perf@alpha.values[[i]],perf@x.values[[i]],
                  rule=2, ties=mean)(alpha.values)
      perf.sampled@y.values[[i]] <-
        approxfun(perf@alpha.values[[i]], perf@y.values[[i]],
                  rule=2, ties=mean)(alpha.values)
    }
    ## compute average curve
    perf.avg <- perf.sampled
    perf.avg@x.values <- list(rowMeans(data.frame(perf.avg@x.values)))
    perf.avg@y.values <- list(rowMeans(data.frame(perf.avg@y.values)))
  }
  return(perf.avg);
}

#'Compute the 95 percent interval for threshold ROC
#'@description Computes the 95 percent interval only for the y-axis
#'@param perf Input performance object
ComputeHighLow <- function(perf){
  all.alphas <- unlist(perf@alpha.values);
  min.alpha <- min(all.alphas);
  if(min.alpha == -Inf){
    min.alpha <- 0;
  }
  max.alpha <- max(all.alphas);
  if(max.alpha == Inf){
    max.alpha <- 1.0;
  }
  
  alpha.values <- rev(seq(min.alpha, max.alpha,length=max(sapply(perf@alpha.values, length))));
  perf.sampled <- perf;
  for (i in 1:length(perf.sampled@y.values)) {
    perf.sampled@x.values[[i]] <-
      approxfun(perf@alpha.values[[i]],perf@x.values[[i]],
                rule=2, ties=mean)(alpha.values)
    perf.sampled@y.values[[i]] <-
      approxfun(perf@alpha.values[[i]], perf@y.values[[i]],
                rule=2, ties=mean)(alpha.values)
  }
  ## compute average curve
  y.data <- data.frame(perf.sampled@y.values)
  con.low <- apply(y.data, 1, quantile, 0.05);
  con.high <- apply(y.data, 1, quantile, 0.95);
  res <- list( 
    con.low = con.low,
    con.high = con.high
  );
  return (res);
}

#'Separate data set using k-fold cross validation (CV)
#'@description Separate data set with k-fold CV
#'@param groupN Input group size
#'@param kfold Input the number of folds
#'@param rseed Input the random seed
createCVset <- function(groupN, kfold, rseed)
{
  set.seed(rseed)    
  idxlist <- sample(1:groupN, size=groupN, replace=FALSE)
  CVsize <- floor(groupN / kfold)
  CV.groupIndexes <- vector(mode="list", length=kfold)
  for (i in 1:kfold) {
    CV.groupIndexes[i] <- list(idxlist[(1+CVsize*(i-1)):(CVsize*i)])
  }
  
  if((groupN %% kfold) > 0) {
    i<-1
    while( i <= (groupN %% kfold) ) {
      CV.groupIndexes[[i]] <- c(CV.groupIndexes[[i]], idxlist[CVsize*kfold + i])
      i <- i+1
    }
  }
  
  return (CV.groupIndexes)
}

#'Merge duplicated columns or rows by their mean
#'@description dim 1 => row,  dim 2 => column
#'@param data Input the data
#'@param dim Numeric, input the dimensions
#'@export
MergeDuplicates <- function(data, dim=2){
  
  if(is.null(dim(data))){ # a vector
    if(is.null(names(data))){
      print("Cannot detect duplicate data without names!!!");
      return();
    }
    nm.cls <- as.factor(names(data));
    uniq.len <- length(levels(nm.cls));
    if(uniq.len == length(data)){
      return(data);
    }
    new.data <- vector (mode="numeric",length=uniq.len);
    for(i in 1:uniq.len){
      dup.inx <- nm.cls == levels(nm.cls)[i];
      new.data[i] <- mean(data[dup.inx]);
    }
    names(new.data) <- levels(nm.cls);
    rem.len <- length(data) - length(new.data);
  }else{
    if(dim == 1){
      data <- t(data);
    }
    if(is.null(colnames(data))){
      print("Cannot detect duplicate data without var names!!!");
      return();
    }
    
    nm.cls <- as.factor(colnames(data));
    uniq.len <- length(levels(nm.cls));
    
    if(uniq.len == ncol(data)){
      if(dim == 1){
        data <- t(data);
      }
      return(data);
    }
    
    new.data <- matrix (nrow=nrow(data), ncol=uniq.len);
    for(i in 1:uniq.len){
      dup.inx <- which(nm.cls == levels(nm.cls)[i]);
      new.data[,i] <- apply(data[,dup.inx, drop=F], 1, mean);
    }
    rownames(new.data) <- rownames(data);
    colnames(new.data) <- levels(nm.cls);
    
    rem.len <- ncol(data) - ncol(new.data);
    if(dim == 1){
      new.data <- t(new.data);
    }
  }
  print(paste(rem.len, "duplicates are merged to their average"));
  new.data;
}

#'Get rpart summary
#'@description Get text description of rpart result
#'@param x An Rpart object
Get.rpart.summary <- function(x) {
  frame <- x$frame
  ylevel <- attr(x, "ylevels")
  node <- as.numeric(row.names(frame))
  
  depth <- floor(log(node, base = 2) + 1e-7)
  depth <- depth - min(depth)
  
  indent <- paste(rep(" ", 5 * 32L), collapse = "")
  
  if(length(node) > 1L) {
    indent <- substring(indent, 1L, 5 * seq(depth))
    indent <- paste(c("", indent[depth]), format(node), ")", sep = "")
  } else {
    indent <- paste(format(node), ")", sep = "")
  }
  tfun <- (x$functions)$print
  if (!is.null(tfun)) {
    if (is.null(frame$yval2)){
      yval <- tfun(frame$yval,  ylevel, 4)
    }else{
      yval <- tfun(frame$yval2,  ylevel, 4)
    }
  }else{
    yval <- format(signif(frame$yval, digits = 4))
  }
  term <- rep(" ", length(depth))
  term[frame$var == "<leaf>"] <- "*"
  z <- labels(x, digits=4, minlength=0)
  n <- frame$n
  z <- paste(indent, z, n, format(signif(frame$dev, digits = 4)),
             yval, term);
  
  msg <- NULL;
  if (x$method=="class"){
    msg <- "node), split, n, loss, yval, (yprob)";
  }else {
    msg <- "node), split, n, deviance, yval";
  }
  msg <- c(msg, "      * denotes terminal node\n");
  msg <- paste(c(msg, z), collapse="\n");
  return(msg)
}

#'Compute data points on the ROC curve
#'@description Compute mean ROC from performance object
#'@param perf Performance object from ROCR
GetMeanROC <- function(perf){
  perf@alpha.values <- lapply(perf@alpha.values,
                              function(x) { isfin <- is.finite(x);
                              x[is.infinite(x)] <-
                                (max(x[isfin]) +
                                   mean(abs(x[isfin][-1] -
                                              x[isfin][-length(x[isfin])])));
                              x } );
  ## remove samples with x or y not finite
  for (i in 1:length(perf@x.values)) {
    ind.bool <- (is.finite(perf@x.values[[i]]) & is.finite(perf@y.values[[i]]))
    
    if (length(perf@alpha.values)>0){
      perf@alpha.values[[i]] <- perf@alpha.values[[i]][ind.bool]
    }
    perf@x.values[[i]] <- perf@x.values[[i]][ind.bool]
    perf@y.values[[i]] <- perf@y.values[[i]][ind.bool]
  }
  
  perf.sampled <- perf;
  alpha.values <- rev(seq(min(unlist(perf@alpha.values)),
                          max(unlist(perf@alpha.values)),
                          length=max( sapply(perf@alpha.values, length))))
  for (i in 1:length(perf.sampled@y.values)) {
    perf.sampled@x.values[[i]] <- approxfun(perf@alpha.values[[i]],perf@x.values[[i]], rule=2, ties=mean)(alpha.values)
    perf.sampled@y.values[[i]] <- approxfun(perf@alpha.values[[i]], perf@y.values[[i]],rule=2, ties=mean)(alpha.values)
  }
  
  ## return the average value
  return (cbind(alpha.values, rowMeans(data.frame(perf.sampled@x.values)), rowMeans(data.frame(perf.sampled@y.values))));
}


#'Prepare data for ROC analysis
#'@description Prepare data for ROC analysis with metadata selection
#'@param dataName Input dataset name
#'@param sel.meta Selected metadata column
#'@param factor1 First factor level
#'@param factor2 Second factor level
#'@export
PrepareROCData <- function(dataName = "", sel.meta="NA", factor1="NA", factor2="NA") {
  
  # Load required objects
  dataSet <- readDataset(dataName);
  msgSet <- readSet(msgSet, "msgSet");
  
  if (sel.meta == "NA") {
    return(PrepareROCData_old(dataName))
  }else if(sel.meta == "Class"){
    if(!sel.meta %in% colnames(dataSet$meta.info)){
      sel.meta <- colnames(dataSet$meta.info)[1];
    }
  }
  msg.vec <<- 0
  data.list <- list()
  omics.vec <- vector()
  featureNms <- vector()
  uniqFeats <- vector()
  
  dataSet$meta.info.proc <- process_metadata(dataSet$meta.info)  
  
  # Check if original normalized data exists, if not, initialize it.
  # When covariate adjustment is active, feature ranking and every downstream
  # ROC view must see the SAME linear-adjusted matrix the final model trains
  # on (biomarker.model.data); data.norm deliberately holds the UN-adjusted
  # matrix (kept for fold-wise re-adjustment) and must not leak in here --
  # otherwise the feature table silently ignores the adjustment.
  if (is.null(dataSet$norm.orig.roc)) {
    if (isTRUE(dataSet$covariate.adjusted) && !is.null(dataSet$biomarker.model.data)) {
      dataSet$norm.orig.roc <- dataSet$biomarker.model.data
    } else {
      dataSet$norm.orig.roc <- t(dataSet$data.norm)
    }
  }
  
  # Get original data and metadata
  merged_data <- dataSet$norm.orig.roc;
  meta.info <- dataSet$meta.info
  
  if(is.null(dataSet$norm.all)){
    dataSet$norm.all <- merged_data;
    dataSet$cls.all<- meta.info[[sel.meta]];
  }
  
  new.inx <- is.na(meta.info[[sel.meta]]) | meta.info[[sel.meta]] == "" | meta.info[[sel.meta]] == "Unknown"
  if (sum(new.inx) > 0) {
    dataSet$new.samples <- TRUE
    dataSet$new.data <- dataSet$norm.all[new.inx, , drop = FALSE]
  } else {
    dataSet$new.samples <- FALSE
    dataSet$new.data <- NULL
  }
  
  # Filter based on selected factors
  if (factor2 != "NA" & factor2 != "all") {
    dataSet$cls.orig.roc <- NULL;
    
    meta.info[[sel.meta]] <- factor(meta.info[[sel.meta]])
    sample_include <- rownames(meta.info[meta.info[[sel.meta]] %in% c(factor1, factor2), , drop = FALSE])
    sample_include <- sample_include[!is.na(sample_include)]
    
    # Subset data
    merged_data <- merged_data[sample_include, , drop = FALSE]
    meta.info <- meta.info[sample_include, , drop = FALSE]
    meta.info[[sel.meta]] <- droplevels(meta.info[[sel.meta]])
    
  } else if (factor2 == "all") {
    dataSet$cls.orig.roc <- meta.info[[sel.meta]];
    meta.info[[sel.meta]] <- as.character(meta.info[[sel.meta]])
    idx <- which(meta.info[[sel.meta]] != factor1)
    meta.info[[sel.meta]][idx] <- "Others"
    meta.info[[sel.meta]] <- factor(meta.info[[sel.meta]], levels = c(factor1, "Others"))
    sample_include <- rownames(meta.info)
    merged_data <- merged_data[sample_include, , drop = FALSE]
  }
  
  # Check sample size validity
  stt <- table(meta.info[[sel.meta]])
  
  if (length(which(stt < 10)) == 2) {
    msg.vec <<- paste0("errorLess than 10 samples in both groups ", names(stt)[1], " and ", names(stt)[2], 
                       ". Please select other groups containing more than 10 samples for biomarker analysis.")
    msgSet$current.msg <- sub("^error", "", msg.vec);
    saveSet(msgSet, "msgSet");
    return(0);
  } else if (length(which(stt < 10)) == 1) {
    msg.vec <<- paste0("errorLess than 10 samples in group ", names(stt)[which(stt < 10)], 
                       ". Please select other groups containing more than 10 samples for biomarker analysis.")
    msgSet$current.msg <- sub("^error", "", msg.vec);
    saveSet(msgSet, "msgSet");
    return(0);
  } else if (length(which(stt < 20)) == 2) {
    msg.vec <<- paste0("warnBiomarker analysis requires a large sample size. Both groups selected have less than 20 samples.")
  } else if (length(which(stt < 20)) == 1) {
    msg.vec <<- paste0("warnBiomarker analysis requires a large sample size. Group ", 
                       names(stt)[which(stt < 20)], " has less than 20 samples.")
  }
  
  dataSet$norm.orig <- merged_data;
  dataSet$data.norm.transposed <- merged_data
  dataSet$cls <- meta.info[[sel.meta]]

  # DEBUG: Check data dimensions and structure
  #msg("[PrepareROCData] DEBUG: merged_data dimensions: ", nrow(merged_data), " x ", ncol(merged_data))
  #msg("[PrepareROCData] DEBUG: data.norm.transposed dimensions: ", nrow(dataSet$data.norm.transposed), " x ", ncol(dataSet$data.norm.transposed))
  #msg("[PrepareROCData] DEBUG: cls length: ", length(dataSet$cls), " levels: ", paste(levels(dataSet$cls), collapse=", "))
  #msg("[PrepareROCData] DEBUG: cls table: ", paste(names(table(dataSet$cls)), "=", table(dataSet$cls), collapse=", "))
  #msg("[PrepareROCData] DEBUG: Any NAs in data? ", any(is.na(merged_data)))
  #msg("[PrepareROCData] DEBUG: Any NAs in cls? ", any(is.na(dataSet$cls)))

  # Handle missing values - critical for ROC analysis
  if (any(is.na(dataSet$data.norm.transposed))) {
    #msg("[PrepareROCData] DEBUG: Handling missing values...")

    # 1. Remove features with >50% missing values
    na_prop <- colSums(is.na(dataSet$data.norm.transposed)) / nrow(dataSet$data.norm.transposed)
    good_features <- na_prop < 0.5
    n_removed <- sum(!good_features)

    if (n_removed > 0) {
      #msg("[PrepareROCData] DEBUG: Removing ", n_removed, " features with >50% missing values")
      dataSet$data.norm.transposed <- dataSet$data.norm.transposed[, good_features, drop=FALSE]
    }

    # 2. Impute remaining missing values with column minimum (conservative for biomarkers)
    if (any(is.na(dataSet$data.norm.transposed))) {
      #msg("[PrepareROCData] DEBUG: Imputing remaining missing values with column minimum")
      for (j in 1:ncol(dataSet$data.norm.transposed)) {
        col_vals <- dataSet$data.norm.transposed[, j]
        if (any(is.na(col_vals))) {
          min_val <- min(col_vals, na.rm = TRUE)
          # If all values are NA or min is infinite, use 0
          if (is.infinite(min_val) || is.na(min_val)) {
            min_val <- 0
          }
          dataSet$data.norm.transposed[is.na(col_vals), j] <- min_val
        }
      }
    }

    #msg("[PrepareROCData] DEBUG: After NA handling - dimensions: ", nrow(dataSet$data.norm.transposed), " x ", ncol(dataSet$data.norm.transposed))
    #msg("[PrepareROCData] DEBUG: Any NAs remaining? ", any(is.na(dataSet$data.norm.transposed)))

    # Update norm.orig to match cleaned data
    dataSet$norm.orig <- dataSet$data.norm.transposed
  }

  # Molecular-only matrix is the base; selected metadata predictors (recorded on
  # the overview page via SetBiomarkerMetaPredictors) are appended here, once the
  # analysis matrix and outcome actually exist.
  dataSet$data.norm.transposed.base <- dataSet$data.norm.transposed;
  extra.msg <- "";
  if(!is.null(dataSet$meta.predictors) && length(dataSet$meta.predictors) > 0){
    meta <- .GetBiomarkerMetaSource(dataSet);
    keep <- dataSet$meta.predictors[!vapply(dataSet$meta.predictors, function(v)
      tryCatch(.IsOutcomeIdentical(meta, v, dataSet), error = function(e) FALSE), logical(1))];
    dropped <- setdiff(dataSet$meta.predictors, keep);
    dataSet$meta.predictors <- if(length(keep) > 0) keep else NULL;
    aug <- tryCatch(.AugmentWithMetaPredictors(dataSet, dataSet$data.norm.transposed),
                    error = function(e) conditionMessage(e));
    if(is.character(aug)){
      dataSet$meta.predictors <- NULL;
      extra.msg <- paste0(" Metadata predictors could not be added (", aug, ") and were skipped.");
    } else {
      dataSet$data.norm.transposed <- aug;
      n.cov <- sum(grepl("^COV_", colnames(aug)));
      if(n.cov > 0) extra.msg <- paste0(" Added ", n.cov, " metadata predictor column(s).");
    }
    if(length(dropped) > 0)
      extra.msg <- paste0(extra.msg, " Excluded (identical to the outcome): ",
                          paste(dropped, collapse=", "), ".");
  }

  msgSet$current.msg <- paste0("ROC data prepared successfully.", extra.msg);
  saveSet(msgSet, "msgSet");
  return(RegisterData(dataSet))
}

#'Prepare ROC data (old version)
#'@description Prepare data for ROC analysis without metadata
#'@param dataName Input dataset name
PrepareROCData_old <- function(dataName = ""){
  
  # Load required objects
  dataSet <- readDataset(dataName);
  
  if(is.null(dataSet$norm.all)){
    # Same adjusted-matrix rule as PrepareROCData: never rebuild ROC caches
    # from the un-adjusted data.norm while covariate adjustment is active.
    if (isTRUE(dataSet$covariate.adjusted) && !is.null(dataSet$biomarker.model.data)) {
      dataSet$norm.all <- dataSet$biomarker.model.data;
    } else {
      dataSet$norm.all <- t(dataSet$data.norm);
    }
    dataSet$cls.all<- dataSet$cls;
  }
  
  new.inx <- is.na(dataSet$cls.all) | dataSet$cls.all == "" | dataSet$cls.all == "Unknown";
  if(sum(new.inx) > 0){
    dataSet$new.samples <- TRUE;
    dataSet$new.data <- dataSet$norm.all[new.inx, ,drop=F];
    dataSet$data.norm.transposed <- dataSet$norm.all[!new.inx, ,drop=F];
    dataSet$cls <- factor(dataSet$cls.all[!new.inx])
  }else{
    dataSet$new.samples <- FALSE;
    dataSet$new.data <- NULL;
    dataSet$data.norm.transposed <- dataSet$norm.all;
    dataSet$cls <- dataSet$cls.all; 
  }
  return(RegisterData(dataSet));
}

#'Set custom data for ROC
#'@description Set custom data selection for hold-out samples
#'@param dataName Input dataset name
#'@param selected.cmpds Vector of selected compounds
#'@param selected.smpls Vector of selected samples
#'@export
SetCustomData <- function(dataName = "", selected.cmpds, selected.smpls){
  
  # Load required objects
  dataSet <- readDataset(dataName);
  
  data.norm.orig <- dataSet$data.norm.transposed;
  cls <- dataSet$cls;
  
  if(length(selected.cmpds) > 0){
    data.norm <- data.norm.orig[, selected.cmpds, drop=F];
    if(!is.null(dataSet$new.data)){
      dataSet$new.data <- dataSet$new.data[, selected.cmpds, drop=F];
    }
  }
  
  if(length(selected.smpls) > 0){
    hit.inx <- rownames(data.norm) %in% selected.smpls;
    dataSet$test.data <- data.norm[hit.inx, ,drop=F];
    dataSet$test.cls <- cls[hit.inx];
    data.norm <- data.norm[!hit.inx, ,drop=F];
    cls <- cls[!hit.inx];
  }else{
    dataSet$test.data <- NULL;
    dataSet$test.cls <- NULL;
  }
  
  dataSet$norm.orig <- data.norm.orig;
  dataSet$data.norm.transposed <- data.norm;
  dataSet$selected.cmpds <- paste(selected.cmpds, collapse="; ");
  dataSet$cls <- cls;
  return(RegisterData(dataSet));
}

#'ROC with CI for AUC
#'@description Prepare detailed ROC analysis for a feature
#'@param dataName Input dataset name
#'@param feat.nm Input the feature name
#'@export
PrepareROCDetails <- function(dataName = "", feat.nm){
  
  # Load required objects
  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  
  if(is.null(analSet)){
    analSet <- list();
  }
  
  x <- dataSet$data.norm.transposed[, feat.nm];
  y <- dataSet$cls;
  
  roc.res <- pROC::roc(y, x, ci = T, of = "auc");
  
  roc.mat <- as.matrix(data.frame(
    "Cut.Offs" = roc.res$thresholds,
    "Sensitivity" = roc.res$sensitivities,
    "Specificity" = roc.res$specificities,
    "Sens.Spec." = roc.res$sensitivities + roc.res$specificities,
    "LRP" = roc.res$sensitivities/(1-roc.res$specificities),
    "LRN" = (1-roc.res$sensitivities)/roc.res$specificities
  ));
  
  # must match the Java-side link: <feature name with "/" -> "_">_roc.csv (RocAnalBean)
  filename <- paste(gsub("/", "_", feat.nm, fixed = TRUE), "_roc.csv", sep="");
  fast.write.csv(signif(roc.mat,4), file=filename, row.names=F);
  
  analSet$roc.mat <- signif(roc.mat, 6);
  analSet$roc.obj <- roc.res;
  
  current.feat.nm <<- feat.nm;
  
  saveSet(analSet, "analSet");
  return(1);
}


##############################################
##############################################
########## Getter Functions for Web ##########
##############################################
##############################################

#'Check if contains new samples
#'@param dataName Input dataset name
ContainNewSamples <- function(dataName = ""){
  dataSet <- readDataset(dataName);
  print(ifelse(dataSet$new.samples, 1, 0));
  print("ContainNewSamples");
  ifelse(dataSet$new.samples, 1, 0);
}

#'Get new sample names
#'@description Obtain sample names for new samples
#'@param dataName Input dataset name
#'@export
GetNewSampleNames <- function(dataName = ""){
  dataSet <- readDataset(dataName);
  
  # Get original data and metadata
  merged_data <- dataSet$norm.orig.roc;
  meta.info <- dataSet$meta.info
  
  if(is.null(dataSet$norm.all)){
    dataSet$norm.all <- merged_data;
    dataSet$cls.all<- meta.info[,1];
  }
  
  new.inx <- is.na(dataSet$cls.all) | dataSet$cls.all == "" | dataSet$cls.all == "Unknown";
  if (sum(new.inx) > 0) {
    dataSet$new.samples <- TRUE;
    dataSet$new.data <- dataSet$norm.all[new.inx, , drop = FALSE];
  } else {
    dataSet$new.samples <- FALSE;
    dataSet$new.data <- NULL;
  }
  
  if(!is.null(dataSet$new.data)){
    smplInfo <- paste(rownames(dataSet$new.data), collapse="\n");
  }else{
    smplInfo <- "No new samples found";
  }
  
  RegisterData(dataSet)
  return(smplInfo);
}

GetNewSampleNameVec <- function(dataName = ""){
  dataSet <- readDataset(dataName);
  rownames(dataSet$new.data);
}

GetNewSampleProbs <- function(dataName = ""){
  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  
  new.res <- analSet$ROCtest$new.res;
  lvls <- levels(dataSet$cls);
  grps <- ifelse(analSet$ROCtest$new.res >= 0.5, lvls[2], lvls[1]);
  new.res <- ifelse(new.res >= 0.5, new.res, 1-new.res);
  return(round(new.res, 5));
}

GetNewSampleGrps <- function(dataName = ""){
  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  
  lvls <- levels(dataSet$cls);
  grps <- ifelse(analSet$ROCtest$new.res >= 0.5, lvls[2], lvls[1]);
  return(grps);
}

GetAccuracyInfo <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  return(analSet$ROCtest$accu.info);
}

GetLR_clsLbl <- function(dataName = ""){
  dataSet <- readDataset(dataName);
  return(paste(dataSet$cls.lbl, collapse="/"));
}

GetLR_clsLblNew <- function(dataName = ""){
  dataSet <- readDataset(dataName);
  return(paste(dataSet$cls.lbl.new, collapse="/"));
}

GetLassoFreqNames <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  return(names(analSet$LR$lassoFreq));
}

# Gene symbols for LASSO-selected features, same order as GetLassoFreqNames().
GetLassoFreqSymbols <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  MapFeatureIdsToSymbols(names(analSet$LR$lassoFreq), dataName);
}

GetLRConvergence <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  return(analSet$LR$LRConverged);
}

GetLREquation <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  return(analSet$LR$LReq);
}

GetLRNote <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  note <- analSet$LR$LRnote;
  return(if (is.null(note)) "" else note);
}

GetLRmodelTable <- function(){
  return(LRmodel.xtable);
}

GetLRperformTable <- function() {
  return(LRperf.xtable);
}

GetLRthreshold <- function(dataName = "") {
  analSet <- readSet(analSet, "analSet");
  return(round(analSet$LR$rStat$cv.threshold,2));
}

GetCurrentConfMat <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  return(analSet$conf.mat);
}

GetCurrentConfMatTest <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  return(analSet$conf.mat.test);
}

GetImpHighLow <- function(dataName = "", inx){
  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  analSet$lowhigh[,levels(dataSet$cls)[inx]];
}

GetImpRowNames <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  rownames(analSet$imp.mat);
}

GetImpRowSymbols <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  paramSet <- readSet(paramSet, "paramSet");
  dataSet <- readDataset(dataName);

  feat.ids <-  rownames(analSet$imp.mat);

  if (file.exists("symbol.map.qs")) {
    tryCatch({
      gene.map <- readDataQs("symbol.map.qs", paramSet$anal.type, dataSet$name);
      if (!is.null(gene.map) && nrow(gene.map) > 0) {
        symbols <- doIdMappingGeneric(feat.ids, gene.map, "gene_id", "symbol", "vec");
        # Use original ID if symbol is NA
        na.inx <- is.na(symbols) | symbols == "";
        symbols[na.inx] <- feat.ids[na.inx];
        #msg("[GetImpRowSymbols] Mapped ", sum(!na.inx), "/", length(feat.ids), " features to symbols");
      } else {
        symbols <- feat.ids;
      }
    }, error = function(e) {
      #msg("[GetImpRowSymbols] Could not load symbol mapping: ", e$message);
      symbols <- feat.ids;
    })
  } else {
    #msg("[GetImpRowSymbols] symbol.map.qs not found, using IDs");
    symbols <- feat.ids;
  }
  return(symbols);
 
}

GetImpColNames <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  colnames(analSet$imp.mat);
}

GetImpValues <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  as.matrix(analSet$imp.mat);
}

GetRocSigFileName <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  analSet$roc.sig.nm
}

GetModelNames <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  test.nums <- analSet$multiROC$test.feats;
  paste("Model", 1:length(test.nums), "(", test.nums, "features)");
}

GetBestModelIndex <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  analSet$multiROC$best.inx;
}

#'Get important biomarkers table with gene symbols
#'@description Returns a table of important biomarkers with IDs, symbols, frequency, importance, and class enrichment
#'@param dataName Dataset name
#'@return Matrix with columns: ID, Symbol, Freq, Importance, and class-specific enrichment
#'@export
GetImpBiomarkersTable <- function(dataName = "") {
  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  paramSet <- readSet(paramSet, "paramSet");

  # Get the importance matrix
  if (is.null(analSet$imp.mat)) {
    #msg("[GetImpBiomarkersTable] No importance matrix available");
    return(NULL);
  }

  imp.mat <- analSet$imp.mat;
  lowhigh <- analSet$lowhigh;

  # Get feature IDs
  feat.ids <- rownames(imp.mat);

  # Try to map to gene symbols
  symbols <- rep(NA_character_, length(feat.ids));
  if (file.exists("symbol.map.qs")) {
    tryCatch({
      gene.map <- readDataQs("symbol.map.qs", paramSet$anal.type, dataSet$name);
      if (!is.null(gene.map) && nrow(gene.map) > 0) {
        symbols <- doIdMappingGeneric(feat.ids, gene.map, "gene_id", "symbol", "vec");
        # Use original ID if symbol is NA
        na.inx <- is.na(symbols) | symbols == "";
        symbols[na.inx] <- feat.ids[na.inx];
        #msg("[GetImpBiomarkersTable] Mapped ", sum(!na.inx), "/", length(feat.ids), " features to symbols");
      } else {
        symbols <- feat.ids;
      }
    }, error = function(e) {
      #msg("[GetImpBiomarkersTable] Could not load symbol mapping: ", e$message);
      symbols <- feat.ids;
    })
  } else {
    #msg("[GetImpBiomarkersTable] symbol.map.qs not found, using IDs");
    symbols <- feat.ids;
  }

  # Combine into result table
  result <- data.frame(
    ID = feat.ids,
    Symbol = symbols,
    Frequency = imp.mat[, 1],
    Importance = imp.mat[, 2],
    stringsAsFactors = FALSE
  );

  # Add class-specific enrichment (High/Low for each class)
  if (!is.null(lowhigh)) {
    for (i in 1:ncol(lowhigh)) {
      result[, colnames(lowhigh)[i]] <- lowhigh[, i];
    }
  }

  return(as.matrix(result));
}

GetUnivRankedFeatureNames <- function(){
  analSet <- readSet(analSet, "analSet");
  rownames(analSet$feat.rank.mat);
}

# Map a vector of feature IDs to gene symbols using symbol.map.qs.
# Falls back to the original ID when no symbol is available.
MapFeatureIdsToSymbols <- function(feat.ids, dataName = ""){
  if (is.null(feat.ids) || length(feat.ids) == 0) {
    return(feat.ids);
  }
  paramSet <- readSet(paramSet, "paramSet");

  symbols <- feat.ids;
  if (file.exists("symbol.map.qs")) {
    tryCatch({
      dataSet <- readDataset(dataName);
      gene.map <- readDataQs("symbol.map.qs", paramSet$anal.type, dataSet$name);
      if (!is.null(gene.map) && nrow(gene.map) > 0) {
        mapped <- doIdMappingGeneric(feat.ids, gene.map, "gene_id", "symbol", "vec");
        na.inx <- is.na(mapped) | mapped == "";
        mapped[na.inx] <- feat.ids[na.inx];
        symbols <- mapped;
      }
    }, error = function(e){
      symbols <- feat.ids;
    });
  }
  return(symbols);
}

# Return gene symbols for the ranked features, in the same order as
# GetUnivRankedFeatureNames(). Falls back to the feature ID when no
# symbol mapping is available.
GetUnivRankedFeatureSymbols <- function(dataName = ""){
  analSet <- readSet(analSet, "analSet");
  MapFeatureIdsToSymbols(rownames(analSet$feat.rank.mat), dataName);
}

GetFeatureRankingMat <- function(){
  analSet <- readSet(analSet, "analSet");

  analSet$feat.rank.mat;
}

# Fisher's exact test per feature on a 2x2 table: feature dichotomized at its
# median (high = above median) vs. the two classes. Returns -log10(p).
# With fixed class margins the p-value depends only on (n.high, n.high in class 1),
# so fisher.test is run once per distinct pair.
Get.Fisher <- function(x, fac, var.equal=TRUE) {
  x <- as.matrix(x);
  fac <- droplevels(as.factor(fac));
  in1 <- fac == levels(fac)[1];
  high <- sweep(x, 2, apply(x, 2, median, na.rm = TRUE), ">");
  high[is.na(high)] <- FALSE;
  n.high <- colSums(high);
  a <- colSums(high[in1, , drop = FALSE]);
  n1 <- sum(in1); n <- length(fac);
  key <- paste(n.high, a);
  uk <- unique(key);
  up <- vapply(uk, function(k) {
    v <- as.integer(strsplit(k, " ")[[1]]);
    tab <- matrix(c(v[2], n1 - v[2], v[1] - v[2], n - n1 - v[1] + v[2]), 2);
    fisher.test(tab)$p.value;
  }, numeric(1));
  p.value <- unname(up[match(key, uk)]);
  -log10(p.value);
}

Get.Fstat <-  function(x, fac, var.equal=TRUE) {
  
  x = t(x);
  sqr = function(x) x*x;
  stopifnot(length(fac)==ncol(x), is.factor(fac), is.matrix(x))
  x   <- x[,!is.na(fac), drop=FALSE]
  fac <- fac[!is.na(fac)]
  
  k <- nlevels(fac)
  
  xm <- matrix(
    sapply(levels(fac), function(fl) rowMeans(x[,which(fac==fl), drop=FALSE])),
    nrow = nrow(x),
    ncol = nlevels(fac))
  
  x1 <- xm[,fac, drop=FALSE]
  dff    <- k - 1
  x0 <- matrix(rowMeans(x), ncol=ncol(x), nrow=nrow(x))
  dfr    <- ncol(x) - dff - 1
  mssf   <- rowSums(sqr(x1 - x0)) / dff
  mssr   <- rowSums(sqr( x - x1)) / dfr
  fstat  <- mssf/mssr
  return(fstat)
}


##############################################
##############################################
########## Advanced Analysis Functions #######
##############################################
##############################################

#'Compute lasso frequency
#'@description Compute lasso frequency for feature selection
#'@param dataName Input dataset name
#'@export
GetLassoFreqs <- function(dataName = ""){
  
  # Load required objects
  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  
  if(is.null(analSet$LR)){
    analSet$LR <- list();
  }
  
  if(ncol(dataSet$data.norm.transposed) < 500){
    lassoFreq <- try(GetROCLassoFreq(dataSet$data.norm.transposed, dataSet$cls));
    if(class(lassoFreq) == "try-error"){
      err.msg <<- "Unknown errors occured during computing lasso!";
      lassoFreq <- rep(0, ncol(dataSet$data.norm.transposed));
    }
  }else{
    err.msg <<- "Too many variables (>500) with small sample size, computing aborted!";
    lassoFreq <- rep(0, ncol(dataSet$data.norm.transposed));
  }
  names(lassoFreq) <- colnames(dataSet$data.norm.transposed);
  analSet$LR$lassoFreq <- sort(lassoFreq, decreasing =TRUE);
  
  saveSet(analSet, "analSet");
  return(analSet$LR$lassoFreq);
}

#'Get p-values from lasso 
#'@description Get p-values from lasso cross-validation
#'@param data Input data
#'@param cls Input class labels
GetROCLassoFreq <- function(data, cls){
  
  # data.frame, not cbind(): data.norm.transposed is a matrix, and cbind on a
  # matrix gives a matrix on which dw.all$cls below fails.
  data <- data.frame(cls = cls, as.data.frame(data), check.names = FALSE);
  d.headers <- names(data);
  names(data) <- c("cls", paste0("V", 1:(ncol(data)-1)));
  
  inx1 <- which(cls==levels(cls)[1]);
  inx2 <- which(cls==levels(cls)[2]);
  data1 <- data[inx1, ];
  data2 <- data[inx2, ];
  
  min.n <- ifelse(length(inx1) <= length(inx2), length(inx1), length(inx2));
  kfold.origin <- ifelse(min.n >= 10, 10, ifelse(min.n >= 5, 5, 0));
  
  if(kfold.origin > 0) {
    random.seed <- 10063927;
    kfold <- kfold.origin;
    CV.inx1 <- createCVset(length(inx1), kfold, random.seed);
    CV.inx2 <- createCVset(length(inx2), kfold, random.seed);        
  } else {
    kfold <- 10;
  }
  
  varlist <- NULL;
  for (i in 1:kfold) {
    if (kfold.origin > 0) {
      dw1 <- data1[-CV.inx1[[i]], ]; 
      dw2 <- data2[-CV.inx2[[i]], ]; 
    } else {
      # resampling if sample size is less than 5 
      CV.inx1 <- sample(inx1, size=length(inx1), replace=TRUE);
      CV.inx2 <- sample(inx2, size=length(inx2), replace=TRUE);
      dw1 <- data[CV.inx1, ]; 
      dw2 <- data[CV.inx2, ]; 
    }
    
    dw.all <- rbind(dw1, dw2);   
    
    # To create a formula for model with large number of independent vars
    xnam <- names(dw.all)[-1];
    (fmla <- as.formula(paste("cls ~ ", paste(xnam, collapse= "+"))));
    
    if (is.numeric(dw.all$cls)) {
      dw.all$cls <- as.numeric(as.character(dw.all$cls)); 
    } else {
      # label/cls should be integer as 0 and 1
      dw.all$cls <- as.numeric(dw.all$cls)-1; 
    }
    
    x <- model.matrix(as.formula(fmla), dw.all)[, -1];
    o <- lars::lars(x, dw.all$cls, type="lasso", trace=FALSE, intercept=TRUE, normalize=FALSE, use.Gram=FALSE);
    
    # Coefficients at the CV-optimal point are taken with coef() in the same
    # mode as the CV grid (cvfit$index is a fraction or step grid, not rows of
    # o$beta). Assignments are plain values here, not inside handler closures.
    m <- tryCatch({
      cvfit <- lars::cv.lars(x, dw.all$cls, type="lasso", mode="fraction", plot.it=FALSE);
      coef(o, s=cvfit$index[which.min(cvfit$cv)], mode="fraction") != 0;
    }, error = function(e) NULL);
    if (is.null(m)) {
      m <- tryCatch({
        cvfit <- lars::cv.lars(x, dw.all$cls, type="lar", mode="step", plot.it=FALSE);
        coef(o, s=min(cvfit$index[which.min(cvfit$cv)], nrow(o$beta) - 1), mode="step") != 0;
      }, error = function(e) NULL);
    }
    if (is.null(m)) {
      m <- ( o$beta[min(5, nrow(o$beta)),] != 0 );
    }
    
    varlist <- c(varlist, names(m[m==TRUE]));
  }
  var.lasso.10CV <- unique(varlist); 
  dt <- table(varlist); 
  
  compnames <- names(dw.all)[-1];
  selfreq <- 0.0;
  compselfreq <- cbind(compnames, selfreq);
  for (i in 1:length(dt)) {
    compselfreq[which(compnames == names(dt[i])), "selfreq"] <- dt[i]/kfold * 100.0;
  }
  
  return(as.numeric(compselfreq[,"selfreq"]));
}

#'Get important feature matrix
#'@description Get feature importance matrix from CV runs
#'@param dataName Input dataset name
#'@param feat.outp Feature output list
#'@param bestFeatNum Best feature number
GetImpFeatureMat <- function(dataName = "", feat.outp, bestFeatNum){
  
  analSet <- readSet(analSet, "analSet");
  anal.mode <- analSet$mode; 
  
  # first order each run by cmpd names so that can be combined to a data frame
  feat.outp <- lapply(feat.outp, function(x) x[order(names(x))]);
  
  # First rank by frequencies of being selected in the given model
  # obtain their ranks
  freqRank <- lapply(feat.outp, function(x) rank(-x));
  runRanksMat <- do.call("cbind", freqRank);
  
  # order by their median rank across runs
  ordRunRanksMat <- as.data.frame(runRanksMat[order(apply(runRanksMat, 1, median)),]);
  
  # Then rank by mean importance measures
  impsMat <- as.data.frame(do.call("cbind", feat.outp));
  # OPTIMIZED: Use rowMeans instead of apply for 60-100x speedup
  impsVec <- rowMeans(impsMat);

  # now count the number being selected in the bestFeatNum
  selectedMat <- apply(ordRunRanksMat, 2, function(x) x <= bestFeatNum);

  # calculate percentage of being selected in the best subsets
  # OPTIMIZED: Use rowSums instead of apply for 60-100x speedup
  percentVec <- rowSums(selectedMat)/ncol(ordRunRanksMat);
  
  # remove ones never being selected
  percentVec <- percentVec[percentVec > 0];
  
  # reorder the imps to percentVec
  impsVec <- impsVec[names(percentVec)];
  
  # combine and return the result
  imp.mat <- cbind(percentVec, impsVec);
  ord.inx <- order(imp.mat[,1], imp.mat[,2], decreasing=T);
  imp.mat <- imp.mat[ord.inx,];
  colnames(imp.mat) <- c("Rank Freq.", "Importance");
  
  return(imp.mat);
}

#'Return ROC coordinates with confidence intervals
#'@description Return ROC coordinates with CI
#'@param dataName Input dataset name
#'@param fld.nm The kind of input coordinate
#'@param val The coordinates to look for
#'@param plot Logical, by default TRUE
#'@param imgNm Input the image name
#'@export
GetROC.coords <- function(dataName = "", fld.nm, val, plot=TRUE, imgNm){
  
  # Load required objects
  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  
  res <- pROC::coords(analSet$roc.obj, val, input=fld.nm, transpose=TRUE);
  
  sp <- res[2];
  se <- res[3];
  res <- round(res, 3);
  
  analSet$thresh.obj <- NULL;
  if(fld.nm == "threshold"){
    ci.s <- pROC::ci.thresholds(analSet$roc.obj, boot.n=100, thresholds=val, progress="none");
    specs <- round(ci.s$specificity,3);
    sens <- round(ci.s$sensitivity, 3);
    res[2] <- paste(res[2], "(", specs[1], "-", specs[3], ")", sep="");
    res[3] <- paste(res[3], "(", sens[1], "-", sens[3], ")", sep="");
    
    analSet$thresh.obj <- ci.s;
    
    # update pos with the thresh obj coords
    sp <- ci.s$specificity[2];
    se <- ci.s$sensitivity[2];
  }
  
  mythresh <- res[1];
  if(is.na(res[1])){
    if(fld.nm == "sensitivity"){
      fld.vals <- analSet$roc.obj$sensitivities;
    }else{
      fld.vals <- analSet$roc.obj$specificities;
    }
    
    inx1 <- which.min(abs(fld.vals-val));
    
    if(inx1 == 1){
      inxb1 <- inx1;
    }else{
      inxb1 <- inx1 - 1;
    }
    
    if(inx1 == length(fld.vals)){
      inxb2 <- inx1;
    }else{
      inxb2 <- inx1 + 1;
    }
    
    if(fld.vals[inx1] > val){
      inx2 <-ifelse(fld.vals[inxb1] > val, inxb2, inxb1);
    }else{
      inx2 <-ifelse(fld.vals[inxb1] > val, inxb1, inxb2);
    }
    
    threshs <- analSet$roc.obj$thresholds;
    
    if(inx1 == inx2){ # out of the threshod range
      if(threshs[inx1] > threshs[2]){ #max
        res[1] <- paste(">",threshs[inx1], sep="");
      }else{
        res[1] <- paste("<",threshs[inx1], sep="");
      }
    }else{
      inx.thresh <- c(inx1, inx2)
      ord.inx <- order(threshs[inx.thresh]);
      inx.thresh <- inx.thresh[ord.inx];
      res[1] <- paste(threshs[inx.thresh], collapse="-")
    }
  }
  if(plot){
    PlotDetailROC(dataName, imgNm, mythresh, sp, se);
    analSet$roc.obj$thresh <- mythresh;
  }
  
  saveSet(analSet, "analSet");
  return(res);
}


##############################################
##############################################
########## Critical Plotting Functions #######
##############################################
##############################################

#'Plot detailed ROC
#'@description Plot detailed ROC with threshold
#'@param dataName Input dataset name
#'@param imgName Input a name for the plot
#'@param thresh Input the threshold
#'@param sp Specificity
#'@param se Sensitivity
#'@param dpi Input the dpi
#'@param format Select the image format
#'@export
PlotDetailROC <- function(dataName = "", imgName, thresh, sp, se, dpi=72, format="png"){
  
  # Load required objects
  analSet <- readSet(analSet, "analSet");
  imgSet <- readSet(imgSet, "imgSet");
  
  imgName = paste(imgName, "_dpi", dpi, ".", format, sep="");
  
  roc.obj <- analSet$roc.obj;
  
  w <- h <- 6;
  imgSet$roc.univ <- imgName;
  
  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");
  par(oma = c(0,0,1,0));
  par(mar=c(4,4,4,4) + .1);
  
  pROC::plot.roc(roc.obj, print.auc=F, legacy.axes=TRUE, col="navy", grid=T,
                 xlab = "False positive rate", ylab="True positive rate",
                 auc.polygon=TRUE, auc.polygon.col="#0000ff22", main=current.feat.nm);
  
  points(sp, se, cex=1.8, col="red");
  
  dev.off();
  
  saveSet(imgSet, "imgSet");
  return(1);
}

#'Perform Classical Univariate ROC
#'@description Perform Classical Univariate ROC analysis
#'@param dataName Input dataset name
#'@param feat.nm Input the feature name
#'@param version image version mark
#'@param format Select the image format
#'@param dpi Input the dpi
#'@param isAUC Logical, compute CI
#'@param isOpt Logical, show optimal cutoff
#'@param optMethod Optimal cutoff method
#'@param isPartial Logical, calculate partial ROC
#'@param measure Parameter to limit pROC
#'@param cutoff Threshold for pROC
#'@export
# In-session cache for peptide_level_data.qs, which the univariate ROC curve and
# box plot used to re-read on every feature click. Keyed by the normalized path
# plus file mtime and size, so any rewrite of the file forces a fresh read; only
# the latest entry is kept. Callers check file.exists() first, as before.
# Held in an option (not .GlobalEnv) so save.image()/Rload.RData never sees it.
.bmReadPeptideLevelData <- function(file = "peptide_level_data.qs") {
  info <- file.info(file)
  key <- paste(normalizePath(file, winslash = "/", mustWork = FALSE),
               as.numeric(info$mtime), info$size, sep = "|")
  cache <- getOption("ov.bm.peplevel.cache")
  if (is.null(cache)) {
    cache <- new.env(parent = emptyenv())
    options(ov.bm.peplevel.cache = cache)
  }
  if (identical(cache$key, key)) {
    return(cache$obj)
  }
  obj <- ov_qs_read(file)
  cache$key <- key
  cache$obj <- obj
  obj
}

Perform.UnivROC <- function(dataName = "", feat.nm,
                            version, format="png",
                            dpi=72, isAUC, isOpt,
                            optMethod, isPartial, measure, cutoff,
                            dataType = "default"){

  dataType <- tolower(dataType)

  # print(paste0("[R DEBUG ROC] Perform.UnivROC called with feat.nm: ", feat.nm, ", dataType: ", dataType))

  # Load required objects
  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  imgSet <- readSet(imgSet, "imgSet");

  if(is.null(analSet)){
    analSet <- list();
  }

  feat.id <- feat.nm
  if (!is.null(dataSet$orig.var.nms) && !(feat.id %in% names(dataSet$url.var.nms))) {
    idx <- which(dataSet$orig.var.nms == feat.id)
    if (length(idx) > 0) {
      feat.id <- names(dataSet$orig.var.nms)[1]
    }
  }
  # print(paste0("[R DEBUG ROC] After ID transformation: feat.id = ", feat.id))

  imgName <- dataSet$url.var.nms[feat.id];
  if (dataType == "peptide") {
    imgName <- feat.nm
  }
  imgName = paste("roc_univ_", imgName, "_", version, "_dpi", dpi, ".", format, sep="");
  # Remove consecutive underscores
  imgName = gsub("__+", "_", imgName);
  # print(paste0("[R DEBUG ROC] Image name: ", imgName))

  if (dataType == "peptide") {
    if (!file.exists("peptide_level_data.qs")) {
      # print("[R DEBUG ROC] peptide_level_data.qs not found")
      return(0)
    }
    pep.mat <- .bmReadPeptideLevelData("peptide_level_data.qs")
    if (!(feat.nm %in% rownames(pep.mat))) {
      # print(paste0("[R DEBUG ROC] feat.nm not found in peptide matrix rows"))
      return(0)
    }
    x <- as.numeric(pep.mat[feat.nm, ])
    y <- dataSet$cls
    if (is.null(names(y)) && length(y) == ncol(pep.mat)) {
      names(y) <- colnames(pep.mat)
    }
    if (!is.null(names(y)) && !is.null(colnames(pep.mat))) {
      y <- y[match(colnames(pep.mat), names(y))]
    }
    if (dataSet$comp.type == "custom") {
      grp.nms <- dataSet$grp.nms
      if (dataSet$cont.inx[dataSet$analysisVar] ||
          any(grepl("(^[0-9]+).*", as.character(dataSet$cls)))) {
        grp.nms <- sub(paste0(dataSet$analysisVar, "_"), "", grp.nms)
      }
      keep <- dataSet$cls %in% grp.nms
      x <- as.numeric(pep.mat[feat.nm, keep])
      y <- droplevels(dataSet$cls[keep])
    } else {
      y <- droplevels(y)
    }
  } else {
    # Use dataSet$data.norm like PlotSelectedGene does for boxplot/violin plots
    if(length(dataSet$rmidx)>0){
      data_ori_norm <- dataSet$data.norm[,-dataSet$rmidx]
      # print("[R DEBUG ROC] Using dataSet$data.norm (with removed samples)")
    } else {
      data_ori_norm <- dataSet$data.norm
      # print("[R DEBUG ROC] Using dataSet$data.norm")
    }

    if (feat.id %in% colnames(data_ori_norm)) {
      x <- data_ori_norm[, feat.id]
      # print("[R DEBUG ROC] Found feat.id in columns")
    } else if (feat.id %in% rownames(data_ori_norm)) {
      x <- data_ori_norm[feat.id, ]
      # print("[R DEBUG ROC] Found feat.id in rows")
    } else {
      x <- numeric(0)
      # print("[R DEBUG ROC] feat.id NOT FOUND in data matrix - returning empty vector")
    }
    y <- dataSet$cls;
  }

  # print(paste0("[R DEBUG ROC] Length of x: ", length(x), ", Length of y: ", length(y)))

  if (length(x) == 0 || length(y) == 0) {
    # print("[R DEBUG ROC] x or y is empty - returning 0")
    return(0)
  }
  if (!is.null(names(x)) && !is.null(names(y))) {
    common <- intersect(names(x), names(y))
    # print(paste0("[R DEBUG ROC] Common names between x and y: ", length(common)))
    if (length(common) > 0) {
      x <- x[common]
      y <- y[common]
      # print(paste0("[R DEBUG ROC] After matching names - x length: ", length(x), ", y length: ", length(y)))
    }
  }
  keep <- !is.na(x) & !is.na(y)
  x <- x[keep]
  y <- y[keep]
  # print(paste0("[R DEBUG ROC] After removing NAs - x length: ", length(x), ", y length: ", length(y)))
  if (length(x) == 0 || length(y) == 0 || length(x) != length(y)) {
    # print(paste0("[R DEBUG ROC] Final check failed - x length: ", length(x), ", y length: ", length(y), " - returning 0"))
    return(0)
  }
  
  if(isPartial){
    if(measure == "se"){
      cutoff = cutoff;
    }else{
      cutoff = 1-cutoff;
    }
    roc.obj <- pROC::roc(y, x, partial.auc=c(1.0, cutoff), ci=TRUE, partial.auc.focus=measure, boot.n=50, percent = F, progress="none");
  }else{
    roc.obj <- pROC::roc(y, x, percent = F);
  }
  
  w <- h <- 6; 
  
  if(length(imgSet$roc.univ.name)==0){
    imgSet$roc.univ.name <- feat.nm;
    imgSet$roc.univ.plot <- imgName;
  } else {
    if(feat.nm %in% imgSet$roc.univ.name){
      idx <- which(feat.nm %in% imgSet$roc.univ.name);
      imgSet$roc.univ.name[idx] <- feat.nm;
      imgSet$roc.univ.plot[idx] <- imgName;
    } else {
      imgSet$roc.univ.name <- c(imgSet$roc.univ.name, feat.nm);
      imgSet$roc.univ.plot <- c(imgSet$roc.univ.plot, imgName);
    }   
  }
  
  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");
  par(oma=c(0,0,1,0));
  par(mar=c(4,4,4,4)+.1);
  
  opt.thresh = NA;
  
  # first plot ROC curve
  if(isAUC){
    pROC::plot.roc(roc.obj, print.auc=F, legacy.axes=TRUE, col="navy", grid=T,
                   xlab = "False positive rate", ylab="True positive rate", main=feat.nm);
    ci.obj <- pROC::ci.se(roc.obj, specificities=seq(0, 1, 0.05), boot.n=200, progress="none");
    ROCR::plot(ci.obj,type="shape",col="#0000ff22");
  }else{
    pROC::plot.roc(roc.obj, print.auc=F, legacy.axes=TRUE, col="navy", grid=T,
                   xlab = "False positive rate", ylab="True positive rate",
                   auc.polygon=TRUE, auc.polygon.col="#0000ff22", main=feat.nm);
  }
  
  auc.ci <- pROC::ci.auc(roc.obj, method="bootstrap", boot.n=500, progress="none");
  roc.obj$ci <- auc.ci;
  auc.lbl <- paste("AUC: ", round(roc.obj$ci[2],3), sep="");
  ci.lbl <- paste("(", round(roc.obj$ci[1],3), "-", round(roc.obj$ci[3],3), ")", sep="");
  text(0.5, 0.5, paste(auc.lbl, "\n", ci.lbl, sep=""), adj=c(0,1), col="navy");
  
  if(isOpt){
    par(xpd=T);
    opt.ps <- data.frame(pROC::coords(roc.obj, "best", best.method=optMethod, transpose = TRUE));
    opt.thresh <- opt.ps["threshold",]
    points(opt.ps["specificity",], opt.ps["sensitivity",], pch=19, col="red");
    lbls=paste(signif(opt.ps["threshold",],3), "(", round(opt.ps["specificity",],1), ", ", round(opt.ps["sensitivity",],1), ")", sep="");
    text(opt.ps["specificity",], opt.ps["sensitivity",], adj=c(-.05,1.25), label=lbls);
  }
  
  dev.off();
  
  analSet$opt.thresh <- opt.thresh
  
  saveSet(analSet, "analSet");
  saveSet(imgSet, "imgSet");
  return(imgName);
}

#'Plot a boxplot view of a selected feature
#'@description Plots a boxplot of the selected feature's concentration
#'@param dataName Input dataset name
#'@param feat.nm Input the feature name
#'@param version version mark for image name
#'@param format Select the image format
#'@param dpi Input the dpi
#'@param isOpt logical
#'@param isQuery logical
#'@export
PlotRocUnivBoxPlot <- function(dataName = "", feat.nm, version, format="png", dpi=72, isOpt, isQuery, dataType = "default"){
  
  # Load required objects
  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  imgSet <- readSet(imgSet, "imgSet");
  
  dataType <- tolower(dataType)

  data_ori_norm <- dataSet$data.norm.transposed
  if(!is.null(dataSet$norm.orig)){
    data_ori_norm <- dataSet$norm.orig
  }
  
  feat.id <- feat.nm
  if (!is.null(dataSet$orig.var.nms) && !(feat.id %in% names(dataSet$url.var.nms))) {
    idx <- which(dataSet$orig.var.nms == feat.id)
    if (length(idx) > 0) {
      feat.id <- names(dataSet$orig.var.nms)[1]
    }
  }
  imgName <- dataSet$url.var.nms[feat.id];
  if (dataType == "peptide") {
    imgName <- feat.nm
  }
  imgName = paste("roc_boxplot_", imgName, "_", version, "_dpi", dpi, ".", format, sep="");
  # Remove consecutive underscores
  imgName = gsub("__+", "_", imgName);
  
  if (dataType == "peptide") {
    if (!file.exists("peptide_level_data.qs")) {
      return(0)
    }
    pep.mat <- .bmReadPeptideLevelData("peptide_level_data.qs")
    if (!(feat.nm %in% rownames(pep.mat))) {
      return(0)
    }
    x <- as.numeric(pep.mat[feat.nm, ])
    if(!is.null(dataSet$cls.orig.roc)){ 
      y <- dataSet$cls.orig.roc;
    }else{
      y <- dataSet$cls;
    }
    if (is.null(names(y)) && length(y) == ncol(pep.mat)) {
      names(y) <- colnames(pep.mat)
    }
    if (!is.null(names(y)) && !is.null(colnames(pep.mat))) {
      y <- y[match(colnames(pep.mat), names(y))]
    }
    if (dataSet$comp.type == "custom") {
      grp.nms <- dataSet$grp.nms
      if (dataSet$cont.inx[dataSet$analysisVar] ||
          any(grepl("(^[0-9]+).*", as.character(dataSet$cls)))) {
        grp.nms <- sub(paste0(dataSet$analysisVar, "_"), "", grp.nms)
      }
      keep <- dataSet$cls %in% grp.nms
      x <- as.numeric(pep.mat[feat.nm, keep])
      y <- droplevels(dataSet$cls[keep])
    } else {
      y <- droplevels(y)
    }
  } else {
    if (feat.id %in% colnames(data_ori_norm)) {
      x <- data_ori_norm[, feat.id]
    } else if (feat.id %in% rownames(data_ori_norm)) {
      x <- data_ori_norm[feat.id, ]
    } else {
      x <- numeric(0)
    }
    # dataSet$cls.orig.roc defined in PrepareROCData
    if(!is.null(dataSet$cls.orig.roc)){ 
      y <- dataSet$cls.orig.roc;
    }else{
      y <- dataSet$cls;
    }
  }
  
  if (length(x) == 0 || length(y) == 0) {
    return(0)
  }
  if (!is.null(names(x)) && !is.null(names(y))) {
    common <- intersect(names(x), names(y))
    if (length(common) > 0) {
      x <- x[common]
      y <- y[common]
    }
  }
  keep <- !is.na(x) & !is.na(y)
  x <- x[keep]
  y <- y[keep]
  if (length(x) == 0 || length(y) == 0 || length(x) != length(y)) {
    return(0)
  }
  
  scale <- dpi/72;
  w <- 200*scale;
  h <- 400*scale; 
  col <- GetColorSchema(y);
  
  if(length(imgSet$roc.univ.boxplot)==0){
    imgSet$roc.univ.boxplot <- imgName;
    imgSet$roc.univ.name2 <- feat.nm;
  } else {
    if(feat.nm %in% imgSet$roc.univ.name2){
      idx <- which(feat.nm %in% imgSet$roc.univ.name);
      imgSet$roc.univ.boxplot[idx] <- imgName;
    } else {
      imgSet$roc.univ.name2 <- c(imgSet$roc.univ.name2, feat.nm);
      imgSet$roc.univ.boxplot <- c(imgSet$roc.univ.boxplot, imgName);
    }   
  }
  
  Cairo::Cairo(file=imgName, width=w, height=h, type=format, bg="white", dpi=dpi);
  par(oma=c(0,0,1,0));
  par(mar=c(4,4,4,4)+.1);
  df <- data.frame(conc = x, class = y)
  p <- ggplot2::ggplot(df, aes(x=class, y=conc, fill=class)) + geom_boxplot(notch=FALSE, outlier.shape = NA, outlier.colour=NA) + theme_bw() + geom_jitter(size=1)
  p <- p + theme(axis.title.x = element_blank(), axis.title.y = element_blank(), legend.position = "none")
  p <- p + stat_summary(fun=mean, colour="yellow", geom="point", shape=18, size=3, show.legend = FALSE)
  p <- p + labs(title = feat.nm)
  p <- p + theme(
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
    axis.text = element_text(size = 10),
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    plot.margin = margin(t=0.45, r=0.25, b=1.5, l=0.25, "cm")
  ) 
  p <- p + scale_fill_manual(values=col)
  if(isOpt){
    opt.thresh <- analSet$opt.thresh
    p <- p + geom_hline(aes(yintercept=opt.thresh), colour="red")
  }
  
  if(isQuery){
    thresh <- as.numeric(analSet$roc.obj$thresh)
    p <- p + geom_hline(aes(yintercept=thresh), colour="red")
  }
  
  print(p)
  dev.off()
  
  saveSet(imgSet, "imgSet");
  return(imgName);
}



process_metadata <- function(df) {
  library(caret)
  
  # Initialize the processed_df with the same number of rows as the input dataframe
  processed_df <- data.frame(matrix(ncol = 0, nrow = nrow(df)))
  
  # Loop through each column of the data frame
  for (col_name in colnames(df)) {
    
    # Check if the column is a factor or character (categorical)
    if (is.factor(df[[col_name]]) || is.character(df[[col_name]])) {
      # One-hot encode categorical variables
      one_hot_encoded <- model.matrix(~ df[[col_name]] - 1, data = df)
      colnames(one_hot_encoded) <- paste0(col_name, "_", colnames(one_hot_encoded))
      # Append to processed dataframe
      processed_df <- cbind(processed_df, one_hot_encoded)
    
    # If the column is numeric (continuous)
    } else if (is.numeric(df[[col_name]])) {
      # Handle missing values by imputing them with the mean
      df[[col_name]][is.na(df[[col_name]])] <- mean(df[[col_name]], na.rm = TRUE)
      
      # Normalize continuous variables (Z-score normalization)
      normalized_column <- scale(df[[col_name]])
      processed_df[[col_name]] <- normalized_column
    }
  }
  
  return(processed_df)
}


#'Plot a summary view of the classification result
#'@description Plot of predicted class probabilities. On the x-axis is the proability, 
#'and the y-axis is the index of each predicted sample based on the probility. 
#'The samples are turned into separations at the x-axis.
#'This plot can be created for multivariate ROC curve analysis using SVM, PLS, and RandomForest.
#'Please note that sometimes, not all samples will be tested, instead they will be plotted
#'at the 0.5 neutral line. 
#'@usage PlotProbView(dataName = "", imgName, format="png", dpi=default.dpi, mdl.inx, show, showPred) 
#'@param dataName Input the name of the dataset (see Init.Data)
#'@param imgName Input a name for the plot
#'@param format Select the image format, "png", of "pdf". 
#'@param dpi Input the dpi. If the image format is "pdf", users need not define the dpi. For "png" images, 
#'the default dpi is 72. It is suggested that for high-resolution images, select a dpi of 300. 
#'@param mdl.inx Model index, 0 means to compare all models, -1 means to use the best model, input 1-6 to plot a ROC curve for one of the top six models
#'@param show 1 or 0, if 1, label samples classified to the wrong groups 
#'@param showPred Show predicted samples
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

PlotProbView <- function(dataName = "", imgName, format="png", dpi=default.dpi, mdl.inx, show, showPred) {

  #msg("[PlotProbView] DEBUG: Function called with dataName='", dataName, "' imgName='", imgName, "' mdl.inx=", mdl.inx)

  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  imgSet <- readSet(imgSet, "imgSet");

  #msg("[PlotProbView] DEBUG: analSet is.null? ", is.null(analSet))
  #msg("[PlotProbView] DEBUG: analSet$multiROC is.null? ", is.null(analSet$multiROC))

  anal.mode <- analSet$mode;

  # Sample names are columns (featuresxsamples orientation)
  smpl.nms <- colnames(dataSet$data.norm);
  prob.vec <- rep(0.5, length(smpl.nms));
  names(prob.vec) <- smpl.nms;

  #msg("[PlotProbView] DEBUG: smpl.nms length: ", length(smpl.nms))

  if(mdl.inx == -1){
    mdl.inx <- analSet$multiROC$best.inx;
    #msg("[PlotProbView] DEBUG: Using best model index: ", mdl.inx)
  }

  #msg("[PlotProbView] DEBUG: About to access analSet$multiROC$pred.cv[[", mdl.inx, "]]")
  #msg("[PlotProbView] DEBUG: length(analSet$multiROC$pred.cv) = ", length(analSet$multiROC$pred.cv))

  probs <- MergeDuplicates(unlist(analSet$multiROC$pred.cv[[mdl.inx]]));

  #msg("[PlotProbView] DEBUG: probs length: ", length(probs))

  prob.vec[names(probs)] <- probs;

  nms <- names(prob.vec);
  ord.inx <- order(nms);
  prob.vec <- prob.vec[ord.inx];
  cls <- dataSet$cls[ord.inx];
  # remember to update the nms itself!
  nms <- names(prob.vec);

  # get html confusion matrix
  pred.out <- as.factor(ifelse(prob.vec > 0.5, 1, 0));
  act.cls <- as.numeric(cls)-1;

  prob.res <- data.frame(Probability=prob.vec, Predicted=pred.out, Actual=act.cls);

  write.table(prob.res, file="roc_pred_prob.csv", sep=",", col.names = TRUE);

  conf.res <- table(pred.out, act.cls);
  analSet$conf.table <- xtable::xtable(conf.res, caption="Confusion Matrix (Cross-Validation)");
  analSet$conf.mat <- print(analSet$conf.table, type = "html", print.results=F, caption.placement="top", html.table.attributes="border=1 width=150" )


  stem <- imgName;
  imgName = paste(imgName, "dpi", dpi, ".", format, sep="");

  imgSet$roc.prob.plot <- imgName;
  imgSet$roc.prob.name <- mdl.inx

  # what the plot reads: each sample's predicted probability and class, the labels, and the hold-out predictions when shown
  pd <- list(prob = prob.vec, cls = cls, nms = nms, show = show, showPred = showPred,
             test.x = NULL, test.cls = NULL, test.nms = NULL);
  if(showPred){
    pd$test.x <- analSet$multiROC$test.res;
    pd$test.cls <- dataSet$test.cls;
    pd$test.nms <- colnames(dataSet$test.data);
  }
  .ov_plot_data(stem, pd, "DrawPaProbView", list(dpi = dpi, format = format));
  DrawPaProbView(pd, stem, dpi, format);
  saveSet(analSet, "analSet");
  saveSet(imgSet, "imgSet");
  return(imgName);
}

# Draws the predicted class probability plot from pd = list(prob = <named probability per sample>, cls = <class factor>,
# nms = <sample names>, show = , showPred = , test.x = <hold-out probabilities or NULL>, test.cls = , test.nms = )
DrawPaProbView <- function(pd, imgNm, dpi=150, format="png"){
  prob.vec <- pd$prob; cls <- pd$cls; nms <- pd$nms; show <- pd$show; showPred <- pd$showPred
  imgName = paste(imgNm, "dpi", dpi, ".", format, sep="");
  w <- 9;
  h <- 8;

  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");
  
  set.seed(123);
  y <- rnorm(length(prob.vec));
  max.y <- max(abs(y));
  ylim <- max.y*c(-1.05, 1.05);
  
  xlim <- c(0, 1.0);
  
  op <- par(mar=c(4,4,3,6));
  pchs <- ifelse(as.numeric(cls) == 1, 1, 19);
  
  colors <- ifelse(show==1, "darkgrey", "black");
  ROCR::plot(prob.vec, y, pch=pchs, col=colors, xlim=xlim, ylim= ylim, xlab = "Predicted Class Probabilities", ylab="Samples");
  abline(h = 0, lty = 2, col="grey");
  abline(v = 0.5, lty = 2, col="grey");
  
  par(xpd=T);
  legend("right",inset=c(-0.11,0), legend = unique(as.character(cls)), pch=unique(pchs));
  
  test.y <- test.x <- 0;
  if(showPred){
    test.y <- rnorm(length(pd$test.x));
    test.x <- pd$test.x;

    pchs <- ifelse(as.numeric(pd$test.cls) == 1, 1, 19);
    points(test.x, test.y, pch=pchs, cex=1.5, col="red");
  }

  if(show == 1){

    # add labels for sample classified wrong
    # the idea is to add labels to the left side for those with prob < 0.5
    # and add labels to the right side of the point for those with prob > 0.5
    # leave 0.5 out

    # first wrong pred as 1 (right side)
    act.ones <- as.numeric(cls)-1 == 1;
    pred.vec <- ifelse(prob.vec > 0.5, 1, 0);

    wrong.inx <- (pred.vec != as.numeric(cls)-1) & pred.vec == 1;
    if(sum(wrong.inx) > 0){
      text(prob.vec[wrong.inx], y[wrong.inx], nms[wrong.inx], pos=4);
    }

    # first wrong pred as 0 (left side)
    act.zeros <- as.numeric(cls)-1 == 0;
    pred.vec <- ifelse(prob.vec < 0.5, 0, 0.5);
    wrong.inx <- pred.vec != as.numeric(cls)-1 & pred.vec == 0;
    if(sum(wrong.inx) > 0){
      text(prob.vec[wrong.inx], y[wrong.inx], nms[wrong.inx], pos=2);
    }

    if(showPred){
      # Sample names are columns (featuresxsamples orientation)
      nms <- pd$test.nms;

      act.ones <- as.numeric(pd$test.cls)-1 == 1;
      act.zeros <- as.numeric(pd$test.cls)-1 == 0;

      # leave 0.5 there
      pred.vec <- ifelse(test.x > 0.5, 1, 0.5);
      wrong.inx <- (pred.vec != as.numeric(pd$test.cls)-1) & act.ones;
      if(sum(wrong.inx) > 0){
        text(test.x[wrong.inx], test.y[wrong.inx], nms[wrong.inx], pos=4, cex=0.9);
      }

      pred.vec <- ifelse(test.x < 0.5, 0, 0.5);
      wrong.inx <- pred.vec != as.numeric(pd$test.cls)-1 & act.zeros;
      if(sum(wrong.inx) > 0){
        text(test.x[wrong.inx], test.y[wrong.inx], nms[wrong.inx], pos=2, cex=0.9);
      }
    }
  }
  par(op)
  dev.off();
  invisible(imgName);
}

#'Plot a summary view of the classification result of tester prediction
#'@description Plot of predicted class probabilities. On the x-axis is the proability, 
#'and the y-axis is the index of each predicted sample based on the probility. 
#'The samples are turned into separations at the x-axis.
#'This plot can be created for multivariate ROC curve analysis using SVM, PLS, and RandomForest.
#'Please note that sometimes, not all samples will be tested, instead they will be plotted
#'at the 0.5 neutral line. 
#'@usage PlotProbViewTest(dataName = "", imgName, format="png", dpi=default.dpi, mdl.inx, show, showPred) 
#'@param dataName Input the name of the dataset (see Init.Data)
#'@param imgName Input a name for the plot
#'@param format Select the image format, "png", of "pdf". 
#'@param dpi Input the dpi. If the image format is "pdf", users need not define the dpi. For "png" images, 
#'the default dpi is 72. It is suggested that for high-resolution images, select a dpi of 300. 
#'@param mdl.inx Model index, 0 means to compare all models, -1 means to use the best model, input 1-6 to plot a ROC curve for one of the top six models
#'@param show 1 or 0, if 1, label samples classified to the wrong groups 
#'@param showPred Show predicted samples
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

PlotProbViewTest <- function(dataName = "", imgName, format="png", dpi=default.dpi, mdl.inx, show, showPred) {

  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  imgSet <- readSet(imgSet, "imgSet");

  anal.mode <- analSet$mode;

  # Sample names are columns (featuresxsamples orientation)
  smpl.nms <- colnames(dataSet$data.norm);
  prob.vec <- rep(0.5, length(smpl.nms));
  names(prob.vec) <- smpl.nms;

  probs <- MergeDuplicates(unlist(analSet$ROCtest$pred.cv));

  prob.vec[names(probs)] <- probs;

  nms <- names(prob.vec);
  ord.inx <- order(nms);
  prob.vec <- prob.vec[ord.inx];
  cls <- dataSet$cls[ord.inx];
  # remember to update the nms itself!
  nms <- names(prob.vec);

  # get html confusion matrix
  pred.out <- as.factor(ifelse(prob.vec > 0.5, 1, 0));
  act.cls <- as.numeric(cls)-1;

  prob.res <- data.frame(Probability=prob.vec, Predicted=pred.out, Actual=act.cls);

  write.table(prob.res, file="roc_pred_prob1.csv", sep=",", col.names = TRUE);

  conf.res <- table(pred.out, act.cls);
  analSet$conf.table <- xtable::xtable(conf.res, caption="Confusion Matrix (Cross-Validation)");
  analSet$conf.mat <- print(analSet$conf.table, type = "html", print.results=F, caption.placement="top", html.table.attributes="border=1 width=150" )

  if(anal.mode == "test"){
    if(!is.null(dataSet$test.data)){

      test.pred <- ifelse(analSet$ROCtest$test.res > 0.5, 1, 0);
      test.cls <- as.numeric(dataSet$test.cls)-1;

      test.df <- data.frame(Prob_HoldOut=analSet$ROCtest$test.res, Predicted_HoldOut=test.pred, Actual_HoldOut=test.cls);
      suppressMessages(write.table(test.df, file="roc_pred_prob1.csv", sep=",", append=TRUE, col.names = TRUE));

      test.res <- table(test.pred, test.cls);
      analSet$conf.mat.test <- print(xtable::xtable(test.res,
                                                            caption="Confusion Matrix (Hold-out)"),
                                             type = "html", print.results=F, xtable.width=120, caption.placement="top",
                                             html.table.attributes="border=1 width=150" );
    }
  }

  imgName = paste(imgName, "dpi", dpi, ".", format, sep="");
  w <- 9; h <- 8;

  imgSet$roc.testprob.plot <- imgName;
  imgSet$roc.testprob.name <- mdl.inx
  
  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");
  
  set.seed(123);
  y <- rnorm(length(prob.vec));
  max.y <- max(abs(y));
  ylim <- max.y*c(-1.05, 1.05);
  
  xlim <- c(0, 1.0);
  
  op <- par(mar=c(4,4,3,6));
  pchs <- ifelse(as.numeric(cls) == 1, 1, 19);
  
  colors <- ifelse(show==1, "darkgrey", "black");
  ROCR::plot(prob.vec, y, pch=pchs, col=colors, xlim=xlim, ylim= ylim, xlab = "Predicted Class Probabilities", ylab="Samples");
  abline(h = 0, lty = 2, col="grey");
  abline(v = 0.5, lty = 2, col="grey");
  
  par(xpd=T);
  legend("right",inset=c(-0.11,0), legend = unique(as.character(cls)), pch=unique(pchs));
  
  test.y <- test.x <- 0;
  if(showPred){
    test.y <- rnorm(length(analSet$ROCtest$test.res));
    test.x <- analSet$ROCtest$test.res;

    pchs <- ifelse(as.numeric(dataSet$test.cls) == 1, 1, 19);
    points(test.x, test.y, pch=pchs, cex=1.5, col="red");
  }

  if(show == 1){

    # add labels for sample classified wrong
    # the idea is to add labels to the left side for those with prob < 0.5
    # and add labels to the right side of the point for those with prob > 0.5
    # leave 0.5 out

    # first wrong pred as 1 (right side)
    act.ones <- as.numeric(cls)-1 == 1;
    pred.vec <- ifelse(prob.vec > 0.5, 1, 0);

    wrong.inx <- (pred.vec != as.numeric(cls)-1) & pred.vec == 1;
    if(sum(wrong.inx) > 0){
      text(prob.vec[wrong.inx], y[wrong.inx], nms[wrong.inx], pos=4);
    }

    # first wrong pred as 0 (left side)
    act.zeros <- as.numeric(cls)-1 == 0;
    pred.vec <- ifelse(prob.vec < 0.5, 0, 0.5);
    wrong.inx <- pred.vec != as.numeric(cls)-1 & pred.vec == 0;
    if(sum(wrong.inx) > 0){
      text(prob.vec[wrong.inx], y[wrong.inx], nms[wrong.inx], pos=2);
    }

    if(showPred){
      # Sample names are columns (featuresxsamples orientation)
      nms <- colnames(dataSet$test.data);

      act.ones <- as.numeric(dataSet$test.cls)-1 == 1;
      act.zeros <- as.numeric(dataSet$test.cls)-1 == 0;

      # leave 0.5 there
      pred.vec <- ifelse(test.x > 0.5, 1, 0.5);
      wrong.inx <- (pred.vec != as.numeric(dataSet$test.cls)-1) & act.ones;
      if(sum(wrong.inx) > 0){
        text(test.x[wrong.inx], test.y[wrong.inx], nms[wrong.inx], pos=4, cex=0.9);
      }

      pred.vec <- ifelse(test.x < 0.5, 0, 0.5);
      wrong.inx <- pred.vec != as.numeric(dataSet$test.cls)-1 & act.zeros;
      if(sum(wrong.inx) > 0){
        text(test.x[wrong.inx], test.y[wrong.inx], nms[wrong.inx], pos=2, cex=0.9);
      }
    }
  }
  par(op)
  dev.off();
  saveSet(analSet, "analSet");
  saveSet(imgSet, "imgSet");
  return(imgName);
}



#'Plot ROC
#'@description Pred and auroc are lists containing predictions
#'and labels from different cross-validations 
#'@usage PlotROC(dataName = "", imgName, format="png", dpi=default.dpi, mdl.inx, 
#'avg.method, show.conf, show.holdout, focus="fpr", cutoff = 1.0)
#'@param dataName Input the name of the dataset (see Init.Data)
#'@param imgName Input a name for the plot
#'@param format Select the image format, "png", of "pdf". 
#'@param dpi Input the dpi. If the image format is "pdf", 
#'users need not define the dpi. For "png" images, 
#'the default dpi is 72. It is suggested that for high-resolution images, select a dpi of 300.  
#'@param mdl.inx Model index, 0 means to compare all models, 
#'input 1-6 to plot a ROC curve for one of the top six models  
#'@param avg.method Input the method to compute the average ROC curve, 
#'either "threshold", "vertical" or "horizontal"
#'@param show.conf Logical, if 1, show confidence interval, if 0 do not show
#'@param show.holdout Logical, if 1, show the ROC curve for hold-out validation, if 0 do not show 
#'@param focus "fpr" 
#'@param cutoff Input the threshold to limit the calculation of the 
#'ROC curve, the number must be between 0 and 1.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
PlotROC <- function(dataName = "", imgName, format="png", dpi=default.dpi, mdl.inx, avg.method, show.conf, show.holdout, focus="fpr", cutoff = 1.0){

  #msg("[PlotROC] DEBUG: Function called with dataName='", dataName, "' imgName='", imgName, "' mdl.inx=", mdl.inx)

  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  imgSet <- readSet(imgSet, "imgSet");

  #msg("[PlotROC] DEBUG: analSet is.null? ", is.null(analSet))
  #msg("[PlotROC] DEBUG: analSet$multiROC is.null? ", is.null(analSet$multiROC))

  anal.mode <- analSet$mode;

  stem <- imgName;
  imgName = paste(imgName, "dpi", dpi, ".", format, sep="");

  imgSet$roc.multi.plot <- imgName;
  imgSet$roc.multi.model <- mdl.inx;

  # what the plot reads: the (averaged) ROC curve of each model and the legend, or the one model's curve with its text and band
  pd <- list(mode = "none");

  if(mdl.inx == 0){ # compare all models
    #msg("[PlotROC] DEBUG: Comparing all models")
    preds <- analSet$multiROC$pred.list;
    auroc <- analSet$multiROC$auc.vec;

    #msg("[PlotROC] DEBUG: length(preds) = ", length(preds))
    #msg("[PlotROC] DEBUG: preds[[1]] class = ", class(preds[[1]]))
    #msg("[PlotROC] DEBUG: avg.method = ", avg.method)

    #msg("[PlotROC] DEBUG: Creating performance object for first model")
    perf <- ROCR::performance(preds[[1]], "tpr", "fpr");
    #msg("[PlotROC] DEBUG: Performance object created, class = ", class(perf))

    #msg("[PlotROC] DEBUG: Computing average curve")
    perf.avg <- ComputeAverageCurve(perf, avg.method);
    #msg("[PlotROC] DEBUG: Average curve computed")

    curves <- list(list(x = perf.avg@x.values[[1]], y = perf.avg@y.values[[1]]));

    #msg("[PlotROC] DEBUG: Adding lines for ", length(preds), " models")
    for(i in 2:length(preds)){
      perf <- ROCR::performance(preds[[i]], "tpr", "fpr");
      avg <- ComputeAverageCurve(perf, avg.method);
      curves[[i]] <- list(x = avg@x.values[[1]], y = avg@y.values[[1]]);
    }

    # now add and format legends to the bottom right corner
    feats <- c("Var.", names(preds));
    feats <- substr(feats, 1, 8);
    feats <- sprintf("%-5s", feats);

    vals <- c("AUC", round(auroc, 3));
    vals <- sprintf("%-8s", vals);

    # Format CIs properly - GetCIs returns a 2xn matrix (lower, upper)
    ci.mat <- analSet$multiROC$auc.ci;
    if (is.matrix(ci.mat)) {
      # Format as "lower-upper" for each model
      ci.strings <- apply(ci.mat, 2, function(x) {
        sprintf("%.3f-%.3f", x[1], x[2])
      });
      cis <- c("95% CI", ci.strings);
    } else {
      # Fallback if not a matrix
      cis <- c("95% CI", rep("N/A", length(preds)));
    }

    legends <- paste(feats, vals, cis, sep=" ");
    pd <- list(mode = "all", curves = curves, legends = legends);

  }else if(mdl.inx > 0){

    preds <- ROCR::prediction(analSet$multiROC$pred.cv[[mdl.inx]], analSet$multiROC$true.cv,
                              label.ordering = GetLabelOrdering(analSet$multiROC$true.cv));
    auroc <- round(analSet$multiROC$auc.vec[mdl.inx],3);
    auc.ci <- AucCiText(analSet$multiROC$auc.ci, mdl.inx);
    perf <- ROCR::performance(preds, "tpr", "fpr");
    perf.avg <- ComputeAverageCurve(perf, avg.method);
    y.all <- perf.avg@y.values[[1]];
    x.all <- perf.avg@x.values[[1]];
    lgd <- paste("Area under the curve (AUC) =", auroc, "\n",
                 "95% CI:", auc.ci);

    conf <- NULL;
    if(show.conf){
      res <- ComputeHighLow(perf);
      conf <- list(low = res$con.low, high = res$con.high);
    }
    pd <- list(mode = "one", x = x.all, y = y.all, legend = lgd, conf = conf);

  }

  .ov_plot_data(stem, pd, "DrawPaRoc", list(dpi = dpi, format = format));
  DrawPaRoc(pd, stem, dpi, format);

  #msg("[PlotROC] DEBUG: Closing graphics device and saving")
  # analSet is only read on this path; re-saving the unchanged object just
  # rewrote analSet.qs (readSet already left it in the in-memory cache).
  if (!file.exists("analSet.qs")) saveSet(analSet, "analSet");
  saveSet(imgSet, "imgSet");
  #msg("[PlotROC] DEBUG: PlotROC completed successfully")
  return(imgName);
}

# Draws the cross-validated ROC plot from pd = list(mode = "all", curves = <list of list(x, y), one per model>, legends = <one
# line per model and a header>) or list(mode = "one", x = , y = , legend = <text>, conf = <list(low, high) or NULL>)
DrawPaRoc <- function(pd, imgNm, dpi=150, format="png"){
  imgName = paste(imgNm, "dpi", dpi, ".", format, sep="");
  w <- 8; h <- 8;

  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");

  op <- par(mar=c(5,4,3,3));

  if(identical(pd$mode, "all")){ # compare all models
    curves <- pd$curves;
    cols <- (1:length(curves))+1;
    ROCR::plot(curves[[1]]$x, curves[[1]]$y, type="n", axes=F,
               xlim=c(0,1), ylim=c(0,1),
               xlab="1-Specificity (False positive rate)",
               ylab="Sensitivity (True positive rate)"
    );

    box()
    axis(side=2)
    lab.at <- seq(0, 1, 0.2);
    grid.at <- seq(0, 1, 0.1);
    lab.labels <- lab.at
    axis(side=1, at=lab.at, labels=as.graphicsAnnot(sprintf( "%.1f", lab.labels)));
    abline(v=grid.at, lty=3, col="lightgrey");
    abline(h=grid.at, lty=3, col="lightgrey");
    lines(curves[[1]]$x, curves[[1]]$y, col=cols[1]);

    for(i in 2:length(curves)){
      lines(curves[[i]]$x, curves[[i]]$y, col=cols[i]);
    }

    pch <- c(NA, rep(15, length(curves)));
    cols <- c(NA, cols);

    legend("bottomright", legend = pd$legends, pch=15, col=cols);

  }else if(identical(pd$mode, "one")){
    x.all <- pd$x;
    y.all <- pd$y;

    ROCR::plot(x.all, y.all, type="n", axes=F,
               xlim=c(0,1), ylim=c(0,1),
               xlab="1-Specificity (False positive rate)",
               ylab="Sensitivity (True positive rate)"
    );

    box()
    axis(side=2)
    lab.at <- seq(0, 1, 0.2);
    grid.at <- seq(0, 1, 0.1);
    lab.labels <- lab.at
    axis(side=1, at=lab.at, labels=as.graphicsAnnot(sprintf( "%.1f", lab.labels)));
    abline(v=grid.at, lty=3, col="lightgrey");
    abline(h=grid.at, lty=3, col="lightgrey");
    lines(x.all, y.all, type="l", lwd=2, col="blue");

    if(!is.null(pd$conf)){
      suppressWarnings(polygon(c(x.all, rev(x.all)), c(pd$conf$low, rev(pd$conf$high)), col="#0000ff22"))
    }

    legend("center", legend = pd$legend, bty="n");

  }

  dev.off();
  invisible(imgName);
}

#'Plot ROC for the ROC Curve Based Model Creation and Evaluation module
#'@description Plot the ROC curve of the biomarker model created using a user-selected subset of features.
#'Pred and auroc are lists containing predictions and labels from different cross-validations. 
#'@usage PlotROCTest(dataName = "", imgName, format="png", 
#'dpi=default.dpi, mdl.inx, avg.method, show.conf, show.holdout, focus="fpr", cutoff = 1.0)
#'@param dataName Input the name of the dataset (see Init.Data)
#'@param imgName Input a name for the plot
#'@param format Select the image format, "png", of "pdf". 
#'@param dpi Input the dpi. If the image format is "pdf", 
#'users need not define the dpi. For "png" images, 
#'the default dpi is 72. It is suggested that for high-resolution images, select a dpi of 300.  
#'@param mdl.inx Model index, 0 means to compare all models, 
#'input 1-6 to plot a ROC curve for one of the top six models  
#'@param avg.method Input the method to compute the average ROC curve, 
#'either "threshold", "vertical" or "horizontal"
#'@param show.conf Logical, if 1, show confidence interval, if 0 do not show
#'@param show.holdout Logical, if 1, show the ROC curve for hold-out validation, if 0 do not show 
#'@param focus "fpr" 
#'@param cutoff Input the threshold to limit the calculation of the ROC curve, the number must be between 0 and 1.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export 

PlotROCTest<-function(dataName = "", imgName, format="png", dpi=default.dpi, mdl.inx, avg.method, show.conf, show.holdout, focus="fpr", cutoff = 1.0){

  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  imgSet <- readSet(imgSet, "imgSet");

  anal.mode <- analSet$mode;

  imgName = paste(imgName, "dpi", dpi, ".", format, sep="");
  w <- 8; h <- 8;
  imgSet$roc.testcurve.plot <- imgName;
  imgSet$roc.testcurve.name <- mdl.inx
  imgSet$roc.testcurve.method <- avg.method

  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");

  op <- par(mar=c(5,4,3,3));

  if(anal.mode=="explore" && mdl.inx == 0){ # compare all models
    preds <- analSet$ROCtest$pred.list;
    auroc <- analSet$ROCtest$auc.vec;
    perf <- ROCR::performance(preds[[1]], "tpr", "fpr");
    perf.avg <- ComputeAverageCurve(perf, avg.method);
    
    cols <- (1:length(preds))+1;
    ROCR::plot(perf.avg@x.values[[1]], perf.avg@y.values[[1]], type="n", axes=F,
               xlim=c(0,1), ylim=c(0,1),
               xlab="1-Specificity (False positive rate)",
               ylab="Sensitivity (True positive rate)"
    );
    
    box()
    axis(side=2)
    lab.at <- seq(0, 1, 0.2);
    grid.at <- seq(0, 1, 0.1);
    lab.labels <- lab.at
    axis(side=1, at=lab.at, labels=as.graphicsAnnot(sprintf( "%.1f", lab.labels)));
    abline(v=grid.at, lty=3, col="lightgrey");
    abline(h=grid.at, lty=3, col="lightgrey");
    lines(perf.avg@x.values[[1]], perf.avg@y.values[[1]], col=cols[1]);
    for(i in 2:length(preds)){
      perf <- ROCR::performance(preds[[i]], "tpr", "fpr");
      avg <- ComputeAverageCurve(perf, avg.method);
      lines(avg@x.values[[1]], avg@y.values[[1]], col=cols[i]);
    }
    
    best.inx <- which.max(auroc);
    
    # now add and format legends to the bottom right corner
    feats <- c("Var.", names(preds));
    feats <- substr(feats, 1, 8);
    feats <- sprintf("%-5s", feats);
    
    vals <- c("AUC", round(auroc, 3));
    
    vals <- sprintf("%-8s", vals);
    
    cis <- vapply(seq_along(preds), function(i) AucCiText(analSet$multiROC$auc.ci, i), character(1));
    cis <- c("CI", cis);
    legends <- paste(feats, vals, cis, sep="");

    pch <- c(NA, rep(15, length(preds)));
    cols <- c(NA, cols);

    legend("bottomright", legend = legends, pch=15, col=cols);

  }else if(mdl.inx > 0 && anal.mode=="explore"){

    preds <- ROCR::prediction(analSet$ROCtest$pred.cv[[mdl.inx]], analSet$ROCtest$true.cv,
                              label.ordering = GetLabelOrdering(analSet$ROCtest$true.cv));
    auroc <- round(analSet$ROCtest$auc.vec[mdl.inx],3);
    auc.ci <- AucCiText(analSet$ROCtest$auc.ci, mdl.inx);
    perf <- ROCR::performance(preds, "tpr", "fpr");
    perf.avg <- ComputeAverageCurve(perf, avg.method);
    y.all <- perf.avg@y.values[[1]];
    x.all <- perf.avg@x.values[[1]];
    lgd <- paste("Area under the curve (AUC) =", auroc, "\n",
                 "95% CI:", auc.ci);
    
    ROCR::plot(x.all, y.all, type="n", axes=F,
               xlim=c(0,1), ylim=c(0,1),
               xlab="1-Specificity (False positive rate)",
               ylab="Sensitivity (True positive rate)"
    );
    
    box()
    axis(side=2)
    lab.at <- seq(0, 1, 0.2);
    grid.at <- seq(0, 1, 0.1);
    lab.labels <- lab.at
    axis(side=1, at=lab.at, labels=as.graphicsAnnot(sprintf( "%.1f", lab.labels)));
    abline(v=grid.at, lty=3, col="lightgrey");
    abline(h=grid.at, lty=3, col="lightgrey");
    lines(x.all, y.all, type="l", lwd=2, col="blue");
    
    if(show.conf){
      res <- ComputeHighLow(perf);
      suppressWarnings(polygon(c(x.all, rev(x.all)), c(res$con.low, rev(res$con.high)), col="#0000ff22"))
    }
    
    legend("center", legend = lgd, bty="n");
    
  }else{ # plot ROC of specific model and save the table for details

    preds <- ROCR::prediction(analSet$ROCtest$pred.cv, analSet$ROCtest$true.cv,
                              label.ordering = GetLabelOrdering(analSet$ROCtest$true.cv));
    auroc <- round(analSet$ROCtest$auc.vec[1],3)
    auc.ci <- AucCiText(analSet$ROCtest$auc.ci, 1);

    perf <- ROCR::performance(preds, "tpr", "fpr");
    perf.avg <- ComputeAverageCurve(perf, avg.method);
    y.all <- perf.avg@y.values[[1]];
    x.all <- perf.avg@x.values[[1]];
    # to draw a roc curve line from (0,0)
    y.all <- c(0.0, y.all);
    x.all <- c(0.0, x.all);

    lgd <- paste("Area under the curve (AUC) =", auroc, "\n",
                 "95% CI:", auc.ci);

    ROCR::plot(x.all, y.all, type="n", axes=F,
               xlim=c(0,1), ylim=c(0,1),
               xlab="1-Specificity (False positive rate)",
               ylab="Sensitivity (True positive rate)"
    );

    box()
    axis(side=2)
    lab.at <- seq(0, 1, 0.2);
    grid.at <- seq(0, 1, 0.1);
    lab.labels <- lab.at
    axis(side=1, at=lab.at, labels=as.graphicsAnnot(sprintf( "%.1f", lab.labels)));
    abline(v=grid.at, lty=3, col="lightgrey");
    abline(h=grid.at, lty=3, col="lightgrey");
    lines(x.all, y.all, type="l", lwd=2, col="blue");

    if(show.conf){
      res <- ComputeHighLow(perf);
      # to draw a roc curve line from (0,0)
      # suppressWarnings(polygon(c(x.all, rev(x.all)), c(res$con.low, rev(res$con.high)), col="#0000ff22"))
      suppressWarnings(polygon(c(x.all, rev(x.all)), c(c(0,res$con.low), c(rev(res$con.high),0)), col="#0000ff22"))
    }
    if(show.holdout){

      roc.obj <- pROC::roc(dataSet$test.cls, analSet$ROCtest$test.res, percent = F);
      test.x <- 1-roc.obj$spec;
      test.y <- roc.obj$sens;

      lbls <- c("Type", "CV","Holdout");
      lbls <- sprintf("%-10s",lbls);

      test.auc <- round(roc.obj$auc[[1]],3);
      aucs <- c("AUC", auroc, test.auc);

      lgd <- paste(lbls, aucs, sep="");
      lines(test.x, test.y, type="l", lwd=2, col="magenta");
      legend("bottomright", legend = lgd, pch=c(NA, 15, 15), col=c(NA, "blue", "magenta"));
    }else{
      legend("center", legend = lgd,  bty="n");
    }
  }
  dev.off();
  # analSet is only read on this path; re-saving the unchanged object just
  # rewrote analSet.qs (readSet already left it in the in-memory cache).
  if (!file.exists("analSet.qs")) saveSet(analSet, "analSet");
  saveSet(imgSet, "imgSet");
  return(imgName);
}

#'Plot classification performance using different features for Multi-Biomarker
#'@description Plot of the accuracy of classification with an increasing number of features.
#'@usage PlotAccuracy(dataName = "", imgName, format="png", dpi=default.dpi)
#'@param dataName Input the name of the dataset (see Init.Data)
#'@param imgName Input a name for the plot
#'@param format Select the image format, "png", of "pdf". 
#'@param dpi Input the dpi. If the image format is "pdf", users need not define the dpi. For "png" images, 
#'the default dpi is 72. It is suggested that for high-resolution images, select a dpi of 300.  
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

PlotAccuracy<-function(dataName = "", imgName, format="png", dpi=default.dpi){

  #msg("[PlotAccuracy] DEBUG: Function called with dataName='", dataName, "' imgName='", imgName, "'")

  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  imgSet <- readSet(imgSet, "imgSet");

  #msg("[PlotAccuracy] DEBUG: analSet is.null? ", is.null(analSet))
  #msg("[PlotAccuracy] DEBUG: analSet$multiROC is.null? ", is.null(analSet$multiROC))

  anal.mode <- analSet$mode;

  stem <- imgName;
  imgName = paste(imgName, "dpi", dpi, ".", format, sep="");

  if(is.null(analSet$multiROC$accu.mat)){
    #msg("[PlotAccuracy] DEBUG: Using ROCtest accu.mat")
    accu.mat <- analSet$ROCtest$accu.mat;
  }else{
    #msg("[PlotAccuracy] DEBUG: Using multiROC accu.mat")
    accu.mat <- analSet$multiROC$accu.mat;
  }

  # what the plot reads: the accuracy of every cross-validation run at each number of features
  pd <- list(accu = accu.mat);
  .ov_plot_data(stem, pd, "DrawPaAccuracy", list(dpi = dpi, format = format));
  DrawPaAccuracy(pd, stem, dpi, format);

  imgSet$roc.pred <- imgName;

  saveSet(imgSet, "imgSet");
  return(imgName);
}

# Draws the predictive accuracy plot from pd = list(accu = <runs x feature-count accuracy matrix>)
DrawPaAccuracy <- function(pd, imgNm, dpi=150, format="png"){
  imgName = paste(imgNm, "dpi", dpi, ".", format, sep="");
  w <- 9; h <- 7;

  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");

  accu.mat <- pd$accu;

  # OPTIMIZED: Use colMeans instead of apply for 60-100x speedup
  mn.accu <- colMeans(accu.mat);
  ylabl <- 'Predictive Accuracy';
  ylim <- c(0,1);
  title <- 'Predictive accuracies with different features';
  txt.lbls <- paste(100*round(mn.accu,3),'%');

  matplot(t(accu.mat),type='l', lty=2, col="grey", xlab='Number of features',ylab=ylabl, ylim=ylim,
          axes=F,main=title);

  lines(1:ncol(accu.mat), mn.accu, lwd=2);
  points(mn.accu, pch=19, col=ifelse(1:length(mn.accu)==which.max(mn.accu),"red","blue"));
  text(mn.accu,labels=txt.lbls, adj=c(-0.3, -0.5), srt=45, xpd=T)
  axis(2);

  lbls <- colnames(accu.mat);
  axis(1, 1:length(mn.accu), labels=lbls);

  dev.off();
  invisible(imgName);
}

#'Plot classification performance using different features for Biomarker Tester
#'@description Plot of the accuracy of classification with an increasing number of features.
#'@usage PlotTestAccuracy(dataName = "", imgName, format="png", dpi=default.dpi)
#'@param dataName Input the name of the dataset (see Init.Data)
#'@param imgName Input a name for the plot
#'@param format Select the image format, "png", of "pdf". 
#'@param dpi Input the dpi. If the image format is "pdf", users need not define the dpi. For "png" images, 
#'the default dpi is 72. It is suggested that for high-resolution images, select a dpi of 300.  
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

PlotTestAccuracy<-function(dataName = "", imgName, format="png", dpi=default.dpi){

  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  imgSet <- readSet(imgSet, "imgSet");

  anal.mode <- analSet$mode;

  imgName = paste(imgName, "dpi", dpi, ".", format, sep="");
  w <- 8; h <- 4;

  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");

  y.vec <- analSet$ROCtest$accu.mat[1,];
  ylim.ext <- GetExtendRange (y.vec, 12); # first increase ylim by 1/12
  #boxplot(y.vec, col="#0000ff22", ylim=ylim.ext, outline=FALSE, boxwex=c(0.5, 0.5), ylab="Predictive Accuracy");
  #stripchart(t(analSet$ROCtest$accu.mat), method = "jitter", vertical=T, add = T, pch=19);
  boxplot(y.vec, col="#0000ff22", ylim=ylim.ext, outline=FALSE, boxwex=c(0.7, 0.7), xlab="Predictive Accuracy", horizontal = TRUE);
  stripchart(y.vec, method = "jitter", add = T, pch=19);
  accu.info <- paste ("The average accuracy based on 100 cross validations is", round(mean(y.vec), 3));

  imgSet$roc.testpred <- imgName;

  if(!is.null(dataSet$test.cls)){
    test.pred <- ifelse(analSet$ROCtest$test.res > 0.5, 1, 0);
    test.cls <- as.numeric(dataSet$test.cls)-1;

    hit <- sum(test.pred == test.cls);
    percent <- round(hit/length(test.cls), 3);
    accu.info <- paste(accu.info, ". The accuracy for hold out data prediction is ",  percent,
                       "(", hit, "/",  length(test.cls), ").", sep="");
  }

  analSet$ROCtest$accu.info <- accu.info;

  dev.off();
  saveSet(analSet, "analSet");
  saveSet(imgSet, "imgSet");
  return(imgName);
}

#'Plot selected compounds by their percentage frequency
#'@description Plot the important variables of single biomarker model ranked by order of importance
#'@usage PlotImpBiomarkers(dataName = "", imgName, format="png", dpi=default.dpi, 
#'mdl.inx, measure = "freq", feat.num = 15)
#'@param dataName Input the name of the dataset (see Init.Data)
#'@param imgName Input a name for the plot
#'@param format elect the image format, "png", of "pdf". 
#'@param dpi Input the dpi. If the image format is "pdf", users need not define the dpi. For "png" images, 
#'the default dpi is 72. It is suggested that for high-resolution images, select a dpi of 300.  
#'@param mdl.inx Model index, -1 selects the model with the best AUC, input 1-6 to 
#'view the important features of one of the top six models
#'@param measure Choose to rank features by the frequency of being selected "freq", or the 
#'mean importance measure "mean"
#'@param feat.num Input the number of features to include in the plot, by default it is 15.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

PlotImpBiomarkers <- function(dataName = "", imgName, format="png", dpi=default.dpi,
                              mdl.inx, measure = "freq", feat.num = 15) {

  #msg("[PlotImpBiomarkers] DEBUG: Function called with dataName='", dataName, "' imgName='", imgName, "' mdl.inx=", mdl.inx)

  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  imgSet <- readSet(imgSet, "imgSet");

  #msg("[PlotImpBiomarkers] DEBUG: analSet is.null? ", is.null(analSet))
  #msg("[PlotImpBiomarkers] DEBUG: analSet$multiROC is.null? ", is.null(analSet$multiROC))

  anal.mode <- analSet$mode;
  stem <- imgName;
  imgName = paste(imgName, "dpi", dpi, ".", format, sep="");
  imgSet$roc.imp.plot <- imgName;
  imgSet$roc.imp.name <- mdl.inx

  if(is.null(dataSet$norm_explore)){
    data <- dataSet$data.norm;
    dataSet$norm_explore <- dataSet$data.norm;
  } else {
    data <- dataSet$norm_explore
  }

  #msg("[PlotImpBiomarkers] DEBUG: data dimensions: ", nrow(data), " x ", ncol(data))

  cls <- dataSet$cls;

  # if(anal.mode == "explore"){
  if(mdl.inx == -1){
    mdl.inx <- analSet$multiROC$best.inx;
    #msg("[PlotImpBiomarkers] DEBUG: Using best model index: ", mdl.inx)
  }

  #msg("[PlotImpBiomarkers] DEBUG: About to call GetImpFeatureMat")
  #msg("[PlotImpBiomarkers] DEBUG: length(analSet$multiROC$imp.cv) = ", length(analSet$multiROC$imp.cv))
  #msg("[PlotImpBiomarkers] DEBUG: analSet$multiROC$test.feats[mdl.inx] = ", analSet$multiROC$test.feats[mdl.inx])

  imp.mat <- GetImpFeatureMat(dataSet, analSet$multiROC$imp.cv, analSet$multiROC$test.feats[mdl.inx]);

  #msg("[PlotImpBiomarkers] DEBUG: imp.mat dimensions: ", nrow(imp.mat), " x ", ncol(imp.mat))
  # }else{
  #   imp.mat <- GetImpFeatureMat(dataSet, analSet$multiROC$imp.cv, null);
  # }

  imp.nms <- rownames(imp.mat);
  # Features are in rows (featuresxsamples orientation)
  hit.nms <- imp.nms[imp.nms %in% rownames(data)];
  data <- data[hit.nms, ];
  
  # note, tapply can only be applied to a vector, we need
  # to combine with apply in order to used on a data frame
  # Featuresxsamples orientation: apply over rows (margin=1)
  mds <- apply(data, 1,
               function(x){
                 tapply(x, cls, median);
               });

  lowhigh <- apply(mds, 2,
                   function(x){
                     ifelse(rank(x)==1, "Low", "High")
                   });
  lowhigh <- t(lowhigh);

  temp.dat <- data.frame(imp.mat, lowhigh);
  colnames(temp.dat) <- c(colnames(imp.mat), levels(cls));
  imp.fileNm <- "imp_features_cv.csv";
  fast.write.csv(temp.dat, file=imp.fileNm);
  temp.dat <- NULL;

  # record the imp.mat for table show
  analSet$imp.mat <- imp.mat;
  analSet$lowhigh <- lowhigh;
  analSet$roc.sig.nm <- imp.fileNm;
  
  if(measure=="freq"){
    # Selected Frequency is the share of CV runs in which a feature fell inside the
    # chosen model's feature subset. When that subset IS the full feature set --
    # which happens whenever the best-AUC model uses every feature -- each feature
    # is inside it in every run by construction, and the plot degenerates to a
    # column of 1.0 that tells the reader nothing. Fall back to the model's own
    # average importance, which always discriminates, and relabel the axis so the
    # figure is not silently showing a different quantity.
    freq.vec <- imp.mat[,1];
    if(length(freq.vec) > 1 && all(abs(freq.vec - 1) < 1e-8)){
      imp.vec <- sort(imp.mat[,2], decreasing=T);
      xlbl <- "Average Importance";
      print("All features selected in every run (model uses the full feature set); showing average importance instead of selected frequency.");
    }else{
      imp.vec <- sort(freq.vec, decreasing=T);
      xlbl <- "Selected Frequency (%)";
    }
  }else{ # default sort by freq, need to reorder
    imp.vec <- sort(imp.mat[,2], decreasing=T);
    xlbl <- "Average Importance";
  }
  var.len <- length(imp.vec);
  
  if(feat.num <= 0){
    feat.num = 15;
  }else if(feat.num > var.len){
    feat.num <- var.len;
  }
  
  imp.vec<-rev(imp.vec[1:feat.num]);

  nms.orig <- names(imp.vec);

  # Convert IDs to gene symbols for better readability
  vip.nms <- nms.orig;  # Default to original names

  # Try to load symbol mapping if available
  paramSet <- readSet(paramSet, "paramSet");
  if (file.exists("symbol.map.qs")) {
    tryCatch({
      gene.map <- readDataQs("symbol.map.qs", paramSet$anal.type, dataSet$name);
      if (!is.null(gene.map) && nrow(gene.map) > 0) {
        # Map IDs to symbols
        symbols <- doIdMappingGeneric(nms.orig, gene.map, "gene_id", "symbol", "vec");
        # Use symbols where available, keep original ID where not
        valid.symbols <- !is.na(symbols) & symbols != "";
        vip.nms[valid.symbols] <- symbols[valid.symbols];
        #msg("[PlotImpBiomarkers] DEBUG: Converted ", sum(valid.symbols), "/", length(nms.orig), " IDs to gene symbols");
      }
    }, error = function(e) {
      #msg("[PlotImpBiomarkers] DEBUG: Could not load symbol mapping: ", e$message);
    })
  } else {
    #msg("[PlotImpBiomarkers] DEBUG: symbol.map.qs not found, using original IDs");
  }

  # Truncate long names
  vip.nms <- substr(vip.nms, 1, 20);

  # what the plot reads: the importance of each plotted feature, its display name, the axis label, the Low/High pattern per
  # class and the class labels
  names(imp.vec) <- nms.orig;
  pd <- list(imp = imp.vec, labels = vip.nms, xlab = xlbl, lowhigh = lowhigh[nms.orig, ,drop=FALSE], cls.lbl = levels(cls));
  .ov_plot_data(stem, pd, "DrawPaImpBiomarkers", list(dpi = dpi, format = format));
  DrawPaImpBiomarkers(pd, stem, dpi, format);

  # Save norm_explore update if it was created
  if(!is.null(dataSet$norm_explore)){
    RegisterData(dataSet);
  }
  saveSet(analSet, "analSet");
  saveSet(imgSet, "imgSet");
  return(imgName);

}

# Draws the important-biomarker dot chart from pd = list(imp = <named importance, plotted bottom to top>, labels = <display name per
# feature>, xlab = , lowhigh = <features x classes matrix of "Low"/"High">, cls.lbl = <class labels>)
DrawPaImpBiomarkers <- function(pd, imgNm, dpi=150, format="png"){
  imgName = paste(imgNm, "dpi", dpi, ".", format, sep="");
  w <- 8; h <- 8;
  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");

  imp.vec <- pd$imp; vip.nms <- pd$labels; xlbl <- pd$xlab; lowhigh <- pd$lowhigh
  nms.orig <- names(imp.vec)
  feat.num <- length(imp.vec)
  op <- par(mar=c(6,10,3,7));

  names(imp.vec) <- NULL;

  xlim.ext <- GetExtendRange(imp.vec, 12);
  dotchart(imp.vec, bg="blue", xlab= xlbl, xlim=xlim.ext);
  
  mtext(side=2, at=1:feat.num, vip.nms, las=2, line=1)
  names(imp.vec) <- nms.orig;
  
  axis.lims <- par("usr"); # x1, x2, y1 ,y2
  
  # get character width
  shift <- 2*par("cxy")[1];
  lgd.x <- axis.lims[2] + shift;
  
  x <- rep(lgd.x, feat.num);
  y <- 1:feat.num;
  
  par(xpd=T);
  
  nc <- ncol(lowhigh);
  col <- colorRampPalette(RColorBrewer::brewer.pal(10, "RdYlBu"))(nc);
  
  # calculate background
  bg <- matrix("", nrow(lowhigh), nc);
  for (m in 1:nrow(lowhigh)){
    bg[m,] <- ifelse(lowhigh[m,]=="High", col[1], col[2]);
  } 
  
  cls.lbl <- pd$cls.lbl;
  
  for (n in 1:ncol(lowhigh)){
    points(x,y, bty="n", pch=22, bg=bg[,n], cex=3);
    # now add label
    text(x[1], axis.lims[4], cls.lbl[n], srt=45, adj=c(0.2,0.5));
    # shift x, note, this is good for current size
    x <- x + shift/1.25;
  }
  
  # now add color key, padding with more intermediate colors for contiuous band
  col <- colorRampPalette(RColorBrewer::brewer.pal(10, "RdYlBu"))(20)
  nc <- length(col);
  x <- rep(x[1] + shift, nc);
  
  shifty <- (axis.lims[4]-axis.lims[3])/3;
  starty <- axis.lims[3] + shifty;
  endy <- axis.lims[3] + 2*shifty;
  y <- seq(from = starty, to = endy, length = nc);
  
  points(x,y, bty="n", pch=15, col=rev(col), cex=2);
  
  text(x[1], endy+shifty/8, "High");
  text(x[1], starty-shifty/8, "Low");
  par(op);
  dev.off();
  invisible(imgName);
}


#'Plot results of permutation tests
#'@description Plot results of permutation tests
#'@usage Plot.Permutation(dataName = "", imgName, format="png", dpi=default.dpi)
#'@param dataName Input the name of the dataset (see Init.Data)
#'@param imgName Input a name for the plot
#'@param format elect the image format, "png", of "pdf". 
#'@param dpi Input the dpi. If the image format is "pdf", users need not define the dpi. For "png" images, 
#'the default dpi is 72. It is suggested that for high-resolution images, select a dpi of 300.  
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
Plot.Permutation<-function(dataName = "", imgName, format="png", dpi=default.dpi){

  dataSet <- readDataset(dataName);
  analSet <- readSet(analSet, "analSet");
  imgSet <- readSet(imgSet, "imgSet");

  imgName = paste(imgName, "dpi", dpi, ".", format, sep="");
  w <- 8; h <- 8;
  imgSet$roc.perm.plot <- imgName;

  if(analSet$ROCtest$perm.res$perf.measure == "auroc"){
    imgSet$roc.perm.method <- "auroc"
  }else{
    imgSet$roc.perm.method <- "predictive accuracy"
  }

  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");

  if(analSet$ROCtest$perm.res$perf.measure == "auroc"){
    ROCR::plot(analSet$ROCtest$perm.res$perf.obj, col="grey", lwd=1, lty=2,
               xlab="1-Specificity (False Positive rate)",
               ylab="Sensitivity (True Positive rate)");

    # now add the original ROC

    preds <- ROCR::prediction(analSet$ROCtest$pred.cv, analSet$ROCtest$true.cv,
                              label.ordering = GetLabelOrdering(analSet$ROCtest$true.cv));
    auroc <- round(analSet$ROCtest$auc.vec[1],3)
    perf <- ROCR::performance(preds, "tpr", "fpr");
    # need to replace Inf with 1
    alpha.vals <- perf@alpha.values;
    perf@alpha.values <- lapply(alpha.vals, function(x){
      x[x==Inf] <- 1;
      x[x==-Inf] <- 0;
      x
    });


    ROCR::plot(perf,lwd=2,avg="threshold", col="blue", add=T);

    # calculate p value
    perm.vec <- analSet$ROCtest$perm.res$auc.vec;
    better.hits <- sum(perm.vec[-1]>=perm.vec[1]);
    num <- length(perm.vec);
    if(better.hits == 0) {
      p <- paste("p <", 1/num);
    }else{
      p <- better.hits/num;
      p <- paste("p =", signif(p, digits=5));
    }
    legend("center", legend = paste('Empirical p-value: ', p), bty="n", cex=1.5);
  }else{ # accuracies
    perms <- PreparePermResult(analSet$ROCtest$perm.res$acc.vec);
    perm.vec <- perms$permut;
    perm.p <- perms$permut.p;

    op<-par(mar=c(5,5,2,4));

    xlim.ext <- GetExtendRange (perm.vec, 10);
    hst <- hist(perm.vec[-1], breaks = "FD", freq=T, ylab="Frequency", xlim=xlim.ext, xaxt="n", xlab= 'Permutation test statistics', col="lightblue", main="");
    axis(1);

    # add the indicator using original label
    h <- max(hst$counts)
    arrows(perm.vec[1], h/5, perm.vec[1], 0, col="red", lwd=2);
    text(perm.vec[1], h/3.5, paste('Observed \n statistic \n', perm.p), xpd=T);
    par(op);
  }
  dev.off();
  # analSet is only read on this path; re-saving the unchanged object just
  # rewrote analSet.qs (readSet already left it in the in-memory cache).
  if (!file.exists("analSet.qs")) saveSet(analSet, "analSet");
  saveSet(imgSet, "imgSet");
  return(imgName);
}

##############################################
## Covariates as candidate predictors ("covariates as data", 2026-09-09)
## Selected metadata variables are ENCODED and APPENDED to the biomarker
## feature matrix, so they pass through the same fold-contained feature
## selection, model training, and permutation testing as every other feature.
## Numeric variables are z-scored (unsupervised, no outcome labels used);
## categorical variables become 0/1 dummy columns (k-1 per k-level factor).
## Appended columns are prefixed "COV_" so they are recognizable in feature
## rankings and importance outputs.
##############################################

# meta.info.original can exist as a 0-column placeholder; fall back to meta.info
# whenever it carries no variables, otherwise every lookup fails.
.GetBiomarkerMetaSource <- function(dataSet){
  meta <- dataSet$meta.info.original;
  if(is.null(meta) || is.null(ncol(meta)) || ncol(meta) == 0)
    meta <- dataSet$meta.info;
  meta;
}

# TRUE when a metadata column is a relabeling of the outcome grouping (bijective
# with cls over the samples in the biomarker matrix) -- such a column would let
# the model read the answer off the design, so it is never offered/accepted.
.IsOutcomeIdentical <- function(meta, v, dataSet){
  base <- dataSet$data.norm.transposed.base;
  if(is.null(base)) base <- dataSet$data.norm.transposed;
  smpls <- intersect(rownames(base), rownames(meta));
  if(length(smpls) < 2) return(FALSE);
  vv <- as.character(meta[smpls, v]);
  cc <- as.character(dataSet$cls[match(smpls, rownames(base))]);
  if(any(is.na(vv)) || any(is.na(cc)) || length(unique(vv)) < 2) return(FALSE);
  num <- suppressWarnings(as.numeric(vv));
  if(all(!is.na(num)) && length(unique(cc)) == 2){
    # a numeric variable whose values separate the two groups with a single threshold
    # (e.g. the exposure level that defined the groups) is the outcome in disguise
    lv <- unique(cc); a <- num[cc == lv[1]]; b <- num[cc == lv[2]];
    return(max(a) < min(b) || max(b) < min(a));
  }
  all(tapply(cc, vv, function(x) length(unique(x))) == 1) &&
    all(tapply(vv, cc, function(x) length(unique(x))) == 1);
}

# Metadata columns that are legal candidate predictors for the current
# biomarker dataset: excludes the outcome (and any relabeling of it),
# constant columns, and columns with missing values. Returns character(0)
# when nothing qualifies (e.g., the only metadata IS the outcome).
GetBiomarkerMetaPredictorOptions <- function(dataName = ""){
  tryCatch({
    dataSet <- readDataset(dataName);
    meta <- .GetBiomarkerMetaSource(dataSet);
    if(is.null(meta) || is.null(ncol(meta)) || ncol(meta) == 0) return(character(0));
    ok <- character(0);
    for(v in colnames(meta)){
      vals <- as.character(meta[[v]]);
      if(any(is.na(vals)) || any(!nzchar(vals))) next;
      if(length(unique(vals)) < 2) next;
      if(.IsOutcomeIdentical(meta, v, dataSet)) next;
      ok <- c(ok, v);
    }
    ok;
  }, error = function(e) character(0));
}

.EncodeMetaPredictors <- function(meta.info, vars, sample.names){
  if(is.null(meta.info) || is.null(rownames(meta.info)))
    stop("Sample metadata with row names is required for metadata predictors.");
  missing.smpls <- setdiff(sample.names, rownames(meta.info));
  if(length(missing.smpls) > 0)
    stop(paste0("Metadata rows missing for sample(s): ",
                paste(utils::head(missing.smpls, 3), collapse=", ")));
  cols <- list();
  for(v in vars){
    if(!v %in% colnames(meta.info))
      stop(paste0("Metadata variable not found: ", v));
    vals <- meta.info[sample.names, v];
    if(any(is.na(vals) | (is.character(vals) & !nzchar(as.character(vals)))))
      stop(paste0("Metadata variable '", v, "' has missing values; ",
                  "metadata predictors must be complete."));
    num <- suppressWarnings(as.numeric(as.character(vals)));
    if(!any(is.na(num)) && length(unique(num)) > 2){
      sdv <- stats::sd(num);
      if(!is.finite(sdv) || sdv == 0)
        stop(paste0("Metadata variable '", v, "' is constant."));
      cols[[paste0("COV_", v)]] <- (num - mean(num)) / sdv;
    } else {
      f <- factor(as.character(vals));
      if(nlevels(f) < 2)
        stop(paste0("Metadata variable '", v, "' is constant."));
      mm <- stats::model.matrix(~ f)[, -1, drop=FALSE];
      colnames(mm) <- paste0("COV_", v, "_", make.names(levels(f)[-1]));
      for(cn in colnames(mm)) cols[[cn]] <- as.numeric(mm[, cn]);
    }
  }
  enc <- do.call(cbind, cols);
  rownames(enc) <- sample.names;
  enc;
}

.AugmentWithMetaPredictors <- function(dataSet, mat){
  vars <- dataSet$meta.predictors;
  if(is.null(vars) || length(vars) == 0 || is.null(mat)) return(mat);
  mat <- mat[, !grepl("^COV_", colnames(mat)), drop=FALSE];
  meta <- .GetBiomarkerMetaSource(dataSet);
  enc <- .EncodeMetaPredictors(meta, vars, rownames(mat));
  cbind(mat, enc);
}

SetBiomarkerMetaPredictors <- function(dataName = "", metaVars = ""){
  msgSet  <- readSet(msgSet, "msgSet");
  dataSet <- readDataset(dataName);

  fail <- function(msg){
    msgSet$current.msg <- msg;
    saveSet(msgSet, "msgSet");
    return(0L);
  }

  if(is.null(dataSet$data.norm.transposed.base) && !is.null(dataSet$data.norm.transposed))
    dataSet$data.norm.transposed.base <- dataSet$data.norm.transposed;

  vars <- trimws(strsplit(metaVars, "[;,]")[[1]]);
  vars <- vars[nzchar(vars) & vars != "NA"];   # drop the UI's "Not Available" placeholder

  meta <- .GetBiomarkerMetaSource(dataSet);
  if(length(vars) > 0){
    if(is.null(meta) || is.null(ncol(meta)) || ncol(meta) == 0)
      return(fail("No sample metadata is available for this dataset; metadata predictors cannot be added."));
    unknown <- setdiff(vars, colnames(meta));
    if(length(unknown) > 0)
      return(fail(paste0("Metadata variable(s) not found in the sample metadata: ",
        paste(unknown, collapse=", "), ". Available: ",
        paste(colnames(meta), collapse=", "), ".")));
    # never allow the outcome itself (or a relabeling of it) in as a predictor
    for(v in vars){
      bad <- tryCatch(.IsOutcomeIdentical(meta, v, dataSet), error = function(e) FALSE);
      if(isTRUE(bad))
        return(fail(paste0("Metadata variable '", v,
          "' is identical to the outcome grouping and cannot be used as a predictor.")));
    }
  }

  base <- dataSet$data.norm.transposed.base;
  if(length(vars) == 0){
    dataSet$meta.predictors <- NULL;
    if(!is.null(base)) dataSet$data.norm.transposed <- base;
    if(!is.null(dataSet$test.data))
      dataSet$test.data <- dataSet$test.data[, !grepl("^COV_", colnames(dataSet$test.data)), drop=FALSE];
    if(!is.null(dataSet$new.data))
      dataSet$new.data <- dataSet$new.data[, !grepl("^COV_", colnames(dataSet$new.data)), drop=FALSE];
    msgSet$current.msg <- "Metadata predictors cleared; the feature matrix contains molecular features only.";
    saveSet(msgSet, "msgSet");
    RegisterData(dataSet);
    return(1L);
  }

  # Validate the encoding against the metadata itself so problems (missing
  # values, constant columns) surface now, on the overview page.
  n.cols <- tryCatch({
    enc <- .EncodeMetaPredictors(meta, vars, rownames(meta));
    ncol(enc);
  }, error = function(e) conditionMessage(e));
  if(is.character(n.cols)) return(fail(paste0("Could not add metadata predictors: ", n.cols)));

  dataSet$meta.predictors <- vars;

  if(is.null(base)){
    # Analysis matrix not built yet (overview page): record the selection;
    # PrepareROCData appends the COV_ columns when the matrix is created.
    msgSet$current.msg <- paste0("Recorded ", length(vars), " metadata variable(s) (",
      paste(vars, collapse=", "), ") as candidate predictors; ", n.cols,
      " encoded column(s) will be appended to the biomarker feature matrix when the ",
      "analysis runs, and are then treated exactly like molecular features in ",
      "cross-validation and permutation testing.");
    saveSet(msgSet, "msgSet");
    RegisterData(dataSet);
    return(as.integer(n.cols));
  }

  res <- tryCatch({
    dataSet$data.norm.transposed <- .AugmentWithMetaPredictors(dataSet, base);
    if(!is.null(dataSet$test.data))
      dataSet$test.data <- .AugmentWithMetaPredictors(dataSet, dataSet$test.data);
    if(!is.null(dataSet$new.data))
      dataSet$new.data <- tryCatch(.AugmentWithMetaPredictors(dataSet, dataSet$new.data),
                                   error = function(e) dataSet$new.data);
    TRUE;
  }, error = function(e) conditionMessage(e));
  if(!isTRUE(res)) return(fail(paste0("Could not add metadata predictors: ", res)));

  n.added <- sum(grepl("^COV_", colnames(dataSet$data.norm.transposed)));
  if(n.added == 0)
    return(fail("No metadata predictor columns could be constructed from the selected variable(s)."));
  msgSet$current.msg <- paste0("Added ", n.added, " metadata predictor column(s) (",
    paste(vars, collapse=", "), ") to the biomarker feature matrix; they are treated ",
    "exactly like molecular features in cross-validation and permutation testing.");
  saveSet(msgSet, "msgSet");
  RegisterData(dataSet);
  return(as.integer(n.added));
}

##############################################
## Covariate adjustment for biomarker analysis REMOVED (2026-09-08).
## The feature was retired: covariates are treated as data (extra feature
## columns), not as corrections. Entry points (PerformCovariateAdjustmentForROC,
## PlotCovariateAdjustmentPCA, biomarker CovariateScatter.Anal,
## .LinearAdjustmentForBiomarker) are archived in the app repo under
## archive/covariate_adjustment_2026-09-08.md. The fold-wise plumbing
## (.BuildCovariateDesign, .RemoveCovariateEffectFold, .GetCVAdjustContext,
## .AdjustPermutationFold, .AdjustNewSamplesForPrediction) remains but is
## inert: dataSet$covariate.adjusted is never set, so every guarded branch
## resolves to the unadjusted path.
##############################################

.invert_named_vector <- function(input_named_vec) {
  # Get names and values of input named vector
  input_names <- names(input_named_vec)
  input_values <- unname(input_named_vec)
  
  # Invert the named vector
  output_named_vec <- setNames(input_names, input_values)
  
  return(output_named_vec)
}
