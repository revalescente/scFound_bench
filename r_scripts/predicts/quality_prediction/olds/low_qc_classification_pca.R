## ---------------------------------------------------------------------------
## Classificazione low_qc dalle prime 50 PC di:
##  - logcounts dei dati grezzi        (log2(counts + 1), nessuna normalizzazione)
##  - logcounts libsize                (size factor = libsize centrata)
##  - logcounts scran                  (deconvoluzione: scuttle::pooledSizeFactors
##                                      su cluster scrapper)
## Preprocessing con scrapper (scran/scater/scuttle NON caricati: l'unica
## funzione esterna e' scuttle::pooledSizeFactors, assente in scrapper)
##  - embeddings scGPT
##  - embeddings GeneFormer
## 5-fold CV stratificata (STESSI fold di cv_setup.rds) | no class weights
## Normalizzazione, HVG e PCA stimate SOLO sul training di ogni fold;
## le cellule di test vengono proiettate (niente data dipping)
##  - Random Forest (ranger): mtry e min.node.size scelti sull'OOB Brier del fold
##  - k-NN (BiocNeighbors, esatto) sulle 50 PC, distanza euclidea, voto pesato
##    1/d (come KNeighborsClassifier(weights = "distance")); k in {5, 10, 20}
##    scelto con leave-one-out sul training del fold
## Da eseguire dopo low_qc_classification.R
## ---------------------------------------------------------------------------

# SISTEMARE PROCESSO DI VALIDAZIONE - STIMA E VERIFICA
#' Ho 5 fold di validazione e 1 di test
#' CV su 5 fold per trovare parametri ottimali rf:
#'  4 train - 1 test x 5 volte -> individuo parametri top
#'  stimo su tutti i dati il modello rf con 5k alberi
#'  testo su test set risultati ottimali con modello ottimale.
#'    

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(scrapper)
  library(BiocNeighbors)  # >= 2.0 (argomento num.threads)
  library(matrixStats)
  library(ranger)
  library(pROC)
  library(PRROC)
  library(purrr)          # >= 1.0 per list_rbind()
  library(tidyr)          # expand_grid()
  library(furrr)
  library(future)
})

SCE_PATH   <- "/projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS"
SETUP_PATH <- "~/scFound_bench/r_scripts/predicts/quality_prediction/results_low_qc/cv_setup.rds"

sce   <- readRDS(SCE_PATH)
setup <- readRDS(SETUP_PATH)

# remove NA 
sce <- sce[,!is.na(sce$low_qc)]

## Creazione fold per CV validation
table(sce$is_train)

add_cv_folds <- function(obj, k = 5, seed = 42, col = "fold_val",
                         remove_test = TRUE, train_col = "is_train") {
  if (!inherits(obj, "SingleCellExperiment")) {
    stop("Oggetto non supportato: usa  SingleCellExperiment")
  }
  if (is.null(colnames(obj)) || anyDuplicated(colnames(obj)) > 0) {
    stop("colnames(obj) devono essere presenti e univoche")
  }
  
  # Celle su cui costruire i fold
  if (remove_test) {
    keep <- which(obj[[train_col]] %in% TRUE)   # NA trattati come FALSE
  } else {
    keep <- seq_len(ncol(obj))
  }
  
  # Fold bilanciati sul sottoinsieme
  set.seed(seed)
  folds_sub <- sample(rep(seq_len(k), length.out = length(keep)))
  
  # Vettore completo: NA per le celle escluse
  fold_vec <- rep(NA_integer_, ncol(obj))
  fold_vec[keep] <- folds_sub
  
  obj[[col]] <- fold_vec   # va in colData (SCE)
  obj
}

# Uso
sce <- add_cv_folds(sce, k = 5, remove_test = TRUE, seed = 42)
table(sce$fold_val, useNA = "ifany")

#---------------------#
## Setup 
#---------------------#

# Train data
keep_tcells <- !is.na(sce$fold_val)
length(keep_tcells)
train_cells      <- colnames(sce)[keep_tcells]
y_train          <- factor(ifelse(sce$low_qc[keep_tcells], "low", "pass"),
                      levels = c("pass", "low"))   # "low" = classe positiva
fold_id    <- sce$fold_val[!is.na(sce$fold_val)]
K          <- max(sce$fold_val, na.rm = TRUE)
eval_pred  <- setup$eval_pred
stopifnot(identical(colnames(sce)[keep_tcells], train_cells),
          length(fold_id) == length(y_train), length(y_train) == length(colnames(sce)[keep_tcells]))
print(table(fold_id, y_train))

# test data
keep_test_cells <- is.na(sce$fold_val)
table(keep_test_cells, keep_tcells) 
test_cells      <- colnames(sce)[keep_test_cells]
y_train          <- factor(ifelse(sce$low_qc[keep_test_cells], "low", "pass"),
                           levels = c("pass", "low"))   # "low" = classe positiva
stopifnot(identical(colnames(sce)[keep_test_cells], test_cells), 
          length(y_train) == length(colnames(sce)[keep_test_cells]))


set.seed(42)
## --- Parametri -------------------------------------------------------------
FM_EMBEDDINGS <- c(scGPT = "scGPT", GeneFormer = "GeneFormer")  # reducedDimNames
N_PC        <- 50
N_HVG       <- 2000
MIN_CL      <- 100                                 # cluster minimo per il pooling scran
N_CORES     <- parallelly::availableCores()        # rispetta SLURM/PBS
RF_TREES    <- 5000
RF_TUNE_TREES <- 1000                              # alberi per la griglia OOB
KNN_K_GRID  <- c(5, 10, 20)
OUTDIR      <- "~/scFound_bench/r_scripts/predicts/quality_prediction/results_low_qc_pca_clean"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

MAX_WORKERS <- 25                                 # abbassa se la RAM non basta

## --- TEST: subset piccolo (metti FALSE per il run completo) ----------------
## Campiona ~N_PER_FOLD cellule per fold, stratificate per classe, mantenendo
## il fold originale di ogni cellula. Meno alberi e meno worker.

TEST_MODE <- TRUE
if (TEST_MODE) {
  N <- 300
  grp <- ifelse(is.na(sce$fold_val), "test", sce$fold_val)
  idx <- sort(unlist(lapply(split(seq_len(ncol(sce)), grp), head, N)))
  
  sce     <- sce[, idx]
  cells   <- colnames(sce)
  y       <- factor(y[idx], levels = c("pass", "low"))
  fold_id <- sce$fold_val            # NA = test set
  keep_cells <- rep(TRUE, ncol(sce))
  
  RF_TREES      <- 300
  RF_TUNE_TREES <- 100
  MAX_WORKERS   <- 2
  OUTDIR        <- paste0(OUTDIR, "_TEST")
  dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
  message(sprintf("TEST_MODE: %d cellule", ncol(sce)))
  print(table(fold = fold_id, y, useNA = "ifany"))
}

## --- 1. Dati di partenza ---------------------------------------------------
## Qui NON si stima nulla: normalizzazione, HVG e PCA sono stimate dentro
## ogni fold sul solo training; il test viene proiettato.
counts_k <- counts(sce)[, keep_cells]
if (any(Matrix::colSums(counts_k) == 0))
  stop("Cellule con 0 UMI: i size factor non sono definiti")

emb_list <- purrr::map(FM_EMBEDDINGS, \(emb) {
  m <- as.matrix(reducedDim(sce, emb))[keep_cells, , drop = FALSE]
  storage.mode(m) <- "double"
  if (anyNA(m)) stop(sprintf("%s: NA nell'embedding", emb))
  m
})

GENE_REPS <- c("logcounts_raw", "logcounts_libsize", "logcounts_scran")
REPS      <- c(GENE_REPS, names(FM_EMBEDDINGS))

rm(sce); invisible(gc())

## --- 2. Preprocessing e modelli per fold -----------------------------------

## Tutto il preprocessing con scrapper. Matrici in input: geni x cellule.
lognorm <- function(x, sf) {
  size.factors <- centerSizeFactors(sf)
  scrapper::normalizeCounts(x, size.factors = sf, log = TRUE,   pseudo.count = 1,
                            log.base = 2)
}

top_hvg <- function(lg, threads) {
  res <- scrapper::modelGeneVariances(lg, num.threads = threads)$statistics$residuals
  scrapper::chooseHighlyVariableGenes(res, top = N_HVG)        # indici 1-based
}

## Normalizzazione con train e test separati
##  - raw:     log2(x + 1), nessun parametro
##  - libsize: size factor = libsize / media delle libsize del TRAINING
##  - scran:   cluster + pooledSizeFactors stimati sul training; per il test
##             stessa procedura sulle sole cellule di test (il pooling ha
##             bisogno di altre cellule; non usa ne' il training ne' le etichette)
norm_fold <- function(repr, ctr, cte, threads) {
  switch(repr,
    logcounts_raw = list(tr = lognorm(ctr, rep(1, ncol(ctr))),
                         te = lognorm(cte, rep(1, ncol(cte)))),
    logcounts_libsize = {
      lib_tr <- Matrix::colSums(ctr); lib_te <- Matrix::colSums(cte)
      list(tr = lognorm(ctr, lib_tr), te = lognorm(cte, lib_te))
    },
    logcounts_scran = {
      sf_scran <- function(x) {
        clusters <- scran::quickCluster(x)
        sf <- scuttle::pooledSizeFactors(x, clusters = clusters)
        sf
      }
      list(tr = lognorm(ctr, sf_scran(ctr)), te = lognorm(cte, sf_scran(cte)))
    })
}

## PCA (scrapper::runPca) stimata sul training, test proiettato con la stessa
## centratura e le stesse loading. Input: feature x cellule.
## Output: cellule x PC.
pca_fit_project <- function(Mtr, Mte, threads) {
  pc  <- scrapper::runPca(Mtr, number = N_PC, scale = FALSE, seed = 1,
                          num.threads = threads)
  rot <- pc$rotation                                           # feature x PC
  te  <- crossprod(rot, as.matrix(Mte)) - drop(crossprod(rot, pc$center))
  list(tr = t(pc$components), te = t(te))
}

make_pcs <- function(repr, tr, te, threads) {
  if (repr %in% GENE_REPS) {
    lg  <- norm_fold(repr, counts_k[, tr], counts_k[, te], threads)
    hvg <- top_hvg(lg$tr, threads)                             # HVG sul training
    pc  <- pca_fit_project(lg$tr[hvg, ], lg$te[hvg, ], threads)
  } else {
    E  <- emb_list[[repr]]                                     # cellule x dimensioni
    ok <- matrixStats::colVars(E[tr, , drop = FALSE]) > 0
    pc <- pca_fit_project(t(E[tr, ok, drop = FALSE]), t(E[te, ok, drop = FALSE]),
                          threads)
  }
  nm <- paste0(repr, "_PC", seq_len(N_PC))
  colnames(pc$tr) <- colnames(pc$te) <- nm
  pc
}

## RF: griglia su mtry x min.node.size, scelta sull'OOB Brier score
validate_rf <- function(Xtr, ytr, Xte, fold, threads) {
  p  <- ncol(Xtr)
  grid <- tidyr::expand_grid(
    mtry          = c(0.5, 1, 2, 3),
    min.node.size = c(1, 5, 10, 25))

  grid$oob_brier <- purrr::pmap_dbl(grid, \(mtry, min.node.size)
    ranger::ranger(x = Xtr, y = ytr, num.trees = RF_TUNE_TREES, mtry = mtry,
                   min.node.size = min.node.size, probability = TRUE,
                   num.threads = threads, seed = 100 + fold, 
                   write.forest = FALSE)$prediction.error)
  best <- grid[which.min(grid$oob_brier), ]
  #  DA RIMUOVERE
  # rf <- ranger::ranger(x = Xtr, y = ytr, num.trees = RF_TREES, mtry = best$mtry,
  #                      min.node.size = best$min.node.size, probability = TRUE,
  #                      importance = "impurity", num.threads = threads,
  #                      seed = 100 + fold)
  list(p     = predict(rf, Xte, num.threads = threads)$predictions[, "low"],
       tune  = data.frame(mtry = best$mtry, min.node.size = best$min.node.size,
                          oob_brier = rf$prediction.error),
       importance = ranger::importance(rf))
}

## k-NN sulle PC, distanza euclidea, voto pesato 1/d (come sklearn
## weights = "distance"; se un vicino ha d = 0 contano solo quelli a d = 0).
## k scelto con leave-one-out sul training: findKNN esclude la cellula stessa,
## quindi un'unica ricerca a k_max da' il Brier LOO per tutti i k della griglia.
knn_prob <- function(index, dist, is_low, k) {
  d <- dist[, seq_len(k), drop = FALSE]
  w <- 1 / d
  exact <- rowSums(d == 0) > 0
  if (any(exact)) w[exact, ] <- (d[exact, , drop = FALSE] == 0) * 1
  L <- matrix(is_low[index[, seq_len(k), drop = FALSE]], nrow = nrow(d))
  rowSums(w * L) / rowSums(w)
}

fit_knn <- function(Xtr, ytr, Xte, threads) {
  bnp    <- BiocNeighbors::KmknnParam(distance = "Euclidean")
  is_low <- as.integer(ytr == "low")

  nn <- BiocNeighbors::findKNN(Xtr, k = max(KNN_K_GRID), BNPARAM = bnp,
                               num.threads = threads, get.distance = TRUE)
  loo_brier <- purrr::map_dbl(KNN_K_GRID, \(k)
    mean((knn_prob(nn$index, nn$distance, is_low, k) - is_low)^2))
  k_best <- KNN_K_GRID[which.min(loo_brier)]

  nn_te <- BiocNeighbors::queryKNN(Xtr, query = Xte, k = k_best, BNPARAM = bnp,
                                   num.threads = threads, get.distance = TRUE)
  list(p    = knn_prob(nn_te$index, nn_te$distance, is_low, k_best),
       tune = data.frame(k = k_best, loo_brier = min(loo_brier)))
}

## Un job = (rappresentazione, fold): preprocessing + RF + kNN
fit_fold <- function(repr, fold, threads) {

  # SISTEMARE: fare subset di repr qui e basta se no devo farlo dentro alle funzioni ogni volta... no sense
  tr <- fold_id != fold; te <- fold_id == fold
  
  # calcola PCA 
  t0 <- Sys.time()
  pc <- make_pcs(repr, tr, te, threads)
  t_pca <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  Xtr <- pc$tr; Xte <- pc$te; rm(pc)

  t0 <- Sys.time()
  rf <- fit_rf(Xtr, y[tr], Xte, fold, threads)
  t_rf <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  t0 <- Sys.time()
  knn <- fit_knn(Xtr, y[tr], Xte, threads)
  t_knn <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  message(sprintf("%-18s fold %d: PCA %.1f min | RF %.1f min | kNN %.1f min (k = %d)",
                  repr, fold, t_pca, t_rf, t_knn, knn$tune$k))

  preds <- list(RF = rf$p, kNN = knn$p)
  times <- c(RF = t_rf, kNN = t_knn)

  metrics <- purrr::imap(preds, \(p, mdl)
    cbind(representation = repr, model = mdl, fold = fold,
          eval_pred(y[te], p), time_min = times[[mdl]], time_pca_min = t_pca,
          stringsAsFactors = FALSE)) |>
    purrr::list_rbind()

  tune <- list(
    rf  = cbind(representation = repr, model = "RF",  fold = fold, rf$tune),
    knn = cbind(representation = repr, model = "kNN", fold = fold, knn$tune))

  list(metrics = metrics,
       oof = data.frame(cell = cells[te], representation = repr, fold = fold,
                        truth = y[te], setNames(as.data.frame(preds),
                                                paste0("p_", names(preds))),
                        stringsAsFactors = FALSE),
       tune = tune,
       importance = data.frame(representation = repr, fold = fold,
                               feature = names(rf$importance),
                               importance = as.numeric(rf$importance)))
}

## --- 3. CV in parallelo ----------------------------------------------------
## multicore (fork): counts_k ed emb_list sono condivisi in memoria, non
## copiati in ogni worker. Ogni job pero' crea le sue matrici log del training:
## se la RAM non basta, abbassa MAX_WORKERS.
## (multicore non funziona dentro RStudio: lancia con Rscript)
jobs     <- tidyr::expand_grid(repr = REPS, fold = seq_len(K))
WORKERS  <- min(nrow(jobs), N_CORES, MAX_WORKERS)
THREADS  <- max(1L, floor(N_CORES / WORKERS))      # thread per job (ranger, kNN)
message(sprintf("%d job | %d worker x %d thread", nrow(jobs), WORKERS, THREADS))

options(future.globals.maxSize = Inf)
plan(multicore, workers = WORKERS)

res <- furrr::future_pmap(
  jobs, \(repr, fold) fit_fold(repr, fold, threads = THREADS),
  .options = furrr::furrr_options(seed = TRUE),
  .progress = TRUE)

plan(sequential)

metrics <- purrr::list_rbind(purrr::map(res, "metrics"))
oof     <- purrr::list_rbind(purrr::map(res, "oof"))
tune_rf  <- purrr::list_rbind(purrr::map(res, \(r) r$tune$rf))
tune_knn <- purrr::list_rbind(purrr::map(res, \(r) r$tune$knn))
imp      <- purrr::list_rbind(purrr::map(res, "importance"))

print(tune_rf); print(tune_knn)

## --- 4. Aggregazione -------------------------------------------------------
summary_cv <- aggregate(
  cbind(balanced_accuracy, sensitivity, specificity, auroc, auprc, mcc, time_min) ~
    representation + model,
  data = metrics, FUN = \(x) c(mean = mean(x), sd = sd(x)))
print(summary_cv)

MODELS <- c("RF", "kNN")
combos <- tidyr::expand_grid(representation = REPS, model = MODELS)

oof_perf <- purrr::pmap(combos, \(representation, model) {
  d <- oof[oof$representation == representation, ]
  cbind(representation = representation, model = model,
        eval_pred(d$truth, d[[paste0("p_", model)]]))
}) |> purrr::list_rbind()
print(oof_perf)

write.csv(metrics,  file.path(OUTDIR, "metrics_per_fold.csv"),   row.names = FALSE)
write.csv(oof_perf, file.path(OUTDIR, "metrics_pooled_oof.csv"), row.names = FALSE)
write.csv(tune_rf,  file.path(OUTDIR, "tuning_rf.csv"),          row.names = FALSE)
write.csv(tune_knn, file.path(OUTDIR, "tuning_knn.csv"),         row.names = FALSE)
saveRDS(list(metrics = metrics, oof = oof, oof_perf = oof_perf,
             tune_rf = tune_rf, tune_knn = tune_knn, importance = imp),
        file.path(OUTDIR, "cv_results_pca50.rds"))

## --- 5. Curve ROC / PR out-of-fold (un pannello per modello) ---------------
cols <- setNames(c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"), REPS)

pdf(file.path(OUTDIR, "roc_pr_curves_pca50.pdf"),
    width = 10, height = 5 * length(MODELS))
par(mfrow = c(length(MODELS), 2))
purrr::walk(MODELS, \(mdl) {
  sc   <- paste0("p_", mdl)
  reps <- REPS
  purrr::iwalk(reps, \(rep, i) {
    d <- oof[oof$representation == rep, ]
    r <- pROC::roc(d$truth, d[[sc]], levels = c("pass", "low"),
                   direction = "<", quiet = TRUE)
    plot(r, add = i > 1, col = cols[rep], legacy.axes = TRUE,
         main = paste("ROC -", mdl, "(OOF)"))
  })
  legend("bottomright", reps, col = cols[reps], lwd = 2, bty = "n")

  purrr::iwalk(reps, \(rep, i) {
    d  <- oof[oof$representation == rep, ]
    pr <- PRROC::pr.curve(scores.class0 = d[[sc]][d$truth == "low"],
                          scores.class1 = d[[sc]][d$truth == "pass"], curve = TRUE)
    if (i == 1)
      plot(pr$curve[, 1], pr$curve[, 2], type = "l", ylim = c(0, 1),
           col = cols[rep], xlab = "Recall", ylab = "Precision",
           main = paste("Precision-Recall -", mdl, "(OOF)"))
    else lines(pr$curve[, 1], pr$curve[, 2], col = cols[rep])
  })
  legend("bottomleft", reps, col = cols[reps], lwd = 2, bty = "n")
})
dev.off()

## --- 6. Importanza RF delle PC ---------------------------------------------
imp_avg <- aggregate(importance ~ representation + feature, data = imp, FUN = mean)
imp_top <- split(imp_avg, imp_avg$representation) |>
  purrr::map(\(d) head(d[order(-d$importance), ], 15)) |>
  purrr::list_rbind()
print(imp_top)
write.csv(imp_avg, file.path(OUTDIR, "rf_importance_pca50.csv"), row.names = FALSE)
