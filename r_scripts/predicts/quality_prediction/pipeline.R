suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(Matrix)
    library(scrapper)
    library(scran)
    library(scuttle)
    library(mlr3)
    library(mlr3learners)
    library(mlr3pipelines)
    library(mlr3tuning)
    library(paradox)
    library(data.table)
    library(future)
    library(parallelly)
})

# Configuration ---------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

SCE_PATH <- if (length(args) >= 1) args[1] else "/projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS" # /projects/shared/intronic_bam/datasets/BE1/BE1_sce.RDS, /projects/shared/intronic_bam/datasets/cord_blood/cord_blood_sce.RDS, /projects/shared/intronic_bam/datasets/sc_mixology/sc_mix.RDS
dataset <- if (length(args) >= 2) args[2] else "raw_log" # raw_log, libsize, scran, scGPT, geneformer
classifier <- if (length(args) >= 3) args[3] else "rf" # rf, knn
SEED <- if (length(args) >= 4) as.integer(args[4]) else 42L # number
USE_RANDOM <- if(length(args) >= 5) as.logical(args[5]) else FALSE # use random split instead of the saved one

OUT_DIR <- "home/vreffo/scFound_bench/r_scripts/predicts/results_mlr3_low_qc/BE1"

TRAIN_RATIO <- 0.8
N_HVG <- 2000L
N_PC <- 50L
N_FOLDS <- 5L
RF_TREES <- 1000L
N_CORES <- parallelly::availableCores()
THREADS <- 2L
N_WORKERS <- max(1L, floor(N_CORES / THREADS))
BATCH_SIZE <- 4L
RUN_DIR <- file.path(
  OUT_DIR,
  paste(dataset, classifier,
        paste0("seed", SEED), if (USE_RANDOM) "random" else "saved",
        format(Sys.time(), "%Y%m%d_%H%M%S"), sep = "_")
)

dir.create(RUN_DIR, recursive = TRUE, showWarnings = FALSE)

options(progressr.enable = FALSE)
lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("info")
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) RhpcBLASctl::blas_set_num_threads(1L)

set.seed(SEED)

# Resource monitoring ---------------------------------------------------------

resources <- data.table()
steps_file <- file.path(RUN_DIR, "steps.tsv")
mem_file <- file.path(RUN_DIR, "mem.tsv")
monitor <- function(step, expr) {
    cat(paste(step, as.numeric(Sys.time()), "\n"), file = steps_file, append = TRUE)
    start <- proc.time()[["elapsed"]]
    result <- force(expr)
    resources <<- rbind(resources, data.table(
        step = step, seconds = proc.time()[["elapsed"]] - start
    ))
    result
}
sampler_code <- paste(
    c(
        sprintf("root <- %dL", Sys.getpid()),
        sprintf("out <- %s", shQuote(mem_file)),
        "self <- Sys.getpid()",
        "repeat {",
        "    ps <- read.table(text = system2('ps', c('-eo', 'pid=,ppid=,rss='), stdout = TRUE),",
        "                     col.names = c('pid', 'ppid', 'rss'))",
        "    if (!root %in% ps$pid) break",
        "    kids <- split(ps$pid, ps$ppid)",
        "    frontier <- root; total <- 0",
        "    while (length(frontier)) {",
        "        total <- total + sum(ps$rss[ps$pid %in% frontier & ps$pid != self])",
        "        frontier <- unlist(kids[as.character(frontier)], use.names = FALSE)",
        "    }",
        "    cat(as.numeric(Sys.time()), total / 1024, '\\n', file = out, append = TRUE)",
        "    Sys.sleep(1)",
        "}"
    ),
    collapse = "\n"
)
sampler <- processx::process$new("Rscript", c("-e", sampler_code))

# Load data and split --------------------------------------------------------

sce <- monitor("load_dataset", readRDS(SCE_PATH))
sce <- sce[, !is.na(sce$low_qc)]
y <- factor(ifelse(sce$low_qc, "low", "pass"), levels = c("pass", "low"))
cell_ids <- colnames(sce)
raw_counts <- t(counts(sce))
representations <- list(
    raw_log = raw_counts,
    libsize = raw_counts,
    scran = raw_counts,
    scGPT = reducedDim(sce, "scGPT"),
    geneformer = reducedDim(sce, "GeneFormer")
)

train_idx <- if (USE_RANDOM) sort(sample(seq_along(y), floor(TRAIN_RATIO * length(y)))) else which(sce$is_train %in% TRUE)
partitions <- list(train = train_idx, test = setdiff(seq_along(y), train_idx))
get_dataset <- function(dataset, partition) {
    idx <- partitions[[partition]]
    list(X = representations[[dataset]][idx, , drop = FALSE], y = y[idx], idx = idx)
}
get_task <- function(dataset, partition) {
    idx <- partitions[[partition]]

    dt <- data.table(cell_idx = idx, y = y[idx])

    as_task_classif(
        dt,
        target = "y",
        positive = "low",
        id = paste(dataset, partition, sep = "_")
    )
}

# Preprocessing: sparse normalization + HVG + PCA, or embedding PCA -------------

Preprocessing <- R6::R6Class(
    "Preprocessing",
    inherit = PipeOpTaskPreproc,

    public = list(
        initialize = function(
            id = "pca", method, X,
            n_hvg = 2000L, n_pc = 50L,
            threads = 1L, timing_dir = NULL
        ) {
            super$initialize(
                id = id,
                can_subset_cols = FALSE,
                packages = c("Matrix", "scrapper", "scran",
                             "scuttle", "data.table")
            )

            private$method <- method
            private$X <- X
            private$n_hvg <- n_hvg
            private$n_pc <- n_pc
            private$threads <- threads
            private$timing_dir <- timing_dir
            private$normalize <- method %in% c("raw_log", "libsize", "scran")
        }
    ),

    private = list(
        method = NULL, X = NULL,
        n_hvg = NULL, n_pc = NULL, threads = NULL,
        timing_dir = NULL, phase = NULL, normalize = NULL,

        .timed = function(step, expr) {
            start <- proc.time()[["elapsed"]]
            result <- force(expr)

            if (!is.null(private$timing_dir) && dir.exists(private$timing_dir)) {
                path <- file.path(private$timing_dir,
                                  paste0("worker_", Sys.getpid(), ".csv"))

                exists <- file.exists(path)

                data.table::fwrite(
                    data.table::data.table(
                        pid = Sys.getpid(),
                        phase = private$phase,
                        step = step,
                        seconds = proc.time()[["elapsed"]] - start
                    ),
                    path, append = exists, col.names = !exists
                )
            }

            result
        },

        .input = function(task) {
            idx <- task$data(rows = task$row_ids, cols = "cell_idx")$cell_idx
            x <- t(private$X[idx, , drop = FALSE])

            if (!private$normalize) return(x)

            private$.timed("normalization", {
                sf <- switch(
                    private$method,
                    raw_log = rep(1, ncol(x)),
                    libsize = Matrix::colSums(x),
                    scran = scuttle::pooledSizeFactors(
                        x, clusters = scran::quickCluster(x)
                    )
                )

                scrapper::normalizeCounts(
                    x,
                    size.factors = scrapper::centerSizeFactors(sf),
                    log = TRUE, pseudo.count = 1,
                    log.base = 2, delayed = FALSE
                )
            })
        },

        .project = function(task, x) {
            s <- self$state

            P <- private$.timed("projection", {
                p <- as.matrix(t(x[s$hvg, , drop = FALSE]) %*% s$rot)
                sweep(p, 2, drop(s$mu %*% s$rot))
            })

            colnames(P) <- paste0("PC", seq_len(ncol(P)))
            task$cbind(data.table::as.data.table(P))
            task$select(colnames(P))
            task
        },

        .train_task = function(task) {
            private$phase <- "train"
            x <- private$.input(task)

            hvg <- if (private$normalize) {
                private$.timed("hvg", {
                    scrapper::chooseHighlyVariableGenes(
                        scrapper::modelGeneVariances(
                            x, num.threads = private$threads
                        )$statistics$residuals,
                        top = private$n_hvg
                    )
                })
            } else seq_len(nrow(x))

            z <- x[hvg, , drop = FALSE]

            pc <- private$.timed("pca_fit", scrapper::runPca(
                z, number = private$n_pc,
                scale = FALSE, seed = 1,
                num.threads = private$threads
            ))

            self$state <- list(
                hvg = hvg,
                mu = Matrix::rowMeans(z),
                rot = pc$rotation
            )

            private$.project(task, x)
        },

        .predict_task = function(task) {
            private$phase <- "predict"
            private$.project(task, private$.input(task))
        }
    )
)

# Pipeline ------------------------------------------------------------------

TIMING_DIR <- file.path(RUN_DIR, "worker_timings")
dir.create(TIMING_DIR, showWarnings = FALSE)
get_pipeline <- function(
    dataset, classifier,
    n_pc = N_PC, n_hvg = N_HVG
) {

    learner <- switch(
        classifier,

        rf = lrn(
            "classif.ranger",
            predict_type = "prob",
            num.trees = RF_TREES,
            num.threads = THREADS,
            seed = SEED,
            verbose = FALSE
        ),

        knn = lrn(
            "classif.kknn",
            predict_type = "prob",
            kernel = "inv",
            distance = 2,
            scale = FALSE
        )
    )

    prep <- Preprocessing$new(
        method = dataset,
        X = representations[[dataset]],
        n_hvg = n_hvg,
        n_pc = n_pc,
        threads = THREADS,
        timing_dir = TIMING_DIR
    )

    GraphLearner$new(prep %>>% learner)
}

task_train <- monitor("create_train_task", get_task(dataset, "train"))
task_test <- monitor("create_test_task", get_task(dataset, "test"))
pipeline <- get_pipeline(dataset, classifier)
if (classifier == "rf") {
    pipeline$param_set$values$classif.ranger.mtry <- to_tune(c(1L, 5L, 10L, 15L, 20L))
    pipeline$param_set$values$classif.ranger.min.node.size <- to_tune(c(1L, 10L, 25L))
} else if (classifier == "knn"){
    pipeline$param_set$values$classif.kknn.k <- to_tune(c(5L, 20L, 30L, 40L))
}

# Tuning --------------------------------------------------------------------
n_configs <- nrow(
    paradox::generate_design_grid(
        pipeline$param_set$search_space()
    )$data
)

cv <- rsmp("cv", folds = N_FOLDS)
cv$instantiate(task_train)

plan(multicore, workers = N_WORKERS)

at <- auto_tuner(
    tuner = tnr("grid_search", batch_size = BATCH_SIZE),
    learner = pipeline,
    resampling = cv,
    measure = msr("classif.prauc"),
    terminator = trm("evals", n_evals = n_configs),
    store_benchmark_result = TRUE,
    store_models = FALSE
)

invisible(monitor("cv_tuning_and_refit", at$train(task_train)))

plan(sequential)

# CV results ----------------------------------------------------------------

measures <- msrs(c(
    "classif.auc",
    "classif.prauc",
    "classif.bacc",
    "classif.mcc",
    "classif.sensitivity",
    "classif.specificity",
    "classif.precision",
    "classif.fbeta",
    "classif.acc"
))
time_measures <- msrs(c("time_train", "time_predict", "time_both"))
archive <- as.data.table(at$archive)
rr_best <- archive$resample_result[[which.max(archive$classif.prauc)]]
cv_scores <- rr_best$score(c(measures, time_measures))
cv_metrics <- rr_best$aggregate(measures)
cv_sd <- vapply(cv_scores[, names(measures), with = FALSE], sd, numeric(1))
cv_times <- rr_best$aggregate(time_measures)
print(at$tuning_result)
print(cv_metrics)
saveRDS(at$tuning_result, file.path(RUN_DIR, "best_params.rds"))
saveRDS(archive, file.path(RUN_DIR, "cv_results.rds"))
fwrite(
    archive[, names(archive)[!vapply(archive, is.list, logical(1))], with = FALSE],
    file.path(RUN_DIR, "cv_results.csv")
)
fwrite(
    cv_scores[, c("iteration", names(measures), names(time_measures)), with = FALSE],
    file.path(RUN_DIR, "cv_best_folds.csv")
)
fwrite(
    data.table(step = names(cv_times), seconds = as.numeric(cv_times)),
    file.path(RUN_DIR, "cv_times.csv")
)

# Final model and independent test ------------------------------------------

final_model <- at$learner$clone(deep = TRUE)
if (classifier == "rf") {
    final_model$param_set$values$classif.ranger.num.trees <- RF_TREES
    final_model$param_set$values$classif.ranger.num.threads <- N_CORES
    final_model$param_set$values$classif.ranger.importance <- "impurity"
    invisible(monitor("final_refit", final_model$train(task_train)))
}
pred_test <- monitor("test_prediction", final_model$predict(task_test))
test_metrics <- pred_test$score(measures)
comparison <- data.table(
    dataset = dataset,
    classifier = classifier,
    metric = names(measures),
    CV = as.numeric(cv_metrics[names(measures)]),
    CV_SD = as.numeric(cv_sd[names(measures)]),
    Test = as.numeric(test_metrics[names(measures)])
)
print(comparison)
fwrite(comparison, file.path(RUN_DIR, "comparison.csv"))
saveRDS(pred_test, file.path(RUN_DIR, "test_predictions.rds"))
predictions <- as.data.table(pred_test)
predictions[, cell_id := cell_ids[partitions$test[row_ids]]]
fwrite(predictions, file.path(RUN_DIR, "test_predictions.csv"))
invisible(monitor("save_final_model", saveRDS(final_model, file.path(RUN_DIR, "final_model.rds"))))

# Resources and reproducibility ---------------------------------------------

sampler$kill()
stamps <- fread(steps_file, col.names = c("step", "t"))
mem <- fread(mem_file, col.names = c("t", "rss_mib"))
mem[, step := stamps$step[pmax(1L, pmin(findInterval(t, stamps$t), nrow(stamps)))]]
resources <- resources[
    mem[, .(mem_peak_mib = max(rss_mib)), by = step],
    on = "step"
]
fwrite(resources, file.path(RUN_DIR, "resources.csv"))

objects <- list(
    sce = sce,
    counts = counts(sce),
    representation = representations[[dataset]],
    task_train = task_train,
    task_test = task_test,
    archive = archive,
    final_model = final_model
)
size_fun <- if (requireNamespace("lobstr", quietly = TRUE)) lobstr::obj_size else object.size
fwrite(
    data.table(object = names(objects), size_mib = vapply(objects, function(x) as.numeric(size_fun(x)) / 1024^2, numeric(1))),
    file.path(RUN_DIR, "memory.csv")
)
worker_files <- list.files(TIMING_DIR, pattern = "[.]csv$", full.names = TRUE)
worker_times <- rbindlist(lapply(worker_files, fread))
fwrite(worker_times, file.path(RUN_DIR, "preprocessing_timings.csv"))
config <- list(
    dataset = dataset,
    classifier = classifier,
    sce_path = SCE_PATH,
    use_random = USE_RANDOM,
    train_ratio = TRAIN_RATIO,
    seed = SEED,
    n_hvg = N_HVG,
    n_pc = N_PC,
    n_folds = N_FOLDS,
    rf_trees = RF_TREES,
    n_cores = N_CORES,
    n_workers = N_WORKERS,
    threads = THREADS,
    batch_size = BATCH_SIZE,
    n_configs = n_configs
)
saveRDS(config, file.path(RUN_DIR, "config.rds"))
saveRDS(
    list(indices = partitions, cells = lapply(partitions, function(i) cell_ids[i])),
    file.path(RUN_DIR, "partitions.rds")
)
saveRDS(cv, file.path(RUN_DIR, "cv_folds.rds"))
writeLines(capture.output(sessionInfo()), file.path(RUN_DIR, "session_info.txt"))
print(resources)
cat("Results saved in:", RUN_DIR, "\n")
