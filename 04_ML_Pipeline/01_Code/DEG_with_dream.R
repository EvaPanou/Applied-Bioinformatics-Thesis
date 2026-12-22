# ==========================================
# DREAM DEG ON THE TRAINING DONORS
# Called automatically by sle_pipeline.py (Section 1b) through Rscript.
# You do not run this file yourself.
# ==========================================
#
# Same model as the old Method C (dream, Hoffman & Roussos, 2021), now run
# on the training donors only. Python writes the training samples' expression
# and metadata to 02_Output and passes the file paths to this script; the
# held-out samples are never written, so they cannot influence which genes
# are chosen.
#
# Model per gene (decision D1, switch DEG_INCLUDE_TIME in configurations.py):
#   with time:    expression ~ 0 + Condition + time_point + (1 | Donor_id)
#   without time: expression ~ 0 + Condition + (1 | Donor_id)
# Contrast: SLE minus Healthy.
#
# This script writes the FULL results table (one row per gene). The cut-offs
# (FDR and |logFC|) are applied in Python, so changing them in
# configurations.py does not require rerunning dream.
#
# Arguments, in order (given by sle_pipeline.py):
#   1. training expression file (genes x samples, first column "Gene")
#   2. training samples file (SampleID, DonorID, Condition_label, Time_label)
#   3. output file for the full results table
#   4. TRUE / FALSE: include time_point as a covariate

# ---- INSTALLATIONS ------------------
# =====================================
# Already installed for your earlier R scripts. If not:
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("limma", "variancePartition", "BiocParallel"))
# install.packages("data.table")

suppressPackageStartupMessages({
  library(data.table)        # fast data import/export
  library(limma)             # topTable
  library(variancePartition) # dream(), makeContrastsDream(), eBayes for dream fits (loaded after limma on purpose)
  library(BiocParallel)      # backend dream() uses
})

# ---- CPU CORES ----------------------------
# ===========================================
# dream fits one mixed model per gene and can split the genes across several
# CPU cores, which makes it roughly N_CORES times faster.
#   3 -> three cores at once (each extra core is an extra copy of R in memory);
#        leaves the rest of the laptop free for light work during the day
#   1 -> one gene at a time (the old safe default)
# If the progress bar stays frozen for a long time, stop the run (Ctrl+C in the
# terminal), set N_CORES to 1 and run the pipeline again.
N_CORES <- 3

if (N_CORES <= 1) {
  BiocParallel::register(BiocParallel::SerialParam(progressbar = TRUE))
} else if (.Platform$OS.type == "windows") {
  # Windows needs "socket" workers (separate R sessions)
  BiocParallel::register(BiocParallel::SnowParam(workers = N_CORES, progressbar = TRUE))
} else {
  # Mac/Linux can use faster "forked" workers
  BiocParallel::register(BiocParallel::MulticoreParam(workers = N_CORES, progressbar = TRUE))
}


# ---- FILE PATHS (from Python) ------------
# ==========================================
arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 4) {
  stop("Expected 4 arguments (expression file, samples file, output file, TRUE/FALSE), got ", length(arguments))
}

EXPR_FILE        <- arguments[1]
SAMPLES_FILE     <- arguments[2]
RESULTS_FILE     <- arguments[3]
INCLUDE_TIME     <- toupper(arguments[4]) == "TRUE"
FAILURES_FILE    <- file.path(dirname(RESULTS_FILE), "01_dream_convergence_failures.tsv")


# ---- VARIABLE DEFINITIONS -----------------
# ===========================================
# Column names as in the ML input file
SAMPLE    <- "SampleID"
SUBJECT   <- "DonorID"
CONDITION <- "Condition_label"   # Healthy / SLE
TIME      <- "Time_label"        # <16 weeks ... PP

# Timepoint labels recoded to plain names, because dream's contrast step
# needs coefficient names without spaces or "<"
TIME_POINT_CODES <- c("<16 weeks"   = "T1_under16w",
                      "16-23 weeks" = "T2_16to23w",
                      "24-31 weeks" = "T3_24to31w",
                      "32-40 weeks" = "T4_32to40w",
                      "PP"          = "T5_PP")


# =====================================================================
# STEP 1: LOAD AND ALIGN
# =====================================================================
expression_table <- fread(EXPR_FILE) |> as.data.frame()
rownames(expression_table) <- expression_table[[1]]
expression_table[[1]] <- NULL
expression <- as.matrix(expression_table)

samples <- fread(SAMPLES_FILE) |> as.data.frame()
samples[[SAMPLE]] <- trimws(samples[[SAMPLE]])

# Same samples, same order, in both files
stopifnot(setequal(colnames(expression), samples[[SAMPLE]]))
expression <- expression[, samples[[SAMPLE]], drop = FALSE]

unknown_time_labels <- setdiff(unique(samples[[TIME]]), names(TIME_POINT_CODES))
if (length(unknown_time_labels) > 0) stop("Unknown time labels: ", paste(unknown_time_labels, collapse = ", "))

model_metadata <- data.frame(
  Condition  = factor(samples[[CONDITION]], levels = c("Healthy", "SLE")),
  time_point = factor(unname(TIME_POINT_CODES[samples[[TIME]]]), levels = unname(TIME_POINT_CODES)),
  Donor_id   = factor(samples[[SUBJECT]])
)
rownames(model_metadata) <- samples[[SAMPLE]]   # lets dream check sample alignment by name
model_metadata$time_point <- droplevels(model_metadata$time_point)

if (any(is.na(model_metadata$Condition))) stop("Some samples have a Condition other than Healthy / SLE.")

message("[1/3] dream input: ", ncol(expression), " training samples, ",
        nlevels(model_metadata$Donor_id), " donors, ", nrow(expression), " genes")
print(table(model_metadata$Condition, model_metadata$time_point))


# =====================================================================
# STEP 2: FIT DREAM (one mixed model per gene)
# =====================================================================
if (INCLUDE_TIME) {
  model_formula <- ~ 0 + Condition + time_point + (1 | Donor_id)
} else {
  model_formula <- ~ 0 + Condition + (1 | Donor_id)
}
message("[2/3] Model: ", paste(deparse(model_formula), collapse = ""))

contrast_matrix <- variancePartition::makeContrastsDream(
  model_formula, model_metadata,
  contrasts = c(SLE_vs_Healthy = "ConditionSLE - ConditionHealthy")
)

dream_started <- Sys.time()
message("      Fitting dream on ", N_CORES, " core(s) -- one mixed model per gene -- started ",
        format(dream_started, "%H:%M"))
dream_fit <- variancePartition::dream(expression, model_formula, model_metadata,
                                      L = contrast_matrix, BPPARAM = BiocParallel::bpparam())
message("      dream finished ", format(Sys.time(), "%H:%M"), " (took ",
        round(as.numeric(difftime(Sys.time(), dream_started, units = "mins")), 1), " minutes)")

# Genes whose model failed to converge are reported, not silently dropped
dream_gene_errors <- attr(dream_fit, "errors")
if (!is.null(dream_gene_errors) && length(dream_gene_errors) > 0) {
  message("      WARNING: dream() failed to converge for ", length(dream_gene_errors), " gene(s)")
  fwrite(data.frame(Gene = names(dream_gene_errors), Error = unlist(dream_gene_errors)),
         FAILURES_FILE, sep = "\t")
} else {
  message("      dream() converged for all genes.")
}

dream_fit <- eBayes(dream_fit)


# =====================================================================
# STEP 3: SAVE THE FULL RESULTS TABLE
# =====================================================================
# Only the SLE_vs_Healthy contrast column is used (the raw ConditionHealthy /
# ConditionSLE columns test "average expression differs from 0", which is
# meaningless -- the bug fixed in the old Method C).
results <- topTable(dream_fit, coef = "SLE_vs_Healthy", number = Inf, sort.by = "P")
results$Gene <- rownames(results)
results <- results[, c("Gene", setdiff(colnames(results), "Gene"))]

fwrite(results, RESULTS_FILE, sep = "\t")

message("[3/3] Saved full dream results: ", RESULTS_FILE)
message("      Genes at adj.P.Val < 0.05 (before the logFC cut-off): ", sum(results$adj.P.Val < 0.05))