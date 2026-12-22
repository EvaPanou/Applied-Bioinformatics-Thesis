# ==========================================
# TIME-EFFECT ANALYSIS
# Runs after 01_RawData_&_PCA, before 03_ML_Prerequisites
# ==========================================
#
# Measures how gestational time affects the blood transcriptome, before any
# machine learning. Every test here only DESCRIBES the data: none of its
# results is used to choose genes for the ML model, so all 475 samples can
# be used without leaking information into the held-out test set.
#
# Questions answered, one step each:
#   Step 2  Is time confounded with SLE status?          -> chi-squared test on sample counts
#   Step 3  Global confirmation: does time (and SLE      -> PERMANOVA on all genes
#           status) shift the whole transcriptome?
#   Step 4  Does time exist as an effect, per gene?      -> joint F-test on the 4 time coefficients
#                                                           (~ Condition + Time, donor-blocked)
#   Step 5  Could that count be chance?                  -> shuffle timepoints within each donor, recount
#   Step 6  Is there a steady trend through pregnancy?   -> time as 1-4 (postpartum excluded)
#   Step 7  How big is it?                               -> variancePartition: % of each gene's variance
#                                                           due to Time, Donor, Condition, batch, Race, Age
#   Step 8  Does the SLE effect change over pregnancy?   -> Condition x Time interaction F-test
#   Step 9  One summary table for the thesis
#
# WHY LIMMA (NOT DREAM) FOR THE PER-GENE TESTS (Steps 4, 5, 6, 8):
# dream fits a separate linear mixed model to every gene (Hoffman & Roussos,
# 2021). On one core that takes hours for 9,055 genes, and Step 5 repeats the
# whole time test once per shuffle (10 now, 100 in the final run), so with
# dream the permutation test alone would take days. limma's
# duplicateCorrelation() instead estimates ONE within-donor correlation for
# all genes and fits every gene in a single generalised-least-squares pass
# (Smyth, Michaud & Scott, 2005; Ritchie et al., 2015), which takes seconds
# to minutes. Because these tests choose no genes, the faster approximation
# is acceptable here; dream is kept for the step that does choose genes
# (DEG on training donors, inside the ML training pipeline).
#
# HOW TO RUN
#   Google Colab (R runtime): upload this script's two 00_ input files to the
#   Files panel (/content), paste the whole script into ONE cell and run it.
#   Missing packages are installed automatically, and /content is used as the folder.
#   Laptop: open in RStudio and Source. Missing packages are installed the first time.
#   HPC cluster: run "Rscript 01_Time_Effect_Analysis.R" from a job script and
#   set the environment variable TIME_EFFECT_DIR to this folder on the cluster.
# Slow parts: PERMANOVA permutations (Step 3), the correlation estimates
# (Steps 4 and 6) and variancePartition (Step 7). Steps 3 and 7 run on
# several CPU cores (N_CORES below) and can each be switched off.

# ---- INSTALLATIONS ------------------
# =====================================
# Installs only the packages that are missing, so on later runs this is instant.
# On Colab every new session starts empty, so the first run there takes
# 15-30 minutes (variancePartition brings many dependencies).

needed_cran <- c("data.table", "ggplot2", "vegan", "BiocManager")
missing_cran <- needed_cran[!sapply(needed_cran, requireNamespace, quietly = TRUE)]
if (length(missing_cran) > 0) {
  message("Installing missing CRAN packages: ", paste(missing_cran, collapse = ", "))
  install.packages(missing_cran)
}

needed_bioc <- c("limma", "variancePartition", "BiocParallel")
missing_bioc <- needed_bioc[!sapply(needed_bioc, requireNamespace, quietly = TRUE)]
if (length(missing_bioc) > 0) {
  message("Installing missing Bioconductor packages: ", paste(missing_bioc, collapse = ", "))
  BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)
}

suppressPackageStartupMessages({
  library(data.table)        # fast data import/export
  library(ggplot2)           # plotting
  library(vegan)             # PERMANOVA (adonis2)
  library(limma)             # per-gene linear models, duplicateCorrelation, eBayes
  library(variancePartition) # canCorPairs, fitExtractVarPartModel, plotVarPart
  library(BiocParallel)      # backend that variancePartition uses
})

# ---- CPU CORES ----------------------------
# ===========================================
# Steps 3 (PERMANOVA) and 7 (variancePartition) can split their work across
# several CPU cores.
#   HPC: the job scheduler (SLURM) says how many cores the job was given,
#        through SLURM_CPUS_PER_TASK; that number is used.
#   Colab / other Linux: all cores the machine has.
#   Windows laptop: 3 (each extra core is an extra copy of R in memory).
if (nzchar(Sys.getenv("SLURM_CPUS_PER_TASK"))) {
  N_CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK"))
} else if (.Platform$OS.type == "windows") {
  N_CORES <- 3
} else {
  N_CORES <- parallel::detectCores()
}
message("Using ", N_CORES, " CPU core(s)")

# Windows (laptop) needs "socket" workers; Linux/HPC can use faster "forked" workers.
# Set N_CORES to 1 above to go back to one core (the old, safe default).
if (N_CORES <= 1) {
  PARALLEL_BACKEND <- BiocParallel::SerialParam(progressbar = TRUE)
} else if (.Platform$OS.type == "windows") {
  PARALLEL_BACKEND <- BiocParallel::SnowParam(workers = N_CORES, progressbar = TRUE)
} else {
  PARALLEL_BACKEND <- BiocParallel::MulticoreParam(workers = N_CORES, progressbar = TRUE)
}
BiocParallel::register(PARALLEL_BACKEND)


# ---- FILE PATHS --------------------------
# ==========================================
# All input files sit in this folder, named 00_..., as in the other folders.

# Folder used, in this order:
#   1. TIME_EFFECT_DIR, if set (HPC)
#   2. /content, if running on Google Colab
#   3. the laptop path below
if (nzchar(Sys.getenv("TIME_EFFECT_DIR"))) {
  PROJECT_DIR <- Sys.getenv("TIME_EFFECT_DIR")
} else if (dir.exists("/content")) {
  PROJECT_DIR <- "/content"
} else {
  PROJECT_DIR <- "C:/Users/evapa/Desktop/AppBio/Thesis/Git_Repo/Applied-Bioinformatics-Thesis/02_Time_Effect_Analysis"
}
setwd(PROJECT_DIR)
message("Working folder: ", PROJECT_DIR)
EXPR_FILE <- "00_final_filtered_expression_non_NP_donors.tsv"  # from 01_RawData_&_PCA: 9,055 genes x 475 samples, log2
META_FILE <- "00_non_NP_metadata.csv"                           # sample metadata (489 rows; 475 match the expression file)

OUTPUT_DIRECTORY   <- "02_Results/"
BALANCE_DIR        <- file.path(OUTPUT_DIRECTORY, "01_Balance")
PERMANOVA_DIR      <- file.path(OUTPUT_DIRECTORY, "02_PERMANOVA")
TIME_FTEST_DIR     <- file.path(OUTPUT_DIRECTORY, "03_Time_Ftest")
PERMUTATION_DIR    <- file.path(OUTPUT_DIRECTORY, "04_Permutation")
TREND_DIR          <- file.path(OUTPUT_DIRECTORY, "05_Trend")
VARPART_DIR        <- file.path(OUTPUT_DIRECTORY, "06_VariancePartition")
INTERACTION_DIR    <- file.path(OUTPUT_DIRECTORY, "07_Interaction")

for (output_folder in c(BALANCE_DIR, PERMANOVA_DIR, TIME_FTEST_DIR, PERMUTATION_DIR,
                        TREND_DIR, VARPART_DIR, INTERACTION_DIR)) {
  dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)
}


# ---- VARIABLE DEFINITIONS -----------------
# ===========================================
# Same column names and levels as the earlier R scripts.
SAMPLE    <- "Sample"
CONDITION <- "Condition"   # Healthy / SLE
TIME      <- "time_point"  # <16 weeks ... PP
SUBJECT   <- "Donor_id"
BATCH     <- "batch"
RACE      <- "Race"
AGE       <- "Age"
# TEST MODE: use only the first N genes so the run is quick (code check only).
# Set to NULL for the real run -- results from a test run are NOT thesis results.
# TEST_N_GENES <- 500      # quick test run
TEST_N_GENES <- NULL       # FULL RUN

TIME_POINT_LEVELS <- c("<16 weeks", "16-23 weeks", "24-31 weeks", "32-40 weeks", "PP")

FDR_THRESHOLD <- 0.05
SEED          <- 42

# Step 3: PERMANOVA permutations (999 -> smallest possible p = 0.001)
RUN_PERMANOVA          <- TRUE
# PERMANOVA_PERMUTATIONS <- 9      # quick test run
PERMANOVA_PERMUTATIONS <- 999      # FULL RUN

# Step 5: within-donor shuffles of the timepoint labels.
# 10 for a quick test run. With 10 shuffles the smallest possible p is
# 1/11 = 0.09, so the test cannot reach significance yet -- switch to 100
# for the real run (smallest possible p = 1/101 = 0.0099).
# N_PERMUTATIONS <- 1        # quick test run
N_PERMUTATIONS <- 100        # FULL RUN

# Step 7: variancePartition (one mixed model per gene -- slow)
RUN_VARIANCE_PARTITION <- TRUE
TOP_GENES_PER_VARIABLE <- 20

CONDITION_COLORS <- c(SLE = "#E69F00", Healthy = "#0072B2")  # same colorblind-safe palette as the rest of the thesis


# ---- LOAD DATA HELPERS ---------------------
# =============================================
# Same helpers as 01_Feature_Validation.R

load_expression <- function(path) {
  x <- data.table::fread(path) |> as.data.frame()
  rownames(x) <- x[[1]]
  x[[1]] <- NULL
  x
}

load_metadata <- function(path) {
  m <- data.table::fread(path) |> as.data.frame()
  m[[SAMPLE]] <- trimws(m[[SAMPLE]])
  m
}


# ---- PERMANOVA HELPERS ---------------------
# =============================================
# Same two tests as 01_Feature_Validation.R, now run on all genes only:
#  - Condition is a BETWEEN-donor factor -> one averaged point per donor,
#    free permutations across donors.
#  - Time is a WITHIN-donor factor -> every sample kept, permutations only
#    within each donor (strata = Donor_id).

run_permanova_condition <- function(mat, meta) {
  donor_ids <- unique(as.character(meta[[SUBJECT]]))
  
  donor_level_matrix <- sapply(donor_ids, function(donor_id) {
    samples_for_this_donor <- meta[[SAMPLE]][as.character(meta[[SUBJECT]]) == donor_id]
    rowMeans(mat[, samples_for_this_donor, drop = FALSE])
  })
  donor_level_matrix <- t(donor_level_matrix)   # donors x genes, as dist() expects
  
  donor_metadata <- data.frame(
    Donor     = donor_ids,
    Condition = meta[[CONDITION]][match(donor_ids, as.character(meta[[SUBJECT]]))]
  )
  
  distance_matrix  <- dist(donor_level_matrix, method = "euclidean")
  permanova_result <- vegan::adonis2(distance_matrix ~ Condition, data = donor_metadata,
                                     permutations = PERMANOVA_PERMUTATIONS, parallel = N_CORES)
  
  data.frame(Test = "Condition (donor-level, 1 point per donor)",
             N = length(donor_ids), N_genes = nrow(mat),
             R2 = permanova_result$R2[1], F_statistic = permanova_result$F[1],
             P_value = permanova_result$`Pr(>F)`[1])
}

run_permanova_time <- function(mat, meta) {
  permanova_data  <- data.frame(Time  = meta[[TIME]], Donor = meta[[SUBJECT]])
  distance_matrix <- dist(t(mat), method = "euclidean")
  
  # Time alone: share of ALL sample-to-sample variation explained by timepoint
  time_only <- vegan::adonis2(distance_matrix ~ Time, data = permanova_data,
                              strata = as.character(permanova_data$Donor),
                              permutations = PERMANOVA_PERMUTATIONS, parallel = N_CORES)
  
  # Donor first, then Time: time's share of the WITHIN-donor variation
  # (partial R2 = SS_time / (SS_time + SS_residual)). Only the Time row of
  # this model is used: within-donor shuffles cannot test the Donor term.
  donor_then_time <- vegan::adonis2(distance_matrix ~ Donor + Time, data = permanova_data,
                                    by = "terms",
                                    strata = as.character(permanova_data$Donor),
                                    permutations = PERMANOVA_PERMUTATIONS, parallel = N_CORES)
  time_row     <- which(rownames(donor_then_time) == "Time")
  residual_row <- which(rownames(donor_then_time) == "Residual")
  partial_r2   <- donor_then_time$SumOfSqs[time_row] /
    (donor_then_time$SumOfSqs[time_row] + donor_then_time$SumOfSqs[residual_row])
  
  rbind(
    data.frame(Test = "Time (sample-level, permutations within donor)",
               N = ncol(mat), N_genes = nrow(mat),
               R2 = time_only$R2[1], F_statistic = time_only$F[1],
               P_value = time_only$`Pr(>F)`[1]),
    data.frame(Test = "Time after Donor (partial R2 = share of within-donor variation)",
               N = ncol(mat), N_genes = nrow(mat),
               R2 = partial_r2, F_statistic = donor_then_time$F[time_row],
               P_value = donor_then_time$`Pr(>F)`[time_row])
  )
}


# ==========================================================================
# THE WHOLE TIME-EFFECT ANALYSIS, AS ONE FUNCTION
# ==========================================================================
# Same pattern as the earlier R scripts: sourcing this file only DEFINES
# run_time_effect_analysis(); nothing runs until it is called at the bottom.

run_time_effect_analysis <- function() {
  
  set.seed(SEED)
  summary_rows <- list()   # one row per test, collected for the Step 9 table
  
  
  # =====================================================================
  # STEP 1: LOAD AND ALIGN DATA
  # =====================================================================
  expr <- load_expression(EXPR_FILE)
  meta <- load_metadata(META_FILE)
  colnames(expr) <- trimws(colnames(expr))
  
  # Keep only samples present in both files, in the same order
  common_samples <- intersect(colnames(expr), meta[[SAMPLE]])
  expr <- as.matrix(expr[, common_samples, drop = FALSE])
  meta <- meta[match(common_samples, meta[[SAMPLE]]), , drop = FALSE]
  stopifnot(identical(colnames(expr), meta[[SAMPLE]]))
  if (!is.null(TEST_N_GENES)) {
    expr <- expr[seq_len(min(TEST_N_GENES, nrow(expr))), , drop = FALSE]
    message("      TEST MODE: using only ", nrow(expr), " genes")
  }
  
  meta[[CONDITION]] <- factor(meta[[CONDITION]], levels = c("Healthy", "SLE"))
  meta[[TIME]]      <- factor(meta[[TIME]], levels = TIME_POINT_LEVELS)
  meta[[SUBJECT]]   <- factor(meta[[SUBJECT]])
  meta[[BATCH]]     <- factor(meta[[BATCH]])
  # Race has missing values; variancePartition cannot use rows with NA, so
  # they become their own level instead of being dropped.
  meta[[RACE]]      <- factor(ifelse(is.na(meta[[RACE]]) | meta[[RACE]] == "", "Unknown", meta[[RACE]]))
  meta[[AGE]]       <- as.numeric(meta[[AGE]])
  
  if (any(is.na(meta[[TIME]])))      stop("Some samples have no valid time_point.")
  if (any(is.na(meta[[CONDITION]]))) stop("Some samples have no valid Condition.")
  # variancePartition (Step 7) cannot use samples with a missing batch or Age
  if (any(is.na(meta[[BATCH]])) || any(is.na(meta[[AGE]]))) {
    stop("Missing batch for ", sum(is.na(meta[[BATCH]])), " samples and missing Age for ",
         sum(is.na(meta[[AGE]])), " samples -- check the metadata before running Step 7.")
  }
  
  message("[1/9] Loaded ", ncol(expr), " samples, ", nrow(expr), " genes, ",
          nlevels(meta[[SUBJECT]]), " donors.")
  
  
  # =====================================================================
  # STEP 2: IS TIME CONFOUNDED WITH SLE STATUS?
  # =====================================================================
  # If SLE and Healthy samples were spread unevenly over the timepoints, a
  # time effect could partly be a Condition effect (and vice versa).
  
  balance_table <- table(meta[[CONDITION]], meta[[TIME]])
  balance_test  <- suppressWarnings(chisq.test(balance_table))
  
  write.table(as.data.frame.matrix(addmargins(balance_table)),
              file.path(BALANCE_DIR, "Condition_by_Time_counts.tsv"),
              sep = "\t", quote = FALSE, col.names = NA)
  data.table::fwrite(data.frame(Chi_squared = unname(balance_test$statistic),
                                df          = unname(balance_test$parameter),
                                P_value     = balance_test$p.value),
                     file.path(BALANCE_DIR, "Balance_test.tsv"), sep = "\t")
  
  message("[2/9] Condition x Time balance: chi-squared p = ", signif(balance_test$p.value, 3))
  print(addmargins(balance_table))
  
  summary_rows[["balance"]] <- data.frame(
    Question = "Is time confounded with SLE status?",
    Test     = "Chi-squared test on Condition x timepoint sample counts",
    Result   = paste0("p = ", signif(balance_test$p.value, 3)),
    Interpretation = ifelse(balance_test$p.value > 0.05,
                            "Timepoints are equally distributed between groups",
                            "Timepoint mix differs between groups"))
  
  
  # =====================================================================
  # STEP 3: GLOBAL CONFIRMATION -- PERMANOVA ON ALL GENES
  # =====================================================================
  if (RUN_PERMANOVA) {
    message("[3/9] PERMANOVA on all genes (", PERMANOVA_PERMUTATIONS, " permutations, ", N_CORES, " cores) -- started ",
            format(Sys.time(), "%H:%M"))
    permanova_summary <- rbind(run_permanova_time(expr, meta),
                               run_permanova_condition(expr, meta))
    data.table::fwrite(permanova_summary,
                       file.path(PERMANOVA_DIR, "PERMANOVA_Time_Condition.tsv"), sep = "\t")
    print(permanova_summary, row.names = FALSE)
    
    for (row_index in seq_len(nrow(permanova_summary))) {
      summary_rows[[paste0("permanova_", row_index)]] <- data.frame(
        Question = "Global confirmation: does the factor shift the whole transcriptome?",
        Test     = paste0("PERMANOVA, ", permanova_summary$Test[row_index]),
        Result   = paste0("R2 = ", round(100 * permanova_summary$R2[row_index], 1), "%, p = ",
                          signif(permanova_summary$P_value[row_index], 3)),
        Interpretation = "Share of variation explained; Condition and Time R2 use different denominators")
    }
  } else {
    # Skipped: reuse the table saved by an earlier full run, so the summary still has it
    saved_permanova_file <- file.path(PERMANOVA_DIR, "PERMANOVA_Time_Condition.tsv")
    if (file.exists(saved_permanova_file)) {
      permanova_summary <- as.data.frame(data.table::fread(saved_permanova_file))
      message("[3/9] RUN_PERMANOVA = FALSE -- reusing saved results from ", saved_permanova_file)
      print(permanova_summary, row.names = FALSE)
      for (row_index in seq_len(nrow(permanova_summary))) {
        summary_rows[[paste0("permanova_", row_index)]] <- data.frame(
          Question = "Global confirmation: does the factor shift the whole transcriptome?",
          Test     = paste0("PERMANOVA, ", permanova_summary$Test[row_index]),
          Result   = paste0("R2 = ", round(100 * permanova_summary$R2[row_index], 1), "%, p = ",
                            signif(permanova_summary$P_value[row_index], 3)),
          Interpretation = "Share of variation explained; Condition and Time R2 use different denominators")
      }
    } else {
      message("[3/9] RUN_PERMANOVA = FALSE and no saved results found -- skipped.")
    }
  }
  
  
  # =====================================================================
  # STEP 4: DOES TIME EXIST AS AN EFFECT? (per-gene joint F-test)
  # =====================================================================
  # Model per gene: expression ~ Condition + Time, donor-blocked.
  # The 4 Time coefficients are each "this timepoint minus <16 weeks";
  # testing them together asks "does this gene differ between ANY timepoints?"
  # Condition is in the model, so the time test is adjusted for SLE status.
  
  model_data   <- data.frame(Condition = meta[[CONDITION]], Time = meta[[TIME]])
  design_time  <- model.matrix(~ Condition + Time, data = model_data)
  colnames(design_time) <- make.names(colnames(design_time))
  time_columns <- grep("^Time", colnames(design_time), value = TRUE)
  
  # Slow part: fits one small model per gene to estimate how alike each
  # donor's samples are. Prints nothing until it finishes, so the start
  # time is printed first.
  message("[4/9] Estimating the within-donor correlation (one small model per gene, slow, no progress bar) -- started ",
          format(Sys.time(), "%H:%M"))
  donor_correlation <- duplicateCorrelation(expr, design_time, block = meta[[SUBJECT]])
  consensus_correlation <- donor_correlation$consensus.correlation
  message("        finished ", format(Sys.time(), "%H:%M"),
          " | within-donor consensus correlation: ", round(consensus_correlation, 3))
  
  fit_time <- lmFit(expr, design_time, block = meta[[SUBJECT]], correlation = consensus_correlation)
  fit_time <- eBayes(fit_time)
  
  time_table <- topTable(fit_time, coef = time_columns, number = Inf, sort.by = "F")
  time_table$Gene <- rownames(time_table)
  
  # Effect size: largest log2 difference between any two timepoints
  # (0 = the <16 weeks reference, plus the 4 coefficients)
  coefficient_matrix <- cbind(0, fit_time$coefficients[time_table$Gene, time_columns, drop = FALSE])
  time_table$Max_log2_difference_between_timepoints <- apply(coefficient_matrix, 1, function(v) max(v) - min(v))
  time_table <- time_table[, c("Gene", setdiff(colnames(time_table), "Gene"))]
  
  data.table::fwrite(time_table, file.path(TIME_FTEST_DIR, "Time_Ftest_all_genes.tsv"), sep = "\t")
  
  png(file.path(TIME_FTEST_DIR, "Time_Ftest_pvalue_histogram.png"), width = 2000, height = 1400, res = 300)
  hist(time_table$P.Value, breaks = 50, col = "#0072B2", border = "white",
       main = "Time F-test: raw p-values (flat = no time effect)", xlab = "Raw p-value")
  dev.off()
  
  observed_n_time_genes <- sum(time_table$adj.P.Val < FDR_THRESHOLD)
  message("        Genes with a significant time effect (FDR < ", FDR_THRESHOLD, "): ",
          observed_n_time_genes, " of ", nrow(time_table))
  
  summary_rows[["time_ftest"]] <- data.frame(
    Question = "Does time exist as an effect?",
    Test     = "Per-gene joint F-test on the 4 time coefficients (~ Condition + Time, donor-blocked)",
    Result   = paste0(observed_n_time_genes, " / ", nrow(time_table), " genes at FDR < ", FDR_THRESHOLD),
    Interpretation = "Genes whose expression differs between timepoints")
  
  
  # =====================================================================
  # STEP 5: COULD THAT COUNT BE CHANCE? (within-donor permutation)
  # =====================================================================
  # Shuffle the timepoint labels WITHIN each donor (Condition and donor stay
  # fixed), refit, recount. Donors with one sample cannot be shuffled and
  # stay as they are. The donor correlation from Step 4 is reused, so each
  # refit stays fast.
  
  message("[5/9] Within-donor permutation test (", N_PERMUTATIONS, " shuffles)...")
  rows_per_donor <- split(seq_len(ncol(expr)), meta[[SUBJECT]])
  null_counts    <- numeric(N_PERMUTATIONS)
  
  for (permutation_index in seq_len(N_PERMUTATIONS)) {
    shuffled_time <- meta[[TIME]]
    for (rows in rows_per_donor) {
      if (length(rows) > 1) shuffled_time[rows] <- meta[[TIME]][rows[sample.int(length(rows))]]
    }
    design_shuffled <- model.matrix(~ Condition + Time,
                                    data = data.frame(Condition = meta[[CONDITION]], Time = shuffled_time))
    colnames(design_shuffled) <- make.names(colnames(design_shuffled))
    
    fit_shuffled <- lmFit(expr, design_shuffled, block = meta[[SUBJECT]], correlation = consensus_correlation)
    fit_shuffled <- eBayes(fit_shuffled)
    shuffled_table <- topTable(fit_shuffled, coef = time_columns, number = Inf, sort.by = "none")
    null_counts[permutation_index] <- sum(shuffled_table$adj.P.Val < FDR_THRESHOLD)
    
    message("        shuffle ", permutation_index, "/", N_PERMUTATIONS, ": ",
            null_counts[permutation_index], " genes")
  }
  
  # +1 correction: the observed labelling counts as one of the possible labellings
  permutation_p <- (1 + sum(null_counts >= observed_n_time_genes)) / (1 + N_PERMUTATIONS)
  
  data.table::fwrite(data.frame(Shuffle = seq_len(N_PERMUTATIONS), N_significant_genes = null_counts),
                     file.path(PERMUTATION_DIR, "Permutation_null_counts.tsv"), sep = "\t")
  data.table::fwrite(data.frame(Observed_N_genes = observed_n_time_genes,
                                Null_median = median(null_counts), Null_max = max(null_counts),
                                N_shuffles = N_PERMUTATIONS, Permutation_p = permutation_p),
                     file.path(PERMUTATION_DIR, "Permutation_summary.tsv"), sep = "\t")
  
  png(file.path(PERMUTATION_DIR, "Permutation_histogram.png"), width = 2000, height = 1400, res = 300)
  hist(null_counts, breaks = 20, col = "#999999", border = "white",
       xlim = range(c(null_counts, observed_n_time_genes)),
       main = "Significant time genes after shuffling time within donors",
       xlab = paste0("Number of genes at FDR < ", FDR_THRESHOLD))
  abline(v = observed_n_time_genes, col = "#E69F00", lwd = 3)
  legend("topright", legend = c("shuffled", "observed"), fill = c("#999999", "#E69F00"), bty = "n")
  dev.off()
  
  message("        Observed ", observed_n_time_genes, " vs shuffled median ", median(null_counts),
          " | permutation p = ", signif(permutation_p, 3))
  
  summary_rows[["permutation"]] <- data.frame(
    Question = "Could that count be chance?",
    Test     = paste0("Timepoint labels shuffled within each donor (", N_PERMUTATIONS, " shuffles)"),
    Result   = paste0("observed ", observed_n_time_genes, " vs shuffled median ", median(null_counts),
                      "; p = ", signif(permutation_p, 3)),
    Interpretation = "p < 0.05: more time genes than chance would give")
  
  
  # =====================================================================
  # STEP 6: IS THERE A STEADY TREND THROUGH PREGNANCY?
  # =====================================================================
  # Time coded as one number (1 = <16 weeks ... 4 = 32-40 weeks). One slope
  # per gene catches steady rises or falls. Postpartum is left out because
  # it is a different state, not "later pregnancy".
  
  pregnancy_rows <- meta[[TIME]] != "PP"
  trend_data <- data.frame(
    Condition = droplevels(meta[[CONDITION]][pregnancy_rows]),
    Gestation = as.integer(droplevels(meta[[TIME]][pregnancy_rows]))   # 1..4
  )
  design_trend <- model.matrix(~ Condition + Gestation, data = trend_data)
  donors_trend <- droplevels(meta[[SUBJECT]][pregnancy_rows])
  
  message("[6/9] Estimating the within-donor correlation for the trend model (slow) -- started ", format(Sys.time(), "%H:%M"))
  trend_correlation <- duplicateCorrelation(expr[, pregnancy_rows], design_trend, block = donors_trend)
  fit_trend <- lmFit(expr[, pregnancy_rows], design_trend, block = donors_trend,
                     correlation = trend_correlation$consensus.correlation)
  fit_trend <- eBayes(fit_trend)
  
  trend_table <- topTable(fit_trend, coef = "Gestation", number = Inf, sort.by = "P")
  trend_table$Gene <- rownames(trend_table)
  trend_table <- trend_table[, c("Gene", setdiff(colnames(trend_table), "Gene"))]
  data.table::fwrite(trend_table, file.path(TREND_DIR, "Gestation_trend_all_genes.tsv"), sep = "\t")
  
  n_rising  <- sum(trend_table$adj.P.Val < FDR_THRESHOLD & trend_table$logFC > 0)
  n_falling <- sum(trend_table$adj.P.Val < FDR_THRESHOLD & trend_table$logFC < 0)
  data.table::fwrite(data.frame(N_rising = n_rising, N_falling = n_falling,
                                N_samples = sum(pregnancy_rows), N_genes = nrow(trend_table)),
                     file.path(TREND_DIR, "Trend_summary.tsv"), sep = "\t")
  
  message("[6/9] Steady gestational trend: ", n_rising, " rising, ", n_falling, " falling genes",
          " (logFC = change per pregnancy window)")
  
  summary_rows[["trend"]] <- data.frame(
    Question = "Is there a steady trend through pregnancy?",
    Test     = "Time coded 1-4 (postpartum excluded), one slope per gene, donor-blocked",
    Result   = paste0(n_rising, " rising, ", n_falling, " falling genes at FDR < ", FDR_THRESHOLD),
    Interpretation = "Genes that change steadily as pregnancy progresses")
  
  
  # =====================================================================
  # STEP 7: HOW BIG IS IT? (variancePartition)
  # =====================================================================
  # For every gene, a mixed model splits the total variance into the share
  # due to each variable plus Residuals; the shares add up to 100%.
  # Categorical variables enter as random effects, Age (continuous) as a
  # fixed effect. Condition, Race and Age are constant within a donor, so
  # they share the between-donor variation with Donor.
  
  if (RUN_VARIANCE_PARTITION) {
    
    variance_metadata <- data.frame(
      Donor_id   = meta[[SUBJECT]],
      time_point = meta[[TIME]],
      Condition  = meta[[CONDITION]],
      batch      = meta[[BATCH]],
      Race       = meta[[RACE]],
      Age        = meta[[AGE]]
    )
    rownames(variance_metadata) <- colnames(expr)
    
    # 7a. Overlap check: how strongly the variables duplicate each other
    # (canonical correlation, 0 = independent, 1 = same information).
    overlap_formula <- ~ Donor_id + time_point + Condition + batch + Race + Age
    overlap_matrix  <- canCorPairs(overlap_formula, variance_metadata)
    write.table(round(overlap_matrix, 3), file.path(VARPART_DIR, "Variable_overlap_matrix.tsv"),
                sep = "\t", quote = FALSE, col.names = NA)
    png(file.path(VARPART_DIR, "Variable_overlap_heatmap.png"), width = 2000, height = 2000, res = 300)
    plotCorrMatrix(overlap_matrix)
    dev.off()
    message("[7/9] Variable overlap (canonical correlations):")
    print(round(overlap_matrix, 2))
    
    # 7b. Variance shares per gene
    variance_formula <- ~ (1 | Donor_id) + (1 | time_point) + (1 | Condition) +
      (1 | batch) + (1 | Race) + Age
    message("        Fitting one mixed model per gene on ", N_CORES, " cores -- started ", format(Sys.time(), "%H:%M"))
    variance_fractions <- fitExtractVarPartModel(expr, variance_formula, variance_metadata,
                                                 BPPARAM = PARALLEL_BACKEND)
    
    variance_table <- as.data.frame(variance_fractions)
    variance_table$Gene <- rownames(variance_table)
    variance_table <- variance_table[, c("Gene", setdiff(colnames(variance_table), "Gene"))]
    data.table::fwrite(variance_table, file.path(VARPART_DIR, "Variance_fractions_per_gene.tsv"), sep = "\t")
    
    violin_plot <- plotVarPart(sortCols(variance_fractions)) +
      ggtitle("Share of each gene's variance explained by each variable (all genes)")
    ggsave(file.path(VARPART_DIR, "Variance_violin.png"), violin_plot, width = 8, height = 5, dpi = 300)
    
    # Median shares (in %), all genes
    fraction_columns <- setdiff(colnames(variance_table), "Gene")
    variance_summary <- data.frame(Gene_set = "All genes",
                                   N_genes  = nrow(variance_table),
                                   t(round(100 * apply(variance_table[, fraction_columns], 2, median), 2)),
                                   check.names = FALSE)
    data.table::fwrite(variance_summary, file.path(VARPART_DIR, "Variance_summary.tsv"), sep = "\t")
    print(variance_summary, row.names = FALSE)
    
    # Top genes per variable (Residuals left out)
    top_genes <- do.call(rbind, lapply(setdiff(fraction_columns, "Residuals"), function(variable) {
      ordered <- variance_table[order(-variance_table[[variable]]), c("Gene", variable)]
      head(data.frame(Variable = variable, Gene = ordered$Gene,
                      Percent_variance = round(100 * ordered[[variable]], 2)),
           TOP_GENES_PER_VARIABLE)
    }))
    data.table::fwrite(top_genes, file.path(VARPART_DIR, "Top_genes_per_variable.tsv"), sep = "\t")
    
    summary_rows[["varpart_all"]] <- data.frame(
      Question = "How big is it?",
      Test     = "variancePartition (median % of each gene's variance), all genes",
      Result   = paste(paste0(fraction_columns, " ", unlist(variance_summary[1, fraction_columns]), "%"), collapse = "; "),
      Interpretation = "Effect size of time on the same scale as Donor, Condition, batch, Race and Age")
    
  } else {
    message("[7/9] RUN_VARIANCE_PARTITION = FALSE -- skipped.")
  }
  
  
  # =====================================================================
  # STEP 8: DOES THE SLE EFFECT CHANGE OVER PREGNANCY? (interaction)
  # =====================================================================
  # Model per gene: expression ~ Condition * Time, donor-blocked. The 4
  # interaction coefficients are each "SLE-Healthy gap at this timepoint
  # minus the gap at <16 weeks"; testing them together asks whether the
  # gap changes at all over pregnancy.
  
  design_interaction  <- model.matrix(~ Condition * Time, data = model_data)
  colnames(design_interaction) <- make.names(colnames(design_interaction))
  interaction_columns <- grep("\\.Time|:Time", colnames(design_interaction), value = TRUE)
  stopifnot(length(interaction_columns) == length(TIME_POINT_LEVELS) - 1)
  
  # The within-donor correlation from Step 4 is reused: same samples, same
  # donors, and the same model plus the interaction terms, so a new estimate
  # would be almost identical and would cost another slow pass over all genes.
  fit_interaction <- lmFit(expr, design_interaction, block = meta[[SUBJECT]],
                           correlation = consensus_correlation)
  fit_interaction <- eBayes(fit_interaction)
  
  interaction_table <- topTable(fit_interaction, coef = interaction_columns, number = Inf, sort.by = "F")
  interaction_table$Gene <- rownames(interaction_table)
  interaction_table <- interaction_table[, c("Gene", setdiff(colnames(interaction_table), "Gene"))]
  data.table::fwrite(interaction_table, file.path(INTERACTION_DIR, "Interaction_Ftest_all_genes.tsv"), sep = "\t")
  
  n_interaction <- sum(interaction_table$adj.P.Val < FDR_THRESHOLD)
  data.table::fwrite(data.frame(N_significant_genes = n_interaction,
                                Smallest_adj_P = min(interaction_table$adj.P.Val),
                                N_raw_p_below_0.05 = sum(interaction_table$P.Value < 0.05),
                                N_expected_by_chance = round(0.05 * nrow(interaction_table))),
                     file.path(INTERACTION_DIR, "Interaction_summary.tsv"), sep = "\t")
  
  message("[8/9] Condition x Time interaction: ", n_interaction, " genes at FDR < ", FDR_THRESHOLD,
          " (smallest adjusted p = ", signif(min(interaction_table$adj.P.Val), 3), ")")
  
  summary_rows[["interaction"]] <- data.frame(
    Question = "Does the SLE effect change over pregnancy?",
    Test     = "Per-gene joint F-test on the 4 Condition x Time coefficients, donor-blocked",
    Result   = paste0(n_interaction, " / ", nrow(interaction_table), " genes at FDR < ", FDR_THRESHOLD),
    Interpretation = "Genes whose SLE-Healthy gap differs between timepoints")
  
  
  # =====================================================================
  # STEP 9: ONE SUMMARY TABLE FOR THE THESIS
  # =====================================================================
  time_effect_summary <- do.call(rbind, summary_rows)
  rownames(time_effect_summary) <- NULL
  data.table::fwrite(time_effect_summary, file.path(OUTPUT_DIRECTORY, "00_Time_Effect_Summary.tsv"), sep = "\t")
  
  # Package versions, for the Methods section
  writeLines(capture.output(sessionInfo()), file.path(OUTPUT_DIRECTORY, "sessionInfo.txt"))
  
  message("[9/9] Done. Results saved under: ", OUTPUT_DIRECTORY)
  print(time_effect_summary, row.names = FALSE)
  
  # On Colab, pack the results into one zip file to download from the Files panel
  # (Colab deletes everything when the session ends).
  if (PROJECT_DIR == "/content") {
    if (file.exists("02_Results.zip")) file.remove("02_Results.zip")   # replace an older zip instead of adding to it
    utils::zip("02_Results.zip", OUTPUT_DIRECTORY)
    message("Colab: results packed into /content/02_Results.zip -- right-click it in the Files panel and Download.")
  }
}


# ==========================================================================
# ACTUALLY RUN IT
# ==========================================================================
run_time_effect_analysis()