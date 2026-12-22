"""
==============================================================================
configurations.py
-----------------------------------------------------------------------------
WHAT THIS FILE DOES:
  It contains all the commands for configured parameters, paths, or column names
  that you will need to have imported for the main pipeline script to run.

  The rest of the scripts then write  `from configurations import *` so they
  do not have to repeat all of these import lines.

WHERE THIS FILE MUST BE SAVED:
  In the same directory as sle_pipeline.py, otherwise the imports 
  from/to other scripts will not work.
=============================================================================
"""

# (stdlib Path is for filesystem paths; everything else lives in requirements.py)
from pathlib import Path
from typing import Tuple

# Paths 
# --------
# Path() handles the spaces and brackets in the folder names natively.
CODE_DIR     = Path(__file__).resolve().parent      # CODE_DIR = 05_ML_Pipeline/01_Code
PIPELINE_DIR = CODE_DIR.parent                       # PIPELINE_DIR = 05_ML_Pipeline
OUTPUT_DIR   = PIPELINE_DIR / "02_Output"

# Colour palette definition
# --------------------------
CB_BLUE   = "#0072B2"             # for the SLE class / primary curve
CB_ORANGE = "#E69F00"             # for healthy / comparator 
CB_GREY   = "#999999"             # Grey is for null distributions / context


# File names/paths 
# ------------------
INPUT_FILE   = "00_ML_Input_File.tsv"
PIPELINE_LOG = "03_pipeline_log.txt"

DATA_PATH    = PIPELINE_DIR / INPUT_FILE
FIGURES_DIR  = OUTPUT_DIR             # no separate "figures" subfolder - figures save straight into 02_Output
LOG_PATH     = OUTPUT_DIR / PIPELINE_LOG


# Metadata columns
# ------------------
SAMPLE_ID_COL        = "SampleID"
DONOR_ID_COL         = "DonorID"
LABEL_COL            = "Condition"        
LABEL_TEXT_COL       = "Condition_label"
TIMEPOINT_COL        = "Timepoint"
TIMEPOINT_LABEL_COL  = "Time_label"


METADATA_COLUMNS: Tuple[str, ...] = (                       # for helper_functions.py
    SAMPLE_ID_COL,
    DONOR_ID_COL,
    LABEL_COL,
    LABEL_TEXT_COL,
    TIMEPOINT_COL,
    TIMEPOINT_LABEL_COL,
)


# Reproducibility 
# -----------------------
SEED = 42


# Splits 
# ------------------------
HOLDOUT_FRACTION    = 0.20
N_OUTER_FOLDS   = 5
N_INNER_FOLDS   = 5
N_REPEATS       = 1


# Feature selectors 
# --------------------
FS_METHODS = ("mrmr", "lasso", "elasticnet", "svm_rfe", "rf", "boruta")   # to feed data into the benchmarking

LASSO_C_VALUES = (0.001, 0.01, 0.1, 1.0, 10.0)      # C is the official scikit-learn name for the regularisation strength
ELASTICNET_C_VALUES = (0.001, 0.01, 0.1, 1.0, 10.0)
ELASTICNET_L1_RATIOS = (0.2, 0.5, 0.8)
RF_IMPORTANCE_TREES = 300
SVM_RFE_STEP = 1
SVM_RFE_MIN_FEATURES = 2
SVM_RFE_INNER_FOLDS = 3
BORUTA_MAX_ITER = 100       


# Classifiers - Hyperparameter Tuning
# -------------------------------------

CLASSIFIERS = ("svm", "logreg", "rf", "xgboost", "nb", "knn")

LR_C_VALUES         = (0.001, 0.01, 0.1, 1.0, 10.0)
SVM_C_VALUES        = (0.1, 1.0, 10.0)
SVM_GAMMA_VALUES    = ("scale", "auto")
RF_DEPTH_VALUES     = (None, 5, 10)
RF_LEAF_VALUES      = (1, 2, 5)
XGB_DEPTH_VALUES    = (3, 5, 7)
XGB_LEARN_VALUES       = (0.01, 0.05, 0.1)
XGB_N_ESTIMATORS    = (100, 200, 300)
NB_VAR_SMOOTHING    = (1e-9, 1e-8, 1e-7)
KNN_NEIGHBORS       = (3, 5, 7, 9)

# Per-fold bootstrap RF stability filter 
# ---------------------------------------------
FOLD_BOOTSTRAP_ITERATIONS = 400
FOLD_BOOTSTRAP_TREES = 200    # meaning RF trees
FOLD_BOOTSTRAP_TOP_PERCENTILE = 20    # keep top 80% by RF importance per iter
FOLD_STABILITY_THRESHOLD = 0.70   # gene must be in top-80% in >=70% of iterations
FOLD_STABLE_FALLBACK_TOP_N = 20     # if too few pass, take top-20 by frequency
FOLD_MIN_STABLE_GENES = 5      # below this, use the fallback


# Final-panel bootstrap stability column 
# -------------------------------------------
N_BOOTSTRAP = 200
FINAL_STABILITY_THRESHOLD = 0.80
FINAL_PEARSON_THRESHOLD = 0.90


# Held-out evaluation 
# -------------------------------------
N_PERMUTATIONS         = 200
N_HOLDOUT_BOOTSTRAP    = 200


# DEG on the training donors (dream, run in R)
# ----------------------------------------------
# sle_pipeline.py calls the R script below through Rscript, right after the
# donor split. Only the training donors' samples are written out for it, so
# the held-out donors can never influence which genes are chosen.

# Full path to Rscript.exe on your computer. To find it, run this in the
# RStudio Console and paste what it prints between the quotes below:
#   normalizePath(file.path(R.home("bin"), "Rscript.exe"))
RSCRIPT_PATH = r"C:\Program Files\R\R-4.6.1\bin\x64\Rscript.exe"

DREAM_SCRIPT = CODE_DIR / "DEG_with_dream.R"          # the R script, saved next to this file

# dream model (decision D1, settled): time_point as a covariate, donor as a random effect
#   True  -> ~ 0 + Condition + time_point + (1 | Donor_id)   <- chosen
#   False -> ~ 0 + Condition + (1 | Donor_id)
# ("0 +" only means the model has no separate intercept, so SLE and Healthy each get
#  their own average and the SLE-minus-Healthy contrast is written explicitly. It is the
#  same model as ~ Condition + time_point + (1 | Donor_id).)
DEG_INCLUDE_TIME = True

# Cut-offs for the candidate genes (same as the old Method C)
DEG_FDR_THRESHOLD   = 0.05
DEG_LOGFC_THRESHOLD = 1.0       # |log2 fold change| must be above this

# Reuse saved dream results, to save time (dream takes hours).
# True: if 02_Output already holds dream results made on EXACTLY the same training
# samples with the same model (checked against 01_dream_settings.json), they are
# reused and dream is not run again. If the samples or DEG_INCLUDE_TIME changed,
# dream runs again automatically. The cut-offs below are applied in Python, so
# changing them never needs a new dream run.
# False: always run dream again.
REUSE_SAVED_DEG = True

# Files written in 02_Output (prefix 01_, since this step belongs to the split stage)
DEG_SAMPLES_PATH    = OUTPUT_DIR / "01_dream_training_samples.tsv"    # training samples + metadata given to R
DEG_EXPRESSION_PATH = OUTPUT_DIR / "01_dream_training_expression.tsv" # temporary, deleted after dream finishes
DEG_RESULTS_PATH    = OUTPUT_DIR / "01_dream_full_results.tsv"        # one row per gene, written by R
DEG_SETTINGS_PATH   = OUTPUT_DIR / "01_dream_settings.json"           # what the saved results were made with
DEG_CANDIDATES_PATH = OUTPUT_DIR / "01_dream_candidate_genes.csv"     # genes passing the cut-offs
