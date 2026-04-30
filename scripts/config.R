#==============================================================================
# Configuration File for Deep Learning NHM Pipeline
#==============================================================================
# 
# This file contains all configuration parameters for the deep learning
# NHM analysis pipeline.
#
# Author: Generated for DL pipeline
# Date: 2025-10-03
#==============================================================================

# Base directories (adjust for your system)
# Point to the ML-MD project root on this machine
BASE_DIR <- "/Users/song/Documents/Research/HPC/dfs2/mrsec/ML-MD-Peptide"
# Functions are available locally in the v1 directory
FUNCTIONS_FILE <- paste0(BASE_DIR, "/DL_for_Peptide/NHM_DL/v1/peptide_nhm_functions.R")

# Data directories for different sequence types within ML-MD project
DATA_DIRS <- list(
  "2mer" = paste0(BASE_DIR, "/Dipeptide/"),
  "3mer" = paste0(BASE_DIR, "/Tripeptide/"),
  "4mer" = paste0(BASE_DIR, "/Tetrapeptide/"),
  "default" = BASE_DIR
)

# Output directories (store under DL_for_Peptide/NHM_DL)
OUTPUT_DIR <- paste0(BASE_DIR, "/DL_for_Peptide/NHM_DL/out")
LOG_DIR <- paste0(OUTPUT_DIR, "/logs")

# Note: No global residue names needed - each network has homogeneous nodes

# Standardized ERGM terms for consistent output across all sequences
STANDARD_ERGM_TERMS <- c(
  "edges",                    # Basic edge term (always included)
  "kstar2",                   # 2-stars
  "triangle",                 # Triangles
  "isolates",                 # Isolated nodes
  "components",               # Number of components
  "deg0", "deg1",             # Degree 0 and degree 1 terms
  "esp0", "esp1", "esp2",     # Edgewise shared partners
  "gwesp_0.05", "gwesp_0.25", "gwesp_0.5", "gwesp_1.0", "gwesp_2.0",  # GWESP terms
  "gwdegree_0.5", "gwdegree_1.0", "gwdegree_2.0"  # GW degree terms
  # Residue-specific terms removed - not needed for single node type networks:
  # "nodematch_Resname", "nodematch_Resname_CSH", "nodematch_Resname_CSSC",
  # "deg0_Resname_CSH", "deg0_Resname_CSSC", "deg1_Resname_CSH", "deg1_Resname_CSSC",
  # "degcor"  # Degree correlation - may not be necessary
)

# Model fitting parameters
MODEL_PARAMS <- list(
  thin = 1e3,                 # MCMC thinning interval (reduced for speed)
  subphases = 3,              # SA subphases (reduced for speed)
  train_ratio = 0.8,          # Training set proportion
  improvement_threshold = 2,   # Minimum deviance improvement for term inclusion
  max_terms = 10,             # Maximum number of terms to include
  verbose = FALSE             # Suppress verbose output
)

# Amino acid codes
AMINO_ACIDS <- c("C", "A", "R", "N", "D", "E", "Q", "G", "H", "I", "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V")

# Candidate terms by sequence type
CANDIDATE_TERMS <- list(
  "base" = c(
    'kstar(2)',
    'isolates',
    'components',
    'degree(0)',              # Degree 0 (isolated nodes alternative)
    'degree(1)'               # Degree 1 (pendant nodes)
  ),
  
  "length_2_plus" = c(
    'esp(0)', 'esp(1)',
    'gwesp(0.25,fixed=TRUE)',
    'gwesp(0.5,fixed=TRUE)'
  ),
  "length_3_plus" = c(
    'triangle',
    'esp(2)',
    'gwesp(1,fixed=TRUE)',
    'gwdegree(0.5,fixed=TRUE)'
  ),
  "length_4_plus" = c(
    'gwdegree(1.0,fixed=TRUE)',
    'gwdegree(2.0,fixed=TRUE)'
  )
)

# SLURM job parameters
SLURM_PARAMS <- list(
  time = "20:00:00",          # Job time limit
  nodes = 1,                  # Number of nodes
  ntasks = 1,                 # Number of tasks
  cpus_per_task = 4,          # CPUs per task
  memory = "16G",             # Memory per job
  partition = "standard"      # SLURM partition
)

# File naming patterns for network data
NETWORK_FILE_PATTERNS <- c(
  "{sequence}_networks.rda",
  "{sequence}_1node.rda",
  "nets_{sequence}.rda",
  "networks_{sequence}.Rdata"
)
