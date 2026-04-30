#!/usr/bin/env Rscript
#==============================================================================
# High-Throughput Sequence NHM Analysis for Deep Learning (Monomer Simulations)
#==============================================================================
# 
# This script processes individual peptide sequences to extract NHM parameters
# for deep learning applications using monomer simulation data. It:
# 1. Determines sequence length and cysteine positions
# 2. Loads edgelist data from monomer simulations
# 3. Takes the later half of frames and splits into train/test/gof sets
# 4. Converts edgelists to network objects
# 5. Fits NHM model with standardized terms
# 6. Outputs parameters in standardized format
#
# Usage: Rscript sequence_nhm_analysis.R <sequence> <output_file>
# Example: Rscript sequence_nhm_analysis.R "CA" results.csv
#
# Author: Generated for DL pipeline
# Date: 2025-10-03
#==============================================================================

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  cat("Usage: Rscript sequence_nhm_analysis.R <sequence> <state>\n")
  cat("Example: Rscript sequence_nhm_analysis.R 'C_F' monomer\n")
  cat("Example: Rscript sequence_nhm_analysis.R 'C_F' dimer\n")
  cat("Example: Rscript sequence_nhm_analysis.R 'C_F_A' monomer\n")
  quit(status = 1)
}

sequence <- args[1]
state <- args[2]

# Validate state
if (!state %in% c("monomer", "dimer")) {
  cat("ERROR: state must be 'monomer' or 'dimer', got:", state, "\n")
  quit(status = 1)
}

# Set R library path
.libPaths(c("/dfs9/tw/yuanmis1/R_libs", .libPaths()))

# Load required libraries
suppressMessages({
  library(sna)
  library(ergm)
  library(ergm.components)
  library(ergm.multi)
  library(parallel)
  library(network)
})

# Set base paths for ML-MD project on DFS
base_dir <- "/dfs9/tw/yuanmis1/mrsec/ML-MD-Peptide"
script_dir <- paste0(base_dir, "/DL_for_Peptide/NHM_DL/v1/")
functions_file <- paste0(script_dir, "scripts/NHM/peptide_nhm_functions.R")

# Determine output file path based on sequence and state
# Output directory structure: out/NHM_out/{state}/{sequence}_nhm_parameters.csv
output_dir <- paste0(script_dir, "out/NHM_out/", state, "/")
output_file <- paste0(output_dir, sequence, "_nhm_parameters.csv")

# Source the modified NHM functions (for single node type networks)
if (file.exists(functions_file)) {
  source(functions_file)
} else {
  cat("ERROR: Cannot find functions file:", functions_file, "\n")
  quit(status = 1)
}

#==============================================================================
# SEQUENCE ANALYSIS FUNCTIONS
#==============================================================================

#' Analyze peptide sequence properties
#' @param seq Character string representing the peptide sequence
#' @return List with sequence properties
analyze_sequence <- function(seq) {
  # Handle both formats: with underscores (C_F) or without (CA)
  if (grepl("_", seq)) {
    # Split by underscore to get actual residues (handles formats like "C_F" or "C_F_A")
    residues <- strsplit(seq, "_")[[1]]
  } else {
    # No underscore: treat each character as a residue (for backward compatibility)
    residues <- strsplit(seq, "")[[1]]
  }
  seq_length <- length(residues)
  
  # Find cysteine positions (assuming C represents cysteine)
  cys_positions <- which(residues == "C")
  n_cys <- length(cys_positions)
  
  # Determine sequence type
  seq_type <- paste0(seq_length, "mer")
  
  list(
    sequence = seq,
    length = seq_length,
    type = seq_type,
    cys_positions = cys_positions,
    n_cys = n_cys,
    chars = residues
  )
}

#' Determine data directory based on sequence properties
#' @param seq_info List from analyze_sequence()
#' @param state Character string: "monomer" or "dimer"
#' @return Character path to data directory
get_data_directory <- function(seq_info, state = "monomer") {
  if (seq_info$type == "2mer") {
    data_dir <- paste0(base_dir, "/Edgelist/Dipeptide/", state, "/")
  } else if (seq_info$type == "3mer") {
    data_dir <- paste0(base_dir, "/Edgelist/Tripeptide/", state, "/")
  } else if (seq_info$type == "4mer") {
    data_dir <- paste0(base_dir, "/Edgelist/Tetrapeptide/", state, "/")
  } else {
    data_dir <- paste0(base_dir, "/Edgelist/")
  }
  
  return(data_dir)
}

#' Load edgelist data for sequence
#' @param seq_info List from analyze_sequence()
#' @param data_dir Character path to data directory
#' @param state Character string: "monomer" or "dimer"
#' @return List of edgelist matrices
load_sequence_edgelists <- function(seq_info, data_dir, state) {
  # For dimer files, use _single_node.rda version
  # For monomer files, use regular .rda version
  if (state == "dimer") {
    filename <- paste0(seq_info$sequence, "_single_node.rda")
  } else {
    filename <- paste0(seq_info$sequence, ".rda")
  }
  file_path <- paste0(data_dir, filename)
  
  if (!file.exists(file_path)) {
    cat("ERROR: Edgelist file not found:", file_path, "\n")
    return(NULL)
  }
  
  cat("Loading edgelist from:", file_path, "\n")
  load(file_path)
  
  # Check if edgelist object exists
  if (!exists("edgelist")) {
    cat("ERROR: 'edgelist' object not found in file\n")
    return(NULL)
  }
  
  cat("Loaded", length(edgelist), "frames from edgelist\n")
  return(edgelist)
}

#' Convert edgelist to network object
#' @param edgelist_matrix Matrix with 3 columns (source, target, weight)
#' @param n_nodes Number of nodes in the network
#' @param sequence Character string representing the peptide sequence
#' @return Network object
edgelist_to_network <- function(edgelist_matrix, n_nodes, sequence) {
  # Create empty network
  net <- network.initialize(n_nodes, directed = FALSE)
  
  # Add edges (columns 1 and 2 are source and target)
  if (nrow(edgelist_matrix) > 0) {
    add.edges(net, tail = edgelist_matrix[, 1], head = edgelist_matrix[, 2])
  }
  
  # Set homogeneous node attributes
  set.vertex.attribute(net, "Resname", rep(sequence, n_nodes))
  set.vertex.attribute(net, "Index", 1:n_nodes)
  set.vertex.attribute(net, "Resid", 1:n_nodes)
  
  return(net)
}

#' Convert edgelist data to network objects
#' @param edgelists List of edgelist matrices
#' @param sequence Character string representing the peptide sequence
#' @return List of network objects
convert_edgelists_to_networks <- function(edgelists, sequence) {
  cat("Converting", length(edgelists), "edgelists to networks\n")
  
  networks <- list()
  n_nodes <- attr(edgelists[[1]], "n")  # Get number of nodes from first frame
  
  for (i in 1:length(edgelists)) {
    networks[[i]] <- edgelist_to_network(edgelists[[i]], n_nodes, sequence)
  }
  
  cat("Converted to", length(networks), "network objects with", n_nodes, "nodes each\n")
  return(networks)
}

#' Split frames into train/test/gof sets using later half
#' @param edgelists List of edgelist matrices
#' @return List with train, test, and gof sets
split_frames_for_analysis <- function(edgelists) {
  n_frames <- length(edgelists)
  
  # Take the later half of frames
  later_half_start <- ceiling(n_frames / 2)
  later_frames <- edgelists[later_half_start:n_frames]
  n_later_frames <- length(later_frames)
  
  cat("Using", n_later_frames, "frames from later half (frames", later_half_start, "to", n_frames, ")\n")
  
  # Split into train/test/gof (60/20/20)
  set.seed(12345)  # For reproducibility
  indices <- sample(1:n_later_frames)
  
  n_train <- floor(0.6 * n_later_frames)
  n_test <- floor(0.2 * n_later_frames)
  n_gof <- n_later_frames - n_train - n_test
  
  train_indices <- indices[1:n_train]
  test_indices <- indices[(n_train + 1):(n_train + n_test)]
  gof_indices <- indices[(n_train + n_test + 1):n_later_frames]
  
  result <- list(
    train = later_frames[train_indices],
    test = later_frames[test_indices],
    gof = later_frames[gof_indices],
    train_indices = train_indices,
    test_indices = test_indices,
    gof_indices = gof_indices
  )
  
  cat("Split: train =", length(result$train), ", test =", length(result$test), ", gof =", length(result$gof), "\n")
  return(result)
}

#==============================================================================
# STANDARDIZED ERGM TERMS FOR DL
#==============================================================================

# Candidate terms for model selection
cand<-c(
  'kstar(2)',
  'isolates',
  'dimers',
  'degree(0)',
  'degree(1)',
  'gwdegree(0.25,fixed=TRUE)',
  'gwdegree(0.5,fixed=TRUE)',
  'gwdegree(1,fixed=TRUE)',
  'gwdegree(2,fixed=TRUE)',
  'components',
  'compsizesum(pow=2)',
  'esp(0)',
  'esp(1)',
  'esp(2)',
  'nsp(1)',
  'nsp(2)',
  'gwesp(0.05,fixed=TRUE)',
  'gwesp(0.25,fixed=TRUE)',
  'gwesp(0.5,fixed=TRUE)',
  'gwesp(0.75,fixed=TRUE)',
  'gwesp(2,fixed=TRUE)',
  'gwesp(1,fixed=TRUE)'
)

#' Convert cand terms to clean column names for output
#' @return Character vector of output column names
get_output_columns <- function() {
  # Convert cand terms to clean column names
  # Always include edges as first column
  output_cols <- c("edges")
  
  # Map cand terms to output column names
  for (term in cand) {
    col_name <- gsub("[()]", "_", term)  # Replace () with _
    col_name <- gsub(",", "", col_name)   # Remove commas
    col_name <- gsub("fixed=TRUE", "fixed", col_name)  # Simplify fixed=TRUE
    col_name <- gsub("pow=2", "pow2", col_name)  # Simplify pow=2
    col_name <- gsub(" ", "", col_name)  # Remove spaces
    if (!col_name %in% output_cols) {
      output_cols <- c(output_cols, col_name)
    }
  }
  
  return(output_cols)
}

#' Convert fitted terms to output format using cand terms
#' @param fitted_terms Character vector of fitted term names
#' @param coefficients Named numeric vector of coefficients
#' @return Named numeric vector with output column names
standardize_coefficients <- function(fitted_terms, coefficients) {
  # Get output columns based on cand
  output_cols <- get_output_columns()
  
  # Initialize output with zeros
  std_coefs <- setNames(rep(0, length(output_cols)), output_cols)
  
  # Check inputs
  if (is.null(fitted_terms) || length(fitted_terms) == 0) {
    cat("Warning: No fitted terms provided, returning zeros\n")
    return(std_coefs)
  }
  
  if (is.null(coefficients) || length(coefficients) == 0) {
    cat("Warning: No coefficients provided, returning zeros\n")
    return(std_coefs)
  }
  
  # Ensure coefficients is a named vector
  if (is.null(names(coefficients))) {
    cat("Warning: Coefficients have no names, using fitted_terms as names\n")
    if (length(coefficients) == length(fitted_terms)) {
      names(coefficients) <- fitted_terms
    } else {
      cat("ERROR: Length mismatch between coefficients and fitted_terms\n")
      return(std_coefs)
    }
  }
  
  # Map fitted terms to output columns
  for (term in fitted_terms) {
    if (is.na(term) || term == "") next
    
    # Convert term to output column name
    col_name <- map_term_to_output_column(term)
    
    # Check if term exists in coefficients
    if (term %in% names(coefficients)) {
      if (col_name %in% names(std_coefs)) {
        std_coefs[col_name] <- coefficients[term]
      } else {
        cat("Warning: Output column '", col_name, "' not in output columns\n", sep="")
      }
    } else {
      cat("Warning: Term '", term, "' not found in coefficients\n", sep="")
    }
  }
  
  return(std_coefs)
}

#' Map fitted term names to output column names (based on cand format)
#' @param term Character string of fitted term name
#' @return Character string of output column name
map_term_to_output_column <- function(term) {
  # Handle "N(1)~edges" format from ergmPool
  if (grepl("N\\(.*\\)~edges", term) || grepl("^edges", term)) return("edges")
  
  # Handle simple terms that don't need conversion (no trailing underscore)
  if (term == "isolates") return("isolates")
  if (term == "dimers") return("dimers")
  if (term == "components") return("components")
  
  # Handle compsizesum.pow.2 -> compsizesum_pow2_ (from ergmPool output)
  if (grepl("^compsizesum\\.pow\\.2", term)) return("compsizesum_pow2_")
  
  # Handle ergmPool output formats and convert to match get_output_columns format
  # Examples: "degree1" -> "degree_1_", "gwdeg.fixed.2" -> "gwdegree_2fixed_", "esp0" -> "esp_0_"
  
  # Handle degree terms: "degree1" -> "degree_1_"
  if (grepl("^degree([0-9]+)$", term)) {
    num <- gsub("^degree", "", term)
    return(paste0("degree_", num, "_"))
  }
  
  # Handle gwdegree terms: "gwdeg.fixed.0.5" -> "gwdegree_0.5fixed_"
  if (grepl("^gwdeg\\.fixed\\.", term)) {
    num <- gsub("^gwdeg\\.fixed\\.", "", term)
    return(paste0("gwdegree_", num, "fixed_"))
  }
  
  # Handle esp terms: "esp0" -> "esp_0_"
  if (grepl("^esp([0-9]+)$", term)) {
    num <- gsub("^esp", "", term)
    return(paste0("esp_", num, "_"))
  }
  
  # Handle nsp terms: "nsp1" -> "nsp_1_"
  if (grepl("^nsp([0-9]+)$", term)) {
    num <- gsub("^nsp", "", term)
    return(paste0("nsp_", num, "_"))
  }
  
  # Handle gwesp terms: "gwesp.fixed.1" -> "gwesp_1fixed_"
  if (grepl("^gwesp\\.fixed\\.", term)) {
    num <- gsub("^gwesp\\.fixed\\.", "", term)
    return(paste0("gwesp_", num, "fixed_"))
  }
  
  # Handle kstar: "kstar2" -> "kstar_2_"
  if (grepl("^kstar([0-9]+)$", term)) {
    num <- gsub("^kstar", "", term)
    return(paste0("kstar_", num, "_"))
  }
  
  # Handle other terms - convert to output column format (same as get_output_columns)
  col_name <- gsub("[()]", "_", term)  # Replace () with _
  col_name <- gsub("\\.", "_", col_name)  # Replace . with _
  col_name <- gsub(",", "", col_name)   # Remove commas
  col_name <- gsub("fixed=TRUE", "fixed", col_name)  # Simplify fixed=TRUE
  col_name <- gsub("pow=2", "pow2", col_name)  # Simplify pow=2
  col_name <- gsub(" ", "", col_name)  # Remove spaces
  # Only add trailing underscore if the original term had parentheses or special formatting
  # Simple terms like "isolates" and "dimers" should not get trailing underscores
  if (grepl("[()]", term) || grepl("fixed", term) || grepl("pow", term)) {
    if (!grepl("_$", col_name)) col_name <- paste0(col_name, "_")
  }
  
  return(col_name)
}

#==============================================================================
# MAIN ANALYSIS FUNCTION
#==============================================================================

#' Perform NHM analysis for a single sequence
#' @param sequence Character string representing the peptide sequence
#' @return Data frame with standardized results
analyze_sequence_nhm <- function(sequence) {
  cat("=== Analyzing sequence:", sequence, "===\n")
  
  # Analyze sequence properties
  seq_info <- analyze_sequence(sequence)
  cat("Sequence type:", seq_info$type, "\n")
  cat("Cysteine positions:", paste(seq_info$cys_positions, collapse = ", "), "\n")
  
  # Determine data directory
  data_dir <- get_data_directory(seq_info, state)
  cat("Data directory:", data_dir, "\n")
  cat("State:", state, "\n")
  
  # Load edgelist data
  edgelists <- load_sequence_edgelists(seq_info, data_dir, state)
  
  if (is.null(edgelists)) {
    cat("ERROR: Could not load edgelist data for sequence:", sequence, "\n")
    # Return row with zeros
    output_cols <- get_output_columns()
    result_row <- data.frame(sequence = sequence, t(setNames(rep(0, length(output_cols)), output_cols)))
    return(result_row)
  }
  
  cat("Loaded", length(edgelists), "frames from edgelist\n")
  
  # Split frames into train/test/gof using later half
  frame_split <- split_frames_for_analysis(edgelists)
  
  # Convert edgelists to networks
  nets_train <- convert_edgelists_to_networks(frame_split$train, sequence)
  nets_test <- convert_edgelists_to_networks(frame_split$test, sequence)
  
  class(nets_train) <- "network.list"
  class(nets_test) <- "network.list"
  
  # Define candidate terms for this sequence type
  candidate_terms <- get_candidate_terms(seq_info)
  
  # Fit NHM model using forward selection
  tryCatch({
    best_model <- fit_sequence_model(candidate_terms, nets_train, nets_test)
    
    # Extract coefficients and standardize
    coefficients <- best_model$coef
    fitted_terms <- names(coefficients)
    
    # Check if coefficients have names
    if (is.null(fitted_terms) || length(fitted_terms) == 0) {
      # If no names, try to infer from model structure
      cat("Warning: Coefficients have no names, attempting to infer...\n")
      if (length(coefficients) > 0) {
        # First coefficient should be edges
        fitted_terms <- c("edges")
        if (length(coefficients) > 1) {
          # Try to get term names from the model
          if (!is.null(best_model$terms) && length(best_model$terms) > 0) {
            fitted_terms <- c("edges", best_model$terms)
          } else {
            fitted_terms <- c("edges", paste0("term", 2:length(coefficients)))
          }
        }
        names(coefficients) <- fitted_terms
      } else {
        stop("Model has no coefficients")
      }
    }
    
    # Debug: print coefficient names
    cat("Fitted terms:", paste(fitted_terms, collapse=", "), "\n")
    cat("Coefficient names:", paste(names(coefficients), collapse=", "), "\n")
    cat("Number of coefficients:", length(coefficients), "\n")
    
    std_coefs <- standardize_coefficients(fitted_terms, coefficients)
    
    # Create result row
    result_row <- data.frame(sequence = sequence, t(std_coefs))
    
    cat("Successfully fitted model with", length(fitted_terms), "terms\n")
    return(result_row)
    
  }, error = function(e) {
    cat("ERROR in model fitting:", e$message, "\n")
    # Return row with zeros
    output_cols <- get_output_columns()
    result_row <- data.frame(sequence = sequence, t(setNames(rep(0, length(output_cols)), output_cols)))
    return(result_row)
  })
}

#' Get candidate terms based on sequence properties
#' @param seq_info List from analyze_sequence()
#' @return Character vector of candidate terms
get_candidate_terms <- function(seq_info) {
  # Use the global candidate terms list
  # Note: nodematch terms removed since there's only one node type per network
  return(cand)
}

#' Fit NHM model with forward selection
#' @param candidate_terms Character vector of candidate terms
#' @param nets_train Training networks
#' @param nets_test Test networks
#' @return Fitted model object
fit_sequence_model <- function(candidate_terms, nets_train, nets_test) {
  # Simplified forward selection for speed
  # Start with baseline model
  cat("Fitting baseline model (edges only)...\n")
  tryCatch({
    best_model <- ergmPool(c(), train = nets_train, test = nets_test, 
                          thin = 1e3, subphases = 3, verbose = FALSE)
    cat("Baseline model fitted successfully\n")
    cat("Model structure:", paste(names(best_model), collapse=", "), "\n")
    
    # Check if deviance.test exists
    if (is.null(best_model$deviance.test)) {
      cat("Warning: deviance.test is NULL, using default value\n")
      best_dev <- Inf
    } else {
      best_dev <- best_model$deviance.test
      cat("Baseline deviance:", best_dev, "\n")
    }
  }, error = function(e) {
    cat("ERROR in baseline model fitting:", e$message, "\n")
    stop(e)
  })
  
  selected_terms <- c()
  
  # Forward selection loop
  for (term in candidate_terms) {
    cat("Testing term:", term, "\n")
    
    tryCatch({
      test_terms <- c(selected_terms, term)
      test_model <- ergmPool(test_terms, train = nets_train, test = nets_test,
                           thin = 1e3, subphases = 3, verbose = FALSE)
      
      # Check if improvement (lower deviance is better)
      if (test_model$deviance.test < best_dev - 2) {  # Require improvement of at least 2 units
        cat("  -> Improvement! Adding term\n")
        best_model <- test_model
        best_dev <- test_model$deviance.test
        selected_terms <- test_terms
      } else {
        cat("  -> No improvement\n")
      }
      
    }, error = function(e) {
      cat("  -> Error fitting term:", e$message, "\n")
    })
  }
  
  return(best_model)
}

#==============================================================================
# MAIN EXECUTION
#==============================================================================

cat("Starting NHM analysis for sequence:", sequence, "\n")
cat("State:", state, "\n")
cat("Output file:", output_file, "\n")

# Ensure output directory exists
output_dir <- dirname(output_file)
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  cat("Created output directory:", output_dir, "\n")
}

# Perform analysis with error handling
result <- tryCatch({
  analyze_sequence_nhm(sequence)
}, error = function(e) {
  # Write error to stderr immediately
  write("ERROR RESUBMIT NEEDED", file = stderr())
  write(paste("ERROR in analysis:", e$message), file = stderr())
  flush(stderr())
  stop(e)
})

# Write results (only if analysis succeeded)
if (!inherits(result, "try-error") && !is.null(result)) {
  tryCatch({
    if (file.exists(output_file)) {
      # Append to existing file
      write.table(result, file = output_file, sep = ",", row.names = FALSE, 
                  col.names = FALSE, append = TRUE)
    } else {
      # Create new file with header
      write.table(result, file = output_file, sep = ",", row.names = FALSE, 
                  col.names = TRUE, append = FALSE)
    }
    
    # Write success message - use cat() instead of write() to avoid parsing issues
    cat("Analysis complete! Results written to output file.\n")
    flush(stdout())
  }, error = function(e) {
    write("ERROR RESUBMIT NEEDED", file = stderr())
    write(paste("ERROR writing results:", e$message), file = stderr())
    flush(stderr())
    quit(status = 1)
  })
} else {
  write("ERROR RESUBMIT NEEDED", file = stderr())
  flush(stderr())
  quit(status = 1)
}
