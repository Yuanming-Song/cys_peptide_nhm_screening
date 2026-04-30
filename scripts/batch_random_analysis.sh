#!/bin/bash
#==============================================================================
# Random Batch NHM Analysis for Deep Learning
#==============================================================================
# 
# This script randomly generates peptide sequences and submits NHM analysis jobs
# for sequences that don't already have results.
#
# Usage: bash batch_random_analysis.sh [num_sequences]
# Example: bash batch_random_analysis.sh 10
#
# Author: Generated for DL pipeline
# Date: 2025-11-12
#==============================================================================

# Get number of sequences to generate (default 10)
NUM_SEQUENCES=${1:-10}

# Set base directories
BASE_DIR="/dfs9/tw/yuanmis1/mrsec/ML-MD-Peptide"
V1_DIR="${BASE_DIR}/DL_for_Peptide/NHM_DL/v1"
SCRIPT_DIR="${V1_DIR}/scripts/NHM"
OUTPUT_DIR="${V1_DIR}/out"
MONOMER_DIR="${OUTPUT_DIR}/NHM_out/monomer"
DIMER_DIR="${OUTPUT_DIR}/NHM_out/dimer"
LOG_DIR="${V1_DIR}/logs"
JOB_LOG_FILE="${V1_DIR}/submitted_jobs.log"

# Create output directories
mkdir -p "${MONOMER_DIR}"
mkdir -p "${DIMER_DIR}"
mkdir -p "${LOG_DIR}"

# Initialize job log file if it doesn't exist
if [ ! -f "${JOB_LOG_FILE}" ]; then
    echo "# Job submission log - Format: timestamp|sequence|state|job_id" > "${JOB_LOG_FILE}"
fi

# Amino acid codes (excluding C since it's placed separately)
AMINO_ACIDS=("A" "R" "N" "D" "E" "Q" "G" "H" "I" "L" "K" "M" "F" "P" "S" "T" "W" "Y" "V")
NUM_AA=${#AMINO_ACIDS[@]}

# Sequence lengths and their weights
# Weights: 19^(length-1) normalized
LENGTHS=(2 3 4)
WEIGHTS=(0.001330672 0.037924152 0.960745176)

echo "=== Random Batch NHM Analysis ==="
echo "Number of sequences to generate: ${NUM_SEQUENCES}"
echo "Output directories:"
echo "  Monomer: ${MONOMER_DIR}"
echo "  Dimer: ${DIMER_DIR}"
echo ""

# Function to generate random sequence length based on weights
# Weights: length * 19^(length-1) normalized
generate_length() {
    local rand=$(awk "BEGIN {srand(); print rand()}")
    local cumsum=0
    
    # Check each length with cumulative probability
    for i in 0 1 2; do
        cumsum=$(awk "BEGIN {print $cumsum + ${WEIGHTS[$i]}}")
        local result=$(awk "BEGIN {if ($rand <= $cumsum) print 1; else print 0}")
        if [ "$result" = "1" ]; then
            echo ${LENGTHS[$i]}
            return
        fi
    done
    echo 4  # Default to 4 if something goes wrong
}

# Function to generate random sequence with exactly one C
generate_sequence() {
    local length=$1
    local c_pos=$2
    
    # Amino acids without C (to ensure only one C)
    local NON_C_AA=("A" "R" "N" "D" "Q" "E" "G" "H" "I" "L" "K" "M" "F" "P" "S" "T" "W" "Y" "V")
    local NUM_NON_C=${#NON_C_AA[@]}
    
    local sequence=""
    for ((i=1; i<=length; i++)); do
        if [ $i -eq $c_pos ]; then
            sequence="${sequence}C"
        else
            # Use non-C amino acids to ensure exactly one C
            local rand_idx=$((RANDOM % NUM_NON_C))
            sequence="${sequence}${NON_C_AA[$rand_idx]}"
        fi
        
        # Add underscore separator (except for last position)
        if [ $i -lt $length ]; then
            sequence="${sequence}_"
        fi
    done
    
    # Verify exactly one C (safety check)
    local c_count=$(echo "$sequence" | tr -cd 'C' | wc -c)
    if [ "$c_count" -ne 1 ]; then
        echo "ERROR: Generated sequence has $c_count C residues, expected 1: $sequence" >&2
        return 1
    fi
    
    echo "$sequence"
}

# Function to check if job completed successfully
check_job_success() {
    local sequence=$1
    local state=$2
    
    local job_name="nhm_${sequence}_${state}"
    local output_file="${LOG_DIR}/${job_name}.out"
    
    # Check if output file exists and contains success message
    if [ -f "$output_file" ]; then
        if grep -q "Analysis complete!" "$output_file" 2>/dev/null; then
            return 0  # Job completed successfully
        fi
    fi
    
    return 1  # Job not completed successfully
}

# Function to check if job was already submitted (by checking log file)
check_job_submitted() {
    local sequence=$1
    local state=$2
    
    # Check if sequence and state combination exists in log file
    if grep -q "^[0-9].*|${sequence}|${state}|" "${JOB_LOG_FILE}" 2>/dev/null; then
        return 0  # Job already submitted
    else
        return 1  # Job not submitted
    fi
}

# Function to submit job
submit_job() {
    local sequence=$1
    local state=$2
    
    local job_name="nhm_${sequence}_${state}"
    local output_file="${LOG_DIR}/${job_name}.out"
    local error_file="${LOG_DIR}/${job_name}.err"
    
    # Read nodes to avoid file
    local avoid_file="${BASE_DIR}/Tetrapeptide/MARTINI_util_script/nodes_to_avoid_gromacs"
    local exclude_nodes=""
    if [[ -r "$avoid_file" ]]; then
        exclude_nodes=$(paste -sd, "$avoid_file")
    fi
    
    # Build sbatch command with exclude nodes if available
    local sbatch_cmd=(
        sbatch
        --job-name="${job_name}"
        --account=dtobias_lab
        --partition=standard
        --nodes=1
        --ntasks-per-node=1
        --cpus-per-task=8
        --mem=32G
        --time=48:00:00
        --output="${output_file}"
        --error="${error_file}"
    )
    
    # Add exclude nodes if available
    if [[ -n "$exclude_nodes" ]]; then
        sbatch_cmd+=(--exclude="${exclude_nodes}")
    fi
    
    # Submit job directly using sbatch with inline script
    local job_output=$("${sbatch_cmd[@]}" << EOF
#!/bin/bash
module load R
cd ${SCRIPT_DIR}
if ! Rscript sequence_nhm_analysis.R "${sequence}" "${state}"; then
    echo "ERROR RESUBMIT NEEDED" >&2
    exit 1
fi
EOF
)
    
    # Extract job ID from sbatch output (format: "Submitted batch job 12345")
    local job_id=$(echo "$job_output" | awk '{print $4}')
    
    # Log the job submission
    local timestamp=$(date '+%Y-%m-%d %H:%M:%S')
    echo "${timestamp}|${sequence}|${state}|${job_id}" >> "${JOB_LOG_FILE}"
    
    echo "  Submitted: ${job_name} (Job ID: ${job_id})"
}

# Main loop
sequences_generated=0
attempts=0
max_attempts=$((NUM_SEQUENCES * 100))  # Prevent infinite loops

while [ $sequences_generated -lt $NUM_SEQUENCES ] && [ $attempts -lt $max_attempts ]; do
    attempts=$((attempts + 1))
    
    # Generate random sequence length
    length=$(generate_length)
    
    # Generate random C position (1 to length)
    c_pos=$((RANDOM % length + 1))
    
    # Generate sequence
    sequence=$(generate_sequence $length $c_pos)
    
    # Check if jobs were already submitted
    monomer_submitted=false
    dimer_submitted=false
    
    if check_job_submitted "$sequence" "monomer"; then
        monomer_submitted=true
    fi
    
    if check_job_submitted "$sequence" "dimer"; then
        dimer_submitted=true
    fi
    
    # If both jobs already submitted, skip and try again
    if [ "$monomer_submitted" = true ] && [ "$dimer_submitted" = true ]; then
        echo "Sequence ${sequence}: Both jobs already submitted, skipping..."
        continue
    fi
    
    # Submit jobs for missing states
    sequences_generated=$((sequences_generated + 1))
    echo "Sequence ${sequences_generated}: ${sequence} (length=${length}, C at position ${c_pos})"
    
    if [ "$monomer_submitted" = false ]; then
        submit_job "$sequence" "monomer"
    else
        echo "  Monomer job already submitted, skipping"
    fi
    
    if [ "$dimer_submitted" = false ]; then
        submit_job "$sequence" "dimer"
    else
        echo "  Dimer job already submitted, skipping"
    fi
    echo ""
    
    # Small delay to avoid overwhelming scheduler
    sleep 0.1
done

if [ $attempts -ge $max_attempts ]; then
    echo "WARNING: Reached maximum attempts (${max_attempts}). Generated ${sequences_generated} sequences."
fi

echo "=== Batch Submission Complete ==="
echo "Total sequences processed: ${sequences_generated}"
echo "Total attempts: ${attempts}"
echo ""
echo "Monitor jobs with: squeue -u \$USER"
echo "Check results in: ${OUTPUT_DIR}"

