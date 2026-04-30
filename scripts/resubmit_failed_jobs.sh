#!/bin/bash
#==============================================================================
# Resubmit Failed Jobs
#==============================================================================
# This script reads failed_jobs.log and resubmits jobs for sequences
# that previously failed
#
# Usage: bash resubmit_failed_jobs.sh
#==============================================================================

# Set base directories
BASE_DIR="/dfs9/tw/yuanmis1/mrsec/ML-MD-Peptide"
V1_DIR="${BASE_DIR}/DL_for_Peptide/NHM_DL/v1"
SCRIPT_DIR="${V1_DIR}/scripts/NHM"
OUTPUT_DIR="${V1_DIR}/out"
MONOMER_DIR="${OUTPUT_DIR}/monomer"
DIMER_DIR="${OUTPUT_DIR}/dimer"
LOG_DIR="${V1_DIR}/logs"
FAILED_LOG="${V1_DIR}/failed_jobs.log"
JOB_LOG_FILE="${V1_DIR}/submitted_jobs.log"

# Check if failed log exists
if [ ! -f "${FAILED_LOG}" ]; then
    echo "ERROR: Failed jobs log not found: ${FAILED_LOG}"
    echo "Please run extract_failed_jobs.sh first"
    exit 1
fi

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
    
    # Determine CSV file path and remove it if it exists
    local csv_file=""
    if [ "$state" == "monomer" ]; then
        csv_file="${MONOMER_DIR}/${sequence}_nhm_parameters.csv"
    else
        csv_file="${DIMER_DIR}/${sequence}_nhm_parameters.csv"
    fi
    
    # Remove CSV file if it exists (might be incomplete/corrupted from failed job)
    if [ -f "$csv_file" ]; then
        rm -f "$csv_file"
        echo "  Removed existing CSV file: ${csv_file}"
    fi
    
    local job_name="nhm_${sequence}_${state}"
    local output_file="${LOG_DIR}/${job_name}.out"
    local error_file="${LOG_DIR}/${job_name}.err"
    
    # Submit job directly using sbatch with inline script
    local job_output=$(sbatch << EOF
#!/bin/bash
#SBATCH --job-name=${job_name}
#SBATCH --account=dtobias_lab
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=${output_file}
#SBATCH --error=${error_file}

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
    
    echo "  Resubmitted: ${job_name} (Job ID: ${job_id})"
}

# Main processing
echo "=== Resubmitting Failed Jobs ==="
echo "Reading from: ${FAILED_LOG}"
echo ""

# Counters
total_failed=0
resubmitted=0
skipped=0

# Read failed log file (skip header line)
while IFS='|' read -r timestamp sequence state error_type; do
    # Skip header and empty lines
    if [[ "$timestamp" == "#"* ]] || [[ -z "$sequence" ]]; then
        continue
    fi
    
    total_failed=$((total_failed + 1))
    
    # Check if job was already resubmitted
    if check_job_submitted "$sequence" "$state"; then
        echo "Skipping ${sequence} (${state}): Already submitted"
        skipped=$((skipped + 1))
        continue
    fi
    
    # Resubmit the job
    echo "Resubmitting: ${sequence} (${state}) - Error: ${error_type}"
    submit_job "$sequence" "$state"
    resubmitted=$((resubmitted + 1))
    
    # Small delay to avoid overwhelming scheduler
    sleep 0.1
done < "${FAILED_LOG}"

echo ""
echo "=== Resubmission Complete ==="
echo "Total failed jobs in log: ${total_failed}"
echo "Jobs resubmitted: ${resubmitted}"
echo "Jobs skipped (already submitted): ${skipped}"
echo ""
echo "Monitor jobs with: squeue -u \$USER"

