#!/bin/bash
#==============================================================================
# Extract Failed Jobs from Error Logs
#==============================================================================
# This script scans error log files and extracts sequences and states
# for jobs that failed, writing them to a failed_jobs.log file
#
# Usage: bash extract_failed_jobs.sh
#==============================================================================

# Set base directories
BASE_DIR="/dfs9/tw/yuanmis1/mrsec/ML-MD-Peptide"
V1_DIR="${BASE_DIR}/DL_for_Peptide/NHM_DL/v1"
LOG_DIR="${V1_DIR}/logs"
FAILED_LOG="${V1_DIR}/failed_jobs.log"

# Error patterns to look for
ERROR_PATTERNS=(
    "ERROR RESUBMIT NEEDED"
    "unexpected symbol"
    "Execution halted"
    "Error:"
    "Fatal error"
)

# Initialize failed log file with header
echo "# Failed jobs log - Format: timestamp|sequence|state|error_type" > "${FAILED_LOG}"

# Counter
failed_count=0

echo "Scanning error logs for failed jobs..."
echo "Log directory: ${LOG_DIR}"
echo ""

# Loop through all error files
for err_file in "${LOG_DIR}"/nhm_*.err; do
    # Check if file exists and is readable
    if [ ! -f "$err_file" ]; then
        continue
    fi
    
    # Extract sequence and state from filename
    # Format: nhm_SEQUENCE_state.err
    filename=$(basename "$err_file" .err)
    # Remove "nhm_" prefix
    job_name="${filename#nhm_}"
    
    # Extract state (last part after last underscore)
    state="${job_name##*_}"
    # Extract sequence (everything before last underscore)
    sequence="${job_name%_${state}}"
    
    # Check corresponding output file for success message
    out_file="${LOG_DIR}/${filename}.out"
    has_success=false
    
    if [ -f "$out_file" ]; then
        if grep -q "Analysis complete!" "$out_file" 2>/dev/null; then
            has_success=true
        fi
    fi
    
    # Check if file contains any error patterns
    has_error=false
    error_type=""
    
    for pattern in "${ERROR_PATTERNS[@]}"; do
        if grep -q "$pattern" "$err_file" 2>/dev/null; then
            has_error=true
            error_type="$pattern"
            break
        fi
    done
    
    # Job is considered failed if:
    # 1. Has error patterns in error file, OR
    # 2. Does NOT have "Analysis complete!" in output file
    if [ "$has_error" = true ] || [ "$has_success" = false ]; then
        # Determine error type
        if [ "$has_error" = true ]; then
            final_error="$error_type"
        elif [ ! -f "$out_file" ]; then
            final_error="No output file"
        else
            final_error="Missing 'Analysis complete!' message"
        fi
        
        timestamp=$(date '+%Y-%m-%d %H:%M:%S')
        echo "${timestamp}|${sequence}|${state}|${final_error}" >> "${FAILED_LOG}"
        failed_count=$((failed_count + 1))
        echo "Found failed job: ${sequence} (${state}) - ${final_error}"
    fi
done

echo ""
echo "=== Extraction Complete ==="
echo "Total failed jobs found: ${failed_count}"
echo "Failed jobs logged to: ${FAILED_LOG}"
echo ""
echo "To resubmit failed jobs, run:"
echo "  bash resubmit_failed_jobs.sh"

