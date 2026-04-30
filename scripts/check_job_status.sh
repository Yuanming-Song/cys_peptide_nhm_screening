#!/bin/bash
#==============================================================================
# Check Job Status Summary
#==============================================================================
# This script counts how many jobs completed successfully vs failed,
# excluding jobs that are still running.
#
# Usage: bash check_job_status.sh
#==============================================================================

# Set base directories
BASE_DIR="/dfs9/tw/yuanmis1/mrsec/ML-MD-Peptide"
V1_DIR="${BASE_DIR}/DL_for_Peptide/NHM_DL/v1"
LOG_DIR="${V1_DIR}/logs"

# Get list of currently running job IDs
echo "Checking for running jobs..."
RUNNING_JOBS=$(squeue -u $USER -h -o %i 2>/dev/null || echo "")

# Initialize counters
total_jobs=0
successful_jobs=0
failed_jobs=0
running_jobs=0
no_output_jobs=0

# Arrays to store job details
declare -a successful_list
declare -a failed_list

echo ""
echo "Scanning output files in ${LOG_DIR}..."
echo ""

# Loop through all output files
for out_file in "${LOG_DIR}"/nhm_*.out; do
    # Check if file exists
    if [ ! -f "$out_file" ]; then
        continue
    fi
    
    total_jobs=$((total_jobs + 1))
    
    # Extract job name from filename (e.g., nhm_C_F_dimer.out -> nhm_C_F_dimer)
    filename=$(basename "$out_file" .out)
    job_name="${filename#nhm_}"
    
    # Extract sequence and state
    state="${job_name##*_}"
    sequence="${job_name%_${state}}"
    
    # Check if job is still running by looking for job ID in submitted_jobs.log
    # and checking if that job ID is in squeue
    is_running=false
    if [ -f "${V1_DIR}/submitted_jobs.log" ]; then
        job_id=$(grep "|${sequence}|${state}|" "${V1_DIR}/submitted_jobs.log" 2>/dev/null | tail -1 | awk -F'|' '{print $4}')
        if [ -n "$job_id" ] && echo "$RUNNING_JOBS" | grep -q "^${job_id}$"; then
            is_running=true
            running_jobs=$((running_jobs + 1))
        fi
    fi
    
    # Skip if job is still running
    if [ "$is_running" = true ]; then
        continue
    fi
    
    # Check for success message (both old and new formats)
    if grep -q "Analysis complete!" "$out_file" 2>/dev/null; then
        successful_jobs=$((successful_jobs + 1))
        successful_list+=("${sequence}_${state}")
    else
        # Check if output file is empty or doesn't exist
        if [ ! -s "$out_file" ]; then
            no_output_jobs=$((no_output_jobs + 1))
            failed_list+=("${sequence}_${state} (no output)")
        else
            failed_jobs=$((failed_jobs + 1))
            failed_list+=("${sequence}_${state}")
        fi
    fi
done

# Print summary
echo "================================================================================"
echo "JOB STATUS SUMMARY"
echo "================================================================================"
echo "Total output files found:     ${total_jobs}"
echo "  - Still running:            ${running_jobs}"
echo "  - Completed successfully:   ${successful_jobs}"
echo "  - Failed/incomplete:        ${failed_jobs}"
echo "  - No output:                ${no_output_jobs}"
echo ""
echo "Completed jobs (excluding running):"
echo "  - Successful: ${successful_jobs}"
echo "  - Failed:     $((failed_jobs + no_output_jobs))"
echo "================================================================================"

# Optionally print lists (commented out to avoid clutter)
# Uncomment if you want to see the lists
if [ ${#successful_list[@]} -gt 0 ] || [ ${#failed_list[@]} -gt 0 ]; then
    echo ""
    read -p "Show detailed lists? (y/n): " show_details
    if [ "$show_details" = "y" ]; then
        echo ""
        echo "=== Successful Jobs ==="
        printf '%s\n' "${successful_list[@]}" | head -20
        if [ ${#successful_list[@]} -gt 20 ]; then
            echo "... and $(( ${#successful_list[@]} - 20 )) more"
        fi
        
        echo ""
        echo "=== Failed/Incomplete Jobs ==="
        printf '%s\n' "${failed_list[@]}" | head -20
        if [ ${#failed_list[@]} -gt 20 ]; then
            echo "... and $(( ${#failed_list[@]} - 20 )) more"
        fi
    fi
fi

echo ""
echo "To extract and resubmit failed jobs, run:"
echo "  bash extract_failed_jobs.sh"
echo "  bash resubmit_failed_jobs.sh"

