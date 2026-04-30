#!/bin/bash
#==============================================================================
# Clean Submitted Jobs Log
#==============================================================================
# 
# This script cleans up submitted_jobs.log by removing entries where:
# - Job is not currently running
# - No CSV file exists for that sequence and state
#
# For entries with .out or .err files, prints sequence and state for review.
#
# Usage: bash clean_submitted_jobs_log.sh
#
# Author: Generated for NHM pipeline
# Date: 2025-11-13
#==============================================================================

# Set base directories
BASE_DIR="/dfs9/tw/yuanmis1/mrsec/ML-MD-Peptide"
V1_DIR="${BASE_DIR}/DL_for_Peptide/NHM_DL/v1"
JOB_LOG_FILE="${V1_DIR}/submitted_jobs.log"
OUTPUT_DIR="${V1_DIR}/out/NHM_out"
LOG_DIR="${V1_DIR}/logs"

# Backup original log file
BACKUP_FILE="${JOB_LOG_FILE}.backup.$(date +%Y%m%d_%H%M%S)"
cp "${JOB_LOG_FILE}" "${BACKUP_FILE}"
echo "Backed up log file to: ${BACKUP_FILE}"

# Create temporary files
TEMP_LOG=$(mktemp)
TEMP_TO_REMOVE=$(mktemp)
TEMP_TO_CHECK=$(mktemp)

# Initialize counters
total_entries=0
removed_entries=0
kept_entries=0
with_logs=0

echo "=== Cleaning Submitted Jobs Log ==="
echo ""

# Process each line in the log file
while IFS='|' read -r timestamp sequence state job_id; do
    # Skip header and empty lines
    if [[ "$timestamp" =~ ^# ]] || [[ -z "$sequence" ]]; then
        echo "$timestamp|$sequence|$state|$job_id" >> "${TEMP_LOG}"
        continue
    fi
    
    total_entries=$((total_entries + 1))
    
    # Check if job is still running or pending
    job_active=false
    job_state=$(squeue -j "$job_id" --format="%T" --noheader 2>/dev/null)
    if [[ -n "$job_state" ]]; then
        # Job is in queue (running, pending, etc.)
        if echo "$job_state" | grep -qE "RUNNING|PENDING|CONFIGURING"; then
            job_active=true
        fi
    fi
    
    # Check if CSV file exists
    csv_file="${OUTPUT_DIR}/${state}/${sequence}_nhm_parameters.csv"
    csv_exists=false
    if [[ -f "$csv_file" ]]; then
        csv_exists=true
    fi
    
    # Check if log files exist
    out_file="${LOG_DIR}/nhm_${sequence}_${state}.out"
    err_file="${LOG_DIR}/nhm_${sequence}_${state}.err"
    has_logs=false
    if [[ -f "$out_file" ]] || [[ -f "$err_file" ]]; then
        has_logs=true
        echo "${sequence}|${state}" >> "${TEMP_TO_CHECK}"
        with_logs=$((with_logs + 1))
    fi
    
    # Decision: Keep entry if job is active (running/pending) OR CSV exists
    # Remove entry if job is not active AND no CSV exists
    if [[ "$job_active" == true ]] || [[ "$csv_exists" == true ]]; then
        # Keep this entry
        echo "${timestamp}|${sequence}|${state}|${job_id}" >> "${TEMP_LOG}"
        kept_entries=$((kept_entries + 1))
    else
        # Remove this entry (not active and no CSV)
        echo "${timestamp}|${sequence}|${state}|${job_id}" >> "${TEMP_TO_REMOVE}"
        removed_entries=$((removed_entries + 1))
    fi
    
done < "${JOB_LOG_FILE}"

# Replace original log file with cleaned version
mv "${TEMP_LOG}" "${JOB_LOG_FILE}"

# Print summary
echo "=== Summary ==="
echo "Total entries processed: ${total_entries}"
echo "Entries kept: ${kept_entries}"
echo "Entries removed: ${removed_entries}"
echo "Entries with log files (to check): ${with_logs}"
echo ""

# Print sequences with log files for review
if [[ -s "${TEMP_TO_CHECK}" ]]; then
    echo "=== Sequences with .out or .err files (for review) ==="
    sort -u "${TEMP_TO_CHECK}" | while IFS='|' read -r seq state; do
        echo "  ${seq} (${state})"
    done
    echo ""
fi

# Print removed entries summary
if [[ -s "${TEMP_TO_REMOVE}" ]]; then
    echo "=== Removed Entries Summary ==="
    echo "First 10 removed entries:"
    head -10 "${TEMP_TO_REMOVE}" | while IFS='|' read -r ts seq st jid; do
        echo "  ${seq} (${st}) - Job ${jid}"
    done
    if [[ $(wc -l < "${TEMP_TO_REMOVE}") -gt 10 ]]; then
        echo "  ... and $((removed_entries - 10)) more"
    fi
    echo ""
fi

# Clean up temp files
rm -f "${TEMP_TO_REMOVE}" "${TEMP_TO_CHECK}"

echo "Cleaning complete!"
echo "Original log backed up to: ${BACKUP_FILE}"
echo "Cleaned log saved to: ${JOB_LOG_FILE}"

