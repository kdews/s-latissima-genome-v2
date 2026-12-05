#!/bin/bash
#SBATCH -J sdr_plot
#SBATCH -o %x_logs/%x_%j.log
#SBATCH --time=01:00:00
#SBATCH --mem=10g
#SBATCH --cpus-per-task=8

# Script variables
# Extract job name from script
if [[ -n ${SLURM_JOB_NAME:-} ]]; then
  job_name="$SLURM_JOB_NAME"
elif [[ -n ${BASH_SOURCE[0]:-} && ${BASH_SOURCE[0]} != "bash" ]]; then
  job_name="$(basename "${BASH_SOURCE[0]}")"
  job_name="${job_name%%.*}"
else
  job_name="sdr_plot"
fi
rscript="sdr_plot.R" # R script to run
scripts_dir="s-latissima-genome-v2" # scripts directory
[[ -d "$scripts_dir" ]] && rscript="$scripts_dir/$rscript"

# Help message
show_help () {
  echo "\
Compares YGS and sex-biased read depth results to identify candidate SDR regions.

Usage: sbatch $job_name.sbatch <ygs_out> <depth_out> [outdir] [assembly.fai]

Input:
  ygs_out       YGS target_U or target_V output directory for one genome
  depth_out     depth output directory for the same genome
  outdir        output directory (optional; defaults to $scripts_dir)
  assembly.fai  matching assembly FASTA index (optional)

Output:
  Paginated YGS/depth PDFs, candidate PDF, Short-sequence plots, and TSV tables.
  Output subdirectories are configured in sdr_plot.R.

Requires:
 - R with tidyverse (dplyr >= 1.1.1) and DNAcopy

Create sdr_plot_logs before submitting directly; sdr_id.sbatch creates it automatically."
}
if [[ ${1:-} == "-h" ]] || [[ ${1:-} == "--help" ]]; then
  show_help
  exit 0
elif [[ "$#" -lt 2 || "$#" -gt 4 ]]; then
  echo "Error: 2 required positional arguments and up to 2 optional arguments."
  echo
  show_help
  exit 1
fi

# Catch status codes in pipes
set -o pipefail

# Print Slurm job information
[[ -n "${SLURM_JOB_ID:-}" ]] && echo "\
==========================================
SLURM_JOB_ID = $SLURM_JOB_ID
SLURM_JOB_NODELIST = ${SLURM_JOB_NODELIST:-}
TMPDIR = ${TMPDIR:-}
=========================================="

# Print date and time
date_fmt="%-I:%M:%S %p (%a %d %b %Y)" # date format
date +"$date_fmt"
echo

# Input
ygs_out="$1" # YGS target output directory
depth_out="$2" # depth output directory
outdir="${3:-$scripts_dir}" # output directory (optional)
[[ -d "$ygs_out" ]] || { echo "Missing YGS directory: $ygs_out" >&2; exit 1; }
[[ -d "$depth_out" ]] || { echo "Missing depth directory: $depth_out" >&2; exit 1; }
[[ -r "$rscript" ]] || { echo "Cannot read R script: $rscript" >&2; exit 1; }

# Analyze outputs
# Load R module
module --latest load r || exit 1
Rscript --version || exit 1
# Run Rscript and preserve its exit status for Slurm
set -x
Rscript "$rscript" "$ygs_out" "$depth_out" "$outdir" || exit 1
{ set +x; } 2>/dev/null

# Print date and time
date +"$date_fmt"
echo