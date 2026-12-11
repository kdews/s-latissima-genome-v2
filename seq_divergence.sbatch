#!/bin/bash
#SBATCH -J seq_divergence
#SBATCH -o %x_logs/%x_%j.log
#SBATCH -p main
#SBATCH --mem=15gb
#SBATCH --time=05:00:00

# Script variables
# Extract job name from script
if [[ -n ${SLURM_JOB_NAME:-} ]]; then
  job_name="$SLURM_JOB_NAME"
elif [[ -n ${BASH_SOURCE[0]:-} && ${BASH_SOURCE[0]} != "bash" ]]; then
  job_name="$(basename "${BASH_SOURCE[0]}")"
  job_name="${job_name%%.*}"
else
  job_name="seq_divergence"
fi
scripts_dir="s-latissima-genome-v2/" # scripts directory
outdir="$job_name" # output directory

# Help message
if [[ $1 == "-h" ]] || [[ $1 == "--help" ]]
then
  echo "\
Extracts individual and merged PAF files from chromosome alignments.
Requires output directory from cactus-pangenome (cactusDir) as input.
Usage: sbatch $job_name.sbatch

Required input:
  minlen   minimum length to filter contigs out below

Output:
  $outdir
  ├── $(basename "$out_md5")      expected md5 of FASTQs parsed ENA TSV
  └── <ENA_ID>.fastq.gz         locally downloaded FASTQs

Requires:
 - R v4.6.0 (https://www.r-project.org/)"
  exit 0
fi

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

# Create output directory
mkdir -p "$outdir"

# Print date and time
echo
date +"$date_fmt"

