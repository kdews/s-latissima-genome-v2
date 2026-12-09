#!/bin/bash
#SBATCH -J orthofinder
#SBATCH -o %x_logs/%x_%j.log
#SBATCH -p gpu
#SBATCH --mem=40g
#SBATCH --time=05:00:00
#SBATCH --cpus-per-task=32

# Script variables
# Extract job name from script
if [[ -n ${SLURM_JOB_NAME:-} ]]; then
  job_name="$SLURM_JOB_NAME"
elif [[ -n ${BASH_SOURCE[0]:-} && ${BASH_SOURCE[0]} != "bash" ]]; then
  job_name="$(basename "${BASH_SOURCE[0]}")"
  job_name="${job_name%%.*}"
else
  job_name="orthofinder"
fi
outdir="${job_name}_results" # main output directory
r_script="${job_name}.R" # analysis Rscript
scripts_dir="s-latissima-genome-v2" # scripts directory
# Prepend scripts_dir
[[ -d "$scripts_dir" ]] && r_script="$scripts_dir/$r_script"

# Help message
show_help () {
  echo "\
Takes as input protein FASTAs intended for OrthoFinder.

Usage: sbatch ${job_name}.sbatch <in_tsv>

Output:
  $outdir/
  └── <label>/
      ├── /           # (if reads provided)
      ├── /
      └── /

Requires: 
 - OrthoFinder (https://github.com/OrthoFinder/OrthoFinder)"
}
if [[ "$1" = "-h" || "$1" = "--help" ]]
then
  show_help
  exit 0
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

# Load conda
module purge
cond="$HOME/.conda_for_sbatch.sh"
if [[ -f "$cond" ]]; then
  source "$cond"
else
  echo "Error sourcing $cond"
  exit 1
fi

# Print date and time
date_fmt="%-I:%M:%S %p (%a %d %b %Y)" # date format
date +"$date_fmt"
echo

# Parallelization
# Low-mem threads
thr_t="$SLURM_CPUS_PER_TASK"
# High-mem threads
thr_a="$(( SLURM_CPUS_PER_TASK / 8 ))"

# Input
if [[ -z "$1" ]]; then
  if [[ -f "$scripts_dir/genomes_metadata.tsv" ]]; then
    in_tsv="$scripts_dir/genomes_metadata.tsv"
  else
    in_tsv="genomes_metadata.tsv"
  fi
else
  in_tsv="$1"
fi
if [[ -f "$in_tsv" ]]; then
  echo "Using TSV: $in_tsv"
  # Assembly labels
  mapfile -t labels < <(grep -v "#" "$in_tsv" | cut -f1)
  mapfile -t pretty_labels < <(grep -v "#" "$in_tsv" | cut -f2)
  echo "Found ${#labels[@]} assembly labels."
else
  echo "Error: input TSV ($in_tsv) not found."
  exit 1
fi
echo

# Create OrthoFinder protein FASTA directory
mkdir -p -v "$outdir"
# Generate translated FASTAs
conda activate gffread
for i in "${!labels[@]}"; do
  label="${labels[i]}"
  annot="annotations/$label.gff3"
  genome="assemblies/$label.fa"
  cds="annotations/$label.cds.fna"
  prot="annotations/$label.prot.faa"
  if [[ -f "$annot" && -f "$genome" ]]; then
    echo "Translating FASTAs for ${pretty_labels[i]}..."
    gffread -v -S "$annot" -g "$genome" -x "$cds" -y "$prot" || exit 1
    # Copy protein FASTAs to OrthoFinder directory
    set -x
    cp -v -u "$prot" "$outdir/$label.prot.faa"
    { set +x; } 2>/dev/null
  fi
done
conda deactivate
echo

# Check existing directory for log of completed OrthoFinder run
ortho_out="${outdir}/OrthoFinder"
[[ -d "$ortho_out" ]] && mapfile -t log < <(ls -t "${ortho_out}"/Results*/Log.txt)
for i in "${!log[@]}"; do
  if [[ -f "${log[i]}" ]] && grep -q "OrthoFinder run completed" "${log[i]}"; then
    echo "Found previous successful run: ${log[i]}"
    res_dir="${log[i]%%"Log.txt"}"
    echo "Skipping OrthoFinder step, using results in: $res_dir"
    break
  fi
done
if [[ -z "$res_dir" ]]; then
  # Run OrthoFinder
  echo
  conda activate orthofinder3
  orthofinder -v || exit 1
  set -x
  orthofinder -t "$thr_t" -a "$thr_a" -f "$outdir" || exit 1
  { set +x; } 2>/dev/null
  conda deactivate
  mapfile -t res_list < <(ls -t "${ortho_out}"/Results*/)
  res_dir="${res_list[0]}"
fi

# # Load R module
# module --latest load r || exit 1
# Rscript --version || exit 1

# # Run analysis of OrthoFinder results in R
# cmd="Rscript $r_script $in_tsv ${ortho_out}/ $res_dir $ragout_dir Saccharina_latissima $scripts_dir"
# echo "$cmd"
# $cmd

# Print date and time
date +"$date_fmt"
echo