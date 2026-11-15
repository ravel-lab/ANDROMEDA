#!/bin/bash
# Example SLURM array job: one `ANDROMEDA map` per sample.
#
# samples.tsv: one line per sample, tab-separated:
#   <sample_name>  <fastq>[,<fastq>...]
# Submit with: sbatch --array=1-$(wc -l < samples.tsv) slurm_map_array.sh
#
#SBATCH --job-name=ANDROMEDA_map
#SBATCH --chdir=.
#SBATCH --export=ALL
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=32G
#SBATCH --output=logs/ANDROMEDA_map-%A-%a.out
#SBATCH --error=logs/ANDROMEDA_map-%A-%a.err
##SBATCH --account=YOUR_ACCOUNT

set -euo pipefail

SAMPLES=samples.tsv
DB=/path/to/ANDROMEDA_DB          # database folder (index + annotation tables)
OUTDIR=outs
TMPDIR_MAP=/path/to/scratch/tmp    # room for one sorted BAM per running job

line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLES")
sample=$(cut -f1 <<< "$line")
IFS=',' read -ra fastqs <<< "$(cut -f2 <<< "$line")"

ANDROMEDA map \
    -r "${fastqs[@]}" \
    --db "$DB" \
    -s "$sample" \
    -o "$OUTDIR" \
    --tmp-dir "$TMPDIR_MAP" \
    -t "${SLURM_CPUS_PER_TASK:-8}"
