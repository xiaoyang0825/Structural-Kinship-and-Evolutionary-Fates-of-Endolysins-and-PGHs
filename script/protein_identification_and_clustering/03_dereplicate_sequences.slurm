#!/usr/bin/env bash
#SBATCH --job-name=protein_dereplication
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=30
#SBATCH --output=dereplicate-%j.out
#SBATCH --error=dereplicate-%j.err
set -euo pipefail

# Run from the same working directory as step 01. An optional argument
# specifies the output root used for that step.
root=${1:-results}
threads=${SLURM_CPUS_PER_TASK:-30}
command -v cd-hit >/dev/null || { echo "cd-hit is missing from PATH" >&2; exit 1; }
mkdir -p "$root/dereplicated"

# Each collection has its own CD-HIT run and sequence representatives.
for group in pgh endolysin; do
    input="$root/candidates/$group.faa"
    output="$root/dereplicated/$group.faa"
    [[ -s "$input" ]] || { echo "Missing or empty FASTA: $input" >&2; exit 1; }
    cd-hit -i "$input" -o "$output" -c 0.99 -n 5 -T "$threads" -M 64000
done
