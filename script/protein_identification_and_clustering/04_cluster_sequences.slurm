#!/usr/bin/env bash
#SBATCH --job-name=protein_clustering
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --output=cluster-%j.out
#SBATCH --error=cluster-%j.err
set -euo pipefail

# Run after step 03 with the same output root.
root=${1:-results}
threads=${SLURM_CPUS_PER_TASK:-6}
command -v mmseqs >/dev/null || { echo "mmseqs is missing from PATH" >&2; exit 1; }
mkdir -p "$root/clusters"

# Keep the two collections and their temporary files separate.
for group in pgh endolysin; do
    input="$root/dereplicated/$group.faa"
    prefix="$root/clusters/$group"
    [[ -s "$input" ]] || { echo "Missing or empty FASTA: $input" >&2; exit 1; }
    mmseqs easy-cluster "$input" "$prefix" "$root/clusters/tmp_$group" \
        --min-seq-id 0.5 -c 0.9 --cov-mode 0 --threads "$threads"
done
