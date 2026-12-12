#!/usr/bin/env bash
#SBATCH --job-name=structure_tree
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=tree-%j.out
#SBATCH --error=tree-%j.err
set -euo pipefail

# Submit from the repository root after step 01 has finished for this family.
cd "${SLURM_SUBMIT_DIR:-$PWD}"
family=${1:?Specify a family name from family_members.tsv}
case "$family" in
    Ami_2|PET_M15|NLPC_P60|GH24|SLT_related|GLUCO) ;;
    *) echo "Unknown family: $family" >&2; exit 1 ;;
esac
work="results/structural_phylogeny/$family"
alignment="$work/${family}_3DiAA.concat.trimal65.fa"
partition="$work/${family}_AA3DI_partition.nex"
model="script/structural_phylogeny/matrices.nex"
for file in "$alignment" "$partition" "$model"; do
    [[ -s "$file" ]] || { echo "Missing or empty file: $file" >&2; exit 1; }
done

iqtree2 -s "$alignment" -p "$partition" -mdef "$model" \
    -B 1000 --alrt 1000 -T "${SLURM_CPUS_PER_TASK:-16}" -keep-ident \
    -pre "$work/${family}_AA3DI_trimal65_IQTREE"
