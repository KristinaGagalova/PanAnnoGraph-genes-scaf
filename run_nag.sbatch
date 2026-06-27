#!/bin/bash --login

#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=100GB #requirements may be high in case user downloads large images
#SBATCH --partition=work
#SBATCH --time=1-00:00:00
#SBATCH --account=pawsey1142
#SBATCH --mail-type=ALL
#SBATCH --export=NONE

# =============================================================================
# run_nagg.sh
# Example run of Nagg pipeline on a local machine
#
# Prerequisites (must be on PATH):
#   - bedtools
#   - GNU parallel
#   - agat
#
# Usage:
#   bash run_nagg.sbatch
# =============================================================================

module load bedtools/2.30.0--h468198e_3
module load parallel/20240822

export PATH=/scratch/pawsey1142/kgagalova/pangenomes/src/agat:$PATH

bash run_nagg.sh \
    --gfa         /scratch/pawsey1142/.../bnapus.gfa.gz \
    --samples_tsv samples.tsv \
    --outdir      results/ \
    --scripts_dir src/ \
    --jobs        8
