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
# example_run_local.sh
# Example run of PanAnnoGraph pipeline on a local machine
#
# Prerequisites (must be on PATH):
#   - bedtools
#   - gffcompare
#   - GNU parallel
#   - python3
#
# Usage:
#   bash example_run_local.sh
# =============================================================================

module load bedtools/2.30.0--h468198e_3
module load parallel/20240822

export PATH=/scratch/pawsey1142/kgagalova/pangenomes/src/gffcompare-0.12.10.Linux_x86_64:$PATH

set -euo pipefail

# ---- paths — edit these ----
GFA=../../../../build-pangenomes/minigraph-cactus-orig2/brassicaPangenome/final/bnapus.gfa.gz
SAMPLES_TSV=samples.tsv
OUTDIR=results/
SCRIPTS_DIR=src/

# ---- run ----
bash panannograph.sh \
    --gfa          ${GFA} \
    --samples_tsv  ${SAMPLES_TSV} \
    --outdir       ${OUTDIR} \
    --scripts_dir  ${SCRIPTS_DIR} \
    --coverage_on  exon \
    --feature      exon \
    --level        mRNA \
    --min_coverage 0.8 \
    --min_identity 0.0 \
    --jobs         6 \
    --skip_db \
    --db results/node_db/nodes.db
