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

module load bedtools/2.30.0--h468198e_3
module load parallel/20240822

bash run_gene_pav.sh \
    --nodes_db    results/node_db/nodes.db \
    --nodes_dir   results/node_db/ \
    --samples_tsv samples.tsv \
    --outdir      results/gene_pav/ \
    --scripts_dir src/ \
    --batch_size  50000
