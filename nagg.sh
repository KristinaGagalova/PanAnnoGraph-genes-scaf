#!/bin/bash
# =============================================================================
# run_nagg.sh
#
# Node-Anchored Gene Graph (NAGG) — complete pipeline steps 1-6
#
#   Step 1: GFA → node DB + per-assembly node BEDs + node adjacency
#   Step 2: add introns to GFF3 (agat)
#   Step 3: bedtools intersect (exon + intron × nodes)
#   Step 4: build gene-node index per sample
#   Step 5: build locus graph (Jaccard clustering)
#   Step 6: output loci (GFF3 + novel_loci.tsv + PAV matrix)
#
# Usage:
#   bash run_nagg.sh \
#       --gfa         /path/to/bnapus.gfa.gz \
#       --samples_tsv samples.tsv \
#       --outdir      results/ \
#       --scripts_dir src/ \
#       --jobs        8
#
# samples.tsv (tab-separated, no header):
#   sample_name   /path/to/assembly.gff3
#
# Prerequisites on PATH:
#   python3, bedtools, gffcompare, GNU parallel
#   agat_sp_add_introns.pl  (from AGAT)
# =============================================================================

set -euo pipefail

# =============================================================================
# Defaults
# =============================================================================
GFA=""
SAMPLES_TSV=""
OUTDIR=""
SCRIPTS_DIR="."
JOBS=4
COVERAGE_ON="exon"
JACCARD_MIN=0.50
SKIP_DB=0
DB_PATH=""
DRY_RUN=0

usage() {
cat << USAGE
Usage: bash run_nagg.sh [OPTIONS]

Required:
  --gfa          PATH   GFA file (plain or .gz)
  --samples_tsv  PATH   TSV: sample_name<tab>gff3_path
  --outdir       PATH   Output directory
  --scripts_dir  PATH   Directory containing Python scripts

Optional:
  --jobs         INT    GNU parallel jobs (default: 4)
  --jaccard_min  FLOAT  Min Jaccard for same locus (default: 0.50)
  --skip_db             Skip step 1 if node DB already exists
  --db           PATH   Path to existing nodes.db (used with --skip_db)
  --dry_run             Print commands without running
  --help

USAGE
exit 0
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --gfa)         GFA="$2";          shift 2 ;;
        --samples_tsv) SAMPLES_TSV="$2";  shift 2 ;;
        --outdir)      OUTDIR="$2";       shift 2 ;;
        --scripts_dir) SCRIPTS_DIR="$2";  shift 2 ;;
        --jobs)        JOBS="$2";         shift 2 ;;
        --jaccard_min) JACCARD_MIN="$2";  shift 2 ;;
        --skip_db)     SKIP_DB=1;         shift ;;
        --db)          DB_PATH="$2";      shift 2 ;;
        --dry_run)     DRY_RUN=1;         shift ;;
        --help)        usage ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

# =============================================================================
# Validate
# =============================================================================
ERRORS=0
for var in GFA SAMPLES_TSV OUTDIR SCRIPTS_DIR; do
    [ -z "${!var}" ] && echo "ERROR: --${var,,} is required" >&2 && ERRORS=$((ERRORS+1))
done
[ $ERRORS -gt 0 ] && echo "Run with --help" >&2 && exit 1
[ ! -f "${GFA}" ]         && echo "ERROR: GFA not found: ${GFA}" >&2 && exit 1
[ ! -f "${SAMPLES_TSV}" ] && echo "ERROR: samples TSV not found: ${SAMPLES_TSV}" >&2 && exit 1

# =============================================================================
# Dependency checks
# =============================================================================
for tool in python3 bedtools parallel gffcompare agat_sp_add_introns.pl; do
    if ! command -v ${tool} &>/dev/null; then
        echo "ERROR: ${tool} not found on PATH" >&2; exit 1
    fi
    echo "${tool} found: $(command -v ${tool})"
done

# =============================================================================
# Output directories
# =============================================================================
NODE_DB_DIR="${OUTDIR}/node_db"
INTRON_GFF_DIR="${OUTDIR}/gff_with_introns"
INTERSECT_DIR="${OUTDIR}/intersect"
GENE_INDEX_DIR="${OUTDIR}/gene_indexes"
LOCI_DIR="${OUTDIR}/loci"
OUTPUT_DIR="${OUTDIR}/output"
LOG_DIR="${OUTDIR}/logs"
CHECKPOINT_DIR="${OUTDIR}/checkpoints"

mkdir -p "${NODE_DB_DIR}" "${INTRON_GFF_DIR}" "${INTERSECT_DIR}" \
         "${GENE_INDEX_DIR}" "${LOCI_DIR}" "${OUTPUT_DIR}" \
         "${LOG_DIR}" "${CHECKPOINT_DIR}"

# =============================================================================
# Helpers
# =============================================================================
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "${OUTDIR}/nagg.log"; }

run_cmd() {
    local logfile="$1"; shift
    log "CMD: $*"
    if [ "${DRY_RUN}" -eq 1 ]; then
        echo "[DRY_RUN] $*"
    else
        "$@" 2>> "${logfile}" || { echo "ERROR — see ${logfile}" >&2; exit 1; }
    fi
}

is_done()   { [ -f "${CHECKPOINT_DIR}/${1}.done" ]; }
mark_done() { echo "$(date '+%Y-%m-%d %H:%M:%S')" > "${CHECKPOINT_DIR}/${1}.done"; log "CHECKPOINT: ${1} done"; }
skip_msg()  { log "SKIP: ${1} (delete ${CHECKPOINT_DIR}/${1}.done to rerun)"; }

# =============================================================================
# Read samples TSV
# =============================================================================
SAMPLES=()
GFFS=()
while IFS=$'\t' read -r sample gff rest; do
    [[ -z "${sample}" || "${sample}" == \#* ]] && continue
    [ ! -f "${gff}" ] && echo "WARNING: GFF not found for ${sample}: ${gff}" >&2 && continue
    SAMPLES+=("${sample}")
    GFFS+=("${gff}")
done < "${SAMPLES_TSV}"

N_SAMPLES=${#SAMPLES[@]}
SAMPLES_CSV=$(IFS=','; echo "${SAMPLES[*]}")

log "====================================================="
log "NAGG pipeline — ${N_SAMPLES} samples"
log "Samples: ${SAMPLES_CSV}"
log "====================================================="

# =============================================================================
# STEP 1: GFA → node DB + node BEDs + node adjacency
# =============================================================================
log "===== STEP 1: GFA → node DB + node BEDs ====="

DB_PATH_DEFAULT="${NODE_DB_DIR}/nodes.db"

if [ "${SKIP_DB}" -eq 1 ]; then
    [ -z "${DB_PATH}" ] && DB_PATH="${DB_PATH_DEFAULT}"
    [ ! -f "${DB_PATH}" ] && echo "ERROR: --skip_db set but DB not found: ${DB_PATH}" >&2 && exit 1
    log "Skipping step 1 — using existing DB: ${DB_PATH}"
elif is_done "step1_gfa_to_bed"; then
    skip_msg "step1_gfa_to_bed"
    DB_PATH="${DB_PATH_DEFAULT}"
else
    run_cmd "${LOG_DIR}/step1_gfa_to_bed.log" \
        python3 "${SCRIPTS_DIR}/1_gfa_to_bed.py" \
            --gfa    "${GFA}" \
            --outdir "${NODE_DB_DIR}" \
            --batch  50000
    DB_PATH="${DB_PATH_DEFAULT}"
    mark_done "step1_gfa_to_bed"
fi

log "  Node DB:       ${DB_PATH}"
log "  Adjacency:     ${NODE_DB_DIR}/node_adjacency.tsv"

# =============================================================================
# STEP 2: add introns to GFF3 (per sample, parallel)
# =============================================================================
log "===== STEP 2: Add introns to GFF3 (${JOBS} parallel jobs) ====="

add_introns_one() {
    local sample="$1"
    local gff="$2"
    local out_dir="$3"
    local log_dir="$4"
    local checkpoint_dir="$5"

    local out="${out_dir}/${sample}_with_introns.gff3"
    local log_f="${log_dir}/${sample}.step2.log"
    local chk="${checkpoint_dir}/step2_introns_${sample}.done"

    if [ -f "${chk}" ] && [ -f "${out}" ]; then
        echo "[$(date '+%H:%M:%S')] SKIP introns ${sample}" >&2
        return 0
    fi

    echo "[$(date '+%H:%M:%S')] Adding introns: ${sample}" >&2

    agat_sp_add_introns.pl \
        --gff "${gff}" \
        --out "${out}" \
        2> "${log_f}"

    echo "$(date '+%Y-%m-%d %H:%M:%S')" > "${chk}"
    echo "[$(date '+%H:%M:%S')] Introns done: ${sample} → ${out}" >&2
}

export -f add_introns_one

if [ "${DRY_RUN}" -eq 1 ]; then
    for i in "${!SAMPLES[@]}"; do
        echo "[DRY_RUN] add_introns_one ${SAMPLES[$i]} ${GFFS[$i]}"
    done
else
    PARALLEL_INPUT=""
    for i in "${!SAMPLES[@]}"; do
        PARALLEL_INPUT+="${SAMPLES[$i]}\t${GFFS[$i]}\n"
    done

    printf "%b" "${PARALLEL_INPUT}" | \
        parallel --jobs "${JOBS}" \
                 --colsep '\t' \
                 --halt now,fail=1 \
                 add_introns_one {1} {2} \
                     "${INTRON_GFF_DIR}" "${LOG_DIR}" "${CHECKPOINT_DIR}"
fi

log "  Intron GFF3s: ${INTRON_GFF_DIR}/"

# =============================================================================
# STEP 3: bedtools intersect (exon + intron × node BED, per sample, parallel)
# =============================================================================
log "===== STEP 3: bedtools intersect (${JOBS} parallel jobs) ====="

intersect_one() {
    local sample="$1"
    local intron_gff_dir="$2"
    local node_db_dir="$3"
    local intersect_dir="$4"
    local log_dir="$5"
    local checkpoint_dir="$6"

    local gff="${intron_gff_dir}/${sample}_with_introns.gff3"
    local nodes_bed="${node_db_dir}/${sample}.nodes.bed"
    local out="${intersect_dir}/${sample}.intersect.bed"
    local log_f="${log_dir}/${sample}.step3.log"
    local chk="${checkpoint_dir}/step3_intersect_${sample}.done"

    if [ -f "${chk}" ] && [ -f "${out}" ]; then
        echo "[$(date '+%H:%M:%S')] SKIP intersect ${sample}" >&2
        return 0
    fi

    echo "[$(date '+%H:%M:%S')] INTERSECT ${sample}" >&2

    bedtools intersect \
        -wao \
        -a <(grep -v '^#' "${gff}" | awk '$3=="exon" || $3=="intron"') \
        -b "${nodes_bed}" \
        > "${out}" \
        2> "${log_f}"

    local n_lines
    n_lines=$(wc -l < "${out}")
    echo "$(date '+%Y-%m-%d %H:%M:%S')" > "${chk}"
    echo "[$(date '+%H:%M:%S')] INTERSECT ${sample} done — ${n_lines} lines" >&2
}

export -f intersect_one

if [ "${DRY_RUN}" -eq 1 ]; then
    for sample in "${SAMPLES[@]}"; do
        echo "[DRY_RUN] intersect_one ${sample} ..."
    done
else
    printf '%s\n' "${SAMPLES[@]}" | \
        parallel --jobs "${JOBS}" \
                 --halt now,fail=1 \
                 intersect_one {} \
                     "${INTRON_GFF_DIR}" "${NODE_DB_DIR}" \
                     "${INTERSECT_DIR}" "${LOG_DIR}" "${CHECKPOINT_DIR}"
fi

log "  Intersect files: ${INTERSECT_DIR}/"

# =============================================================================
# STEP 4: build gene-node index per sample (parallel)
# =============================================================================
log "===== STEP 4: Build gene-node index (${JOBS} parallel jobs) ====="

INVERTED_FILE="${GENE_INDEX_DIR}/node_genes.tsv"
> "${INVERTED_FILE}"

step4_one() {
    local sample="$1"
    local intersect_dir="$2"
    local gene_index_dir="$3"
    local scripts_dir="$4"
    local log_dir="$5"
    local checkpoint_dir="$6"

    local intersect="${intersect_dir}/${sample}.intersect.bed"
    local out_genes="${gene_index_dir}/${sample}.gene_node_index.json"
    local log_f="${log_dir}/${sample}.step4.log"
    local chk="${checkpoint_dir}/step4_geneindex_${sample}.done"

    if [ -f "${chk}" ] && [ -f "${out_genes}" ]; then
        echo "[$(date '+%H:%M:%S')] SKIP gene index ${sample}" >&2
        return 0
    fi

    echo "[$(date '+%H:%M:%S')] Gene-node index: ${sample}" >&2

    python3 "${scripts_dir}/2_build_gene_node_index.py" \
        --intersect    "${intersect}" \
        --sample       "${sample}" \
        --out_genes    "${out_genes}" \
        --out_inverted "${gene_index_dir}/node_genes_${sample}.tsv" \
        2> "${log_f}"

    echo "$(date '+%Y-%m-%d %H:%M:%S')" > "${chk}"
    echo "[$(date '+%H:%M:%S')] Gene-node index ${sample} done" >&2
}

export -f step4_one

if [ "${DRY_RUN}" -eq 1 ]; then
    for sample in "${SAMPLES[@]}"; do
        echo "[DRY_RUN] step4_one ${sample} ..."
    done
else
    printf '%s\n' "${SAMPLES[@]}" | \
        parallel --jobs "${JOBS}" \
                 --halt now,fail=1 \
                 step4_one {} \
                     "${INTERSECT_DIR}" "${GENE_INDEX_DIR}" \
                     "${SCRIPTS_DIR}" "${LOG_DIR}" "${CHECKPOINT_DIR}"
fi

# merge inverted indexes
log "Merging inverted indexes..."
if [ "${DRY_RUN}" -eq 0 ]; then
    cat "${GENE_INDEX_DIR}/node_genes_"*.tsv | sort -k1,1n > "${INVERTED_FILE}"
    log "  ${INVERTED_FILE} ($(wc -l < "${INVERTED_FILE}") entries)"
fi

# collect gene index + nodes bed file lists
GENE_INDEX_FILES=()
NODES_BEDS=()
for sample in "${SAMPLES[@]}"; do
    fi="${GENE_INDEX_DIR}/${sample}.gene_node_index.json"
    fb="${NODE_DB_DIR}/${sample}.nodes.bed"
    [ -f "${fi}" ] && GENE_INDEX_FILES+=("${fi}")
    [ -f "${fb}" ] && NODES_BEDS+=("${fb}")
done

# =============================================================================
# STEP 5: build locus graph
# =============================================================================
log "===== STEP 5: Build locus graph ====="

if is_done "step5_locus_graph"; then
    skip_msg "step5_locus_graph"
elif [ "${DRY_RUN}" -eq 0 ]; then
    python3 "${SCRIPTS_DIR}/3_build_locus_graph.py" \
        --gene_indexes  "${GENE_INDEX_FILES[@]}" \
        --inverted      "${INVERTED_FILE}" \
        --samples       "${SAMPLES_CSV}" \
        --out_loci      "${LOCI_DIR}/locus_graph.tsv" \
        --out_node_class "${LOCI_DIR}/node_classification.tsv" \
        --out_pav       "${LOCI_DIR}/pav_matrix.tsv" \
        --jaccard_min   "${JACCARD_MIN}" \
        2>> "${LOG_DIR}/step5.log"
    mark_done "step5_locus_graph"
fi

log "  Locus graph:   ${LOCI_DIR}/locus_graph.tsv"
log "  Node classes:  ${LOCI_DIR}/node_classification.tsv"
log "  PAV matrix:    ${LOCI_DIR}/pav_matrix.tsv"

# =============================================================================
# STEP 6: output loci
# =============================================================================
log "===== STEP 6: Output loci ====="

ADJACENCY="${NODE_DB_DIR}/node_adjacency.tsv"
if [ ! -f "${ADJACENCY}" ]; then
    log "WARNING: node_adjacency.tsv not found — creating empty placeholder"
    echo -e "node_from\tnode_to" > "${ADJACENCY}"
fi

if is_done "step6_output_loci"; then
    skip_msg "step6_output_loci"
elif [ "${DRY_RUN}" -eq 0 ]; then
    python3 "${SCRIPTS_DIR}/4_output_loci.py" \
        --loci         "${LOCI_DIR}/locus_graph.tsv" \
        --node_class   "${LOCI_DIR}/node_classification.tsv" \
        --gene_indexes "${GENE_INDEX_FILES[@]}" \
        --nodes_beds   "${NODES_BEDS[@]}" \
        --adjacency    "${ADJACENCY}" \
        --samples      "${SAMPLES_CSV}" \
        --out_dir      "${OUTPUT_DIR}" \
        2>> "${LOG_DIR}/step6.log"
    mark_done "step6_output_loci"
fi

# =============================================================================
# STEP 7: gffcompare (anchored loci only)
# =============================================================================
log "===== STEP 7: gffcompare ====="

GFF_LIST="${OUTPUT_DIR}/gff_list.txt"
ls "${OUTPUT_DIR}"/*.ref_coords.gff3 > "${GFF_LIST}"
log "  Merging $(wc -l < "${GFF_LIST}") GFF3 files"

if is_done "step7_gffcompare"; then
    skip_msg "step7_gffcompare"
elif [ "${DRY_RUN}" -eq 0 ]; then
    gffcompare \
        -o "${OUTPUT_DIR}/pangenome" \
        -i "${GFF_LIST}" \
        2>> "${LOG_DIR}/step7_gffcompare.log"
    mark_done "step7_gffcompare"
fi

# =============================================================================
# Final summary
# =============================================================================
log "====================================================="
log "NAGG PIPELINE COMPLETE"
log "====================================================="
log "Outputs:"
log "  Node DB:          ${NODE_DB_DIR}/nodes.db"
log "  Node BEDs:        ${NODE_DB_DIR}/*.nodes.bed"
log "  Node adjacency:   ${NODE_DB_DIR}/node_adjacency.tsv"
log "  Intron GFF3s:     ${INTRON_GFF_DIR}/*_with_introns.gff3"
log "  Intersect files:  ${INTERSECT_DIR}/*.intersect.bed"
log "  Gene indexes:     ${GENE_INDEX_DIR}/*.gene_node_index.json"
log "  Locus graph:      ${LOCI_DIR}/locus_graph.tsv"
log "  PAV matrix:       ${LOCI_DIR}/pav_matrix.tsv"
log "  Projected GFF3s:  ${OUTPUT_DIR}/*.ref_coords.gff3"
log "  Novel loci:       ${OUTPUT_DIR}/novel_loci.tsv"
log "  Combined GTF:     ${OUTPUT_DIR}/pangenome.combined.gtf"
log "  Tracking:         ${OUTPUT_DIR}/pangenome.tracking"
log "  Checkpoints:      ${CHECKPOINT_DIR}/*.done"
log "  Pipeline log:     ${OUTDIR}/nagg.log"
