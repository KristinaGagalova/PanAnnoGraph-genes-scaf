#!/bin/bash
# =============================================================================
# run_pangenome_annotation.sh
#
# Brassica napus pangenome annotation pipeline
# Uses GNU parallel for per-sample steps
#
# Steps:
#   1. BUILD_PAV_DB   — GFA → SQLite DB + per-assembly node BEDs (once)
#   2. INTERSECT      — bedtools intersect per sample (parallel)
#   3. AGGREGATE_COV  — gene coverage TSV per sample (parallel)
#   4. PROJECT        — project genes to reference coords per sample (parallel)
#   5. GFFCOMPARE     — merge all projected GFFs (once)
#   6. PAV_SUMMARY    — core/accessory PAV matrix (once)
#
# Usage:
#   bash run_pangenome_annotation.sh --help
#   bash run_pangenome_annotation.sh \
#       --gfa         /path/to/bnapus.gfa.gz \
#       --samples_tsv samples.tsv \
#       --outdir      results/ \
#       --scripts_dir scripts/ \
#       (gffcompare must be on PATH — load module or singularity exec before running)
#
# samples.tsv (tab-separated, no header, lines starting with # ignored):
#   sample_name   /path/to/assembly.gff
#
# =============================================================================

set -euo pipefail

# =============================================================================
# Defaults
# =============================================================================
GFA=""
SAMPLES_TSV=""
OUTDIR=""
SCRIPTS_DIR="."

COVERAGE_ON="exon"
FEATURE="exon"
LEVEL="mRNA"
MIN_COVERAGE=0.8
MIN_IDENTITY=0.0
JOBS=4            # GNU parallel jobs (number of samples to run in parallel)
SKIP_DB=0         # set to 1 to skip BUILD_PAV_DB if already done
DB_PATH=""        # path to existing nodes.db (only used when SKIP_DB=1)
DRY_RUN=0         # set to 1 to print commands without running

usage() {
cat << USAGE
Usage: bash run_pangenome_annotation.sh [OPTIONS]

Required:
  --gfa         PATH    GFA file (plain or .gz)
  --samples_tsv PATH    TSV: sample_name<tab>gff_path
  --outdir      PATH    Output directory
  --scripts_dir PATH    Directory containing Python scripts

Optional:
  --coverage_on STR     CDS or exon (default: exon)
  --feature     STR     Feature type to project (default: exon)
  --level       STR     mRNA or gene (default: mRNA)
  --min_coverage FLOAT  Min coverage to include gene (default: 0.8)
  --min_identity FLOAT  Min identity to include gene (default: 0.0)
  --jobs        INT     GNU parallel jobs (default: 4)
  --skip_db             Skip BUILD_PAV_DB step (DB already exists)
  --db          PATH    Path to existing nodes.db (used with --skip_db)
  --dry_run             Print commands without running
  --help                Show this help

USAGE
exit 0
}

# =============================================================================
# Parse arguments
# =============================================================================
while [[ $# -gt 0 ]]; do
    case "$1" in
        --gfa)          GFA="$2";          shift 2 ;;
        --samples_tsv)  SAMPLES_TSV="$2";  shift 2 ;;
        --outdir)       OUTDIR="$2";       shift 2 ;;
        --scripts_dir)  SCRIPTS_DIR="$2";  shift 2 ;;
        --coverage_on)  COVERAGE_ON="$2";  shift 2 ;;
        --feature)      FEATURE="$2";      shift 2 ;;
        --level)        LEVEL="$2";        shift 2 ;;
        --min_coverage) MIN_COVERAGE="$2"; shift 2 ;;
        --min_identity) MIN_IDENTITY="$2"; shift 2 ;;
        --jobs)         JOBS="$2";         shift 2 ;;
        --skip_db)      SKIP_DB=1;         shift ;;
        --db)           DB_PATH="$2";      shift 2 ;;
        --dry_run)      DRY_RUN=1;         shift ;;
        --help)         usage ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

# =============================================================================
# Validate required args
# =============================================================================
ERRORS=0
for var in GFA SAMPLES_TSV OUTDIR SCRIPTS_DIR; do
    if [ -z "${!var}" ]; then
        echo "ERROR: --${var,,} is required" >&2
        ERRORS=$((ERRORS+1))
    fi
done
[ $ERRORS -gt 0 ] && echo "Run with --help for usage" >&2 && exit 1

if [ ! -f "${GFA}" ];         then echo "ERROR: GFA not found: ${GFA}" >&2; exit 1; fi
if [ ! -f "${SAMPLES_TSV}" ]; then echo "ERROR: samples TSV not found: ${SAMPLES_TSV}" >&2; exit 1; fi

# =============================================================================
# Dependency checks
# =============================================================================

# Check gffcompare
if ! command -v gffcompare &>/dev/null; then
    echo "ERROR: gffcompare not found — make sure it is loaded or on PATH" >&2
    echo "  e.g. module load gffcompare  or  singularity exec ..." >&2
    exit 1
fi
echo "gffcompare found: $(command -v gffcompare)  $(gffcompare --version 2>&1 | head -1)"

# Check bedtools
if ! command -v bedtools &>/dev/null; then
    echo "ERROR: bedtools not found. Load module: module load bedtools/2.30.0--h468198e_3" >&2
    exit 1
fi
echo "bedtools found: $(command -v bedtools)  $(bedtools --version | head -1)"

# Check GNU parallel
if ! command -v parallel &>/dev/null; then
    echo "ERROR: GNU parallel not found. Load module: module load parallel" >&2
    exit 1
fi
echo "parallel found: $(command -v parallel)  $(parallel --version | head -1)"

# Check python3
if ! command -v python3 &>/dev/null; then
    echo "ERROR: python3 not found" >&2
    exit 1
fi
echo "python3 found: $(command -v python3)  $(python3 --version)"


# =============================================================================
# Script paths
# =============================================================================
GFA_SCRIPT="${SCRIPTS_DIR}/1_gfa_to_bed.py"
AGG_SCRIPT="${SCRIPTS_DIR}/2_aggregate_gene_coverage.py"
PROJ_SCRIPT="${SCRIPTS_DIR}/3_project_to_reference.py"


for script in "${GFA_SCRIPT}" "${AGG_SCRIPT}" "${PROJ_SCRIPT}"; do
    if [ ! -f "${script}" ]; then
        echo "ERROR: script not found: ${script}" >&2; exit 1
    fi
done

# =============================================================================
# Output directories
# =============================================================================
NODE_DB_DIR="${OUTDIR}/node_db"
INTERSECT_DIR="${OUTDIR}/intersect"
COVERAGE_DIR="${OUTDIR}/coverage"
PROJECTED_DIR="${OUTDIR}/projected"
GFFCOMPARE_DIR="${OUTDIR}/gffcompare"
LOG_DIR="${OUTDIR}/logs"

mkdir -p "${NODE_DB_DIR}" "${INTERSECT_DIR}" "${COVERAGE_DIR}" \
         "${PROJECTED_DIR}" "${GFFCOMPARE_DIR}" "${LOG_DIR}"

CHECKPOINT_DIR="${OUTDIR}/checkpoints"
mkdir -p "${CHECKPOINT_DIR}"


# =============================================================================
# Helper functions
# =============================================================================
log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "${OUTDIR}/pipeline.log"
}

run_cmd() {
    # run_cmd LOGFILE CMD [ARGS...]
    local logfile="$1"; shift
    log "CMD: $*"
    if [ "${DRY_RUN}" -eq 1 ]; then
        echo "[DRY_RUN] $*"
    else
        "$@" 2>> "${logfile}" || { echo "ERROR: command failed — see ${logfile}" >&2; exit 1; }
    fi
}

# Checkpoint helpers — skip steps already completed
is_done()   { [ -f "${CHECKPOINT_DIR}/${1}.done" ]; }
mark_done() { echo "$(date +'%Y-%m-%d %H:%M:%S')" > "${CHECKPOINT_DIR}/${1}.done"; log "CHECKPOINT: ${1} done"; }
skip_msg()  { log "SKIP: ${1} already complete (delete ${CHECKPOINT_DIR}/${1}.done to rerun)"; }



# =============================================================================
# Read samples TSV → arrays
# =============================================================================
SAMPLES=()
GFFS=()

while IFS=$'\t' read -r sample gff rest; do
    [[ -z "${sample}" || "${sample}" == \#* ]] && continue
    if [ ! -f "${gff}" ]; then
        echo "WARNING: GFF not found for ${sample}: ${gff}" >&2
        continue
    fi
    SAMPLES+=("${sample}")
    GFFS+=("${gff}")
done < "${SAMPLES_TSV}"

N_SAMPLES=${#SAMPLES[@]}
log "Samples: ${N_SAMPLES} — ${SAMPLES[*]}"

if [ ${N_SAMPLES} -eq 0 ]; then
    echo "ERROR: no valid samples found in ${SAMPLES_TSV}" >&2; exit 1
fi

# =============================================================================
# STEP 1: BUILD_PAV_DB
# Parse GFA → SQLite DB + per-assembly node BEDs
# Runs ONCE — heavy step (~24h for 46M nodes)
# =============================================================================
log "========================================"
log "STEP 1: Building node DB from GFA"
log "========================================"

if [ "${SKIP_DB}" -eq 1 ]; then
    if [ -z "${DB_PATH}" ]; then
        DB_PATH="${NODE_DB_DIR}/nodes.db"
    fi
    if [ ! -f "${DB_PATH}" ]; then
        echo "ERROR: --skip_db set but DB not found: ${DB_PATH}" >&2; exit 1
    fi
    log "Skipping BUILD_PAV_DB — using existing DB: ${DB_PATH}"
    DB_FLAG="--db ${DB_PATH}"
else
    if is_done "build_pav_db"; then
        skip_msg "build_pav_db"
        DB_PATH="${NODE_DB_DIR}/nodes.db"
    else
        run_cmd "${LOG_DIR}/build_pav_db.log" \
            python3 "${GFA_SCRIPT}" \
                --gfa    "${GFA}" \
                --outdir "${NODE_DB_DIR}" \
                --batch  50000
        DB_PATH="${NODE_DB_DIR}/nodes.db"
        log "Node DB built: ${DB_PATH}"
        mark_done "build_pav_db"
    fi
fi

# verify node BEDs exist
for sample in "${SAMPLES[@]}"; do
    bed="${NODE_DB_DIR}/${sample}.nodes.bed"
    if [ ! -f "${bed}" ]; then
        echo "ERROR: node BED missing for ${sample}: ${bed}" >&2
        echo "  Run without --skip_db or check gfa_to_pav_lite2.py output" >&2
        exit 1
    fi
done
log "Node BEDs verified for all ${N_SAMPLES} samples"

# =============================================================================
# STEP 2: INTERSECT (parallel)
# bedtools intersect per sample
# =============================================================================
log "========================================"
log "STEP 2: bedtools intersect (${JOBS} parallel jobs)"
log "========================================"


intersect_one() {
    local sample="$1"
    local gff="$2"
    local feature="$3"
    local node_db_dir="$4"
    local intersect_dir="$5"
    local log_dir="$6"

    local nodes_bed="${node_db_dir}/${sample}.nodes.bed"
    local out="${intersect_dir}/${sample}.intersect.bed"
    local log="${log_dir}/${sample}.intersect.log"

    local chk="${CHECKPOINT_DIR}/intersect_${sample}.done"
    if [ -f "${chk}" ] && [ -f "${out}" ]; then
        echo "[$(date '+%H:%M:%S')] SKIP INTERSECT ${sample}" >&2; return 0
    fi

    echo "[$(date '+%H:%M:%S')] INTERSECT ${sample}" >&2

    bedtools intersect \
        -wao \
        -a <(grep -v '^#' "${gff}" | awk -v f="${feature}" '$3==f') \
        -b "${nodes_bed}" \
        > "${out}" \
        2> "${log}"

    local n_lines
    n_lines=$(wc -l < "${out}")
    echo "$(date '+%Y-%m-%d %H:%M:%S')" > "${chk}"
    echo "[$(date '+%H:%M:%S')] INTERSECT ${sample} done — ${n_lines} lines → ${out}" >&2
}

export -f intersect_one

# build parallel input: sample<tab>gff
PARALLEL_INPUT=""
for i in "${!SAMPLES[@]}"; do
    PARALLEL_INPUT+="${SAMPLES[$i]}\t${GFFS[$i]}\n"
done

if [ "${DRY_RUN}" -eq 1 ]; then
    for i in "${!SAMPLES[@]}"; do
        echo "[DRY_RUN] intersect_one ${SAMPLES[$i]} ${GFFS[$i]} ${FEATURE} ${NODE_DB_DIR} ${INTERSECT_DIR} ${LOG_DIR}"
    done
else
    printf "%b" "${PARALLEL_INPUT}" | \
        parallel --jobs "${JOBS}" \
                 --colsep '\t' \
                 --halt now,fail=1 \
                 intersect_one {1} {2} \
                     "${FEATURE}" "${NODE_DB_DIR}" "${INTERSECT_DIR}" "${LOG_DIR}"
fi

log "INTERSECT done for all samples"

# =============================================================================
# STEP 3: AGGREGATE_COVERAGE (parallel)
# Compute per-gene coverage and identity from intersect output
# =============================================================================
log "========================================"
log "STEP 3: Aggregate gene coverage (${JOBS} parallel jobs)"
log "========================================"

aggregate_one() {
    local sample="$1"
    local agg_script="$2"
    local intersect_dir="$3"
    local coverage_dir="$4"
    local log_dir="$5"
    local coverage_on="$6"
    local level="$7"
    local min_coverage="$8"

    local intersect="${intersect_dir}/${sample}.intersect.bed"
    local out="${coverage_dir}/${sample}.mrna_coverage.tsv"
    local log="${log_dir}/${sample}.aggregate.log"

    local chk="${CHECKPOINT_DIR}/aggregate_${sample}.done"
    if [ -f "${chk}" ] && [ -f "${out}" ]; then
        echo "[$(date '+%H:%M:%S')] SKIP AGGREGATE ${sample}" >&2; return 0
    fi

    echo "[$(date '+%H:%M:%S')] AGGREGATE ${sample}" >&2

    python3 "${agg_script}" \
        --intersect   "${intersect}" \
        --out         "${out}" \
        --sample      "${sample}" \
        --coverage_on "${coverage_on}" \
        --level       "${level}" \
        --min_coverage "${min_coverage}" \
        2> "${log}"

    echo "$(date '+%Y-%m-%d %H:%M:%S')" > "${chk}"
    echo "[$(date '+%H:%M:%S')] AGGREGATE ${sample} done → ${out}" >&2
}

export -f aggregate_one

if [ "${DRY_RUN}" -eq 1 ]; then
    for sample in "${SAMPLES[@]}"; do
        echo "[DRY_RUN] aggregate_one ${sample} ..."
    done
else
    printf '%s\n' "${SAMPLES[@]}" | \
        parallel --jobs "${JOBS}" \
                 --halt now,fail=1 \
                 aggregate_one {} \
                     "${AGG_SCRIPT}" "${INTERSECT_DIR}" "${COVERAGE_DIR}" \
                     "${LOG_DIR}" "${COVERAGE_ON}" "${LEVEL}" "${MIN_COVERAGE}"
fi

log "AGGREGATE_COVERAGE done for all samples"

# =============================================================================
# STEP 4: PROJECT_TO_REFERENCE (parallel)
# Project in_graph genes to reference coordinate space
# =============================================================================
log "========================================"
log "STEP 4: Project to reference (${JOBS} parallel jobs)"
log "========================================"

project_one() {
    local sample="$1"
    local gff="$2"
    local proj_script="$3"
    local node_db_dir="$4"
    local coverage_dir="$5"
    local projected_dir="$6"
    local log_dir="$7"
    local feature="$8"
    local level="$9"
    local min_coverage="${10}"
    local min_identity="${11}"

    local nodes_bed="${node_db_dir}/${sample}.nodes.bed"
    local coverage="${coverage_dir}/${sample}.mrna_coverage.tsv"
    local out="${projected_dir}/${sample}.ref_coords.gff3"
    local log="${log_dir}/${sample}.project.log"

    local chk="${CHECKPOINT_DIR}/project_${sample}.done"
    if [ -f "${chk}" ] && [ -f "${out}" ]; then
        echo "[$(date '+%H:%M:%S')] SKIP PROJECT ${sample}" >&2; return 0
    fi

    echo "[$(date '+%H:%M:%S')] PROJECT ${sample}" >&2

    python3 "${proj_script}" \
        --gff          "${gff}" \
        --nodes        "${nodes_bed}" \
        --coverage     "${coverage}" \
        --sample       "${sample}" \
        --out          "${out}" \
        --feature      "${feature}" \
        --level        "${level}" \
        --min_coverage "${min_coverage}" \
        --min_identity "${min_identity}" \
        2> "${log}"

    local n_tx
    n_tx=$(grep -c $'\ttranscript\t' "${out}" || echo 0)
    echo "$(date '+%Y-%m-%d %H:%M:%S')" > "${chk}"
    echo "[$(date '+%H:%M:%S')] PROJECT ${sample} done — ${n_tx} transcripts → ${out}" >&2
}

export -f project_one

if [ "${DRY_RUN}" -eq 1 ]; then
    for i in "${!SAMPLES[@]}"; do
        echo "[DRY_RUN] project_one ${SAMPLES[$i]} ${GFFS[$i]} ..."
    done
else
    printf "%b" "${PARALLEL_INPUT}" | \
        parallel --jobs "${JOBS}" \
                 --colsep '\t' \
                 --halt now,fail=1 \
                 project_one {1} {2} \
                     "${PROJ_SCRIPT}" "${NODE_DB_DIR}" "${COVERAGE_DIR}" \
                     "${PROJECTED_DIR}" "${LOG_DIR}" \
                     "${FEATURE}" "${LEVEL}" "${MIN_COVERAGE}" "${MIN_IDENTITY}"
fi

log "PROJECT done for all samples"

# =============================================================================
# STEP 5: GFFCOMPARE
# Merge all projected GFFs into pangenome annotation
# Runs ONCE
# =============================================================================
log "========================================"
log "STEP 5: gffcompare — merging all samples"
log "========================================"

# collect all projected GFF3 files
GFF_LIST="${GFFCOMPARE_DIR}/gff_list.txt"
ls "${PROJECTED_DIR}"/*.ref_coords.gff3 > "${GFF_LIST}"

N_PROJECTED=$(wc -l < "${GFF_LIST}")
log "Merging ${N_PROJECTED} projected GFFs"

if [ "${DRY_RUN}" -eq 1 ]; then
    echo "[DRY_RUN] gffcompare -o ${GFFCOMPARE_DIR}/pangenome -i ${GFF_LIST}"
else
    if is_done "gffcompare"; then
        skip_msg "gffcompare"
    else
        run_cmd "${LOG_DIR}/gffcompare.log" \
            gffcompare \
                -o "${GFFCOMPARE_DIR}/pangenome" \
                -i "${GFF_LIST}"
        mark_done "gffcompare"
    fi
fi

log "gffcompare done"
log "  combined GTF : ${GFFCOMPARE_DIR}/pangenome.combined.gtf"
log "  tracking     : ${GFFCOMPARE_DIR}/pangenome.tracking"

# =============================================================================
# STEP 6: PAV_SUMMARY
# Parse tracking file → core/accessory/unique PAV matrix
# =============================================================================
log "========================================"
log "STEP 6: PAV summary"
log "========================================"

PAV_OUT="${GFFCOMPARE_DIR}/pav_summary.tsv"
TRACKING="${GFFCOMPARE_DIR}/pangenome.tracking"

if [ "${DRY_RUN}" -eq 0 ]; then
  if is_done "pav_summary"; then
    skip_msg "pav_summary"
  else
python3 - "${TRACKING}" "${GFF_LIST}" "${PAV_OUT}" << 'PYEOF'
import sys
import os

tracking_file = sys.argv[1]
gff_list_file = sys.argv[2]
out_file      = sys.argv[3]

with open(gff_list_file) as f:
    gff_files = [l.strip() for l in f if l.strip()]
samples   = [os.path.basename(f).replace('.ref_coords.gff3', '') for f in gff_files]
n_samples = len(samples)

total = core = accessory = unique = 0
rows  = []

with open(tracking_file) as f:
    for line in f:
        cols = line.rstrip('\n').split('\t')
        if len(cols) < 4:
            continue
        transfrag_id = cols[0]
        locus_id     = cols[1]
        ref_gene     = cols[2]
        class_code   = cols[3]
        sample_cols  = cols[4:4+n_samples]
        pav = [0 if c.strip() in ('-', '') else 1 for c in sample_cols]
        n_present = sum(pav)
        total += 1
        if n_present == n_samples:
            category = "core";      core      += 1
        elif n_present == 1:
            category = "unique";    unique    += 1
        else:
            category = "accessory"; accessory += 1
        rows.append([transfrag_id, locus_id, ref_gene, class_code,
                     str(n_present), category] + [str(v) for v in pav])

with open(out_file, 'w') as out:
    header = ['transfrag_id', 'locus_id', 'ref_gene', 'class_code',
              'n_assemblies', 'category'] + samples
    out.write('\t'.join(header) + '\n')
    for row in rows:
        out.write('\t'.join(row) + '\n')

print(f"Total loci  : {total:,}")
print(f"Core        : {core:,}  ({100*core/total:.1f}%)  present in all {n_samples} assemblies")
print(f"Accessory   : {accessory:,}  ({100*accessory/total:.1f}%)  present in 2-{n_samples-1} assemblies")
print(f"Unique      : {unique:,}  ({100*unique/total:.1f}%)  present in 1 assembly only")
PYEOF
    mark_done "pav_summary"
  fi
fi

# =============================================================================
# Final summary
# =============================================================================
log "========================================"
log "PIPELINE COMPLETE"
log "========================================"
log "Outputs:"
log "  Node DB       : ${NODE_DB_DIR}/nodes.db"
log "  Node BEDs     : ${NODE_DB_DIR}/*.nodes.bed"
log "  Segment PAV   : ${NODE_DB_DIR}/segment_pav.bed"
log "  Intersects    : ${INTERSECT_DIR}/*.intersect.bed"
log "  Coverage TSVs : ${COVERAGE_DIR}/*.mrna_coverage.tsv"
log "  Projected GFFs: ${PROJECTED_DIR}/*.ref_coords.gff3"
log "  Combined GTF  : ${GFFCOMPARE_DIR}/pangenome.combined.gtf"
log "  Tracking      : ${GFFCOMPARE_DIR}/pangenome.tracking"
log "  PAV matrix    : ${PAV_OUT}"
log "  Pipeline log  : ${OUTDIR}/pipeline.log"
log "  Checkpoints   : ${CHECKPOINT_DIR}/*.done  (delete to rerun a step)"
