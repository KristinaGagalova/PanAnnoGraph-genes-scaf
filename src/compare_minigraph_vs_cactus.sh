#!/bin/bash
# =============================================================================
# compare_minigraph_vs_cactus.sh
#
# Compare coverage of assemblies in two pangenome approaches:
#   A) Minigraph progressive: GAF alignment → BED (assembly coords)
#   B) Minigraph-Cactus:      W lines → node BED (assembly coords)
#
# Comparison is done in ASSEMBLY coordinate space per chromosome:
#   - how many bp of each assembly are covered by each approach
#   - where are the gaps (regions not captured by each method)
#   - where do they agree and disagree
#
# This does NOT compare node IDs (different graphs) but compares
# the genomic intervals each approach captures per assembly.
#
# Usage:
#   bash compare_minigraph_vs_cactus.sh \
#       --gaf         ganganF73_vs_round20.gaf \
#       --nodes_bed   results/node_db/ganganF73.nodes.bed \
#       --sample      ganganF73 \
#       --outdir      results/comparison/ \
#       --min_mapq    10 \
#       --min_block   100
# =============================================================================

set -euo pipefail

GAF=""
NODES_BED=""
SAMPLE=""
OUTDIR="results/comparison"
MIN_MAPQ=10
MIN_BLOCK=100

usage() {
cat << USAGE
Usage: bash compare_minigraph_vs_cactus.sh [OPTIONS]

Required:
  --gaf        PATH   GAF file from minigraph remapping
  --nodes_bed  PATH   <sample>.nodes.bed from 1_gfa_to_bed.py (Minigraph-Cactus)
  --sample     STR    sample name

Optional:
  --outdir     PATH   output directory (default: results/comparison)
  --min_mapq   INT    min mapping quality for GAF (default: 10)
  --min_block  INT    min alignment block length bp (default: 100)
  --help

USAGE
exit 0
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --gaf)       GAF="$2";       shift 2 ;;
        --nodes_bed) NODES_BED="$2"; shift 2 ;;
        --sample)    SAMPLE="$2";    shift 2 ;;
        --outdir)    OUTDIR="$2";    shift 2 ;;
        --min_mapq)  MIN_MAPQ="$2";  shift 2 ;;
        --min_block) MIN_BLOCK="$2"; shift 2 ;;
        --help)      usage ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

for var in GAF NODES_BED SAMPLE; do
    [ -z "${!var}" ] && echo "ERROR: --${var,,} required" >&2 && exit 1
done
[ ! -f "${GAF}" ]       && echo "ERROR: GAF not found: ${GAF}" >&2 && exit 1
[ ! -f "${NODES_BED}" ] && echo "ERROR: nodes BED not found: ${NODES_BED}" >&2 && exit 1

OUTDIR="${OUTDIR%/}"
mkdir -p "${OUTDIR}"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

log "====================================================="
log "Comparing minigraph (GAF) vs Minigraph-Cactus (GFA)"
log "Sample: ${SAMPLE}"
log "====================================================="

# =============================================================================
# STEP 1: GAF → assembly coordinate BED
#
# GAF col 1:  query name (assembly chromosome)
# GAF col 3:  query start (0-based)
# GAF col 4:  query end
# GAF col 12: mapping quality
# GAF col 9:  alignment block length (matches)
# tp:A:P = primary alignment
#
# Output: BED of assembly regions captured by minigraph alignment
# =============================================================================
log "STEP 1: GAF → assembly coordinate BED..."

GAF_BED="${OUTDIR}/${SAMPLE}.minigraph.bed"

python3 - "${GAF}" "${MIN_MAPQ}" "${MIN_BLOCK}" "${GAF_BED}" << 'PYEOF'
import sys
import re

gaf_file  = sys.argv[1]
min_mapq  = int(sys.argv[2])
min_block = int(sys.argv[3])
out_file  = sys.argv[4]

n_good = n_skip = 0

with open(gaf_file) as fh, open(out_file, 'w') as out:
    for raw in fh:
        cols = raw.rstrip('\n').split('\t')
        if len(cols) < 12:
            continue
        try:
            query_name  = cols[0]
            query_len   = int(cols[1])
            query_start = int(cols[2])
            query_end   = int(cols[3])
            mapq        = int(cols[11])
            block_len   = int(cols[9])
        except ValueError:
            continue

        if mapq < min_mapq or block_len < min_block:
            n_skip += 1
            continue

        # primary alignment only
        align_type = None
        for f in cols[12:]:
            if f.startswith('tp:A:'):
                align_type = f.split(':')[-1]
                break
        if align_type != 'P':
            n_skip += 1
            continue

        out.write(f"{query_name}\t{query_start}\t{query_end}\t"
                  f"minigraph\t{mapq}\t{block_len}\n")
        n_good += 1

print(f"  alignments kept: {n_good:,}", file=sys.stderr)
print(f"  alignments skipped: {n_skip:,}", file=sys.stderr)
PYEOF

log "  GAF BED: ${GAF_BED} ($(wc -l < "${GAF_BED}") records)"

# sort and merge overlapping intervals
GAF_BED_MERGED="${OUTDIR}/${SAMPLE}.minigraph.merged.bed"
sort -k1,1 -k2,2n "${GAF_BED}" | \
    bedtools merge -i - > "${GAF_BED_MERGED}"

log "  Merged: ${GAF_BED_MERGED} ($(wc -l < "${GAF_BED_MERGED}") intervals)"

# =============================================================================
# STEP 2: Minigraph-Cactus node BED → assembly coordinate BED
#
# nodes.bed columns:
#   0: assembly_chrom
#   1: query_start (assembly coords, 0-based)
#   2: query_end
#   6: node_rank
#
# All nodes (rank=0, -1, ≥1) represent sequence the assembly walks through
# → union of all node intervals = assembly regions captured by Cactus
# =============================================================================
log "STEP 2: Minigraph-Cactus nodes → assembly coordinate BED..."

CACTUS_BED="${OUTDIR}/${SAMPLE}.cactus.bed"
CACTUS_BED_MERGED="${OUTDIR}/${SAMPLE}.cactus.merged.bed"

# skip header line
grep -v '^#' "${NODES_BED}" | \
    awk 'BEGIN{OFS="\t"} NF>=3 && $2~/^[0-9]+$/ && $3~/^[0-9]+$/ \
         {print $1, $2, $3, "cactus", $7, $8}' \
    > "${CACTUS_BED}"

sort -k1,1 -k2,2n "${CACTUS_BED}" | \
    bedtools merge -i - > "${CACTUS_BED_MERGED}"

log "  Cactus BED merged: ${CACTUS_BED_MERGED} ($(wc -l < "${CACTUS_BED_MERGED}") intervals)"

# =============================================================================
# STEP 3: Coverage comparison
#
# Total bp captured by each method
# Regions in Cactus only (W line walks but alignment missed)
# Regions in Minigraph only (alignment but no Cactus walk — unusual)
# Regions in both
# =============================================================================
log "STEP 3: Coverage comparison..."

CACTUS_ONLY="${OUTDIR}/${SAMPLE}.cactus_only.bed"
MINIGRAPH_ONLY="${OUTDIR}/${SAMPLE}.minigraph_only.bed"
BOTH="${OUTDIR}/${SAMPLE}.in_both.bed"

bedtools subtract -a "${CACTUS_BED_MERGED}"   -b "${GAF_BED_MERGED}"   > "${CACTUS_ONLY}"
bedtools subtract -a "${GAF_BED_MERGED}"       -b "${CACTUS_BED_MERGED}" > "${MINIGRAPH_ONLY}"
bedtools intersect -a "${CACTUS_BED_MERGED}"   -b "${GAF_BED_MERGED}"   > "${BOTH}"

# compute bp totals
bp_cactus=$(awk '{s+=$3-$2} END{print s+0}' "${CACTUS_BED_MERGED}")
bp_minigraph=$(awk '{s+=$3-$2} END{print s+0}' "${GAF_BED_MERGED}")
bp_cactus_only=$(awk '{s+=$3-$2} END{print s+0}' "${CACTUS_ONLY}")
bp_minigraph_only=$(awk '{s+=$3-$2} END{print s+0}' "${MINIGRAPH_ONLY}")
bp_both=$(awk '{s+=$3-$2} END{print s+0}' "${BOTH}")

log "========================================"
log "COVERAGE SUMMARY: ${SAMPLE}"
log "========================================"
log "  Minigraph-Cactus (W lines):          ${bp_cactus} bp"
log "  Minigraph progressive (GAF):         ${bp_minigraph} bp"
log "  Confirmed by both:                   ${bp_both} bp"
log "  Cactus-only (GAF missed):            ${bp_cactus_only} bp"
log "  Minigraph-only (spurious alignment): ${bp_minigraph_only} bp"

# cactus-centric metrics
python3 - "${bp_cactus}" "${bp_minigraph}" "${bp_both}" \
          "${bp_cactus_only}" "${bp_minigraph_only}" << 'PYEOF'
import sys
bp_cactus         = int(sys.argv[1])
bp_minigraph      = int(sys.argv[2])
bp_both           = int(sys.argv[3])
bp_cactus_only    = int(sys.argv[4])
bp_minigraph_only = int(sys.argv[5])

print("")
print("  --- Cactus-centric metrics ---")

if bp_cactus > 0:
    confirmed      = 100 * bp_both / bp_cactus
    missed_by_gaf  = 100 * bp_cactus_only / bp_cactus
    inflation      = 100 * bp_minigraph_only / bp_cactus
    print(f"  Cactus confirmed by GAF:     {confirmed:.1f}%"
          f"  ({bp_both:,} / {bp_cactus:,} bp)")
    print(f"  Cactus missed by GAF:        {missed_by_gaf:.1f}%"
          f"  ({bp_cactus_only:,} bp)")
    print(f"  GAF inflation vs Cactus:     +{inflation:.1f}%"
          f"  ({bp_minigraph_only:,} bp spurious)")
    print(f"  GAF overcalls Cactus by:     "
          f"  {(bp_minigraph-bp_cactus)/1e6:.1f} Mb"
          f"  ({100*(bp_minigraph-bp_cactus)/bp_cactus:.1f}% excess)")
PYEOF

# =============================================================================
# STEP 4: Per-chromosome breakdown
# =============================================================================
log "STEP 4: Per-chromosome breakdown..."

CHROM_STATS="${OUTDIR}/${SAMPLE}.per_chrom_stats.tsv"

python3 - "${CACTUS_BED_MERGED}" "${GAF_BED_MERGED}" \
          "${CACTUS_ONLY}" "${MINIGRAPH_ONLY}" "${BOTH}" \
          "${CHROM_STATS}" << 'PYEOF'
import sys
from collections import defaultdict

def sum_bp(bedfile):
    d = defaultdict(int)
    try:
        for line in open(bedfile):
            cols = line.rstrip('\n').split('\t')
            if len(cols) >= 3:
                try:
                    d[cols[0]] += int(cols[2]) - int(cols[1])
                except ValueError:
                    pass
    except FileNotFoundError:
        pass
    return d

cactus    = sum_bp(sys.argv[1])
minigraph = sum_bp(sys.argv[2])
c_only    = sum_bp(sys.argv[3])
m_only    = sum_bp(sys.argv[4])
both      = sum_bp(sys.argv[5])
out_file  = sys.argv[6]

chroms = sorted(set(list(cactus.keys()) + list(minigraph.keys())))

with open(out_file, 'w') as out:
    out.write('\t'.join([
        'chrom', 'cactus_bp', 'minigraph_bp',
        'both_bp', 'cactus_only_bp', 'minigraph_only_bp',
        'confirmed_pct', 'missed_by_gaf_pct', 'gaf_inflation_pct'
    ]) + '\n')
    for c in chroms:
        cb   = cactus.get(c, 0)
        mb   = minigraph.get(c, 0)
        bth  = both.get(c, 0)
        co   = c_only.get(c, 0)
        mo   = m_only.get(c, 0)
        confirmed  = f"{100*bth/cb:.1f}"      if cb > 0 else 'NA'
        missed     = f"{100*co/cb:.1f}"       if cb > 0 else 'NA'
        inflation  = f"{100*mo/cb:.1f}"       if cb > 0 else 'NA'
        out.write(f"{c}\t{cb}\t{mb}\t{bth}\t{co}\t{mo}\t"
                  f"{confirmed}\t{missed}\t{inflation}\n")

print(f"Per-chromosome stats written: {out_file}", file=sys.stderr)
PYEOF

log "  Per-chromosome stats: ${CHROM_STATS}"

# =============================================================================
# Final summary
# =============================================================================
log "========================================"
log "COMPLETE"
log "========================================"
log "Outputs:"
log "  GAF BED (merged):          ${GAF_BED_MERGED}"
log "  Cactus BED (merged):       ${CACTUS_BED_MERGED}"
log "  Cactus only:               ${CACTUS_ONLY}"
log "  Minigraph only:            ${MINIGRAPH_ONLY}"
log "  In both:                   ${BOTH}"
log "  Per-chromosome stats:      ${CHROM_STATS}"
log ""
log "Interpretation:"
log "  Cactus-only regions:   Minigraph-Cactus W lines capture these"
log "  but GAF alignment misses them — SV boundaries, low-mappability,"
log "  or regions where progressive build reference bias caused gaps"
log ""
log "  Minigraph-only regions: alignment hits not in Cactus walks"
log "  — possible spurious alignments or regions clipped from Cactus graph"
