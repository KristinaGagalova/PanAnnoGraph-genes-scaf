#!/bin/bash
# =============================================================================
# run_gene_pav.sh
#
# Self-contained gene-level PAV pipeline using Minigraph-Cactus nodes.bed.
# No external Python scripts required — everything is inlined.
#
# Steps:
#   1. Find gene-overlapping nodes (bedtools intersect, parallel per assembly)
#   2. Build gene-node BED from nodes.bed (metadata for all gene nodes)
#   3. Build segment PAV matrix (which assemblies walk each gene node)
#   4. Gene PAV (coverage-weighted: covered_bp / gene_length >= 0.75)
#
# Usage:
#   bash run_gene_pav.sh \
#       --nodes_dir   results/node_db/ \
#       --samples_tsv samples.tsv \
#       --outdir      results/gene_pav/ \
#       --feature     gene \
#       --overlap     0.75 \
#       --jobs        8
# =============================================================================

set -euo pipefail

# =============================================================================
# Defaults
# =============================================================================
NODES_DIR=""
SAMPLES_TSV=""
OUTDIR=""
FEATURE="gene"
OVERLAP=0.75
JOBS=4

usage() {
cat << USAGE
Usage: bash run_gene_pav.sh [OPTIONS]

Required:
  --nodes_dir   PATH   directory with <sample>.nodes.bed files
  --samples_tsv PATH   CSV/TSV: sample_name,gff3_path
  --outdir      PATH   output directory

Optional:
  --feature     STR    GFF3 feature type (default: gene)
  --overlap     FLOAT  min coverage fraction for gene presence (default: 0.75)
  --jobs        INT    parallel jobs for Step 1 (default: 4)
  --help

Checkpoints: <outdir>/checkpoints/
Delete a checkpoint file to force rerun of that step.
USAGE
exit 0
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --nodes_dir)   NODES_DIR="$2";   shift 2 ;;
        --samples_tsv) SAMPLES_TSV="$2"; shift 2 ;;
        --outdir)      OUTDIR="$2";      shift 2 ;;
        --feature)     FEATURE="$2";     shift 2 ;;
        --overlap)     OVERLAP="$2";     shift 2 ;;
        --jobs)        JOBS="$2";        shift 2 ;;
        --help)        usage ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

for var in NODES_DIR SAMPLES_TSV OUTDIR; do
    [ -z "${!var}" ] && echo "ERROR: --${var,,} required" >&2 && exit 1
done
[ ! -f "${SAMPLES_TSV}" ] && echo "ERROR: not found: ${SAMPLES_TSV}" >&2 && exit 1

OUTDIR="${OUTDIR%/}"
NODES_DIR="${NODES_DIR%/}"

mkdir -p "${OUTDIR}/checkpoints" "${OUTDIR}/logs"

LOG="${OUTDIR}/logs/pipeline.log"
log()       { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "${LOG}"; }
is_done()   { [ -f "${OUTDIR}/checkpoints/${1}.done" ]; }
mark_done() { date '+%Y-%m-%d %H:%M:%S' > "${OUTDIR}/checkpoints/${1}.done"
              log "  ✓ checkpoint: ${1}"; }
skip()      { log "  SKIP ${1} — delete checkpoints/${1}.done to rerun"; }

# =============================================================================
# Parse samples TSV/CSV
# =============================================================================
declare -A SAMPLE_GFF
SAMPLES=()

while IFS= read -r line; do
    [[ -z "${line}" || "${line}" == \#* ]] && continue
    [[ "${line,,}" =~ ^sample[,[:space:]] ]] && continue
    sample=$(echo "${line}" | awk -F'[,\t]' '{print $1}' | tr -d ' ')
    gff=$(   echo "${line}" | awk -F'[,\t]' '{print $2}' | tr -d ' ')
    [[ -z "${sample}" ]] && continue
    if [ -z "${gff}" ] || [ ! -f "${gff}" ]; then
        log "WARNING: GFF not found for ${sample}: ${gff} — skipping"
        continue
    fi
    SAMPLES+=("${sample}")
    SAMPLE_GFF["${sample}"]="${gff}"
done < "${SAMPLES_TSV}"

N_SAMPLES=${#SAMPLES[@]}
SAMPLES_CSV=$(IFS=','; echo "${SAMPLES[*]}")
log "Samples (${N_SAMPLES}): ${SAMPLES_CSV}"

# =============================================================================
# STEP 1: Find gene-overlapping nodes (bedtools intersect, parallel)
#
# For each assembly:
#   sort GFF3 gene features
#   reformat nodes.bed to 4-col BED (node_id in col 4)
#   bedtools intersect → extract node_ids overlapping genes
# Union across all assemblies → gene_nodes.txt
# =============================================================================
log "======================================================"
log "STEP 1: Find gene-overlapping nodes"
log "======================================================"

GENE_NODES="${OUTDIR}/gene_nodes.txt"

if is_done "step1_gene_nodes"; then
    skip "step1_gene_nodes"
else
    find_gene_nodes_one() {
        local sample="$1"
        local gff="$2"
        local nodes_bed="$3"
        local out_f="$4"
        local feature="$5"
        local log_f="$6"

        local sorted_gff="${out_f%.txt}.sorted.gff3"
        grep -v '^#' "${gff}" | \
            awk -v ft="${feature}" 'BEGIN{OFS="\t"} $3==ft' | \
            sort -k1,1 -k4,4n > "${sorted_gff}"

        # reformat nodes.bed to 4-col BED: chrom start end node_id
        # nodes.bed is already sorted; pipe directly into bedtools
        local raw_intersect="${out_f%.txt}.raw_intersect.bed"

        awk 'BEGIN{OFS="\t"} !/^#/ && NF>=8 {print $1,$2,$3,$8}' \
            "${nodes_bed}" | \
        bedtools intersect \
            -a "${sorted_gff}" \
            -b - \
            -wao \
            2>> "${log_f}" \
            > "${raw_intersect}"

        # col 14 = overlap_bp (from -wao)
        # col 13 = node_id
        cut -f13 "${raw_intersect}" | sort -u > "${out_f}"

        echo "  ${sample}: $(wc -l < "${out_f}") gene-nodes" >> "${log_f}"
        echo "  ${sample}: $(wc -l < "${raw_intersect}") intersect rows" >> "${log_f}"
        rm -f "${sorted_gff}"
    }
    export -f find_gene_nodes_one

    PARALLEL_INPUT=""
    for sample in "${SAMPLES[@]}"; do
        nodes_bed="${NODES_DIR}/${sample}.nodes.bed"
        if [ ! -f "${nodes_bed}" ]; then
            log "  WARNING: ${nodes_bed} not found — skipping ${sample}"
            continue
        fi
        out_f="${OUTDIR}/logs/gene_nodes_${sample}.txt"
        log_f="${OUTDIR}/logs/step1_${sample}.log"
        PARALLEL_INPUT+="${sample}\t${SAMPLE_GFF[$sample]}\t${nodes_bed}\t${out_f}\t${FEATURE}\t${log_f}\n"
    done

    log "  Running bedtools intersect (${JOBS} parallel jobs)..."
    printf "%b" "${PARALLEL_INPUT}" | \
        parallel --jobs "${JOBS}" --colsep '\t' --halt now,fail=1 \
                 find_gene_nodes_one {1} {2} {3} {4} {5} {6}

    for sample in "${SAMPLES[@]}"; do
        out_f="${OUTDIR}/logs/gene_nodes_${sample}.txt"
        [ -f "${out_f}" ] && log "  ${sample}: $(wc -l < "${out_f}") gene-nodes"
    done

    log "  Merging node lists..."
    cat "${OUTDIR}/logs/gene_nodes_"*.txt | sort -n | uniq > "${GENE_NODES}"
    log "  Total gene-overlapping nodes: $(wc -l < "${GENE_NODES}")"
    mark_done "step1_gene_nodes"
fi

log "  Gene nodes: $(wc -l < "${GENE_NODES}")"

# =============================================================================
# STEP 2: Build gene-node BED from nodes.bed
#
# Scans ALL assembly nodes.bed files to collect node metadata
# (length = q_end - q_start, rank = col 7).
# Novel nodes only appear in one assembly's nodes.bed — scanning all
# assemblies ensures complete coverage.
# =============================================================================
log "======================================================"
log "STEP 2: Build gene-node BED"
log "======================================================"

GENE_NODES_BED="${OUTDIR}/gene_nodes.bed"

if is_done "step2_gene_nodes_bed"; then
    skip "step2_gene_nodes_bed"
else
    log "  Scanning all nodes.bed files for gene-node metadata..."

    python3 - "${GENE_NODES}" "${NODES_DIR}" \
              "${SAMPLES_CSV}" \
              "${GENE_NODES_BED}" \
        2>> "${OUTDIR}/logs/step2.log" << 'PYEOF'
import sys, os

nodes_file = sys.argv[1]
nodes_dir  = sys.argv[2]
samples    = sys.argv[3].split(',')
out_bed    = sys.argv[4]

gene_nodes = set(open(nodes_file).read().split())
print(f"  Gene nodes to find: {len(gene_nodes):,}", file=sys.stderr)

node_meta = {}   # node_id → (length, rank)

for sample in samples:
    nodes_bed_f = os.path.join(nodes_dir, f"{sample}.nodes.bed")
    if not os.path.exists(nodes_bed_f):
        print(f"  WARNING: {nodes_bed_f} not found", file=sys.stderr)
        continue

    remaining = gene_nodes - set(node_meta.keys())
    if not remaining:
        break

    print(f"  Scanning {sample}.nodes.bed "
          f"({len(remaining):,} nodes still needed)...", file=sys.stderr)

    found_this = 0
    with open(nodes_bed_f) as fh:
        for line in fh:
            if line.startswith('#'): continue
            c = line.rstrip('\n').split('\t')
            if len(c) < 8: continue
            node_id = c[7]
            if node_id not in remaining or node_id in node_meta: continue
            try:
                length = int(c[2]) - int(c[1])
                rank   = c[6]
            except (ValueError, IndexError): continue
            if length <= 0: continue
            node_meta[node_id] = (length, rank)
            found_this += 1

    print(f"    found {found_this:,} new nodes "
          f"(total: {len(node_meta):,})", file=sys.stderr)

missing = len(gene_nodes) - len(node_meta)
if missing > 0:
    print(f"  WARNING: {missing:,} nodes not found in any nodes.bed",
          file=sys.stderr)

n = 0
with open(out_bed, 'w') as bed:
    for node_id in sorted(node_meta,
                           key=lambda x: int(x) if x.isdigit() else 0):
        length, rank = node_meta[node_id]
        bed.write(f"{node_id}\t0\t{length}\t{rank}\n")
        n += 1

print(f"  {n:,} gene-nodes written", file=sys.stderr)
PYEOF

    log "  Gene-node BED: $(wc -l < "${GENE_NODES_BED}") nodes"
    mark_done "step2_gene_nodes_bed"
fi

# =============================================================================
# STEP 3: Build segment PAV matrix
#
# For each gene-overlapping node: which assemblies walk through it?
# Scans each assembly's nodes.bed (col 8 = node_id) and records 0/1
# per assembly. No multiinter needed — direct Python set membership.
#
# Output columns:
#   node_id | start | end | node_rank | n_assemblies | sample1 | sample2 | ...
# =============================================================================
log "======================================================"
log "STEP 3: Build segment PAV matrix"
log "======================================================"

SEGMENT_PAV="${OUTDIR}/segment_pav_gene_nodes.clean.bed"

if is_done "step3_segment_pav"; then
    skip "step3_segment_pav"
else
    python3 - "${GENE_NODES_BED}" "${NODES_DIR}" \
              "${SEGMENT_PAV}" "${SAMPLES_CSV}" \
        2>> "${OUTDIR}/logs/step3.log" << 'PYEOF'
import sys, os

gene_nodes_bed = sys.argv[1]
nodes_dir      = sys.argv[2]
out_f          = sys.argv[3]
samples        = sys.argv[4].split(',')

# load gene node metadata
print("Loading gene-node BED...", file=sys.stderr)
node_meta = {}
with open(gene_nodes_bed) as fh:
    for line in fh:
        c = line.rstrip('\n').split('\t')
        if len(c) >= 4:
            node_meta[c[0]] = (c[2], c[3])   # (length, rank)
print(f"  {len(node_meta):,} gene-overlapping nodes", file=sys.stderr)

# for each assembly: which gene-nodes does it walk?
sample_walked = {}
for sample in samples:
    nodes_bed_f = os.path.join(nodes_dir, f"{sample}.nodes.bed")
    if not os.path.exists(nodes_bed_f):
        print(f"  WARNING: {nodes_bed_f} not found", file=sys.stderr)
        sample_walked[sample] = set()
        continue
    walked = set()
    with open(nodes_bed_f) as fh:
        for line in fh:
            if line.startswith('#'): continue
            c = line.rstrip('\n').split('\t')
            if len(c) >= 8 and c[7] in node_meta:
                walked.add(c[7])
    sample_walked[sample] = walked
    print(f"  {sample}: {len(walked):,} gene-nodes walked", file=sys.stderr)

# write PAV matrix
print("Writing segment PAV matrix...", file=sys.stderr)
n = 0
with open(out_f, 'w') as out:
    out.write('\t'.join(
        ['node_id','start','end','node_rank','n_assemblies'] + samples
    ) + '\n')
    for node_id, (length, rank) in node_meta.items():
        pav   = [1 if node_id in sample_walked[s] else 0 for s in samples]
        n_asm = sum(pav)
        out.write('\t'.join(
            [node_id, '0', length, rank, str(n_asm)]
            + [str(v) for v in pav]
        ) + '\n')
        n += 1
        if n % 1000000 == 0:
            print(f"  {n:,} nodes written...", file=sys.stderr, end='\r')

print(f"\n  {n:,} nodes written", file=sys.stderr)
PYEOF

    log "  Segment PAV: $(wc -l < "${SEGMENT_PAV}") rows"
    mark_done "step3_segment_pav"
fi

# =============================================================================
# STEP 4a: Per-assembly gene coverage from raw intersect (parallel)
#
# Reuses the raw_intersect.bed files already produced in Step 1.
# Each file has cols:
#   1-9:  GFF3 gene record (chrom,source,feature,start,end,score,strand,phase,attrs)
#   10-13: node BED (chrom, start, end, node_id)
#   14:   overlap_bp  (from -wao in step 1)
#
# For each gene × node row:
#   look up PAV per assembly from segment_pav (which assemblies have node_id)
#   covered_bp[assembly] += overlap_bp × PAV[node][assembly]
#
# Parallel: each assembly processed independently
# =============================================================================
log "======================================================"
log "STEP 4a: Per-assembly gene coverage (parallel)"
log "======================================================"

mkdir -p "${OUTDIR}/gene_coverage"

compute_coverage_one() {
    local sample="$1"
    local raw_intersect="$2"
    local segment_pav="$3"
    local samples_csv="$4"
    local out_f="$5"
    local log_f="$6"

    python3 - "${sample}" "${raw_intersect}" \
              "${segment_pav}" "${samples_csv}" "${out_f}" \
        >> "${log_f}" 2>&1 << 'PYEOF'
import sys, re
from collections import defaultdict

sample        = sys.argv[1]
intersect_f   = sys.argv[2]
seg_pav_f     = sys.argv[3]
samples       = sys.argv[4].split(',')
out_f         = sys.argv[5]
N             = len(samples)

def parse_attr(s, key):
    m = re.search(r'(?:^|;)' + re.escape(key) + r'=([^;]+)', s)
    return m.group(1) if m else None

# load segment PAV: node_id → [pav per sample]
print(f"  [{sample}] Loading segment PAV...", file=sys.stderr)
node_pav = {}
with open(seg_pav_f) as fh:
    header = fh.readline().rstrip('\n').split('\t')
    sample_cols = []
    for s in samples:
        try: sample_cols.append(header.index(s))
        except ValueError: sample_cols.append(-1)
    for line in fh:
        c = line.rstrip('\n').split('\t')
        if not c: continue
        pav = []
        for col in sample_cols:
            try: pav.append(int(c[col]) if 0 <= col < len(c) else 0)
            except ValueError: pav.append(0)
        node_pav[c[0]] = pav

print(f"  [{sample}] {len(node_pav):,} nodes in PAV", file=sys.stderr)

# read raw intersect — accumulate covered_bp per gene per assembly
# cols: 0-8=GFF  9-12=node_BED(chrom,start,end,node_id)  13=overlap_bp
#
# KEY FIX for --feature CDS or exon:
#   When feature is a sub-gene feature (CDS, exon, UTR):
#     gene_id  = Parent= attribute (groups all CDS/exons to the gene)
#     gene_length = SUM of all sub-feature lengths (total coding/exonic bp)
#                   NOT the span from gene start to gene end (which includes introns)
#   When feature is gene:
#     gene_id  = ID= attribute
#     gene_length = gene end - gene start (as before)
#
# This ensures coverage_frac = covered_CDS_bp / total_CDS_bp
# rather than covered_CDS_bp / gene_span_including_introns

SUB_FEATURES = {'CDS', 'exon', 'five_prime_UTR', 'three_prime_UTR',
                'five_prime_utr', 'three_prime_utr', 'UTR', 'utr'}

gene_covered_bp = defaultdict(lambda: [0] * N)
gene_length     = defaultdict(int)   # SUM of sub-feature lengths per gene
gene_meta       = {}

with open(intersect_f) as fh:
    for line in fh:
        c = line.rstrip('\n').split('\t')
        if len(c) < 14: continue

        feat_type  = c[2]
        node_id    = c[12]
        try:
            ov_bp  = int(c[13])
        except ValueError: continue

        if node_id == '.': continue   # no-hit row from -wao

        pav = node_pav.get(node_id)
        if pav is None: continue

        attrs   = c[8]
        chrom   = c[0]
        try:
            g_start = int(c[3]) - 1   # GFF3 1-based → 0-based
            g_end   = int(c[4])
        except ValueError: continue

        feat_len = g_end - g_start

        # resolve gene_id:
        #   sub-gene feature (CDS, exon) → use Parent= as gene_id
        #   gene feature                 → use ID= as gene_id
        if feat_type in SUB_FEATURES:
            gene_id = parse_attr(attrs, 'Parent') or \
                      parse_attr(attrs, 'gene_id') or \
                      f"{chrom}:{g_start+1}-{g_end}"
        else:
            gene_id = parse_attr(attrs, 'ID') or \
                      parse_attr(attrs, 'Name') or \
                      f"{chrom}:{g_start+1}-{g_end}"

        gene_id = re.sub(r'^(gene:|transcript:|mRNA:)', '', gene_id)

        # accumulate gene_length as sum of sub-feature lengths
        # for gene features this is called once (full span)
        # for CDS/exon features this sums all exon/CDS lengths
        gene_length[gene_id] += feat_len

        if gene_id not in gene_meta:
            gene_meta[gene_id] = {
                'chrom': chrom, 'start': str(g_start+1),
                'end': str(g_end), 'strand': c[6], 'attrs': attrs
            }

        if ov_bp > 0:
            for i, v in enumerate(pav):
                if v > 0:
                    gene_covered_bp[gene_id][i] += ov_bp

# write coverage file
with open(out_f, 'w') as out:
    out.write('\t'.join(
        ['gene_id','gene_length','chrom','start','end','strand','attrs']
        + [f"covered_bp_{s}" for s in samples]
    ) + '\n')
    for gene_id in sorted(gene_meta):
        meta  = gene_meta[gene_id]
        g_len = gene_length[gene_id]
        out.write('\t'.join([
            gene_id, str(g_len),
            meta['chrom'], meta['start'], meta['end'],
            meta['strand'], meta['attrs']
        ] + [str(bp) for bp in gene_covered_bp[gene_id]]) + '\n')

print(f"  [{sample}] {len(gene_meta):,} genes written", file=sys.stderr)
PYEOF
}
export -f compute_coverage_one

PARALLEL_INPUT=""
for sample in "${SAMPLES[@]}"; do
    if is_done "step4a_coverage_${sample}"; then
        skip "step4a_coverage_${sample}"
        continue
    fi
    raw_intersect="${OUTDIR}/logs/gene_nodes_${sample}.raw_intersect.bed"
    if [ ! -f "${raw_intersect}" ]; then
        log "  WARNING: raw intersect not found for ${sample}: ${raw_intersect}"
        log "  Delete step1_gene_nodes checkpoint and rerun step 1"
        continue
    fi
    out_f="${OUTDIR}/gene_coverage/${sample}.gene_coverage.tsv"
    log_f="${OUTDIR}/logs/step4a_${sample}.log"
    PARALLEL_INPUT+="${sample}\t${raw_intersect}\t${SEGMENT_PAV}\t${SAMPLES_CSV}\t${out_f}\t${log_f}\n"
done

if [ -n "${PARALLEL_INPUT}" ]; then
    log "  Computing gene coverage (${JOBS} parallel jobs)..."
    printf "%b" "${PARALLEL_INPUT}" | \
        parallel --jobs "${JOBS}" --colsep '\t' --halt now,fail=1 \
                 compute_coverage_one {1} {2} {3} {4} {5} {6}
    for sample in "${SAMPLES[@]}"; do
        out_f="${OUTDIR}/gene_coverage/${sample}.gene_coverage.tsv"
        [ -f "${out_f}" ] && mark_done "step4a_coverage_${sample}"
    done
fi

for sample in "${SAMPLES[@]}"; do
    out_f="${OUTDIR}/gene_coverage/${sample}.gene_coverage.tsv"
    [ -f "${out_f}" ] && \
        log "  ${sample}: $(( $(wc -l < "${out_f}") - 1 )) genes"
done

# =============================================================================
# STEP 4b: Join per-assembly coverage → gene PAV matrix
# =============================================================================
log "======================================================"
log "STEP 4b: Build gene PAV matrix"
log "======================================================"

GENE_PAV="${OUTDIR}/gene_pav.tsv"
GENE_PAV_CLEAN="${OUTDIR}/gene_pav.clean.tsv"
PANGENOME_GFF="${OUTDIR}/pangenome_annotation.gff3"
STATS_OUT="${OUTDIR}/gene_presence_stats.tsv"

if is_done "step4b_gene_pav"; then
    skip "step4b_gene_pav"
else
    COV_FILES=""
    for sample in "${SAMPLES[@]}"; do
        f="${OUTDIR}/gene_coverage/${sample}.gene_coverage.tsv"
        [ -f "${f}" ] && COV_FILES+="${f},"
    done
    COV_FILES="${COV_FILES%,}"

    python3 - "${COV_FILES}" "${SAMPLES_CSV}" "${OVERLAP}" \
              "${GENE_PAV}" "${PANGENOME_GFF}" \
        2>> "${OUTDIR}/logs/step4b.log" << 'PYEOF'
import sys, re
from collections import defaultdict

cov_files = sys.argv[1].split(',')
samples   = sys.argv[2].split(',')
min_cov   = float(sys.argv[3])
out_f     = sys.argv[4]
gff_out_f = sys.argv[5]
N         = len(samples)

gene_meta   = {}
gene_len    = defaultdict(int)   # SUM across all CDS/exon rows per gene
gene_cov    = defaultdict(lambda: [0] * N)
seen_annot  = set()
annot_lines = []

for f in cov_files:
    print(f"  Loading {f}...", file=sys.stderr)
    with open(f) as fh:
        fh.readline()  # skip header
        for line in fh:
            c = line.rstrip('\n').split('\t')
            if len(c) < 7 + N: continue
            gene_id = re.sub(r'^(gene:|transcript:|mRNA:)', '', c[0])
            try:
                g_len = int(c[1])
            except ValueError:
                g_len = 0

            # gene_len: accumulate (handles both gene-level and CDS/exon-level)
            # For gene feature: called once per gene → gene_len = gene span
            # For CDS/exon:     called once per sub-feature → gene_len = sum of exon lengths
            gene_len[gene_id] += g_len

            if gene_id not in gene_meta:
                gene_meta[gene_id] = {'chrom':c[2],'start':c[3],
                                      'end':c[4],'strand':c[5],'attrs':c[6]}

            # covered_bp: take MAX across assemblies from different files
            # (different assemblies' GFF3 may annotate same gene differently)
            for i in range(N):
                try:
                    bp = int(c[7 + i])
                    if bp > gene_cov[gene_id][i]:
                        gene_cov[gene_id][i] = bp
                except (ValueError, IndexError): pass

            annot_key = '\t'.join(c[2:7])
            if annot_key not in seen_annot:
                seen_annot.add(annot_key)
                annot_lines.append(c)

print(f"  {len(gene_meta):,} unique genes", file=sys.stderr)
core = acc = uniq = absent = 0

with open(out_f, 'w') as out:
    out.write('\t'.join(
        ['GeneID','AnnotSeqID','AnnotStart','AnnotEnd',
         'gene_length','n_assemblies','category']
        + [f"{s}_cov_frac" for s in samples] + samples
    ) + '\n')
    for gene_id in sorted(gene_meta):
        meta  = gene_meta[gene_id]
        g_len = gene_len.get(gene_id, 0)
        cov_fracs, pav = [], []
        for bp in gene_cov[gene_id]:
            frac = min(bp/g_len, 1.0) if g_len > 0 else 0.0
            cov_fracs.append(round(frac, 4))
            pav.append(1 if frac >= min_cov else 0)
        n_pres = sum(pav)
        if   n_pres == N: cat='core';      core   += 1
        elif n_pres == 0: cat='absent';    absent += 1
        elif n_pres == 1: cat='unique';    uniq   += 1
        else:             cat='accessory'; acc    += 1
        out.write('\t'.join([
            gene_id, meta['chrom'], meta['start'], meta['end'],
            str(g_len), str(n_pres), cat
        ] + [str(f) for f in cov_fracs] + [str(v) for v in pav]) + '\n')

print(f"  Core:{core:,} Acc:{acc:,} Unique:{uniq:,} Absent:{absent:,}",
      file=sys.stderr)

with open(gff_out_f, 'w') as out:
    out.write("##gff-version 3\n")
    out.write(f"# PanAnnoGraph min_coverage:{min_cov} samples:{','.join(samples)}\n")
    for c in annot_lines:
        out.write('\t'.join(c[:7]) + '\n')
PYEOF

    awk 'BEGIN{FS=OFS="\t"} NR==1{print;next} {sub(/^gene:/,"",  $1);print}' \
        "${GENE_PAV}" > "${GENE_PAV_CLEAN}"

    python3 - "${GENE_PAV_CLEAN}" "${STATS_OUT}" "${SAMPLES_CSV}" \
              "${SAMPLES_TSV}" \
        2>> "${OUTDIR}/logs/step4b.log" << 'PYEOF'
import sys, os, re
from collections import defaultdict

infile      = sys.argv[1]
outfile     = sys.argv[2]
samples     = sys.argv[3].split(',')
samples_tsv = sys.argv[4]   # needed to find GFF3 files for per-assembly counts
N = len(samples)

# load per-assembly gene counts from GFF3 files
def parse_attr(s, key):
    m = re.search(r'(?:^|;)' + re.escape(key) + r'=([^;]+)', s)
    return m.group(1) if m else None

sample_gffs = {}
with open(samples_tsv) as fh:
    for line in fh:
        line = line.rstrip('\n')
        if not line or line.startswith('#'): continue
        if line.lower().startswith('sample'): continue
        cols = re.split(r'[,\t]', line)
        if len(cols) >= 2:
            sample_gffs[cols[0].strip()] = cols[1].strip()

gff_counts = {}
for s in samples:
    gff = sample_gffs.get(s, '')
    if gff and os.path.exists(gff):
        n = sum(1 for l in open(gff)
                if not l.startswith('#') and
                len(l.split('\t')) >= 3 and
                l.split('\t')[2] == 'gene')
        gff_counts[s] = n
    else:
        gff_counts[s] = 0

totals = defaultdict(int)
unique = defaultdict(int)
core_n = acc_n = uniq_n = total_n = 0

with open(infile) as fh:
    header    = fh.readline().rstrip('\n').split('\t')
    pav_start = len(header) - N
    for line in fh:
        cols = line.rstrip('\n').split('\t')
        if len(cols) < pav_start + N: continue
        total_n += 1
        pav = [int(cols[pav_start + i]) for i in range(N)]
        n   = sum(pav)
        if   n == N: core_n += 1
        elif n == 1: uniq_n += 1
        elif n >  1: acc_n  += 1
        for i, v in enumerate(pav):
            if v > 0: totals[samples[i]] += 1
            if v > 0 and n == 1: unique[samples[i]] += 1

print(f"Total:{total_n:,} Core:{core_n:,} Acc:{acc_n:,} Unique:{uniq_n:,}",
      file=sys.stderr)

with open(outfile, 'w') as out:
    out.write('sample\tn_in_gff\tn_present\tpct_present\t'
              'n_unique\tpct_unique\tpct_unique_of_present\n')
    for s in samples:
        n_gff   = gff_counts[s]
        n_pres  = totals[s]
        n_uniq  = unique[s]
        pct_pres         = 100 * n_pres / n_gff  if n_gff  > 0 else 0
        pct_uniq         = 100 * n_uniq / n_gff  if n_gff  > 0 else 0
        pct_uniq_of_pres = 100 * n_uniq / n_pres if n_pres > 0 else 0
        out.write(
            f"{s}\t{n_gff}\t{n_pres}\t{pct_pres:.1f}\t"
            f"{n_uniq}\t{pct_uniq:.1f}\t{pct_uniq_of_pres:.1f}\n"
        )
PYEOF

    log "  Per-sample stats:"
    column -t -s $'\t' "${STATS_OUT}" | \
        while IFS= read -r l; do log "    ${l}"; done
    mark_done "step4b_gene_pav"
fi

# =============================================================================
# Summary
# =============================================================================
log "======================================================"
log "COMPLETE"
log "======================================================"
log "Outputs:"
log "  Gene nodes:             ${GENE_NODES}"
log "  Gene-node BED:          ${GENE_NODES_BED}"
log "  Segment PAV:            ${SEGMENT_PAV}"
log "  Gene PAV (clean):       ${GENE_PAV_CLEAN}"
log "  Pangenome GFF3:         ${PANGENOME_GFF}"
log "  Per-sample stats:       ${STATS_OUT}"
log "  Checkpoints:            ${OUTDIR}/checkpoints/"
log "  Logs:                   ${OUTDIR}/logs/"
log ""
log "Checkpoints — delete to rerun a step:"
log "  rm ${OUTDIR}/checkpoints/step1_gene_nodes.done"
log "  rm ${OUTDIR}/checkpoints/step2_gene_nodes_bed.done"
log "  rm ${OUTDIR}/checkpoints/step3_segment_pav.done"
log "  rm ${OUTDIR}/checkpoints/step4b_gene_pav.done"
