#!/bin/bash
# =============================================================================
# run_gene_pav.sh
#
# Generate gene-level PAV table from PanAnnoGraph output.
# Uses ALL graph nodes (rank=0, rank=-1, rank>=1) by working in node-space,
# analogous to the wheat pangenome Watkins approach.
#
# Pipeline:
#   nodes.db + *.nodes.bed (from 1_gfa_to_bed.py)
#       ↓ build_all_assembly_segment_pav.sh
#   segment_pav_all.clean.bed  (node_id as chromosome, ALL nodes)
#       ↓ convert each assembly GFF3 to node-space coords
#   all_assemblies.node_space.gff3
#       ↓ bedtools intersect -loj -F 0.75
#   segment_pav_annotation.raw.bed
#       ↓ gene_pav_from_segment_pav.py
#   gene_pav.clean.tsv + pangenome_annotation.gff3
#
# Key improvement over previous version:
#   Old:  filter segment_pav.bed to rank=0 only → misses ~30% of nodes
#   New:  node_id as coordinate system → all nodes included
#
# Usage:
#   bash run_gene_pav.sh \
#       --nodes_db    results/node_db/nodes.db \
#       --nodes_dir   results/node_db/ \
#       --samples_tsv samples.tsv \
#       --outdir      results/gene_pav/ \
#       --scripts_dir scripts/ \
#       --feature     gene \
#       --overlap     0.75 \
#       --batch_size  1000
#
# samples.tsv (CSV or TSV):
#   sample_name,/path/to/assembly.gff3
# =============================================================================

set -euo pipefail

NODES_DB=""
NODES_DIR=""
SAMPLES_TSV=""
OUTDIR=""
SCRIPTS_DIR="."
FEATURE="gene"
OVERLAP=0.75
BATCH_SIZE=50000

usage() {
cat << USAGE
Usage: bash run_gene_pav.sh [OPTIONS]

Required:
  --nodes_db    PATH   nodes.db from 1_gfa_to_bed.py
  --nodes_dir   PATH   directory with <sample>.nodes.bed files
  --samples_tsv PATH   CSV/TSV: sample_name,gff3_path
  --outdir      PATH   output directory

Optional:
  --scripts_dir PATH   directory with gene_pav_from_segment_pav.py (default: .)
  --feature     STR    GFF3 feature type (default: gene)
  --overlap     FLOAT  min overlap fraction for bedtools -F (default: 0.75)
  --batch_size  INT    nodes per multiinter batch (default: 1000)
  --help

USAGE
exit 0
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --nodes_db)    NODES_DB="$2";    shift 2 ;;
        --nodes_dir)   NODES_DIR="$2";   shift 2 ;;
        --samples_tsv) SAMPLES_TSV="$2"; shift 2 ;;
        --outdir)      OUTDIR="$2";      shift 2 ;;
        --scripts_dir) SCRIPTS_DIR="$2"; shift 2 ;;
        --feature)     FEATURE="$2";     shift 2 ;;
        --overlap)     OVERLAP="$2";     shift 2 ;;
        --batch_size)  BATCH_SIZE="$2";  shift 2 ;;
        --help)        usage ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

for var in NODES_DB NODES_DIR SAMPLES_TSV OUTDIR; do
    [ -z "${!var}" ] && echo "ERROR: --${var,,} required" >&2 && exit 1
done
[ ! -f "${NODES_DB}" ]    && echo "ERROR: not found: ${NODES_DB}"    >&2 && exit 1
[ ! -f "${SAMPLES_TSV}" ] && echo "ERROR: not found: ${SAMPLES_TSV}" >&2 && exit 1

OUTDIR="${OUTDIR%/}"
NODES_DIR="${NODES_DIR%/}"
mkdir -p "${OUTDIR}/node_space_beds" \
         "${OUTDIR}/node_space_gffs" \
         "${OUTDIR}/batches" \
         "${OUTDIR}/multiinter"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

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
# STEP 1: Build all-nodes BED in node-space
# Each node → chrom=node_id, start=0, end=node_length
# Includes ALL nodes: rank=0 (ref), rank=-1 (alt bubble), rank>=1 (novel)
# =============================================================================
log "===== STEP 1: Build all-nodes BED ====="

ALL_NODES_BED="${OUTDIR}/all_nodes.bed"
GENOME_FILE="${OUTDIR}/all_nodes.genome"

python3 - "${NODES_DB}" "${ALL_NODES_BED}" "${GENOME_FILE}" << 'PYEOF'
import sys, sqlite3

db_path    = sys.argv[1]
out_bed    = sys.argv[2]
out_genome = sys.argv[3]

conn = sqlite3.connect(db_path)
cur  = conn.cursor()
cur.execute("SELECT node_id, length, rank FROM nodes ORDER BY CAST(node_id AS INTEGER)")
rows = cur.fetchall()
conn.close()

with open(out_bed, 'w') as bed, open(out_genome, 'w') as genome:
    for node_id, length, rank in rows:
        bed.write(f"{node_id}\t0\t{length}\t{rank}\n")
        genome.write(f"{node_id}\t{length}\n")

print(f"  {len(rows):,} nodes written", file=sys.stderr)
PYEOF

N_NODES=$(wc -l < "${ALL_NODES_BED}")
log "  All-nodes BED: ${N_NODES} nodes"

# =============================================================================
# STEP 2: Per-assembly node-space BED
# For each assembly: which nodes does it walk through?
# chrom=node_id, start=0, end=node_length
# =============================================================================
log "===== STEP 2: Per-assembly node-space BEDs ====="

NODE_SPACE_BEDS=()

for sample in "${SAMPLES[@]}"; do
    nodes_bed="${NODES_DIR}/${sample}.nodes.bed"
    if [ ! -f "${nodes_bed}" ]; then
        log "  WARNING: ${nodes_bed} not found — skipping ${sample}"
        continue
    fi

    out_bed="${OUTDIR}/node_space_beds/${sample}.node_space.bed"

    python3 - "${nodes_bed}" "${ALL_NODES_BED}" "${out_bed}" "${sample}" << 'PYEOF'
import sys

nodes_bed_f = sys.argv[1]
all_nodes_f = sys.argv[2]
out_f       = sys.argv[3]
sample      = sys.argv[4]

# load node lengths
node_len = {}
with open(all_nodes_f) as fh:
    for line in fh:
        c = line.rstrip('\n').split('\t')
        if len(c) >= 3:
            try: node_len[c[0]] = int(c[2])
            except ValueError: pass

# extract unique node_ids walked by this assembly (col 8, 0-based col 7)
walked = set()
with open(nodes_bed_f) as fh:
    for line in fh:
        if line.startswith('#'): continue
        c = line.rstrip('\n').split('\t')
        if len(c) >= 8:
            walked.add(c[7])

n_written = 0
with open(out_f, 'w') as out:
    for node_id in sorted(walked, key=lambda x: int(x) if x.isdigit() else 0):
        length = node_len.get(node_id)
        if length is not None:
            out.write(f"{node_id}\t0\t{length}\n")
            n_written += 1

print(f"  {sample}: {len(walked):,} nodes walked → {n_written:,} written",
      file=sys.stderr)
PYEOF

    NODE_SPACE_BEDS+=("${out_bed}")
    log "  ${sample}: $(wc -l < "${out_bed}") nodes"
done

# =============================================================================
# STEP 3: bedtools multiinter in batches
# Analogous to wheat PDF run_multiinter_by_contig_batches.sh
# =============================================================================
log "===== STEP 3: bedtools multiinter (batch_size=${BATCH_SIZE}) ====="

NODE_LIST="${OUTDIR}/node_ids.list"
cut -f1 "${ALL_NODES_BED}" > "${NODE_LIST}"
N_TOTAL=$(wc -l < "${NODE_LIST}")
log "  Total nodes: ${N_TOTAL}"

split -d -a 6 -l "${BATCH_SIZE}" "${NODE_LIST}" "${OUTDIR}/batches/batch_"
N_BATCHES=$(ls "${OUTDIR}/batches/batch_"?????? 2>/dev/null | wc -l)
log "  ${N_BATCHES} batches"

NAMES=("all_nodes" "${SAMPLES[@]}")

for batch_file in "${OUTDIR}"/batches/batch_??????; do
    batch_id=$(basename "${batch_file}")
    batch_dir="${OUTDIR}/batches/${batch_id}_beds"
    mkdir -p "${batch_dir}"

    # all_nodes.bed subset
    all_nodes_batch="${batch_dir}/all_nodes.bed"
    awk 'NR==FNR{keep[$1]=1; next} ($1 in keep)' \
        "${batch_file}" "${ALL_NODES_BED}" > "${all_nodes_batch}"

    # per-assembly subsets
    asm_beds=("${all_nodes_batch}")
    for sample in "${SAMPLES[@]}"; do
        src="${OUTDIR}/node_space_beds/${sample}.node_space.bed"
        [ ! -f "${src}" ] && continue
        out="${batch_dir}/${sample}.bed"
        awk 'NR==FNR{keep[$1]=1; next} ($1 in keep)' \
            "${batch_file}" "${src}" > "${out}"
        asm_beds+=("${out}")
    done

    bedtools multiinter \
        -header \
        -g "${GENOME_FILE}" \
        -i "${asm_beds[@]}" \
        -names "${NAMES[@]}" \
        > "${OUTDIR}/multiinter/${batch_id}.multiinter.bed"
done

# =============================================================================
# STEP 4: Concatenate multiinter batches
# =============================================================================
log "===== STEP 4: Concatenating multiinter output ====="

MULTIINTER_OUT="${OUTDIR}/segment_pav_all.bed"
first=1
for f in "${OUTDIR}"/multiinter/batch_??????.multiinter.bed; do
    if [ "${first}" -eq 1 ]; then cat "${f}" > "${MULTIINTER_OUT}"; first=0
    else tail -n +2 "${f}" >> "${MULTIINTER_OUT}"; fi
done

N_ROWS=$(wc -l < "${MULTIINTER_OUT}")
log "  Combined multiinter: ${N_ROWS} rows"

# =============================================================================
# STEP 5: Build clean segment PAV table
# node_id | start | end | node_rank | n_assemblies | sample1 | sample2 | ...
# =============================================================================
log "===== STEP 5: Building clean segment PAV table ====="

SEGMENT_PAV_CLEAN="${OUTDIR}/segment_pav_all.clean.bed"

python3 - "${MULTIINTER_OUT}" "${ALL_NODES_BED}" \
          "${SEGMENT_PAV_CLEAN}" "${SAMPLES_CSV}" << 'PYEOF'
import sys

multiinter_f = sys.argv[1]
all_nodes_f  = sys.argv[2]
out_f        = sys.argv[3]
samples      = sys.argv[4].split(',')

# load node ranks
node_rank = {}
with open(all_nodes_f) as fh:
    for line in fh:
        c = line.rstrip('\n').split('\t')
        if len(c) >= 4:
            node_rank[c[0]] = c[3]

with open(multiinter_f) as fh, open(out_f, 'w') as out:
    header = fh.readline().rstrip('\n').split('\t')
    out.write('\t'.join(
        ['node_id','start','end','node_rank','n_assemblies'] + samples
    ) + '\n')

    # find sample column indices
    sample_cols = {}
    for s in samples:
        try: sample_cols[s] = header.index(s)
        except ValueError:
            print(f"WARNING: {s} not in header", file=sys.stderr)

    num_col = header.index('num') if 'num' in header else 3

    for line in fh:
        c = line.rstrip('\n').split('\t')
        if not c or c[0].startswith('#'): continue
        node_id = c[0]
        rank    = node_rank.get(node_id, '.')
        n_asm   = c[num_col] if len(c) > num_col else '0'
        pav     = [c[sample_cols[s]] if s in sample_cols and len(c) > sample_cols[s]
                   else '0' for s in samples]
        out.write('\t'.join([node_id, c[1], c[2], rank, n_asm] + pav) + '\n')
PYEOF

log "  Clean segment PAV: ${SEGMENT_PAV_CLEAN}"

# =============================================================================
# STEP 6: Convert GFF3 files to node-space coordinates
# For each gene, find overlapping nodes via nodes.bed → write node-space GFF3
# =============================================================================
log "===== STEP 6: Converting GFF3 to node-space ====="

NODE_SPACE_GFFS=()

for sample in "${SAMPLES[@]}"; do
    gff="${SAMPLE_GFF[$sample]}"
    nodes_bed="${NODES_DIR}/${sample}.nodes.bed"
    out_gff="${OUTDIR}/node_space_gffs/${sample}.node_space.gff3"

    python3 - "${gff}" "${nodes_bed}" "${out_gff}" \
              "${sample}" "${FEATURE}" "${ALL_NODES_BED}" << 'PYEOF'
import sys, re, bisect
from collections import defaultdict

gff_f       = sys.argv[1]
nodes_bed_f = sys.argv[2]
out_f       = sys.argv[3]
sample      = sys.argv[4]
feature     = sys.argv[5]
all_nodes_f = sys.argv[6]

def parse_attr(s, key):
    m = re.search(r'(?:^|;)' + re.escape(key) + r'=([^;]+)', s)
    return m.group(1) if m else None

# load node lengths
node_len = {}
with open(all_nodes_f) as fh:
    for line in fh:
        c = line.rstrip('\n').split('\t')
        if len(c) >= 3:
            try: node_len[c[0]] = int(c[2])
            except: pass

# build interval index from nodes.bed
node_ivs = defaultdict(list)
with open(nodes_bed_f) as fh:
    for line in fh:
        if line.startswith('#'): continue
        c = line.rstrip('\n').split('\t')
        if len(c) < 8: continue
        try:
            node_ivs[c[0]].append((int(c[1]), int(c[2]), c[7]))
        except ValueError: continue

for chrom in node_ivs:
    node_ivs[chrom].sort()

n_genes = n_nodes = 0

with open(gff_f) as fh, open(out_f, 'w') as out:
    out.write("##gff-version 3\n")
    out.write(f"# sample={sample} coordinate_space=node_space\n")

    for line in fh:
        if line.startswith('#'): continue
        c = line.rstrip('\n').split('\t')
        if len(c) < 9 or c[2] != feature: continue
        try:
            g_start = int(c[3]) - 1
            g_end   = int(c[4])
        except ValueError: continue

        chrom  = c[0]
        strand = c[6]
        attrs  = c[8]
        gene_id = re.sub(r'^gene:', '',
                  parse_attr(attrs,'ID') or
                  parse_attr(attrs,'Name') or
                  f"{chrom}:{g_start}-{g_end}")

        ivs = node_ivs.get(chrom, [])
        if not ivs: continue

        starts = [iv[0] for iv in ivs]
        found  = []
        idx = bisect.bisect_left(starts, g_start)
        i = idx
        while i < len(ivs) and ivs[i][0] < g_end:
            if ivs[i][1] > g_start: found.append(ivs[i])
            i += 1
        i = idx - 1
        while i >= 0:
            if ivs[i][1] <= g_start: break
            found.append(ivs[i])
            i -= 1

        if not found: continue
        n_genes += 1

        for q_start, q_end, node_id in found:
            length = node_len.get(node_id, q_end - q_start)
            new_attrs = (
                f"ID={gene_id}_{sample}_{node_id};"
                f"gene_id={gene_id};sample={sample};"
                f"original_chrom={chrom};"
                f"original_start={g_start+1};original_end={g_end};"
                f"node_id={node_id}"
            )
            out.write('\t'.join([
                node_id, sample, feature,
                "1", str(length), ".", strand, ".", new_attrs
            ]) + '\n')
            n_nodes += 1

print(f"  {sample}: {n_genes:,} genes → {n_nodes:,} node-space rows",
      file=sys.stderr)
PYEOF

    NODE_SPACE_GFFS+=("${out_gff}")
    log "  ${sample}: $(grep -c -v '^#' "${out_gff}") node-space rows"
done

# =============================================================================
# STEP 7: Sort and concatenate all node-space GFF3 files
# =============================================================================
log "===== STEP 7: Concatenating node-space GFF3 files ====="

ALL_GFF="${OUTDIR}/all_assemblies.node_space.gff3"
GFF_SORTED="${OUTDIR}/all_assemblies.node_space.sorted.gff3"

{
    echo "##gff-version 3"
    for gff in "${NODE_SPACE_GFFS[@]}"; do
        grep -v '^#' "${gff}"
    done
} > "${ALL_GFF}"

grep -v '^#' "${ALL_GFF}" | sort -k1,1 -k4,4n > "${GFF_SORTED}"
log "  Sorted node-space GFF3: $(wc -l < "${GFF_SORTED}") rows"

# =============================================================================
# STEP 8: bedtools intersect
# -a segment_pav_all.clean.bed (node_id as chrom)
# -b all_assemblies.node_space.sorted.gff3 (node_id as chrom)
# Both share the same coordinate system → valid intersection
# =============================================================================
log "===== STEP 8: bedtools intersect (F=${OVERLAP}) ====="

# strip header from segment PAV for bedtools
SEGMENT_PAV_NOHEADER="${OUTDIR}/segment_pav_noheader.bed"
tail -n +2 "${SEGMENT_PAV_CLEAN}" | sort -k1,1 -k2,2n > "${SEGMENT_PAV_NOHEADER}"

RAW_BED="${OUTDIR}/segment_pav_annotation.raw.bed"

bedtools intersect \
    -loj \
    -F "${OVERLAP}" \
    -a "${SEGMENT_PAV_NOHEADER}" \
    -b "${GFF_SORTED}" \
    > "${RAW_BED}"

N_RAW=$(wc -l < "${RAW_BED}")
log "  Raw intersect: ${N_RAW} rows"

# =============================================================================
# STEP 9: Generate gene PAV table
# Analogous to wheat PDF gene_pav_from_raw.py
# =============================================================================
log "===== STEP 9: Generating gene PAV table ====="

GENE_PAV="${OUTDIR}/gene_pav.tsv"
PANGENOME_GFF="${OUTDIR}/pangenome_annotation.gff3"

python3 "${SCRIPTS_DIR}/gene_pav_from_segment_pav.py" \
    --raw         "${RAW_BED}" \
    --samples     "${SAMPLES_CSV}" \
    --out         "${GENE_PAV}" \
    --out_gff     "${PANGENOME_GFF}" \
    --feature     "${FEATURE}" \
    --min_overlap "${OVERLAP}"

# =============================================================================
# STEP 10: Clean gene IDs
# Analogous to wheat PDF:
#   awk 'NR==1{print} NR>1{sub(/^gene:/, "", $1); print}' gene_PAV.tsv
# =============================================================================
log "===== STEP 10: Cleaning gene IDs ====="

GENE_PAV_CLEAN="${OUTDIR}/gene_pav.clean.tsv"
awk 'BEGIN{FS=OFS="\t"} NR==1{print; next} {sub(/^gene:/, "", $1); print}' \
    "${GENE_PAV}" > "${GENE_PAV_CLEAN}"

# =============================================================================
# STEP 11: Per-assembly summary stats
# =============================================================================
log "===== STEP 11: Per-assembly stats ====="

STATS_OUT="${OUTDIR}/gene_presence_stats.tsv"

python3 - "${GENE_PAV_CLEAN}" "${STATS_OUT}" "${SAMPLES_CSV}" << 'PYEOF'
import sys
from collections import defaultdict

infile  = sys.argv[1]
outfile = sys.argv[2]
samples = sys.argv[3].split(',')
N       = len(samples)
PAV_START = 6

totals = defaultdict(int)
unique = defaultdict(int)
core_n = acc_n = uniq_n = total_n = 0

with open(infile) as fh:
    fh.readline()
    for line in fh:
        cols = line.rstrip('\n').split('\t')
        if len(cols) < PAV_START + N: continue
        total_n += 1
        pav    = [int(cols[PAV_START + i]) for i in range(N)]
        n_pres = sum(pav)
        if n_pres == N: core_n += 1
        elif n_pres == 1: uniq_n += 1
        elif n_pres > 1: acc_n  += 1
        for i, v in enumerate(pav):
            if v > 0: totals[samples[i]] += 1
            if v > 0 and n_pres == 1: unique[samples[i]] += 1

with open(outfile, 'w') as out:
    out.write('\t'.join(['sample','n_present','n_unique','pct_present']) + '\n')
    for s in samples:
        pct = 100 * totals[s] / total_n if total_n > 0 else 0
        out.write(f"{s}\t{totals[s]}\t{unique[s]}\t{pct:.1f}\n")

print(f"Total:     {total_n:,}", file=sys.stderr)
print(f"Core:      {core_n:,} ({100*core_n/total_n:.1f}%)", file=sys.stderr)
print(f"Accessory: {acc_n:,}  ({100*acc_n/total_n:.1f}%)", file=sys.stderr)
print(f"Unique:    {uniq_n:,} ({100*uniq_n/total_n:.1f}%)", file=sys.stderr)
PYEOF

log "========================================"
log "GENE PAV COMPLETE"
log "========================================"
log "Outputs:"
log "  All-nodes BED:       ${ALL_NODES_BED}"
log "  Segment PAV (all):   ${SEGMENT_PAV_CLEAN}"
log "  Node-space GFF3s:    ${OUTDIR}/node_space_gffs/"
log "  Raw intersect:       ${RAW_BED}"
log "  Gene PAV:            ${GENE_PAV_CLEAN}"
log "  Pangenome GFF3:      ${PANGENOME_GFF}"
log "  Per-sample stats:    ${STATS_OUT}"
