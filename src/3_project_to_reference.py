#!/usr/bin/env python3
"""
project_to_reference.py

Project assembly gene annotations to pangenome reference coordinate space
using the node BED as the coordinate bridge.
Output is a valid GFF3 ready for gffcompare.

Uses bisect for fast node lookup — O(log n) per feature instead of O(n).

Usage:
    python3 project_to_reference.py \\
        --gff      ganganF73.gff \\
        --nodes    ganganF73.nodes.bed \\
        --coverage ganganF73.gene_coverage.tsv \\
        --sample   ganganF73 \\
        --out      ganganF73.ref_coords.gff3 \\
        --feature  exon \\
        --level    mRNA \\
        --min_coverage 0.8 \\
        --min_identity 0.0
"""

import sys
import re
import os
import bisect
import argparse
from collections import defaultdict, OrderedDict

parser = argparse.ArgumentParser()
parser.add_argument("--gff",          required=True)
parser.add_argument("--nodes",        required=True)
parser.add_argument("--coverage",     required=True)
parser.add_argument("--sample",       required=True)
parser.add_argument("--out",          required=True)
parser.add_argument("--feature",      nargs="+", default=["exon"])
parser.add_argument("--level",        choices=["mRNA", "gene"], default="mRNA")
parser.add_argument("--min_coverage", type=float, default=0.8)
parser.add_argument("--min_identity", type=float, default=0.0)
args = parser.parse_args()

os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)


def parse_attr(attr_string, key):
    m = re.search(r'(?:^|;)' + re.escape(key) + r'=([^;]+)', attr_string)
    return m.group(1) if m else None

def clean_id(s):
    return re.sub(r'^(mRNA:|transcript:|gene:|CDS:|exon:)', '', s or '')

def merge_intervals(intervals):
    if not intervals:
        return []
    intervals = sorted(set(intervals))
    merged = [list(intervals[0])]
    for start, end in intervals[1:]:
        if start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged


# ============================================================
# Step 1: load coverage TSV → set of in_graph IDs
# ============================================================
print(f"[{args.sample}] Loading coverage TSV...", file=sys.stderr)

in_graph  = set()
gene_meta = {}

with open(args.coverage) as fh:
    header = fh.readline().rstrip('\n').split('\t')
    try:
        id_col       = 0
        status_col   = header.index("status")
        ingraph_col  = header.index("in_graph")
        identity_col = header.index("identity")
        coverage_col = header.index("coverage")
    except ValueError as e:
        print(f"ERROR: column not found: {e}", file=sys.stderr)
        sys.exit(1)

    for line in fh:
        cols = line.rstrip('\n').split('\t')
        if len(cols) <= max(id_col, status_col, ingraph_col):
            continue
        feat_id  = clean_id(cols[id_col])
        status   = cols[status_col]
        ingraph  = cols[ingraph_col]
        try:
            identity = float(cols[identity_col])
            coverage = float(cols[coverage_col])
        except ValueError:
            continue
        if ingraph == '1' \
                and coverage >= args.min_coverage \
                and identity >= args.min_identity:
            in_graph.add(feat_id)
            gene_meta[feat_id] = {
                'status':   status,
                'coverage': coverage,
                'identity': identity,
            }

print(f"[{args.sample}] {len(in_graph):,} transcripts to project", file=sys.stderr)


# ============================================================
# Step 2: load node BED — rank=0 only
# Build sorted arrays per chromosome for binary search
# ============================================================
print(f"[{args.sample}] Loading node BED...", file=sys.stderr)

# node_rows[chrom]  = list of node dicts, sorted by q_start
# node_starts[chrom] = list of q_start values (parallel, for bisect)
node_rows   = defaultdict(list)

with open(args.nodes) as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        cols = line.rstrip('\n').split('\t')
        if len(cols) < 10:
            continue
        try:
            rank = int(cols[6])
        except ValueError:
            continue
        if rank != 0:
            continue
        if cols[3] == '.' or cols[4] == '.' or cols[5] == '.':
            continue
        try:
            node_rows[cols[0]].append({
                'q_start': int(cols[1]),
                'q_end':   int(cols[2]),
                'g_chrom': cols[3],
                'g_start': int(cols[4]),
                'g_end':   int(cols[5]),
                'strand':  cols[8],
            })
        except ValueError:
            continue

# sort by q_start and build parallel start arrays
node_starts = {}
for chrom in node_rows:
    node_rows[chrom].sort(key=lambda x: x['q_start'])
    node_starts[chrom] = [n['q_start'] for n in node_rows[chrom]]

print(f"[{args.sample}] {sum(len(v) for v in node_rows.values()):,} ref nodes across "
      f"{len(node_rows)} chromosomes", file=sys.stderr)


def project_feature(chrom, feat_start, feat_end):
    """
    Project a feature to reference coordinates using binary search.
    O(log n + k) where k = number of overlapping nodes.
    """
    nodes  = node_rows.get(chrom)
    starts = node_starts.get(chrom)
    if not nodes:
        return None

    intervals = []

    # binary search: first node with q_start >= feat_start
    idx = bisect.bisect_left(starts, feat_start)

    # scan forward from idx: nodes with q_start in [feat_start, feat_end)
    i = idx
    while i < len(nodes) and nodes[i]['q_start'] < feat_end:
        node = nodes[i]
        if node['q_end'] > feat_start:   # overlaps
            _project_node(node, feat_start, feat_end, intervals)
        i += 1

    # scan backward from idx-1: nodes with q_start < feat_start
    # that may still overlap if their q_end > feat_start
    i = idx - 1
    while i >= 0:
        node = nodes[i]
        if node['q_end'] <= feat_start:
            break   # no earlier node can overlap
        _project_node(node, feat_start, feat_end, intervals)
        i -= 1

    if not intervals:
        return None

    ref_chrom = intervals[0][0]
    r_start   = min(iv[1] for iv in intervals)
    r_end     = max(iv[2] for iv in intervals)
    return ref_chrom, r_start, r_end


def _project_node(node, feat_start, feat_end, intervals):
    """Project the overlap of feat with node onto reference coords."""
    clamped_start = max(feat_start, node['q_start'])
    clamped_end   = min(feat_end,   node['q_end'])
    if clamped_end <= clamped_start:
        return

    offset_start = clamped_start - node['q_start']
    offset_end   = clamped_end   - node['q_start']
    node_len     = node['q_end'] - node['q_start']

    if node['strand'] == '+':
        r_start = node['g_start'] + offset_start
        r_end   = node['g_start'] + offset_end
    else:
        r_start = node['g_start'] + (node_len - offset_end)
        r_end   = node['g_start'] + (node_len - offset_start)

    intervals.append((node['g_chrom'], r_start, r_end))


# ============================================================
# Step 3: stream GFF, project in_graph transcripts
# ============================================================
print(f"[{args.sample}] Streaming GFF and projecting...", file=sys.stderr)

transcripts   = OrderedDict()
n_projected   = 0
n_skipped_id  = 0
n_skipped_map = 0

with open(args.gff) as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        cols = line.rstrip('\n').split('\t')
        if len(cols) < 9:
            continue

        feat_type = cols[2]
        if feat_type not in args.feature:
            continue

        chrom  = cols[0]
        try:
            feat_start = int(cols[3]) - 1
            feat_end   = int(cols[4])
        except ValueError:
            continue

        strand     = cols[6]
        attributes = cols[8]

        mrna_id = clean_id(
            parse_attr(attributes, "Parent")
            or parse_attr(attributes, "ID")
            or f"{chrom}:{feat_start}-{feat_end}"
        )

        check_id = mrna_id
        if args.level == "gene":
            check_id = re.sub(r'\.\d+$', '', mrna_id)

        if check_id not in in_graph:
            n_skipped_id += 1
            continue

        result = project_feature(chrom, feat_start, feat_end)
        if result is None:
            n_skipped_map += 1
            continue

        ref_chrom, ref_start, ref_end = result

        if mrna_id not in transcripts:
            meta = gene_meta.get(check_id, {})
            transcripts[mrna_id] = {
                'strand':   strand,
                'status':   meta.get('status', 'UNKNOWN'),
                'coverage': meta.get('coverage', 0.0),
                'identity': meta.get('identity', 0.0),
                'exons':    [],
            }

        transcripts[mrna_id]['exons'].append((ref_chrom, ref_start, ref_end))
        n_projected += 1

        if n_projected % 100000 == 0:
            print(f"  {n_projected:,} features projected...", file=sys.stderr, end='\r')

print(f"\n[{args.sample}] features projected     : {n_projected:,}", file=sys.stderr)
print(f"[{args.sample}] skipped (not in_graph) : {n_skipped_id:,}", file=sys.stderr)
print(f"[{args.sample}] skipped (no ref nodes) : {n_skipped_map:,}", file=sys.stderr)


# ============================================================
# Step 4: write GFF3
# ============================================================
print(f"[{args.sample}] Writing {args.out}...", file=sys.stderr)

tx_written    = 0
tx_flagged    = 0
status_counts = defaultdict(int)

with open(args.out, 'w') as out:
    out.write("##gff-version 3\n")
    out.write(f"# sample={args.sample}\n")
    out.write(f"# reference coordinate space\n")
    out.write(f"# min_coverage={args.min_coverage}  min_identity={args.min_identity}\n")

    for mrna_id, tx in transcripts.items():
        exons = tx['exons']
        if not exons:
            continue

        ref_chrom = exons[0][0]
        raw       = [(e[1], e[2]) for e in exons if e[0] == ref_chrom]
        merged    = merge_intervals(raw)
        if not merged:
            continue

        tx_start = merged[0][0]
        tx_end   = merged[-1][1]
        strand   = tx['strand']
        status   = tx['status']
        flagged  = status in ('HAS_DELETION', 'COMPLEX_SV')

        tx_attrs = (
            f"ID={mrna_id}_{args.sample};"
            f"sample={args.sample};"
            f"original_id={mrna_id};"
            f"status={status};"
            f"coverage={tx['coverage']:.3f};"
            f"identity={tx['identity']:.3f};"
            f"flagged={'True' if flagged else 'False'}"
        )

        out.write(
            f"{ref_chrom}\t{args.sample}\ttranscript\t"
            f"{tx_start+1}\t{tx_end}\t.\t{strand}\t.\t{tx_attrs}\n"
        )

        for i, (ex_start, ex_end) in enumerate(merged):
            out.write(
                f"{ref_chrom}\t{args.sample}\texon\t"
                f"{ex_start+1}\t{ex_end}\t.\t{strand}\t.\t"
                f"ID={mrna_id}_{args.sample}.exon{i+1};"
                f"Parent={mrna_id}_{args.sample}\n"
            )

        tx_written += 1
        if flagged:
            tx_flagged += 1
        status_counts[status] += 1

print("", file=sys.stderr)
print("=" * 55, file=sys.stderr)
print(f"[{args.sample}] OUTPUT SUMMARY", file=sys.stderr)
print("=" * 55, file=sys.stderr)
print(f"Transcripts written : {tx_written:,}", file=sys.stderr)
for status, count in sorted(status_counts.items()):
    print(f"  {status:<20}: {count:,}", file=sys.stderr)
print(f"Flagged (SV)        : {tx_flagged:,}", file=sys.stderr)
print(f"Output              : {args.out}", file=sys.stderr)
print("=" * 55, file=sys.stderr)
