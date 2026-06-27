#!/usr/bin/env python3
"""
2_build_gene_node_index.py

Build a gene-node index from bedtools intersect output (exon + intron features).

For each gene in each assembly, records the ordered exon/intron node structure
from the W-line walk topology — not from linear coordinates.

Also builds an inverted index: node_id → list of (assembly, gene_id) pairs
for fast candidate pair detection in step 5.

Input:
    --intersect   <sample>.intersect.bed   (exon + intron rows, from step 3)
    --sample      sample name
    --out_genes   <sample>.gene_node_index.json
    --out_inverted node_genes_<sample>.tsv  (appended — run for all samples then merge)

Usage (per sample):
    python3 2_build_gene_node_index.py \
        --intersect  ganganF73.intersect.bed \
        --sample     ganganF73 \
        --out_genes  ganganF73.gene_node_index.json \
        --out_inverted node_genes.tsv
"""

import sys
import re
import json
import argparse
from collections import defaultdict

parser = argparse.ArgumentParser()
parser.add_argument("--intersect",    required=True,
                    help="bedtools intersect -wao output (exon + intron features)")
parser.add_argument("--sample",       required=True,
                    help="Assembly/sample name")
parser.add_argument("--out_genes",    required=True,
                    help="Output JSON: gene-node index for this sample")
parser.add_argument("--out_inverted", required=True,
                    help="Output TSV: node_id → gene entries (append mode)")
args = parser.parse_args()

EXPECTED_FEATURES = {"exon", "intron"}


def parse_attr(attr_string, key):
    m = re.search(r'(?:^|;)' + re.escape(key) + r'=([^;]+)', attr_string)
    return m.group(1) if m else None


def clean_id(s):
    return re.sub(r'^(mRNA:|transcript:|gene:)', '', s or '')


# ============================================================
# Data structures
# genes[mrna_id] = {
#     'assembly':      str,
#     'chrom':         str,
#     'strand':        str,
#     'features':      list of feature dicts (ordered by feat_start)
#     'exon_nodes':    set of node_ids
#     'intron_nodes':  set of node_ids
#     'all_nodes':     set of node_ids
# }
#
# feature dict = {
#     'type':    'exon' or 'intron',
#     'order':   int (1-based, per feature type),
#     'start':   int (0-based feat_start, for ordering),
#     'end':     int,
#     'nodes':   {node_id: overlap_bp}
#     'rank_bp': {'ref': int, 'snp': int, 'indel': int, 'novel': int}
# }
# ============================================================

# intermediate: group rows by (mrna_id, feat_type, feat_start, feat_end)
# then collapse into ordered feature list
feat_nodes = defaultdict(lambda: defaultdict(lambda: {
    'overlap_bp': {},   # node_id → overlap_bp
    'rank_bp':    {'ref': 0, 'snp': 0, 'indel': 0, 'novel': 0},
}))

# gene-level metadata
gene_meta = {}   # mrna_id → {chrom, strand, feat_intervals}

# inverted index
node_genes = defaultdict(list)   # node_id → [(assembly, mrna_id)]

n_lines = 0
n_skip  = 0
n_no_hit = 0

print(f"[{args.sample}] Reading intersect file...", file=sys.stderr)

with open(args.intersect) as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        cols = line.rstrip('\n').split('\t')
        if len(cols) < 20:
            n_skip += 1
            continue

        feat_type = cols[2]
        if feat_type not in EXPECTED_FEATURES:
            n_skip += 1
            continue

        chrom  = cols[0]
        try:
            feat_start = int(cols[3]) - 1   # GFF 1-based → 0-based
            feat_end   = int(cols[4])
        except ValueError:
            n_skip += 1
            continue

        strand     = cols[6]
        attributes = cols[8]

        mrna_id = clean_id(
            parse_attr(attributes, "Parent")
            or parse_attr(attributes, "ID")
            or f"{chrom}:{feat_start}-{feat_end}"
        )

        try:
            overlap_bp = int(cols[-1])
        except ValueError:
            n_skip += 1
            continue

        # record gene metadata
        if mrna_id not in gene_meta:
            gene_meta[mrna_id] = {
                'chrom':    chrom,
                'strand':   strand,
                'features': set(),  # set of (feat_type, feat_start, feat_end) tuples
            }
        gene_meta[mrna_id]['features'].add((feat_type, feat_start, feat_end))

        if overlap_bp == 0:
            n_no_hit += 1
            n_lines  += 1
            continue

        # node columns
        try:
            node_q_start = int(cols[10])
            node_q_end   = int(cols[11])
            rank_str     = cols[15]
            node_id      = int(cols[16])
            rank = -1 if rank_str in ('.', '') else int(rank_str)
        except (ValueError, IndexError):
            n_skip += 1
            continue

        node_len = node_q_end - node_q_start

        # key = (mrna_id, feat_type, feat_start, feat_end)
        feat_key = (mrna_id, feat_type, feat_start, feat_end)

        # accumulate node overlap
        existing = feat_nodes[feat_key]['overlap_bp'].get(node_id, 0)
        feat_nodes[feat_key]['overlap_bp'][node_id] = max(existing, overlap_bp)

        # accumulate rank_bp
        rb = feat_nodes[feat_key]['rank_bp']
        if rank == 0:
            rb['ref']   += overlap_bp
        elif rank == -1:
            if node_len == 1:
                rb['snp']   += overlap_bp
            else:
                rb['indel'] += overlap_bp
        elif rank >= 1:
            rb['novel'] += overlap_bp

        # inverted index — only add once per (node, gene)
        entry = (args.sample, mrna_id)
        if entry not in node_genes[node_id]:
            node_genes[node_id].append(entry)

        n_lines += 1

print(f"[{args.sample}]   {n_lines:,} lines processed", file=sys.stderr)
print(f"[{args.sample}]   {n_skip:,} skipped", file=sys.stderr)
print(f"[{args.sample}]   {n_no_hit:,} no-hit rows", file=sys.stderr)
print(f"[{args.sample}]   {len(gene_meta):,} genes", file=sys.stderr)


# ============================================================
# Build ordered gene-node index
# Sort features by feat_start (5'→3') then assign order per type
# ============================================================

print(f"[{args.sample}] Building gene-node index...", file=sys.stderr)

genes = {}

for mrna_id, meta in gene_meta.items():
    # sort features by start position
    sorted_feats = sorted(meta['features'], key=lambda x: x[1])

    # assign order per feature type
    exon_order   = 0
    intron_order = 0
    features     = []
    exon_nodes   = {}   # node_id → overlap_bp
    intron_nodes = {}
    all_nodes    = {}

    for feat_type, feat_start, feat_end in sorted_feats:
        feat_key = (mrna_id, feat_type, feat_start, feat_end)
        fn = feat_nodes.get(feat_key)

        if feat_type == 'exon':
            exon_order += 1
            order = exon_order
        else:
            intron_order += 1
            order = intron_order

        nodes    = fn['overlap_bp']   if fn else {}
        rank_bp  = fn['rank_bp']      if fn else {'ref': 0, 'snp': 0, 'indel': 0, 'novel': 0}

        features.append({
            'type':    feat_type,
            'order':   order,
            'start':   feat_start,
            'end':     feat_end,
            'nodes':   nodes,
            'rank_bp': rank_bp,
        })

        if feat_type == 'exon':
            exon_nodes.update(nodes)
        else:
            intron_nodes.update(nodes)
        all_nodes.update(nodes)

    genes[mrna_id] = {
        'assembly':     args.sample,
        'chrom':        meta['chrom'],
        'strand':       meta['strand'],
        'features':     features,
        'exon_nodes':   list(exon_nodes.keys()),
        'intron_nodes': list(intron_nodes.keys()),
        'all_nodes':    list(all_nodes.keys()),
    }

print(f"[{args.sample}]   {len(genes):,} gene-node records built", file=sys.stderr)


# ============================================================
# Write gene-node index as JSON
# ============================================================
with open(args.out_genes, 'w') as out:
    json.dump(genes, out)

print(f"[{args.sample}] Gene-node index → {args.out_genes}", file=sys.stderr)


# ============================================================
# Write inverted index (append mode — one line per node)
# Format: node_id <TAB> assembly <TAB> mrna_id
# ============================================================
with open(args.out_inverted, 'a') as out:
    for node_id, entries in node_genes.items():
        for assembly, mrna_id in entries:
            out.write(f"{node_id}\t{assembly}\t{mrna_id}\n")

print(f"[{args.sample}] Inverted index appended → {args.out_inverted}", file=sys.stderr)
print(f"[{args.sample}]   {sum(len(v) for v in node_genes.values()):,} node-gene entries", file=sys.stderr)	

