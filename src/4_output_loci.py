#!/usr/bin/env python3
"""
4_output_loci.py

Output loci from the locus graph in two forms:

  Reference-anchored loci (has_ref_anchor=1):
    Project constitutive exon nodes to westar linear coords
    → <sample>.ref_coords.gff3 per assembly
    → merged via gffcompare (called externally)

  Novel loci (has_ref_anchor=0):
    Topological sort of shared nodes → anchor to best assembly
    → novel_loci.tsv

  PAV matrix:
    Already written by step 5 (pav_matrix.tsv)
    Here we add the locus_node_index.tsv needed by step 8 (node counts)

Input:
    --loci         loci/locus_graph.tsv         (from step 5)
    --node_class   loci/node_classification.tsv (from step 5)
    --gene_indexes <sample>.gene_node_index.json ...  (from step 4)
    --nodes_beds   <sample>.nodes.bed ...        (from step 1)
    --adjacency    node_adjacency.tsv            (from step 1)
    --samples      ganganF73,no2127,...
    --out_dir      loci/output/

Output:
    loci/output/<sample>.ref_coords.gff3   (per anchored assembly)
    loci/output/novel_loci.tsv
    loci/output/locus_node_index.tsv       (for step 8 node counts)

Usage:
    python3 4_output_loci.py \
        --loci         loci/locus_graph.tsv \
        --node_class   loci/node_classification.tsv \
        --gene_indexes ganganF73.gene_node_index.json no2127.gene_node_index.json ... \
        --nodes_beds   ganganF73.nodes.bed no2127.nodes.bed ... \
        --adjacency    node_adjacency.tsv \
        --samples      ganganF73,no2127,quintaA,shengli3,tapidor3,westar,zheyou73,zs11 \
        --out_dir      loci/output/
"""

import sys
import os
import json
import bisect
import argparse
from collections import defaultdict

parser = argparse.ArgumentParser()
parser.add_argument("--loci",         required=True)
parser.add_argument("--node_class",   required=True)
parser.add_argument("--gene_indexes", nargs="+", required=True)
parser.add_argument("--nodes_beds",   nargs="+", required=True)
parser.add_argument("--adjacency",    required=True)
parser.add_argument("--samples",      required=True)
parser.add_argument("--out_dir",      required=True)
parser.add_argument("--min_coverage", type=float, default=0.8,
                    help="Min constitutive exon fraction to project (default: 0.8)")
args = parser.parse_args()

os.makedirs(args.out_dir, exist_ok=True)
ALL_SAMPLES = args.samples.split(',')


# ============================================================
# Load locus graph
# ============================================================

print("Loading locus graph...", file=sys.stderr)

loci = {}       # locus_id → dict
member_to_locus = {}   # (assembly, mrna_id) → locus_id

with open(args.loci) as fh:
    header = fh.readline().rstrip('\n').split('\t')
    # find sample PAV columns
    fixed_cols = ['locus_id','category','de_confidence','n_assemblies','assemblies',
                  'min_jaccard_exon','mean_jaccard_exon','max_indel_frac',
                  'max_snp_frac','mean_const_frac','has_ref_anchor',
                  'n_constitutive_exon','n_constitutive_intron']
    n_fixed = len(fixed_cols)

    for line in fh:
        cols = line.rstrip('\n').split('\t')
        if not cols or cols[0].startswith('#'):
            continue
        locus_id = cols[0]
        pav = {s: int(cols[n_fixed + i]) for i, s in enumerate(ALL_SAMPLES)}
        loci[locus_id] = {
            'locus_id':          locus_id,
            'category':          cols[1],
            'de_confidence':     cols[2],
            'n_assemblies':      int(cols[3]),
            'assemblies':        cols[4].split(','),
            'min_jaccard_exon':  float(cols[5]),
            'mean_jaccard_exon': float(cols[6]),
            'has_ref_anchor':    int(cols[10]),
            'n_constitutive_exon': int(cols[11]),
            'pav':               pav,
        }

print(f"  {len(loci):,} loci", file=sys.stderr)

# ============================================================
# Load node classification
# ============================================================

print("Loading node classification...", file=sys.stderr)

# locus_id → node_class → [node_id]
locus_node_class = defaultdict(lambda: defaultdict(list))

with open(args.node_class) as fh:
    fh.readline()  # header
    for line in fh:
        cols = line.rstrip('\n').split('\t')
        if len(cols) < 4:
            continue
        locus_id       = cols[0]
        node_id        = int(cols[1])
        classification = cols[2]
        locus_node_class[locus_id][classification].append(node_id)

# ============================================================
# Load gene-node indexes
# ============================================================

print("Loading gene-node indexes...", file=sys.stderr)

genes = {}

for json_file in args.gene_indexes:
    with open(json_file) as fh:
        sample_genes = json.load(fh)
    for mrna_id, gdata in sample_genes.items():
        key = (gdata['assembly'], mrna_id)
        genes[key] = gdata

# ============================================================
# Load node BEDs (rank=0 only) for coordinate projection
# node_ref[node_id] = {g_chrom, g_start, g_end, strand}
# Also build per-assembly walk order: (assembly, chrom) → sorted nodes
# ============================================================

print("Loading node BEDs...", file=sys.stderr)

node_ref = {}    # node_id → ref coords (rank=0 only)
asm_nodes = defaultdict(list)   # (assembly, chrom) → list of node dicts
asm_starts = {}                 # (assembly, chrom) → list of q_starts (parallel)

for bed_file in args.nodes_beds:
    with open(bed_file) as fh:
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
            if cols[3] in ('.', ''):
                continue
            try:
                node_id = int(cols[7])
                q_start = int(cols[1])
                q_end   = int(cols[2])
                g_start = int(cols[4])
                g_end   = int(cols[5])
            except ValueError:
                continue

            asm    = cols[9]
            chrom  = cols[0]
            g_chrom = cols[3]
            strand  = cols[8]

            node_ref[node_id] = {
                'g_chrom': g_chrom,
                'g_start': g_start,
                'g_end':   g_end,
            }

            asm_nodes[(asm, chrom)].append({
                'node_id': node_id,
                'q_start': q_start,
                'q_end':   q_end,
                'g_chrom': g_chrom,
                'g_start': g_start,
                'g_end':   g_end,
                'strand':  strand,
            })

# sort and build bisect arrays
for key in asm_nodes:
    asm_nodes[key].sort(key=lambda x: x['q_start'])
    asm_starts[key] = [n['q_start'] for n in asm_nodes[key]]

print(f"  {len(node_ref):,} reference nodes loaded", file=sys.stderr)

# ============================================================
# Load node adjacency for topological sort (novel loci)
# adjacency[node_id] = [neighbour_node_id, ...]
# ============================================================

print("Loading node adjacency...", file=sys.stderr)

adjacency = defaultdict(set)

with open(args.adjacency) as fh:
    fh.readline()  # header
    for line in fh:
        cols = line.rstrip('\n').split('\t')
        if len(cols) < 2:
            continue
        try:
            a = int(cols[0])
            b = int(cols[1])
        except ValueError:
            continue
        adjacency[a].add(b)
        adjacency[b].add(a)

# ============================================================
# Coordinate projection helper
# ============================================================

def project_feature(asm, chrom, feat_start, feat_end):
    """
    Project a feature from assembly coords to reference linear coords.
    Uses bisect on rank=0 nodes for O(log n) lookup.
    Returns (ref_chrom, ref_start, ref_end) or None.
    """
    key    = (asm, chrom)
    nodes  = asm_nodes.get(key, [])
    starts = asm_starts.get(key, [])
    if not nodes:
        return None

    intervals = []
    idx = bisect.bisect_left(starts, feat_start)

    # forward from idx
    i = idx
    while i < len(nodes) and nodes[i]['q_start'] < feat_end:
        n = nodes[i]
        if n['q_end'] > feat_start:
            _add_projection(n, feat_start, feat_end, intervals)
        i += 1

    # backward from idx-1
    i = idx - 1
    while i >= 0:
        n = nodes[i]
        if n['q_end'] <= feat_start:
            break
        _add_projection(n, feat_start, feat_end, intervals)
        i -= 1

    if not intervals:
        return None

    ref_chrom = intervals[0][0]
    r_start   = min(iv[1] for iv in intervals)
    r_end     = max(iv[2] for iv in intervals)
    return ref_chrom, r_start, r_end


def _add_projection(node, feat_start, feat_end, intervals):
    cs = max(feat_start, node['q_start'])
    ce = min(feat_end,   node['q_end'])
    if ce <= cs:
        return
    os_ = cs - node['q_start']
    oe  = ce - node['q_start']
    r_start = node['g_start'] + os_
    r_end   = node['g_start'] + oe
    intervals.append((node['g_chrom'], r_start, r_end))


def merge_intervals(intervals):
    if not intervals:
        return []
    intervals = sorted(set(intervals))
    merged = [list(intervals[0])]
    for s, e in intervals[1:]:
        if s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return merged


# ============================================================
# Topological sort for novel loci
# ============================================================

def topological_sort_nodes(node_set, adjacency):
    """Simple topological sort on a node subgraph."""
    visited = set()
    order   = []

    def dfs(n):
        visited.add(n)
        for nb in adjacency.get(n, set()):
            if nb in node_set and nb not in visited:
                dfs(nb)
        order.append(n)

    for n in node_set:
        if n not in visited:
            dfs(n)

    return list(reversed(order))


# ============================================================
# Main output loop
# ============================================================

# GFF3 writers per sample (anchored loci)
gff_writers = {}
for sample in ALL_SAMPLES:
    gff_path = os.path.join(args.out_dir, f"{sample}.ref_coords.gff3")
    gff_writers[sample] = open(gff_path, 'w')
    gff_writers[sample].write("##gff-version 3\n")
    gff_writers[sample].write(f"# sample={sample}\n")
    gff_writers[sample].write("# source=PanAnnoGraph-NAGG step 6\n")
    gff_writers[sample].write("# reference coordinate space (westar)\n")

# novel loci TSV
novel_out = open(os.path.join(args.out_dir, "novel_loci.tsv"), 'w')
novel_out.write('\t'.join([
    'locus_id', 'category', 'de_confidence',
    'n_assemblies', 'assemblies',
    'consensus_nodes', 'anchor_assembly', 'anchor_chrom',
    'anchor_start', 'anchor_end'
]) + '\n')

# locus node index (for step 8 node counts)
lni_out = open(os.path.join(args.out_dir, "locus_node_index.tsv"), 'w')
lni_out.write('\t'.join([
    'locus_id', 'category', 'node_class', 'node_id', 'assemblies', 'bp'
]) + '\n')

n_anchored  = 0
n_novel     = 0
n_projected = 0

print("Writing outputs...", file=sys.stderr)

for locus_id, locus in loci.items():

    # write node class index for ALL loci (used in step 8)
    nc = locus_node_class.get(locus_id, {})
    for node_class, node_ids in nc.items():
        for node_id in node_ids:
            lni_out.write('\t'.join([
                locus_id,
                locus['category'],
                node_class,
                str(node_id),
                ','.join(locus['assemblies']),
                '0',   # bp placeholder
            ]) + '\n')

    # ---- ANCHORED loci → project to reference GFF3 ----
    if locus['has_ref_anchor']:
        n_anchored += 1
        const_exon_nodes = set(nc.get('constitutive_exon', []))

        for sample in locus['assemblies']:
            # find gene for this sample in this locus
            # (match by assembly name in members)
            gene_key = None
            for key in genes:
                if key[0] == sample:
                    g = genes[key]
                    if set(g.get('all_nodes', [])) & const_exon_nodes:
                        gene_key = key
                        break
            if gene_key is None:
                continue

            g = genes[gene_key]
            mrna_id = gene_key[1]
            chrom   = g['chrom']
            strand  = g['strand']

            # project each constitutive exon feature
            exon_intervals = []
            for feat in g['features']:
                if feat['type'] != 'exon':
                    continue
                if not set(feat['nodes'].keys()) & const_exon_nodes:
                    continue
                result = project_feature(sample, chrom, feat['start'], feat['end'])
                if result:
                    exon_intervals.append((result[1], result[2]))
                    ref_chrom_out = result[0]

            if not exon_intervals:
                continue

            merged = merge_intervals(exon_intervals)
            tx_start = merged[0][0]
            tx_end   = merged[-1][1]

            tx_attr = (
                f"ID={mrna_id}_{sample};"
                f"sample={sample};"
                f"original_id={mrna_id};"
                f"locus_id={locus_id};"
                f"category={locus['category']};"
                f"de_confidence={locus['de_confidence']};"
                f"min_jaccard={locus['min_jaccard_exon']:.3f}"
            )

            w = gff_writers[sample]
            w.write(f"{ref_chrom_out}\t{sample}\ttranscript\t"
                    f"{tx_start+1}\t{tx_end}\t.\t{strand}\t.\t{tx_attr}\n")

            for i, (ex_s, ex_e) in enumerate(merged):
                w.write(f"{ref_chrom_out}\t{sample}\texon\t"
                        f"{ex_s+1}\t{ex_e}\t.\t{strand}\t.\t"
                        f"ID={mrna_id}_{sample}.exon{i+1};"
                        f"Parent={mrna_id}_{sample}\n")

            n_projected += 1

    # ---- NOVEL loci → topological sort + anchor ----
    else:
        n_novel += 1
        all_exon_nodes = set(nc.get('constitutive_exon', []))

        if not all_exon_nodes:
            continue

        # topological sort
        try:
            sorted_nodes = topological_sort_nodes(all_exon_nodes, adjacency)
        except RecursionError:
            sorted_nodes = list(all_exon_nodes)

        # anchor to assembly with most members
        anchor_asm = locus['assemblies'][0]
        anchor_gene = None
        for key in genes:
            if key[0] == anchor_asm:
                g = genes[key]
                if set(g.get('all_nodes', [])) & all_exon_nodes:
                    anchor_gene = g
                    break

        anchor_chrom = anchor_gene['chrom']  if anchor_gene else '.'
        anchor_start = anchor_gene['features'][0]['start'] if anchor_gene else 0
        anchor_end   = anchor_gene['features'][-1]['end']  if anchor_gene else 0

        novel_out.write('\t'.join([
            locus_id,
            locus['category'],
            locus['de_confidence'],
            str(locus['n_assemblies']),
            ','.join(locus['assemblies']),
            ','.join(str(n) for n in sorted_nodes),
            anchor_asm,
            anchor_chrom,
            str(anchor_start),
            str(anchor_end),
        ]) + '\n')

# close all writers
for w in gff_writers.values():
    w.close()
novel_out.close()
lni_out.close()

print("", file=sys.stderr)
print("=" * 60, file=sys.stderr)
print("STEP 6 COMPLETE", file=sys.stderr)
print("=" * 60, file=sys.stderr)
print(f"  Anchored loci:      {n_anchored:,}", file=sys.stderr)
print(f"  Novel loci:         {n_novel:,}", file=sys.stderr)
print(f"  Transcripts written:{n_projected:,}", file=sys.stderr)
print(f"  Output dir:         {args.out_dir}", file=sys.stderr)
