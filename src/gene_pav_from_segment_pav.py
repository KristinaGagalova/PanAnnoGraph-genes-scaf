#!/usr/bin/env python3
"""
gene_pav_from_segment_pav.py

Gene-level PAV from multiinter segment PAV + per-assembly GFF3 + nodes.bed.

Coverage-weighted PAV:
  For each gene × assembly:
    find all nodes overlapping the gene (via nodes.bed assembly coords)
    look up PAV per assembly for each node (from segment_pav_all.clean.bed)
    covered_bp[sample] += overlap_bp × PAV[sample]
  coverage_frac = covered_bp / gene_length
  present = coverage_frac >= min_coverage (default 0.75)

This uses node-space multiinter (all nodes including novel) and computes
coverage correctly using per-assembly coordinate overlaps — not node lengths.

Usage:
    python3 gene_pav_from_segment_pav.py \
        --segment_pav  segment_pav_all.clean.bed \
        --nodes_dir    results/node_db/ \
        --samples_tsv  samples.tsv \
        --out          gene_pav.tsv \
        --out_gff      pangenome_annotation.gff3 \
        --feature      gene \
        --min_coverage 0.75
"""

import sys
import re
import os
import argparse
import bisect
from collections import defaultdict

parser = argparse.ArgumentParser()
parser.add_argument("--segment_pav",  required=True,
                    help="segment_pav_all.clean.bed from multiinter")
parser.add_argument("--nodes_dir",    required=True,
                    help="directory with <sample>.nodes.bed files")
parser.add_argument("--samples_tsv",  required=True,
                    help="CSV/TSV: sample_name,gff3_path")
parser.add_argument("--out",          required=True,
                    help="output gene PAV TSV")
parser.add_argument("--out_gff",      default=None,
                    help="output pangenome-wide annotation GFF3")
parser.add_argument("--feature",      default="gene",
                    help="GFF3 feature type (default: gene)")
parser.add_argument("--min_coverage", type=float, default=0.75,
                    help="min coverage fraction to call gene present (default: 0.75)")
args = parser.parse_args()

MIN_COV = args.min_coverage


def parse_attr(s, key):
    m = re.search(r'(?:^|;)' + re.escape(key) + r'=([^;]+)', s)
    return m.group(1) if m else None


# =============================================================================
# Parse samples TSV/CSV
# =============================================================================
samples     = []
sample_gffs = {}

with open(args.samples_tsv) as fh:
    for line in fh:
        line = line.rstrip('\n')
        if not line or line.startswith('#'):
            continue
        if line.lower().startswith('sample'):
            continue
        cols   = re.split(r'[,\t]', line)
        sample = cols[0].strip()
        gff    = cols[1].strip() if len(cols) > 1 else ''
        if not sample:
            continue
        if not gff or not os.path.exists(gff):
            print(f"WARNING: GFF not found for {sample}: {gff}", file=sys.stderr)
            continue
        samples.append(sample)
        sample_gffs[sample] = gff

N = len(samples)
print(f"Samples ({N}): {', '.join(samples)}", file=sys.stderr)

# =============================================================================
# Load segment PAV (multiinter output)
# node_id → [pav_sample0, pav_sample1, ...]
#
# segment_pav_all.clean.bed columns:
#   0: node_id  1: start  2: end  3: node_rank  4: n_assemblies
#   5..5+N-1: per-sample PAV (0/1)
# =============================================================================
print("Loading segment PAV...", file=sys.stderr)

node_pav = {}   # node_id → list of N ints (0/1)

PAV_START = 5

with open(args.segment_pav) as fh:
    header = fh.readline().rstrip('\n').split('\t')

    # find sample column indices
    sample_cols = []
    for s in samples:
        try:
            sample_cols.append(header.index(s))
        except ValueError:
            print(f"WARNING: {s} not in segment PAV header", file=sys.stderr)
            sample_cols.append(-1)

    for line in fh:
        c = line.rstrip('\n').split('\t')
        if not c or c[0].startswith('#'):
            continue
        node_id = c[0]
        pav = []
        for col in sample_cols:
            try:
                pav.append(int(c[col]) if col >= 0 and col < len(c) else 0)
            except ValueError:
                pav.append(0)
        node_pav[node_id] = pav

print(f"  {len(node_pav):,} nodes loaded", file=sys.stderr)

# =============================================================================
# Load per-assembly nodes.bed into interval index
# For each sample: chrom → sorted list of (q_start, q_end, node_id)
# This lets us find which nodes overlap a gene in assembly coords
# =============================================================================
print("Loading nodes.bed files...", file=sys.stderr)

# sample → chrom → sorted list of (q_start, q_end, node_id)
node_intervals = {}

for sample in samples:
    nodes_bed = os.path.join(args.nodes_dir, f"{sample}.nodes.bed")
    if not os.path.exists(nodes_bed):
        print(f"  WARNING: {nodes_bed} not found", file=sys.stderr)
        node_intervals[sample] = {}
        continue

    ivs = defaultdict(list)
    with open(nodes_bed) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            c = line.rstrip('\n').split('\t')
            if len(c) < 8:
                continue
            try:
                chrom   = c[0]
                q_start = int(c[1])
                q_end   = int(c[2])
                node_id = c[7]
            except (ValueError, IndexError):
                continue
            # only include nodes that are in the segment PAV
            if node_id in node_pav:
                ivs[chrom].append((q_start, q_end, node_id))

    # sort by start position for bisect lookup
    for chrom in ivs:
        ivs[chrom].sort(key=lambda x: x[0])

    node_intervals[sample] = dict(ivs)
    n_chroms = len(ivs)
    n_nodes  = sum(len(v) for v in ivs.values())
    print(f"  {sample}: {n_chroms} chroms, {n_nodes:,} node intervals",
          file=sys.stderr)

# =============================================================================
# Process each assembly's GFF3
# For each gene:
#   find overlapping nodes in assembly coords
#   for each node: covered_bp[sample] += overlap × node_pav[node][sample]
#   coverage_frac[sample] = covered_bp[sample] / gene_length
#   present[sample] = coverage_frac >= MIN_COV
# =============================================================================
print("Processing GFF3 files...", file=sys.stderr)

# gene_covered_bp[gene_id][sample_idx] = covered bp
gene_covered_bp = defaultdict(lambda: [0] * N)
gene_length     = {}
gene_meta       = {}
seen_annot      = set()
annot_lines     = []

for asm_sample in samples:
    gff_path = sample_gffs[asm_sample]
    ivs      = node_intervals.get(asm_sample, {})
    n_genes  = 0

    with open(gff_path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            c = line.rstrip('\n').split('\t')
            if len(c) < 9 or c[2] != args.feature:
                continue
            try:
                chrom   = c[0]
                g_start = int(c[3]) - 1   # GFF3 1-based → 0-based
                g_end   = int(c[4])
            except ValueError:
                continue

            attrs   = c[8]
            strand  = c[6]
            gene_id = parse_attr(attrs, 'ID') or \
                      parse_attr(attrs, 'Name') or \
                      f"{chrom}:{g_start+1}-{g_end}"
            gene_id = re.sub(r'^gene:', '', gene_id)

            g_len = g_end - g_start
            if gene_id not in gene_length:
                gene_length[gene_id] = g_len

            if gene_id not in gene_meta:
                gene_meta[gene_id] = {
                    'chrom':  chrom,
                    'start':  str(g_start + 1),
                    'end':    str(g_end),
                    'source': c[1],
                    'strand': strand,
                    'attrs':  attrs,
                }

            # find overlapping nodes via bisect
            chrom_ivs = ivs.get(chrom, [])
            if not chrom_ivs:
                continue

            starts = [iv[0] for iv in chrom_ivs]
            idx    = bisect.bisect_left(starts, g_start)

            found = []
            i = idx
            while i < len(chrom_ivs) and chrom_ivs[i][0] < g_end:
                if chrom_ivs[i][1] > g_start:
                    found.append(chrom_ivs[i])
                i += 1
            i = idx - 1
            while i >= 0:
                if chrom_ivs[i][1] <= g_start:
                    break
                found.append(chrom_ivs[i])
                i -= 1

            if not found:
                continue

            n_genes += 1

            # for each overlapping node: accumulate covered bp per assembly
            for q_start, q_end, node_id in found:
                pav = node_pav.get(node_id)
                if pav is None:
                    continue

                # actual overlap with gene in assembly coords
                ov_start = max(q_start, g_start)
                ov_end   = min(q_end,   g_end)
                ov_bp    = max(0, ov_end - ov_start)

                if ov_bp == 0:
                    continue

                # add covered bp for each assembly that has this node
                for i, v in enumerate(pav):
                    if v > 0:
                        gene_covered_bp[gene_id][i] += ov_bp

            # collect annotation
            annot_key = '\t'.join(c)
            if annot_key not in seen_annot:
                seen_annot.add(annot_key)
                annot_lines.append(annot_key)

    print(f"  {asm_sample}: {n_genes:,} {args.feature} features processed",
          file=sys.stderr)

print(f"  {len(gene_meta):,} unique genes total", file=sys.stderr)

# =============================================================================
# Write gene PAV table
# =============================================================================
print(f"Writing gene PAV → {args.out}", file=sys.stderr)

core = acc = uniq = absent = 0

with open(args.out, 'w') as out:
    header = ['GeneID', 'AnnotSeqID', 'AnnotStart', 'AnnotEnd',
              'gene_length', 'n_assemblies', 'category'] + \
             [f"{s}_cov_frac" for s in samples] + samples
    out.write('\t'.join(header) + '\n')

    for gene_id in sorted(gene_meta):
        meta  = gene_meta[gene_id]
        g_len = gene_length.get(gene_id, 0)
        cov   = gene_covered_bp[gene_id]

        cov_fracs = []
        pav       = []
        for bp in cov:
            frac = bp / g_len if g_len > 0 else 0.0
            # cap at 1.0 (can exceed due to novel insertions)
            frac = min(frac, 1.0)
            cov_fracs.append(round(frac, 4))
            pav.append(1 if frac >= MIN_COV else 0)

        n_pres = sum(pav)
        if   n_pres == N: cat = 'core';      core   += 1
        elif n_pres == 0: cat = 'absent';    absent += 1
        elif n_pres == 1: cat = 'unique';    uniq   += 1
        else:             cat = 'accessory'; acc    += 1

        out.write('\t'.join([
            gene_id, meta['chrom'], meta['start'], meta['end'],
            str(g_len), str(n_pres), cat
        ] + [str(f) for f in cov_fracs]
          + [str(v) for v in pav]) + '\n')

print(f"  {len(gene_meta):,} genes written", file=sys.stderr)
print(f"  Core:      {core:,} ({100*core/max(len(gene_meta),1):.1f}%)",
      file=sys.stderr)
print(f"  Accessory: {acc:,}  ({100*acc/max(len(gene_meta),1):.1f}%)",
      file=sys.stderr)
print(f"  Unique:    {uniq:,} ({100*uniq/max(len(gene_meta),1):.1f}%)",
      file=sys.stderr)
print(f"  Absent:    {absent:,} ({100*absent/max(len(gene_meta),1):.1f}%)",
      file=sys.stderr)

# =============================================================================
# Write pangenome-wide annotation GFF3
# =============================================================================
if args.out_gff:
    print(f"Writing pangenome GFF3 → {args.out_gff}", file=sys.stderr)
    with open(args.out_gff, 'w') as out:
        out.write("##gff-version 3\n")
        out.write(f"# PanAnnoGraph pangenome-wide annotation\n")
        out.write(f"# feature: {args.feature}\n")
        out.write(f"# min_coverage: {MIN_COV}\n")
        out.write(f"# samples: {', '.join(samples)}\n")
        for line in annot_lines:
            out.write(line + '\n')
    print(f"  {len(annot_lines):,} records written", file=sys.stderr)

print("Done.", file=sys.stderr)
