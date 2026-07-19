#!/usr/bin/env python3
"""
gene_pav_from_segment_pav.py

Generate a gene-level PAV table from PanAnnoGraph segment PAV output.

This is the analogue of the wheat pangenome gene PAV approach (Watkins wiki),
adapted for Minigraph-Cactus GFA output where segment positions are known
directly from the graph (no remapping step needed).

Instead of:
  GAF alignment → BED → bedtools multiinter → segment PAV
  → bedtools intersect GFF → gene PAV

We use:
  GFA W lines → segment_pav.bed  (from 1_gfa_to_bed.py, already done)
  → bedtools intersect GFF3      (this script orchestrates)
  → gene_pav_from_segment_pav.py → gene PAV table

The segment_pav.bed from 1_gfa_to_bed.py has columns:
  graph_chrom  graph_start  graph_end  node_id  node_rank  n_assemblies
  <sample1>  <sample2>  ...

Because this uses Minigraph-Cactus output, only rank=0 (reference) nodes
have linear reference coordinates — those are what we intersect with GFF3.
Alt allele bubbles (rank=-1) have '.' coords and are excluded from intersection.

Usage:
    # Step 1: filter segment PAV to rank=0 reference nodes only
    # (these have valid reference coordinates for bedtools)
    awk 'NR==1 || $5==0' segment_pav.bed > segment_pav.rank0.bed

    # Step 2: sort GFF3 by coordinate
    grep -v '^#' assembly.gff3 | awk '$3=="gene"' | sort -k1,1 -k4,4n > genes.bed

    # Step 3: intersect (run separately per-assembly or all together)
    bedtools intersect -loj -F 0.75 \\
        -a segment_pav.rank0.bed \\
        -b westar_genes.gff3 \\
           ganganF73_genes.gff3 \\
        > segment_pav_annotation.raw.bed

    # Step 4: generate gene PAV
    python3 gene_pav_from_segment_pav.py \\
        --raw        segment_pav_annotation.raw.bed \\
        --samples    ganganF73,no2127,quintaA,shengli3,tapidor3,westar,zheyou73,zs11 \\
        --out        gene_pav.tsv \\
        --out_gff    pangenome_annotation.gff3

Input column layout of raw bed (after bedtools intersect -loj):
  0:  graph_chrom
  1:  graph_start
  2:  graph_end
  3:  node_id
  4:  node_rank
  5:  n_assemblies
  6..6+N: per-sample PAV (0/1) for N samples
  6+N:    GFF seqid       (or '.' if no hit)
  6+N+1:  GFF source
  6+N+2:  GFF feature_type
  6+N+3:  GFF start
  6+N+4:  GFF end
  6+N+5:  GFF score
  6+N+6:  GFF strand
  6+N+7:  GFF phase
  6+N+8:  GFF attributes
"""

import sys
import re
import argparse
from collections import defaultdict

parser = argparse.ArgumentParser()
parser.add_argument("--raw",     required=True,
                    help="bedtools intersect -loj output (segment_pav_annotation.raw.bed)")
parser.add_argument("--samples", required=True,
                    help="Comma-separated sample names in same order as segment_pav.bed columns")
parser.add_argument("--out",     required=True,
                    help="Output gene PAV TSV")
parser.add_argument("--out_gff", default=None,
                    help="Output pangenome-wide annotation GFF3 (optional)")
parser.add_argument("--feature", default="gene",
                    help="GFF feature type to use (default: gene)")
parser.add_argument("--min_overlap", type=float, default=0.75,
                    help="Min overlap fraction passed to bedtools -F (informational only, default: 0.75)")
args = parser.parse_args()

SAMPLES = args.samples.split(',')
N       = len(SAMPLES)

# column offsets in the raw intersect file
# cols 0..5 = segment PAV fixed columns
# cols 6..6+N-1 = per-sample PAV values
# cols 6+N onwards = GFF columns appended by bedtools
GFF_SEQID_COL   = 6 + N        # GFF col 1 (seqid)
GFF_SOURCE_COL  = 6 + N + 1
GFF_FEAT_COL    = 6 + N + 2    # GFF col 3 (feature type)
GFF_START_COL   = 6 + N + 3
GFF_END_COL     = 6 + N + 4
GFF_SCORE_COL   = 6 + N + 5
GFF_STRAND_COL  = 6 + N + 6
GFF_PHASE_COL   = 6 + N + 7
GFF_ATTR_COL    = 6 + N + 8
EXPECTED_COLS   = 6 + N + 9

print(f"Samples ({N}): {', '.join(SAMPLES)}", file=sys.stderr)
print(f"Expected columns per row: {EXPECTED_COLS}", file=sys.stderr)


def parse_attr(attr_string, key):
    m = re.search(r'(?:^|;)' + re.escape(key) + r'=([^;]+)', attr_string)
    return m.group(1) if m else None


# ============================================================
# Read raw intersect file
# For each gene, take the MAX PAV value across all overlapping
# segment PAV rows (same logic as wheat PDF gene_pav_from_raw.py)
# ============================================================

# gene_pav[gene_id] = list of N ints (0/1), one per sample
gene_pav  = defaultdict(lambda: [0] * N)
gene_meta = {}   # gene_id → {seqid, start, end, source, strand, phase, attributes}

# for pangenome-wide annotation output
seen_lines = set()
annot_lines = []

n_lines      = 0
n_skip_feat  = 0
n_skip_nohit = 0
n_genes      = 0

print(f"Reading {args.raw}...", file=sys.stderr)

with open(args.raw) as fh:
    # skip header if present
    first = fh.readline()
    if first.startswith('graph_chrom') or first.startswith('#'):
        pass   # header consumed
    else:
        fh.seek(0)   # no header — rewind

    for line in fh:
        ll = line.rstrip('\n').split('\t')

        if len(ll) < EXPECTED_COLS:
            continue

        # ---- GFF columns ----
        gff_seqid   = ll[GFF_SEQID_COL]
        feature_type = ll[GFF_FEAT_COL]
        gff_start   = ll[GFF_START_COL]
        gff_end     = ll[GFF_END_COL]
        attributes  = ll[GFF_ATTR_COL]

        # skip no-hit rows from -loj
        if gff_seqid in ('.', '-1') or feature_type in ('.', '-1'):
            n_skip_nohit += 1
            continue

        # only process the requested feature type
        if feature_type != args.feature:
            n_skip_feat += 1
            continue

        # ---- gene ID ----
        gene_id = parse_attr(attributes, "ID")
        if gene_id is None:
            gene_id = parse_attr(attributes, "Name")
        if gene_id is None:
            gene_id = f"{gff_seqid}:{gff_start}-{gff_end}"

        # strip common "gene:" prefix
        gene_id = re.sub(r'^gene:', '', gene_id)

        # ---- segment PAV values for this segment row ----
        try:
            pav_vals = [int(ll[6 + i]) for i in range(N)]
        except (ValueError, IndexError):
            continue

        # MAX over all overlapping segments (same as wheat PDF)
        for i, v in enumerate(pav_vals):
            if v > gene_pav[gene_id][i]:
                gene_pav[gene_id][i] = v

        # store gene metadata (first occurrence)
        if gene_id not in gene_meta:
            gene_meta[gene_id] = {
                'seqid':      gff_seqid,
                'source':     ll[GFF_SOURCE_COL],
                'start':      gff_start,
                'end':        gff_end,
                'score':      ll[GFF_SCORE_COL],
                'strand':     ll[GFF_STRAND_COL],
                'phase':      ll[GFF_PHASE_COL],
                'attributes': attributes,
            }
            n_genes += 1

        # collect for pangenome annotation (deduplicated)
        annot_key = '\t'.join([
            gff_seqid, ll[GFF_SOURCE_COL], feature_type,
            gff_start, gff_end, ll[GFF_SCORE_COL],
            ll[GFF_STRAND_COL], ll[GFF_PHASE_COL], attributes
        ])
        if annot_key not in seen_lines:
            seen_lines.add(annot_key)
            annot_lines.append(annot_key)

        n_lines += 1
        if n_lines % 500000 == 0:
            print(f"  {n_lines:,} lines...", file=sys.stderr, end='\r')

print(f"\n  {n_lines:,} lines processed", file=sys.stderr)
print(f"  {n_skip_nohit:,} no-hit rows skipped", file=sys.stderr)
print(f"  {n_skip_feat:,} wrong feature type skipped", file=sys.stderr)
print(f"  {n_genes:,} unique genes", file=sys.stderr)


# ============================================================
# Write gene PAV table
# ============================================================
print(f"Writing gene PAV → {args.out}", file=sys.stderr)

# count summary
core       = 0
accessory  = 0
unique_    = 0
absent_all = 0

with open(args.out, 'w') as out:
    header = ['GeneID', 'AnnotSeqID', 'AnnotStart', 'AnnotEnd',
              'n_assemblies', 'category'] + SAMPLES
    out.write('\t'.join(header) + '\n')

    for gene_id in sorted(gene_pav):
        meta    = gene_meta[gene_id]
        pav     = gene_pav[gene_id]
        n_pres  = sum(pav)

        if n_pres == N:
            category = 'core'
            core += 1
        elif n_pres == 0:
            category = 'absent'
            absent_all += 1
        elif n_pres == 1:
            category = 'unique'
            unique_ += 1
        else:
            category = 'accessory'
            accessory += 1

        row = [
            gene_id,
            meta['seqid'],
            meta['start'],
            meta['end'],
            str(n_pres),
            category,
        ] + [str(v) for v in pav]

        out.write('\t'.join(row) + '\n')

print(f"  {len(gene_pav):,} genes written", file=sys.stderr)
print(f"  Core      (in all {N}):   {core:,}", file=sys.stderr)
print(f"  Accessory (in 2-{N-1}):   {accessory:,}", file=sys.stderr)
print(f"  Unique    (in 1 only): {unique_:,}", file=sys.stderr)
print(f"  Absent    (in none):   {absent_all:,}", file=sys.stderr)


# ============================================================
# Write pangenome-wide annotation GFF3 (optional)
# Deduplicated union of all gene annotations that overlap
# at least one segment in the graph
# Analogous to wheat PDF's wheat_pangenome_annotation.gff3
# ============================================================
if args.out_gff:
    print(f"Writing pangenome annotation GFF3 → {args.out_gff}", file=sys.stderr)
    with open(args.out_gff, 'w') as out:
        out.write("##gff-version 3\n")
        out.write(f"# PanAnnoGraph pangenome-wide annotation\n")
        out.write(f"# feature: {args.feature}\n")
        out.write(f"# samples: {', '.join(SAMPLES)}\n")
        for line in annot_lines:
            out.write(line + '\n')
    print(f"  {len(annot_lines):,} unique annotation records written", file=sys.stderr)

print("Done.", file=sys.stderr)
