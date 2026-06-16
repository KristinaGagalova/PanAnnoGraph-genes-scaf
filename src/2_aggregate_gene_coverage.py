#!/usr/bin/env python3
"""
aggregate_gene_coverage.py

Read bedtools intersect -wao output and compute per-gene
coverage, identity and variant classification from graph node overlaps.

IMPORTANT: use --coverage_on to select ONE feature type for coverage.
The bedtools intersect should be run with the SAME feature type:

    # if using CDS:
    bedtools intersect -wao \\
        -a <(grep -v '^#' sample.gff | awk '$3=="CDS"') \\
        -b sample.nodes.bed > sample.intersect.bed

    # if using exon:
    bedtools intersect -wao \\
        -a <(grep -v '^#' sample.gff | awk '$3=="exon"') \\
        -b sample.nodes.bed > sample.intersect.bed

Node rank flags (from SR:i: tag in GFA S lines):
    rank =  0   reference node (SR:i:0)         → ref_bp
    rank = -1   alt allele bubble (no SR tag)   → bucketed by size:
                  length=1  → snp_bp  (SNP)
                  length>1  → indel_bp (multi-base indel)
    rank >= 1   novel node (SR:i:1+)             → novel_bp
    overlap = 0 → gene not covered by any node  → gap_bp

Status classification:
    IDENTICAL    coverage=100%, snp=0, indel=0, novel=0
    SNP_ONLY     coverage=100%, only 1bp alt bubbles
    HAS_INDEL    coverage=100%, has multi-base alt bubbles
    HAS_NOVEL    coverage=100%, has novel nodes (rank>=1)
    HAS_DELETION coverage<100%, gap in coverage
    COMPLEX_SV   gap>0 and novel>0
    NOT_IN_GRAPH coverage below min_coverage threshold

Usage:
    python3 aggregate_gene_coverage.py \\
        --intersect sample.intersect.bed \\
        --out       sample.gene_coverage.tsv \\
        --sample    sample_name \\
        --coverage_on CDS \\
        --min_coverage 0.8
"""

import sys
import re
import argparse
from collections import defaultdict

parser = argparse.ArgumentParser()
parser.add_argument("--intersect",    required=True,
                    help="bedtools intersect -wao output")
parser.add_argument("--out",          required=True,
                    help="Output TSV")
parser.add_argument("--sample",       default=None,
                    help="Sample name for no-hit rows")
parser.add_argument("--min_coverage", type=float, default=0.8,
                    help="Min coverage to be IN_GRAPH (default 0.8)")
parser.add_argument("--coverage_on",  choices=["CDS", "exon"], default="CDS",
                    help="""Feature type used for coverage calculation.
                    Must match the feature type used in bedtools intersect -a.
                    CDS  → coding sequence only (no UTRs).
                    exon → full transcribed region (CDS + UTRs).""")
parser.add_argument("--level",        choices=["mRNA", "gene"], default="mRNA",
                    help="Grouping level: mRNA (per transcript) or gene (per gene, best isoform)")
args = parser.parse_args()

# derive expected feature type from coverage_on
EXPECTED_FEATURE = args.coverage_on   # "CDS" or "exon"


# ============================================================
# Helpers
# ============================================================

def parse_attr(attr_string, key):
    m = re.search(r'(?:^|;)' + re.escape(key) + r'=([^;]+)', attr_string)
    return m.group(1) if m else None


def merge_intervals(intervals):
    if not intervals:
        return 0
    intervals = sorted(set(intervals))
    merged = [list(intervals[0])]
    for start, end in intervals[1:]:
        if start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return sum(e - s for s, e in merged)


def clean_id(s):
    return re.sub(r'^(mRNA:|transcript:|gene:)', '', s or '')


# ============================================================
# Accumulator keyed by (sample, mrna_id)
# Only the selected coverage_on feature type populates intervals
# ============================================================

mrnas = defaultdict(lambda: {
    'gene_id':         None,
    'feat_intervals':  [],   # for gene_length — coverage_on feature only
    'ref_intervals':   [],   # rank=0  overlaps
    'snp_intervals':   [],   # rank=-1, length=1  (SNPs)
    'indel_intervals': [],   # rank=-1, length>1  (indels)
    'novel_intervals': [],   # rank>=1
    'ref_nodes':       set(),
    'snp_nodes':       set(),
    'indel_nodes':     set(),
    'novel_nodes':     set(),
    'chrom':           None,
    'strand':          None,
    'sample':          None,
})

gene_to_mrnas = defaultdict(list)

n_lines      = 0
n_skip       = 0
n_no_hit     = 0
n_wrong_feat = 0

print(f"Reading intersect file (coverage_on={args.coverage_on})...", file=sys.stderr)

with open(args.intersect) as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        cols = line.rstrip('\n').split('\t')

        if len(cols) < 20:
            n_skip += 1
            continue

        # ---- GFF columns (0-8) ----
        feat_type = cols[2]

        # ONLY process the feature type matching --coverage_on
        # This prevents double-counting when both CDS and exon are in the file
        if feat_type != EXPECTED_FEATURE:
            n_wrong_feat += 1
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

        # mRNA ID from Parent attribute
        mrna_id = clean_id(
            parse_attr(attributes, "Parent")
            or parse_attr(attributes, "ID")
            or f"{chrom}:{feat_start}-{feat_end}"
        )

        # gene ID — strip isoform suffix
        gene_id = re.sub(r'\.\d+$', '', mrna_id)
        if gene_id == mrna_id:
            gene_id = mrna_id

        # overlap bp from -wao last column
        try:
            overlap_bp = int(cols[-1])
        except ValueError:
            n_skip += 1
            continue

        no_hit = (overlap_bp == 0)

        # sample name
        if no_hit:
            sample = args.sample or cols[9]
        else:
            try:
                sample = cols[18]
            except IndexError:
                n_skip += 1
                continue

        key = (sample, mrna_id)

        # always record feature interval for gene_length
        mrnas[key]['feat_intervals'].append((feat_start, feat_end))
        mrnas[key]['chrom']   = chrom
        mrnas[key]['strand']  = strand
        mrnas[key]['sample']  = sample
        mrnas[key]['gene_id'] = gene_id

        gene_key = (sample, gene_id)
        if key not in gene_to_mrnas[gene_key]:
            gene_to_mrnas[gene_key].append(key)

        if no_hit:
            n_no_hit += 1
            n_lines  += 1
            continue

        # ---- node BED columns (9-18) ----
        # col 10: node query_start
        # col 11: node query_end
        # col 15: node_rank
        # col 16: node_id
        try:
            node_q_start = int(cols[10])
            node_q_end   = int(cols[11])
            rank_str     = cols[15]
            node_id      = cols[16]
            rank = -1 if rank_str in ('.', '') else int(rank_str)
        except (ValueError, IndexError):
            n_skip += 1
            continue

        # overlap interval
        overlap_start = max(feat_start, node_q_start)
        overlap_end   = min(overlap_start + overlap_bp, min(feat_end, node_q_end))
        if overlap_end <= overlap_start:
            n_lines += 1
            continue

        overlap  = (overlap_start, overlap_end)
        node_len = node_q_end - node_q_start

        # bucket by rank and node length
        if rank == 0:
            mrnas[key]['ref_intervals'].append(overlap)
            mrnas[key]['ref_nodes'].add(node_id)
        elif rank == -1:
            if node_len == 1:
                mrnas[key]['snp_intervals'].append(overlap)
                mrnas[key]['snp_nodes'].add(node_id)
            else:
                mrnas[key]['indel_intervals'].append(overlap)
                mrnas[key]['indel_nodes'].add(node_id)
        elif rank >= 1:
            mrnas[key]['novel_intervals'].append(overlap)
            mrnas[key]['novel_nodes'].add(node_id)

        n_lines += 1

print(f"  {n_lines:,} lines processed", file=sys.stderr)
print(f"  {n_skip:,} skipped", file=sys.stderr)
print(f"  {n_no_hit:,} no-hit rows (zero node overlap)", file=sys.stderr)
print(f"  {n_wrong_feat:,} skipped (wrong feature type — expected {EXPECTED_FEATURE})", file=sys.stderr)
print(f"  {len(mrnas):,} unique mRNAs", file=sys.stderr)
print(f"  {len(gene_to_mrnas):,} unique genes", file=sys.stderr)


# ============================================================
# Compute metrics for one mRNA
# ============================================================

def compute_metrics(m):
    gene_length = merge_intervals(m['feat_intervals'])
    if gene_length == 0:
        return None

    ref_bp   = merge_intervals(m['ref_intervals'])
    snp_bp   = merge_intervals(m['snp_intervals'])
    indel_bp = merge_intervals(m['indel_intervals'])
    novel_bp = merge_intervals(m['novel_intervals'])

    covered_bp = merge_intervals(
        m['ref_intervals'] + m['snp_intervals'] +
        m['indel_intervals'] + m['novel_intervals']
    )
    # covered_bp cannot exceed gene_length
    covered_bp = min(covered_bp, gene_length)
    gap_bp     = max(0, gene_length - covered_bp)

    coverage       = covered_bp / gene_length
    ref_fraction   = ref_bp     / gene_length
    snp_fraction   = snp_bp     / gene_length
    indel_fraction = indel_bp   / gene_length
    novel_fraction = novel_bp   / gene_length
    identity       = ref_bp     / covered_bp if covered_bp > 0 else 0.0

    in_graph = coverage >= args.min_coverage

    if not in_graph:
        status = "NOT_IN_GRAPH"
    elif gap_bp == 0 and snp_bp == 0 and indel_bp == 0 and novel_bp == 0:
        status = "IDENTICAL"
    elif gap_bp == 0 and indel_bp == 0 and novel_bp == 0 and snp_bp > 0:
        status = "SNP_ONLY"
    elif gap_bp == 0 and novel_bp == 0 and indel_bp > 0:
        status = "HAS_INDEL"
    elif gap_bp == 0 and novel_bp > 0:
        status = "HAS_NOVEL"
    elif gap_bp > 0 and novel_bp == 0:
        status = "HAS_DELETION"
    else:
        status = "COMPLEX_SV"

    return {
        'gene_length':    gene_length,
        'covered_bp':     covered_bp,
        'ref_bp':         ref_bp,
        'snp_bp':         snp_bp,
        'indel_bp':       indel_bp,
        'novel_bp':       novel_bp,
        'gap_bp':         gap_bp,
        'coverage':       coverage,
        'ref_fraction':   ref_fraction,
        'snp_fraction':   snp_fraction,
        'indel_fraction': indel_fraction,
        'novel_fraction': novel_fraction,
        'identity':       identity,
        'n_ref_nodes':    len(m['ref_nodes']),
        'n_snp_nodes':    len(m['snp_nodes']),
        'n_indel_nodes':  len(m['indel_nodes']),
        'n_novel_nodes':  len(m['novel_nodes']),
        'status':         status,
        'in_graph':       in_graph,
    }


def write_row(out, id_val, extra_col, g, met, sample):
    out.write("\t".join([
        id_val,
        extra_col,
        sample,
        g['chrom']  or '.',
        g['strand'] or '.',
        str(met['gene_length']),
        str(met['covered_bp']),
        str(met['ref_bp']),
        str(met['snp_bp']),
        str(met['indel_bp']),
        str(met['novel_bp']),
        str(met['gap_bp']),
        f"{met['coverage']:.4f}",
        f"{met['ref_fraction']:.4f}",
        f"{met['snp_fraction']:.4f}",
        f"{met['indel_fraction']:.4f}",
        f"{met['novel_fraction']:.4f}",
        f"{met['identity']:.4f}",
        str(met['n_ref_nodes']),
        str(met['n_snp_nodes']),
        str(met['n_indel_nodes']),
        str(met['n_novel_nodes']),
        met['status'],
        "1" if met['in_graph'] else "0",
        args.coverage_on,
    ]) + "\n")


# ============================================================
# Write output
# ============================================================
sample_stats = defaultdict(lambda: defaultdict(int))

print(f"Writing output (level={args.level})...", file=sys.stderr)

with open(args.out, 'w') as out:

    if args.level == "mRNA":
        id_label    = "mrna_id"
        extra_label = "gene_id"
    else:
        id_label    = "gene_id"
        extra_label = "n_isoforms"

    header = [
        id_label, extra_label, "sample", "chrom", "strand",
        "gene_length_bp", "covered_bp",
        "ref_bp", "snp_bp", "indel_bp", "novel_bp", "gap_bp",
        "coverage", "ref_fraction", "snp_fraction",
        "indel_fraction", "novel_fraction", "identity",
        "n_ref_nodes", "n_snp_nodes", "n_indel_nodes", "n_novel_nodes",
        "status", "in_graph", "coverage_based_on",
    ]
    out.write("\t".join(header) + "\n")

    if args.level == "mRNA":
        for (sample, mrna_id), m in sorted(mrnas.items()):
            met = compute_metrics(m)
            if met is None:
                continue
            sample_stats[sample]['total'] += 1
            sample_stats[sample][met['status']] += 1
            write_row(out, mrna_id, m['gene_id'] or '.', m, met, sample)

    else:
        for (sample, gene_id), mrna_keys in sorted(gene_to_mrnas.items()):
            best   = None
            n_iso  = 0
            chrom  = None
            strand = None
            for mrna_key in mrna_keys:
                m   = mrnas[mrna_key]
                met = compute_metrics(m)
                if met is None:
                    continue
                n_iso  += 1
                chrom   = m['chrom']
                strand  = m['strand']
                if best is None or met['coverage'] > best['coverage']:
                    best = met
            if best is None:
                continue
            sample_stats[sample]['total'] += 1
            sample_stats[sample][best['status']] += 1
            # create a dummy m for write_row
            dummy_m = {'chrom': chrom, 'strand': strand}
            write_row(out, gene_id, str(n_iso), dummy_m, best, sample)

# ============================================================
# Per-sample summary
# ============================================================
print("", file=sys.stderr)
print("=" * 90, file=sys.stderr)
print(f"SUMMARY  level={args.level}  coverage_on={args.coverage_on}  "
      f"min_coverage={args.min_coverage:.0%}", file=sys.stderr)
print("=" * 90, file=sys.stderr)
print(
    f"{'sample':<20} {'total':>8} {'identical':>10} {'snp_only':>10} "
    f"{'has_indel':>10} {'has_novel':>10} {'deletion':>10} {'complex':>9} {'not_graph':>10}",
    file=sys.stderr
)
print("-" * 90, file=sys.stderr)
for sample in sorted(sample_stats):
    s = sample_stats[sample]
    print(
        f"{sample:<20} "
        f"{s['total']:>8,} "
        f"{s.get('IDENTICAL',0):>10,} "
        f"{s.get('SNP_ONLY',0):>10,} "
        f"{s.get('HAS_INDEL',0):>10,} "
        f"{s.get('HAS_NOVEL',0):>10,} "
        f"{s.get('HAS_DELETION',0):>10,} "
        f"{s.get('COMPLEX_SV',0):>9,} "
        f"{s.get('NOT_IN_GRAPH',0):>10,}",
        file=sys.stderr
    )
print("=" * 90, file=sys.stderr)

# ============================================================
# Write tabular summary file
# ============================================================
summary_out = re.sub(r'\.tsv$', '.summary.tsv', args.out)
if summary_out == args.out:
    summary_out = args.out + '.summary.tsv'

with open(summary_out, 'w') as s:
    s.write("\t".join([
        "sample", "level", "coverage_on", "min_coverage", "total",
        "identical",  "identical_pct",
        "snp_only",   "snp_only_pct",
        "has_indel",  "has_indel_pct",
        "has_novel",  "has_novel_pct",
        "has_deletion", "has_deletion_pct",
        "complex_sv", "complex_sv_pct",
        "not_in_graph", "not_in_graph_pct",
        "in_graph",   "in_graph_pct",
    ]) + "\n")

    for sample in sorted(sample_stats):
        st    = sample_stats[sample]
        total = st['total']
        if total == 0:
            continue

        def pct(n):
            return f"{100 * n / total:.1f}"

        identical    = st.get('IDENTICAL',    0)
        snp_only     = st.get('SNP_ONLY',     0)
        has_indel    = st.get('HAS_INDEL',    0)
        has_novel    = st.get('HAS_NOVEL',    0)
        deletion     = st.get('HAS_DELETION', 0)
        complex_sv   = st.get('COMPLEX_SV',   0)
        not_in_graph = st.get('NOT_IN_GRAPH', 0)
        in_graph     = total - not_in_graph

        s.write("\t".join([
            sample, args.level, args.coverage_on, str(args.min_coverage),
            str(total),
            str(identical),    pct(identical),
            str(snp_only),     pct(snp_only),
            str(has_indel),    pct(has_indel),
            str(has_novel),    pct(has_novel),
            str(deletion),     pct(deletion),
            str(complex_sv),   pct(complex_sv),
            str(not_in_graph), pct(not_in_graph),
            str(in_graph),     pct(in_graph),
        ]) + "\n")

print(f"Output : {args.out}", file=sys.stderr)
print(f"Summary: {summary_out}", file=sys.stderr)
