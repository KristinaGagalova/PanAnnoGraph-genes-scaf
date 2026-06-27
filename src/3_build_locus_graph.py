#!/usr/bin/env python3
"""
3_build_locus_graph.py

Build a locus graph from the gene-node indexes of all assemblies.

Steps:
  5a  Load inverted index → candidate gene pairs (share ≥1 node)
  5b  Compute pairwise Jaccard similarity on exon node sets
  5c  Cluster genes into loci (connected components, jaccard_exon > threshold)
  5d  Classify nodes per locus: constitutive_exon / constitutive_intron /
      intron_retention / alternative_exon / constitutive_exon_flanking
  5e  Compute DE confidence per locus from divergence metrics

Input:
    --gene_indexes   space-separated list of JSON files from step 4
    --inverted       merged node_genes.tsv from step 4 (all samples)
    --samples        comma-separated list of sample names (all 8 assemblies)
    --out_loci       locus_graph.tsv       (main output — one row per locus)
    --out_node_class node_classification.tsv (one row per node per locus)
    --out_pav        pav_matrix.tsv         (presence/absence per locus per assembly)
    --jaccard_min    minimum Jaccard for same locus (default: 0.50)

Usage:
    python3 3_build_locus_graph.py \
        --gene_indexes ganganF73.gene_node_index.json no2127.gene_node_index.json ... \
        --inverted     node_genes.tsv \
        --samples      ganganF73,no2127,quintaA,shengli3,tapidor3,westar,zheyou73,zs11 \
        --out_loci     loci/locus_graph.tsv \
        --out_node_class loci/node_classification.tsv \
        --out_pav      loci/pav_matrix.tsv
"""

import sys
import os
import json
import argparse
from collections import defaultdict


# ============================================================
# Union-Find (Disjoint Set Union) — native Python
# Replaces networkx connected_components
# O(α(n)) per operation — effectively O(1)
# ============================================================

class UnionFind:
    def __init__(self):
        self.parent = {}
        self.rank   = {}

    def add(self, x):
        if x not in self.parent:
            self.parent[x] = x
            self.rank[x]   = 0

    def find(self, x):
        """Path-compressed find."""
        if self.parent[x] != x:
            self.parent[x] = self.find(self.parent[x])
        return self.parent[x]

    def union(self, x, y):
        """Union by rank."""
        rx, ry = self.find(x), self.find(y)
        if rx == ry:
            return
        if self.rank[rx] < self.rank[ry]:
            rx, ry = ry, rx
        self.parent[ry] = rx
        if self.rank[rx] == self.rank[ry]:
            self.rank[rx] += 1

    def components(self):
        """Return list of sets — one set per connected component."""
        groups = defaultdict(set)
        for x in self.parent:
            groups[self.find(x)].add(x)
        return list(groups.values())

parser = argparse.ArgumentParser()
parser.add_argument("--gene_indexes",  nargs="+", required=True)
parser.add_argument("--inverted",      required=True)
parser.add_argument("--samples",       required=True,
                    help="Comma-separated sample names")
parser.add_argument("--out_loci",      required=True)
parser.add_argument("--out_node_class",required=True)
parser.add_argument("--out_pav",       required=True)
parser.add_argument("--jaccard_min",   type=float, default=0.50,
                    help="Min Jaccard (exon) to be same locus (default: 0.50)")
parser.add_argument("--jaccard_high",  type=float, default=0.90,
                    help="Min Jaccard for HIGH DE confidence (default: 0.90)")
parser.add_argument("--jaccard_medium",type=float, default=0.70,
                    help="Min Jaccard for MEDIUM DE confidence (default: 0.70)")
parser.add_argument("--indel_high",    type=float, default=0.05,
                    help="Max indel fraction for HIGH DE confidence (default: 0.05)")
args = parser.parse_args()

os.makedirs(os.path.dirname(os.path.abspath(args.out_loci)), exist_ok=True)
ALL_SAMPLES = args.samples.split(',')
N_SAMPLES   = len(ALL_SAMPLES)


# ============================================================
# Load all gene-node indexes
# genes[(assembly, mrna_id)] = gene dict
# ============================================================

print("Loading gene-node indexes...", file=sys.stderr)

genes = {}   # (assembly, mrna_id) → gene dict

for json_file in args.gene_indexes:
    print(f"  {json_file}", file=sys.stderr)
    with open(json_file) as fh:
        sample_genes = json.load(fh)
    for mrna_id, gdata in sample_genes.items():
        key = (gdata['assembly'], mrna_id)
        # convert node lists back to sets for fast intersection
        gdata['exon_nodes_set']   = set(gdata['exon_nodes'])
        gdata['intron_nodes_set'] = set(gdata['intron_nodes'])
        gdata['all_nodes_set']    = set(gdata['all_nodes'])
        genes[key] = gdata

print(f"  {len(genes):,} total genes across all assemblies", file=sys.stderr)


# ============================================================
# Load inverted index
# node_id → [(assembly, mrna_id)]
# ============================================================

print("Loading inverted index...", file=sys.stderr)

node_genes = defaultdict(list)   # node_id → [(assembly, mrna_id)]

with open(args.inverted) as fh:
    for line in fh:
        cols = line.rstrip('\n').split('\t')
        if len(cols) < 3:
            continue
        node_id  = int(cols[0])
        assembly = cols[1]
        mrna_id  = cols[2]
        node_genes[node_id].append((assembly, mrna_id))

print(f"  {len(node_genes):,} nodes in inverted index", file=sys.stderr)


# ============================================================
# 5a: find candidate pairs (share ≥1 node, different assemblies)
# ============================================================

print("Finding candidate pairs...", file=sys.stderr)

candidate_pairs = set()

for node_id, gene_list in node_genes.items():
    n = len(gene_list)
    for i in range(n):
        for j in range(i + 1, n):
            asm_i, mid_i = gene_list[i]
            asm_j, mid_j = gene_list[j]
            if asm_i != asm_j:   # only cross-assembly pairs
                pair = tuple(sorted([(asm_i, mid_i), (asm_j, mid_j)]))
                candidate_pairs.add(pair)

print(f"  {len(candidate_pairs):,} candidate pairs", file=sys.stderr)


# ============================================================
# 5b: pairwise Jaccard on exon node sets
# ============================================================

print("Computing Jaccard similarities...", file=sys.stderr)

def jaccard(set_a, set_b):
    if not set_a and not set_b:
        return 0.0
    inter = len(set_a & set_b)
    union = len(set_a | set_b)
    return inter / union if union > 0 else 0.0

edges = []   # (key_a, key_b, jaccard_exon, jaccard_all)

n_done = 0
for key_a, key_b in candidate_pairs:
    ga = genes.get(key_a)
    gb = genes.get(key_b)
    if ga is None or gb is None:
        continue

    j_exon = jaccard(ga['exon_nodes_set'], gb['exon_nodes_set'])
    j_all  = jaccard(ga['all_nodes_set'],  gb['all_nodes_set'])

    if j_exon >= args.jaccard_min:
        edges.append((key_a, key_b, j_exon, j_all))

    n_done += 1
    if n_done % 500000 == 0:
        print(f"  {n_done:,} pairs computed...", file=sys.stderr, end='\r')

print(f"\n  {len(edges):,} pairs above Jaccard threshold ({args.jaccard_min})",
      file=sys.stderr)


# ============================================================
# 5c: cluster into loci (connected components)
# ============================================================

print("Clustering into loci...", file=sys.stderr)

uf = UnionFind()

# add all genes (including singletons with no cross-assembly pairs)
for key in genes:
    uf.add(key)

# union pairs above Jaccard threshold
for key_a, key_b, j_exon, j_all in edges:
    uf.union(key_a, key_b)

components = uf.components()
print(f"  {len(components):,} loci (connected components)", file=sys.stderr)


# ============================================================
# 5d + 5e: per-locus analysis
# For each locus:
#   - which assemblies are present (PAV)
#   - node classification (constitutive/IR/alt)
#   - divergence metrics
#   - DE confidence
# ============================================================

print("Classifying loci and nodes...", file=sys.stderr)

locus_records     = []   # one dict per locus
node_class_records = []  # one dict per node per locus

for locus_idx, component in enumerate(components):
    locus_id = f"PLOC_{locus_idx+1:07d}"

    members = list(component)

    # assemblies present in this locus
    assemblies_present = sorted({key[0] for key in members})
    n_assemblies       = len(assemblies_present)

    # PAV
    pav = {s: 1 if s in assemblies_present else 0 for s in ALL_SAMPLES}

    # category
    if n_assemblies == N_SAMPLES:
        category = "core"
    elif n_assemblies == 1:
        category = "unique"
    else:
        category = "accessory"

    # ---- pairwise Jaccard stats for this locus ----
    locus_edges = [
        (j_exon, j_all)
        for (ka, kb, j_exon, j_all) in edges
        if ka in component and kb in component
    ]

    if locus_edges:
        min_jaccard_exon  = min(j[0] for j in locus_edges)
        mean_jaccard_exon = sum(j[0] for j in locus_edges) / len(locus_edges)
    else:
        # single-member locus (unique)
        min_jaccard_exon  = 1.0
        mean_jaccard_exon = 1.0

    # ---- max indel fraction across all members ----
    max_indel_frac = 0.0
    max_snp_frac   = 0.0
    total_exon_bp  = 0

    for key in members:
        g = genes[key]
        exon_total = sum(
            sum(f['rank_bp'].values())
            for f in g['features']
            if f['type'] == 'exon'
        )
        exon_indel = sum(
            f['rank_bp']['indel']
            for f in g['features']
            if f['type'] == 'exon'
        )
        exon_snp = sum(
            f['rank_bp']['snp']
            for f in g['features']
            if f['type'] == 'exon'
        )
        if exon_total > 0:
            max_indel_frac = max(max_indel_frac, exon_indel / exon_total)
            max_snp_frac   = max(max_snp_frac,   exon_snp   / exon_total)
        total_exon_bp += exon_total

    # ---- DE confidence ----
    if min_jaccard_exon > args.jaccard_high and max_indel_frac < args.indel_high:
        de_confidence = "HIGH"
    elif min_jaccard_exon > args.jaccard_medium:
        de_confidence = "MEDIUM"
    else:
        de_confidence = "LOW"

    # ---- reference anchoring ----
    # locus is anchored if ANY member gene has any rank=0 node
    has_ref_anchor = False
    for key in members:
        g = genes[key]
        for feat in g['features']:
            if feat['rank_bp']['ref'] > 0:
                has_ref_anchor = True
                break
        if has_ref_anchor:
            break

    # ---- constitutive exon fraction ----
    # per member: fraction of exon nodes that are constitutive
    # constitutive = in exon of ALL members
    # collect all exon node sets
    member_exon_sets = [genes[key]['exon_nodes_set'] for key in members]
    if member_exon_sets:
        all_exon_union     = set.union(*member_exon_sets)
        constitutive_exons = set.intersection(*member_exon_sets) if len(member_exon_sets) > 1 \
                             else member_exon_sets[0]
    else:
        all_exon_union     = set()
        constitutive_exons = set()

    # similarly for introns
    member_intron_sets = [genes[key]['intron_nodes_set'] for key in members]
    if member_intron_sets:
        constitutive_introns = set.intersection(*member_intron_sets) if len(member_intron_sets) > 1 \
                               else member_intron_sets[0]
    else:
        constitutive_introns = set()

    # constitutive fraction per member
    const_fracs = []
    for key in members:
        g = genes[key]
        en = g['exon_nodes_set']
        if en:
            const_fracs.append(len(constitutive_exons & en) / len(en))
    mean_const_frac = sum(const_fracs) / len(const_fracs) if const_fracs else 0.0

    # ---- 5d: node classification ----
    # For each node that appears in at least one member:
    #   compare its feature type (exon/intron/absent) across members
    all_nodes_in_locus = set.union(
        *[genes[key]['all_nodes_set'] for key in members]
    ) if members else set()

    for node_id in all_nodes_in_locus:
        # get feature type per assembly
        type_per_asm = {}
        for key in members:
            g = genes[key]
            if node_id in g['exon_nodes_set']:
                type_per_asm[key[0]] = 'exon'
            elif node_id in g['intron_nodes_set']:
                type_per_asm[key[0]] = 'intron'
            # else: absent from this member

        types_present = set(type_per_asm.values())
        n_members_with = len(type_per_asm)

        if n_members_with == 0:
            continue

        if types_present == {'exon'} and n_members_with == len(members):
            classification = 'constitutive_exon'
        elif types_present == {'intron'} and n_members_with == len(members):
            classification = 'constitutive_intron'
        elif 'exon' in types_present and 'intron' in types_present:
            classification = 'intron_retention'
        elif types_present == {'exon'} and n_members_with < len(members):
            classification = 'alternative_exon'
        elif types_present == {'intron'} and n_members_with < len(members):
            classification = 'variable_intron'
        else:
            classification = 'other'

        # assemblies that have this node
        assemblies_with = ','.join(sorted(type_per_asm.keys()))

        node_class_records.append({
            'locus_id':       locus_id,
            'node_id':        node_id,
            'classification': classification,
            'assemblies':     assemblies_with,
            'n_assemblies':   n_members_with,
        })

    locus_records.append({
        'locus_id':           locus_id,
        'category':           category,
        'de_confidence':      de_confidence,
        'n_assemblies':       n_assemblies,
        'assemblies':         ','.join(assemblies_present),
        'min_jaccard_exon':   round(min_jaccard_exon, 4),
        'mean_jaccard_exon':  round(mean_jaccard_exon, 4),
        'max_indel_frac':     round(max_indel_frac, 4),
        'max_snp_frac':       round(max_snp_frac, 4),
        'mean_const_frac':    round(mean_const_frac, 4),
        'has_ref_anchor':     int(has_ref_anchor),
        'n_constitutive_exon':len(constitutive_exons),
        'n_constitutive_intron': len(constitutive_introns),
        'pav':                pav,
        'members':            [(key[0], key[1]) for key in members],
    })


# ============================================================
# Write outputs
# ============================================================

# --- locus graph TSV ---
locus_out = args.out_loci
with open(locus_out, 'w') as out:
    cols = ['locus_id', 'category', 'de_confidence',
            'n_assemblies', 'assemblies',
            'min_jaccard_exon', 'mean_jaccard_exon',
            'max_indel_frac', 'max_snp_frac', 'mean_const_frac',
            'has_ref_anchor',
            'n_constitutive_exon', 'n_constitutive_intron'] + ALL_SAMPLES
    out.write('\t'.join(cols) + '\n')
    for r in locus_records:
        row = [
            r['locus_id'], r['category'], r['de_confidence'],
            str(r['n_assemblies']), r['assemblies'],
            str(r['min_jaccard_exon']), str(r['mean_jaccard_exon']),
            str(r['max_indel_frac']), str(r['max_snp_frac']),
            str(r['mean_const_frac']),
            str(r['has_ref_anchor']),
            str(r['n_constitutive_exon']), str(r['n_constitutive_intron']),
        ] + [str(r['pav'][s]) for s in ALL_SAMPLES]
        out.write('\t'.join(row) + '\n')

print(f"Locus graph → {locus_out}", file=sys.stderr)

# --- node classification TSV ---
nc_out = args.out_node_class
with open(nc_out, 'w') as out:
    out.write('\t'.join(['locus_id', 'node_id', 'classification',
                         'assemblies', 'n_assemblies']) + '\n')
    for r in node_class_records:
        out.write('\t'.join([
            r['locus_id'], str(r['node_id']), r['classification'],
            r['assemblies'], str(r['n_assemblies'])
        ]) + '\n')

print(f"Node classification → {nc_out}", file=sys.stderr)

# --- PAV matrix ---
pav_out = args.out_pav
with open(pav_out, 'w') as out:
    cols = ['locus_id', 'category', 'de_confidence',
            'min_jaccard_exon', 'mean_const_frac'] + ALL_SAMPLES
    out.write('\t'.join(cols) + '\n')
    for r in locus_records:
        row = [
            r['locus_id'], r['category'], r['de_confidence'],
            str(r['min_jaccard_exon']), str(r['mean_const_frac']),
        ] + [str(r['pav'][s]) for s in ALL_SAMPLES]
        out.write('\t'.join(row) + '\n')

print(f"PAV matrix → {pav_out}", file=sys.stderr)

# summary
print("", file=sys.stderr)
print("=" * 60, file=sys.stderr)
print("SUMMARY", file=sys.stderr)
print("=" * 60, file=sys.stderr)
by_cat = defaultdict(int)
by_conf = defaultdict(int)
for r in locus_records:
    by_cat[r['category']]      += 1
    by_conf[r['de_confidence']] += 1
for cat in ['core', 'accessory', 'unique']:
    print(f"  {cat:<12}: {by_cat[cat]:>8,}", file=sys.stderr)
print("", file=sys.stderr)
for conf in ['HIGH', 'MEDIUM', 'LOW']:
    print(f"  DE {conf:<8}: {by_conf[conf]:>8,}", file=sys.stderr)
print("=" * 60, file=sys.stderr)
