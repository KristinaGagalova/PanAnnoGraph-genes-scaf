#!/usr/bin/env python3
"""
1_gfa_to_bed.py
Fully disk-based GFA → segment PAV using SQLite.
RAM usage: O(batch_size + lru_cache) only.

Improvements:
  1. Reads gzipped GFA (.gfa.gz) automatically
  2. Saves W line walks to SQLite so DB can be fully reused
  3. segment_pav.bed includes ALL nodes (ref + alt bubbles + novel)
     not just rank=0 reference nodes

Node rank encoding (from GFA SR:i: tag):
    rank =  0   reference node (westar backbone, SR:i:0)
    rank = -1   alt allele bubble (no SR tag — SNP/indel)
    rank >= 1   novel node from another assembly (SR:i:1+)

Usage:
    # Full run:
    python3 1_gfa_to_bed.py --gfa bnapus.gfa --outdir output/
    python3 1_gfa_to_bed.py --gfa bnapus.gfa.gz --outdir output/

    # Reuse existing DB (skip Pass 1 + 2a/2b):
    python3 1_gfa_to_bed.py --gfa bnapus.gfa --outdir output/ --db output/nodes.db

    # Subset of samples:
    python3 1_gfa_to_bed.py --gfa bnapus.gfa --outdir output/ --samples westar ganganF73
"""

import sys
import os
import sqlite3
import gzip
import argparse
from functools import lru_cache

parser = argparse.ArgumentParser()
parser.add_argument("--gfa",     required=True,  help="GFA file (plain or .gz)")
parser.add_argument("--outdir",  required=True,  help="Output directory")
parser.add_argument("--db",      default=None,   help="Existing nodes.db (skips Pass 1 + walks)")
parser.add_argument("--samples", nargs="*",      help="Subset of sample names (default: all)")
parser.add_argument("--batch",   type=int, default=50000, help="SQLite batch size (default 50000)")
args = parser.parse_args()

os.makedirs(args.outdir, exist_ok=True)

# ============================================================
# GFA opener — handles plain and gzipped
# ============================================================
def open_gfa(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path, 'r')

# ============================================================
# DB path
# ============================================================
if args.db:
    db_path = args.db
    if not os.path.exists(db_path):
        print(f"ERROR: --db file not found: {db_path}", file=sys.stderr)
        sys.exit(1)
    skip_pass1 = True
    print(f"Using existing node DB: {db_path}", file=sys.stderr)
else:
    db_path    = os.path.join(args.outdir, "nodes.db")
    skip_pass1 = False

conn = sqlite3.connect(db_path)
conn.execute("PRAGMA journal_mode=WAL")
conn.execute("PRAGMA synchronous=OFF")
conn.execute("PRAGMA cache_size=-128000")
conn.execute("PRAGMA temp_store=MEMORY")

# ============================================================
# Pass 1 — S lines → nodes table
# ============================================================
if skip_pass1:
    print("Pass 1: skipped (using existing DB)", file=sys.stderr)
    n_s = conn.execute("SELECT COUNT(*) FROM nodes").fetchone()[0]
    print(f"  {n_s:,} nodes in DB", file=sys.stderr)
else:
    print(f"Pass 1: S lines → {db_path}", file=sys.stderr)

    conn.execute("DROP TABLE IF EXISTS nodes")
    conn.execute("""
        CREATE TABLE nodes (
            node_id TEXT PRIMARY KEY,
            chrom   TEXT,
            start   INTEGER,
            end     INTEGER,
            length  INTEGER,
            rank    INTEGER
        )
    """)

    def parse_tag(fields, prefix):
        for f in fields:
            if f.startswith(prefix):
                return f.split(':', 2)[2]
        return None

    batch = []
    n_s   = 0

    with open_gfa(args.gfa) as fh:
        for line in fh:
            if not line.startswith('S\t'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 3:
                continue

            node_id  = cols[1]
            sequence = cols[2]
            tags     = cols[3:]

            length = len(sequence) if sequence != '*' else 0
            if length == 0:
                ln = parse_tag(tags, 'LN:i:')
                length = int(ln) if ln else 0
            if length == 0:
                continue

            sn = parse_tag(tags, 'SN:Z:')
            so = parse_tag(tags, 'SO:i:')
            sr = parse_tag(tags, 'SR:i:')

            if sn and so and sr:
                s = int(so)
                batch.append((node_id, sn, s, s + length, length, int(sr)))
            else:
                # alt allele bubble — no coords, rank=-1
                batch.append((node_id, None, None, None, length, -1))

            n_s += 1
            if len(batch) >= args.batch:
                conn.executemany(
                    "INSERT OR IGNORE INTO nodes VALUES (?,?,?,?,?,?)", batch
                )
                conn.commit()
                batch.clear()
                print(f"  {n_s:,} nodes...", file=sys.stderr, end='\r')

    if batch:
        conn.executemany(
            "INSERT OR IGNORE INTO nodes VALUES (?,?,?,?,?,?)", batch
        )
        conn.commit()
        batch.clear()

    conn.execute("CREATE INDEX IF NOT EXISTS idx_node   ON nodes(node_id)")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_coords ON nodes(chrom, start)")
    conn.commit()
    print(f"\n  {n_s:,} nodes loaded → {db_path}", file=sys.stderr)

# ============================================================
# Pass 2a — collect sample names
# Try DB first (if walks already stored), then scan GFA
# ============================================================
print("Pass 2a: collecting sample names...", file=sys.stderr)

all_samples = []
seen        = set()

# check if walks table already exists in DB
walks_in_db = conn.execute(
    "SELECT name FROM sqlite_master WHERE type='table' AND name='walks'"
).fetchone() is not None

if walks_in_db and skip_pass1:
    print("  walks table found in DB — reusing", file=sys.stderr)
    rows = conn.execute(
        "SELECT DISTINCT sample FROM walks ORDER BY rowid"
    ).fetchall()
    for (s,) in rows:
        if args.samples and s not in args.samples:
            continue
        if s not in seen:
            all_samples.append(s)
            seen.add(s)
else:
    with open_gfa(args.gfa) as fh:
        for line in fh:
            if not line.startswith('W\t'):
                continue
            cols   = line.split('\t', 5)
            sample = cols[1]
            if args.samples and sample not in args.samples:
                continue
            if sample not in seen:
                all_samples.append(sample)
                seen.add(sample)

print(f"  Samples: {all_samples}", file=sys.stderr)

if not all_samples:
    print("ERROR: no samples found", file=sys.stderr)
    sys.exit(1)

# ============================================================
# Pass 2b — create/reset presence table
# ============================================================
print("Pass 2b: creating presence table...", file=sys.stderr)

conn.execute("DROP TABLE IF EXISTS presence")
sample_cols = ", ".join(f'"{s}" INTEGER DEFAULT 0' for s in all_samples)
conn.execute(f"CREATE TABLE presence (node_id TEXT PRIMARY KEY, {sample_cols})")
conn.commit()

# ============================================================
# Pass 2c — stream W lines → BED + presence + walks table
# ============================================================
print("Pass 2c: streaming W lines → BED + presence + walks DB...", file=sys.stderr)

# create walks table in DB for reuse
# stores one row per W line: sample, seq_name, seq_start, seq_end, walk_str
if not walks_in_db or not skip_pass1:
    conn.execute("DROP TABLE IF EXISTS walks")
    conn.execute("""
        CREATE TABLE walks (
            id        INTEGER PRIMARY KEY AUTOINCREMENT,
            sample    TEXT,
            seq_name  TEXT,
            seq_start INTEGER,
            seq_end   INTEGER,
            walk_str  TEXT
        )
    """)
    conn.execute("CREATE INDEX IF NOT EXISTS idx_walks_sample ON walks(sample)")
    conn.commit()
    store_walks = True
else:
    store_walks = False
    print("  walks already in DB — skipping walk storage", file=sys.stderr)

# open per-assembly BED output files
bed_files = {}
for sample in all_samples:
    path = os.path.join(args.outdir, f"{sample}.nodes.bed")
    fh   = open(path, 'w')
    fh.write(
        "# assembly_chrom\tquery_start\tquery_end\t"
        "graph_chrom\tgraph_node_start\tgraph_node_end\t"
        "node_rank\tnode_id\tstrand\tsample\n"
    )
    bed_files[sample] = fh

def parse_walk(walk_str):
    result, current, strand = [], '', '+'
    for ch in walk_str:
        if ch in '><':
            if current:
                result.append((current, strand))
            strand, current = ('+' if ch == '>' else '-'), ''
        else:
            current += ch
    if current:
        result.append((current, strand))
    return result

@lru_cache(maxsize=200000)
def get_node(node_id):
    return conn.execute(
        "SELECT chrom, start, end, length, rank FROM nodes WHERE node_id=?",
        (node_id,)
    ).fetchone()

presence_batch = {}
walks_batch    = []

# adjacency set — node pairs that are consecutive in any walk
# stored as (min_id, max_id) tuples to avoid duplicates
adjacency_pairs = set()

def flush_presence(batch, samples):
    if not batch:
        return
    rows = []
    for node_id, present_samples in batch.items():
        vals = [1 if s in present_samples else 0 for s in samples]
        rows.append((node_id, *vals))

    placeholders = ", ".join(["?"] * (1 + len(samples)))
    update_parts = ", ".join([f'"{s}"=MAX("{s}", excluded."{s}")' for s in samples])

    conn.executemany(
        f"INSERT INTO presence VALUES ({placeholders}) "
        f"ON CONFLICT(node_id) DO UPDATE SET {update_parts}",
        rows
    )
    conn.commit()
    batch.clear()

n_w = 0

with open_gfa(args.gfa) as fh:
    for line in fh:
        if not line.startswith('W\t'):
            continue
        cols = line.rstrip('\n').split('\t')
        if len(cols) < 7:
            continue

        sample    = cols[1]
        seq_name  = cols[3]
        seq_start = int(cols[4])
        seq_end   = int(cols[5])
        walk_str  = cols[6]

        if args.samples and sample not in args.samples:
            continue

        # store walk in DB for future reuse
        if store_walks:
            walks_batch.append((sample, seq_name, seq_start, seq_end, walk_str))
            if len(walks_batch) >= args.batch:
                conn.executemany(
                    "INSERT INTO walks(sample,seq_name,seq_start,seq_end,walk_str) "
                    "VALUES (?,?,?,?,?)",
                    walks_batch
                )
                conn.commit()
                walks_batch.clear()

        bed_fh     = bed_files[sample]
        cumulative = seq_start
        prev_node_id = None

        for node_id, strand in parse_walk(walk_str):
            row = get_node(node_id)
            if row is None:
                print(f"WARNING: node {node_id} not in DB", file=sys.stderr)
                continue

            chrom, g_start, g_end, length, rank = row
            q_start    = cumulative
            q_end      = cumulative + length
            cumulative = q_end

            # rank encoding:
            #   0    → westar reference node (SR:i:0)
            #   -1   → alt allele bubble (no SR tag)
            #   1+   → novel node from another assembly (SR:i:1+)
            rank_str = str(rank) if rank is not None else '-1'

            bed_fh.write(
                f"{seq_name}\t{q_start}\t{q_end}\t"
                f"{chrom or '.'}\t{g_start or '.'}\t{g_end or '.'}\t"
                f"{rank_str}\t"
                f"{node_id}\t{strand}\t{sample}\n"
            )

            if node_id not in presence_batch:
                presence_batch[node_id] = set()
            presence_batch[node_id].add(sample)

            # record adjacency edge (consecutive nodes in walk)
            if prev_node_id is not None:
                a = min(prev_node_id, node_id)
                b = max(prev_node_id, node_id)
                adjacency_pairs.add((a, b))
            prev_node_id = node_id

            if len(presence_batch) >= args.batch:
                flush_presence(presence_batch, all_samples)

        n_w += 1
        if n_w % 500 == 0:
            print(f"  {n_w:,} W lines...", file=sys.stderr, end='\r')

# final flushes
flush_presence(presence_batch, all_samples)

if store_walks and walks_batch:
    conn.executemany(
        "INSERT INTO walks(sample,seq_name,seq_start,seq_end,walk_str) VALUES (?,?,?,?,?)",
        walks_batch
    )
    conn.commit()
    walks_batch.clear()

for fh in bed_files.values():
    fh.close()

print(f"\n  {n_w:,} W lines processed", file=sys.stderr)

# ============================================================
# Write node adjacency table
# One row per unique consecutive node pair across all walks
# Used by NAGG step 6 for topological sort of novel loci
# ============================================================
adjacency_path = os.path.join(args.outdir, "node_adjacency.tsv")
print(f"Writing node adjacency → {adjacency_path}", file=sys.stderr)

with open(adjacency_path, 'w') as out:
    out.write("node_from\tnode_to\n")
    for a, b in sorted(adjacency_pairs):
        out.write(f"{a}\t{b}\n")

print(f"  {len(adjacency_pairs):,} unique node edges written", file=sys.stderr)

# ============================================================
# Pass 3 — segment PAV table
# Now includes ALL nodes: rank=0 (ref) + rank=-1 (alt) + rank>=1 (novel)
# rank=0:  graph_chrom = westar chrom, graph_start/end = westar coords
# rank=-1: graph_chrom = '.', no westar coords (alt allele bubble)
# rank>=1: graph_chrom = source assembly chrom, coords from that assembly
# ============================================================
print("Pass 3: writing segment_pav.bed (all nodes)...", file=sys.stderr)

pav_out   = os.path.join(args.outdir, "segment_pav.bed")
n_samples = len(all_samples)

n_written = n_ref = n_alt = n_novel = core = unique = 0

sample_col_str = ", ".join([f'p."{s}"' for s in all_samples])

with open(pav_out, 'w') as out:
    header = (
        ["graph_chrom", "graph_start", "graph_end",
         "node_id", "node_rank", "n_assemblies"]
        + all_samples
    )
    out.write("\t".join(header) + "\n")

    # include ALL nodes — ref, alt bubbles, and novel
    cursor = conn.execute(f"""
        SELECT n.chrom, n.start, n.end, n.node_id, n.rank, {sample_col_str}
        FROM nodes n
        LEFT JOIN presence p ON n.node_id = p.node_id
        ORDER BY
            CASE WHEN n.chrom IS NOT NULL THEN n.chrom ELSE 'zzz' END,
            CASE WHEN n.start IS NOT NULL THEN n.start ELSE 0 END
    """)

    for row in cursor:
        chrom, start, end, node_id, rank = row[0], row[1], row[2], row[3], row[4]
        pav_vals  = [v if v is not None else 0 for v in row[5:]]
        n_present = sum(pav_vals)

        # use '.' for missing coords (alt allele bubbles)
        chrom_out = chrom if chrom is not None else '.'
        start_out = str(start) if start is not None else '.'
        end_out   = str(end)   if end   is not None else '.'
        rank_out  = str(rank)  if rank  is not None else '-1'

        out.write(
            f"{chrom_out}\t{start_out}\t{end_out}\t"
            f"{node_id}\t{rank_out}\t{n_present}\t"
            + "\t".join(map(str, pav_vals)) + "\n"
        )
        n_written += 1

        if rank == 0:  n_ref   += 1
        elif rank == -1: n_alt  += 1
        else:            n_novel += 1

        if n_present == n_samples: core   += 1
        if n_present == 1:         unique += 1

        if n_written % 500000 == 0:
            print(f"  {n_written:,} nodes written...", file=sys.stderr, end='\r')

print(f"\n  {n_written:,} total nodes written", file=sys.stderr)

# ============================================================
# Summary
# ============================================================
print("", file=sys.stderr)
print("=" * 55, file=sys.stderr)
print("SUMMARY", file=sys.stderr)
print("=" * 55, file=sys.stderr)
print(f"Samples             : {all_samples}", file=sys.stderr)
print(f"", file=sys.stderr)
print(f"Nodes in PAV table  : {n_written:,}", file=sys.stderr)
print(f"  reference (rank=0): {n_ref:,}   ← westar backbone", file=sys.stderr)
print(f"  alt bubble (rank=-1): {n_alt:,} ← SNPs/indels", file=sys.stderr)
print(f"  novel (rank>=1)   : {n_novel:,} ← assembly-specific", file=sys.stderr)
print(f"", file=sys.stderr)
print(f"Core (all {n_samples} asm)    : {core:,}", file=sys.stderr)
print(f"Unique (1 asm only) : {unique:,}", file=sys.stderr)
print(f"Dispensable         : {n_written - core - unique:,}", file=sys.stderr)
print(f"", file=sys.stderr)
print(f"Outputs:", file=sys.stderr)
print(f"  {pav_out}", file=sys.stderr)
for s in all_samples:
    print(f"  {os.path.join(args.outdir, s)}.nodes.bed", file=sys.stderr)
print(f"  {adjacency_path}", file=sys.stderr)
print(f"  {db_path}", file=sys.stderr)
print(f"    tables: nodes, presence, walks", file=sys.stderr)
print(f"    reuse: --db {db_path}", file=sys.stderr)
print("=" * 55, file=sys.stderr)

conn.close()
