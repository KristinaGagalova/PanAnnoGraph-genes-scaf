# 🌿 PanAnnoGraph

![PanAnnoLogo](img/panannograph_logo_final.svg)

**Graph-guided projection of multi-assembly gene annotations to a common reference space for pangenome core/accessory classification**

PanAnnoGraph is a pipeline for projecting and merging gene annotations across multiple assemblies in a pangenome graph context. It works directly from standard [Minigraph-Cactus](https://github.com/ComparativeGenomicsToolkit/cactus) output without any remapping step, using the graph node coordinate system as a bridge between assembly-native annotations and a common reference space.

---

## Background

### Pangenome graphs and node coordinates

A pangenome graph built with Minigraph-Cactus encodes the sequence and structural variation of multiple assemblies in a single graph structure (GFA format). Each node in the graph represents a segment of sequence, and each assembly's chromosomes are described as walks (W lines) through those nodes.

The GFA S lines carry three key tags per node:

| Tag | Meaning |
|-----|---------|
| `SN:Z:` | Source chromosome name (e.g. `westar#0#westarv0_A01`) |
| `SO:i:` | Offset — start position of this node on its source chromosome |
| `SR:i:` | Rank — which genome this node came from (0 = reference) |

These tags are the coordinate bridge that PanAnnoGraph uses. A `SR:i:0` node with `SO:i:11687469` sits at position 11,687,469 on the reference chromosome. Every assembly that walks through that node shares that reference coordinate — regardless of where the node falls in that assembly's own coordinate space.

### Node types

```
SR:i:0   rank=0    Reference backbone nodes — reference genome sequence
                   Have stable reference coordinates via SO:i:
                   → used for coordinate projection

no SR tag rank=-1  Alt allele bubble nodes — no coordinate tags
                   1bp nodes  = SNP sites
                   >1bp nodes = small indels
                   → encode sequence variation between assemblies

SR:i:1+  rank>=1  Novel nodes from other assemblies
                   Have their own assembly coordinates but not reference coords
```

### Why this approach differs from GRAnnoT

[GRAnnoT](https://forge.ird.fr/diade/dynadiv/grannot/-/blob/main/GrAnnoT/grannot_help.md) takes one reference annotation and projects it onto all other assemblies through the graph — a **one-to-many** approach. PanAnnoGraph takes the opposite direction: each assembly's native annotation is projected independently to a common reference coordinate space, then all annotations are merged — a **many-to-one** approach.

```
GRAnnoT:         reference annotation → graph nodes → target assembly coords
PanAnnoGraph:    each assembly annotation → graph nodes → reference coords → merge
```

This means PanAnnoGraph captures assembly-specific gene models that would be invisible to a reference-centric transfer, including genes with isoforms or structures unique to non-reference assemblies.

---

## Pipeline overview

```
GFA (Minigraph-Cactus output)
        │
        ▼
┌─────────────────────────────────────┐
│  STEP 1: BUILD_PAV_DB               │  runs once
│  GFA → SQLite node DB               │
│  + per-assembly node BED files      │
│  + segment PAV table                │
└─────────────────────────────────────┘
        │
        ▼  (per sample, parallel)
┌─────────────────────────────────────┐
│  STEP 2: INTERSECT                  │
│  bedtools intersect                 │
│  assembly GFF × node BED            │
│  → gene × node overlap table        │
└─────────────────────────────────────┘
        │
        ▼  (per sample, parallel)
┌─────────────────────────────────────┐
│  STEP 3: AGGREGATE_COVERAGE         │
│  per-gene coverage + identity       │
│  from node overlaps                 │
│  → gene_coverage.tsv                │
└─────────────────────────────────────┘
        │
        ▼  (per sample, parallel)
┌─────────────────────────────────────┐
│  STEP 4: PROJECT_TO_REFERENCE       │
│  project in_graph genes to          │
│  reference coordinate space         │
│  → <sample>.ref_coords.gff3         │
└─────────────────────────────────────┘
        │
        ▼  (all samples, once)
┌─────────────────────────────────────┐
│  STEP 5: GFFCOMPARE                 │
│  merge all projected GFF3 files     │
│  → pangenome.combined.gtf           │
│  → pangenome.tracking               │
└─────────────────────────────────────┘
        │
        ▼
┌─────────────────────────────────────┐
│  STEP 6: PAV_SUMMARY                │
│  parse tracking file                │
│  → core / accessory / unique loci   │
│  → pav_summary.tsv                  │
└─────────────────────────────────────┘
```

---

## Installation

### Dependencies

| Tool | Version | Purpose |
|------|---------|---------|
| Python 3 | >= 3.8 | All scripts |
| bedtools | >= 2.30 | Intersect annotations with node BED |
| gffcompare | >= 0.12 | Merge projected annotations |
| GNU parallel | any | Per-sample parallelisation |
| sqlite3 | any | Node coordinate database (Python built-in) |

### Clone and set up

```bash
git clone https://github.com/KristinaGagalova/PanAnnoGraph.git
cd PanAnnoGraph
```

No additional Python packages required — only standard library modules (`sqlite3`, `bisect`, `collections`, `re`).

The pipeline scripts are in the `src/` directory:

```
src/
├── 1_gfa_to_bed.py               <- Step 1: GFA → node DB + BED files
├── 2_aggregate_gene_coverage.py  <- Step 3: coverage + identity per gene
└── 3_project_to_reference.py     <- Step 4: project genes to reference coords

panannograph.sh                   <- main pipeline script
run_panannograph.sbatch           <- SLURM submit script for Pawsey/Setonix
samples.tsv                       <- sample list
```

---

## Input files

### 1. GFA file

Standard Minigraph-Cactus output, plain or gzipped:

```
bnapus.gfa
bnapus.gfa.gz   <- supported
```

Must contain:
- `S` lines with `SN:Z:`, `SO:i:`, `SR:i:` tags on reference nodes
- `W` lines describing each assembly's walk through the graph

### 2. samples.tsv

Tab-separated, one assembly per line. Lines starting with `#` are ignored:

```tsv
# sample_name   gff_path
ganganF73       /data/annotations/ganganF73.v0.clean.gff3
no2127          /data/annotations/no2127.v0.clean.gff3
westar          /data/annotations/westar.v0.clean.gff3
```

### 3. Per-assembly GFF3 annotations

Standard GFF3 format with a `gene -> mRNA -> exon/CDS` hierarchy. The chromosome names in the GFF must match the assembly chromosome names used in the GFA W lines.

---

## Usage

### Basic run

**On Pawsey/Setonix (recommended):**

```bash
# edit paths in run_panannograph.sbatch then submit
sbatch run_panannograph.sbatch
```

**Locally:**

```bash
module load bedtools/2.30.0--h468198e_3
module load parallel/20240822
export PATH=/path/to/gffcompare-0.12.10.Linux_x86_64:${PATH}

bash panannograph.sh \
    --gfa         /path/to/bnapus.gfa.gz \
    --samples_tsv samples.tsv \
    --outdir      results/ \
    --scripts_dir src/ \
    --coverage_on exon \
    --min_coverage 0.8 \
    --jobs        6
```

### SLURM submit script — `run_panannograph.sbatch`

```bash
#!/bin/bash --login
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=100GB
#SBATCH --partition=work
#SBATCH --time=1-00:00:00
#SBATCH --account=pawsey1142
#SBATCH --mail-type=ALL
#SBATCH --export=NONE

module load bedtools/2.30.0--h468198e_3
module load parallel/20240822
export PATH=/scratch/pawsey1142/kgagalova/pangenomes/src/gffcompare-0.12.10.Linux_x86_64:${PATH}

set -euo pipefail

GFA=../../../../build-pangenomes/minigraph-cactus-orig2/brassicaPangenome/final/bnapus.gfa.gz
SAMPLES_TSV=samples.tsv
OUTDIR=results/
SCRIPTS_DIR=src/

bash panannograph.sh \
    --gfa          ${GFA} \
    --samples_tsv  ${SAMPLES_TSV} \
    --outdir       ${OUTDIR} \
    --scripts_dir  ${SCRIPTS_DIR} \
    --coverage_on  exon \
    --feature      exon \
    --level        mRNA \
    --min_coverage 0.8 \
    --min_identity 0.0 \
    --jobs         6
```

### Resume a run (checkpoints)

The pipeline writes a checkpoint file after each completed step. If the run is interrupted, simply relaunch with the same command — completed steps are skipped automatically:

```bash
# checkpoint files live in results/checkpoints/
ls results/checkpoints/
# build_pav_db.done
# intersect_ganganF73.done
# aggregate_ganganF73.done
# ...

# relaunch — completed steps are skipped
bash panannograph.sh --gfa ... --outdir results/ ...
```

To force a step to rerun, delete its checkpoint:

```bash
# rerun gffcompare and PAV summary only
rm results/checkpoints/gffcompare.done
rm results/checkpoints/pav_summary.done

# rerun everything from scratch
rm -rf results/checkpoints/
```

If you already have a completed DB from a previous run, create the checkpoint manually and relaunch:

```bash
mkdir -p results/checkpoints
touch results/checkpoints/build_pav_db.done
bash run_pangenome_annotation.sh ...
```

### All options

```
Required:
  --gfa         PATH    GFA file (plain or .gz)
  --samples_tsv PATH    TSV: sample_name<tab>gff_path
  --outdir      PATH    Output directory
  --scripts_dir PATH    Directory containing Python scripts

Optional:
  --coverage_on STR     CDS or exon (default: exon)
  --feature     STR     Feature type to project (default: exon)
  --level       STR     mRNA or gene (default: mRNA)
  --min_coverage FLOAT  Min fraction of gene covered by nodes (default: 0.8)
  --min_identity FLOAT  Min fraction of covered sequence on ref nodes (default: 0.0)
  --jobs        INT     GNU parallel jobs for per-sample steps (default: 4)
  --skip_db             Skip step 1 if node DB already exists
  --db          PATH    Path to existing nodes.db (used with --skip_db)
  --dry_run             Print commands without running
  --help                Show help
```

---

## Steps in detail

### Step 1: BUILD_PAV_DB — `src/1_gfa_to_bed.py`

Parses the GFA in two passes using a fully disk-based approach (SQLite) to keep RAM usage low even for graphs with 46M+ nodes.

**Pass 1 — S lines to SQLite database**

Each node is stored with its coordinate tags:

```
node_id   chrom                       start       end      length  rank
8476      westar#0#westarv0_A01       0           1024     1024    0      <- reference node
15549     westar#0#westarv0_A01       11606566    11606567 1       0      <- 1bp ref (SNP site)
15552     NULL                        NULL        NULL     1       -1     <- alt allele bubble
```

Nodes with no `SR:i:` tag are stored with `rank=-1`. The database is reusable across runs via `--db`.

**Pass 2 — W lines to node BED files**

For each assembly walk, cumulative query offsets are tracked to compute each node's position in assembly coordinates:

```
# ganganF73.nodes.bed
assembly_chrom    query_start  query_end  graph_chrom                graph_start  graph_end  rank  node_id  strand  sample
ganganF73v0_A01   3419540      3420564    westar#0#westarv0_A01      11606566     11607590   0     8476     +       ganganF73
ganganF73v0_A01   3420565      3420566    .                          .            .          -1    15552    +       ganganF73
```

A `MAX()` strategy in SQL ensures presence values are never overwritten across processing batches. The final **segment PAV table** records node presence/absence across all assemblies:

```
# segment_pav.bed
graph_chrom                   start    end     node_id  node_rank  n_assemblies  ganganF73  no2127  westar ...
westar#0#westarv0_A01         0        1024    8476     0          8             1          1       1      ...
westar#0#westarv0_A01         11606566 11606567 15549   0          7             1          0       1      ...
```

---

### Step 2: INTERSECT — bedtools

For each assembly, `bedtools intersect -wao` finds all graph nodes overlapping each annotated feature. A single exon commonly spans multiple nodes — one output row per node overlap is correct:

```
# exon1 of BnaA01T0066000GG spans 5 nodes:
ganganF73v0_A01  exon  3508560  3508878  ...  node 26330  rank=0   35bp
ganganF73v0_A01  exon  3508560  3508878  ...  node 26331  rank=0    1bp  <- SNP site
ganganF73v0_A01  exon  3508560  3508878  ...  node 26333  rank=0  220bp
ganganF73v0_A01  exon  3508560  3508878  ...  node 26334  rank=0    1bp  <- SNP site
ganganF73v0_A01  exon  3508560  3508878  ...  node 26336  rank=0   62bp
```

The `-wao` flag preserves genes with zero node overlap (needed to detect `NOT_IN_GRAPH` genes).

---

### Step 3: AGGREGATE_COVERAGE — `src/2_aggregate_gene_coverage.py`

Aggregates node overlaps per gene to compute coverage and identity metrics.

**Node breakdown by type**

| Column | Node source | Meaning |
|--------|------------|---------|
| `ref_bp` | rank=0 | Sequence identical to reference |
| `snp_bp` | rank=-1, length=1 | Single nucleotide variants |
| `indel_bp` | rank=-1, length>1 | Multi-base indels |
| `novel_bp` | rank>=1 | Novel assembly-specific sequence |
| `gap_bp` | no overlap | Deletion relative to reference |

**Gene status classification**

| Status | Condition | Biological meaning |
|--------|-----------|-------------------|
| `IDENTICAL` | coverage=1.0, snp=0, indel=0 | Fully conserved vs reference |
| `SNP_ONLY` | coverage=1.0, only 1bp alt bubbles | Present, sequence variants only |
| `HAS_INDEL` | coverage=1.0, has >1bp alt bubbles | Present, structural indels |
| `HAS_NOVEL` | coverage=1.0, has rank>=1 nodes | Present, novel insertion |
| `HAS_DELETION` | coverage<1.0, no novel nodes | Partial coverage, deletion vs reference |
| `COMPLEX_SV` | gap>0 and novel>0 | Complex structural variant |
| `NOT_IN_GRAPH` | coverage < threshold | Not sufficiently represented in graph |

---

### Step 4: PROJECT_TO_REFERENCE — `src/3_project_to_reference.py`

Projects `in_graph=1` genes from assembly space to reference space using binary search (`bisect`) for O(log n) node lookup.

**Projection math**

For each exon overlapping a reference node:

```
offset_start = feat_start - node.query_start
offset_end   = feat_end   - node.query_start
ref_start    = node.graph_start + offset_start
ref_end      = node.graph_start + offset_end
```

Projections from all overlapping nodes are merged into continuous exon intervals. Small gaps between adjacent nodes (assembly-relative deletions within introns) are bridged by taking `min(ref_start)` and `max(ref_end)` across all overlapping nodes.

**Output GFF3 attributes**

```
ID=BnaA01T0066000GG_ganganF73
sample=ganganF73
original_id=BnaA01T0066000GG
status=SNP_ONLY
coverage=1.000
identity=0.965
flagged=False
```

Genes with `HAS_DELETION` or `COMPLEX_SV` status are included but marked `flagged=True` for downstream filtering.

---

### Step 5: GFFCOMPARE

Merges all projected GFF3 files in reference coordinate space into a single pangenome annotation. Overlapping transcripts from different assemblies are clustered into shared loci (XLOC identifiers).

---

### Step 6: PAV_SUMMARY

Parses the gffcompare tracking file to classify each locus:

| Category | Definition |
|----------|-----------|
| Core | Present in all N assemblies |
| Accessory | Present in 2 to N-1 assemblies |
| Unique | Present in exactly 1 assembly |

---

## Output structure

```
results/
├── node_db/
│   ├── nodes.db                  <- SQLite node coordinate database
│   ├── segment_pav.bed           <- PAV table for all graph nodes
│   ├── ganganF73.nodes.bed       <- per-assembly node coordinate BEDs
│   └── ...
├── intersect/
│   ├── ganganF73.intersect.bed
│   └── ...
├── coverage/
│   ├── ganganF73.mrna_coverage.tsv
│   ├── ganganF73.mrna_coverage.summary.tsv
│   └── ...
├── projected/
│   ├── ganganF73.ref_coords.gff3
│   └── ...
├── gffcompare/
│   ├── pangenome.combined.gtf    <- merged pangenome annotation
│   ├── pangenome.tracking        <- assembly contribution per locus
│   ├── pangenome.stats
│   └── pav_summary.tsv           <- core/accessory/unique PAV matrix
├── logs/
├── checkpoints/
└── pipeline.log
```

---

## Coverage and identity thresholds

Default thresholds (`--min_coverage 0.8`, `--min_identity 0.0`) match GRAnnoT defaults. These can be tuned:

```bash
# strict — only highly conserved genes
--min_coverage 0.95 --min_identity 0.90

# lenient — include partially covered genes
--min_coverage 0.5 --min_identity 0.0
```

Per-gene values are available in `mrna_coverage.tsv` for post-hoc filtering.

---

## Downstream applications

### Core/accessory gene analysis

```python
import pandas as pd

pav = pd.read_csv("results/gffcompare/pav_summary.tsv", sep="\t")
print(pav["category"].value_counts())
```

### Integration with Giraffe for expression quantification

The `pangenome.combined.gtf` is in reference coordinate space and can be used directly for RNA-seq quantification after mapping with vg Giraffe and surjecting to reference:

```bash
vg giraffe -Z graph.gbz -d graph.dist -m graph.min \
    -f sample_R1.fastq.gz -f sample_R2.fastq.gz -o gam > sample.gam

vg surject -x graph.gbz -b --ref-paths westar_paths.txt \
    sample.gam > sample.bam

featureCounts \
    -a results/gffcompare/pangenome.combined.gtf \
    -o sample.counts.tsv sample.bam
```

The PAV matrix can serve as a presence mask on expression counts — zeroing out loci absent in a given assembly.

---

## Citation

If you use PanAnnoGraph in your work, please cite:

---

## Authors

Kristina K. Gagalova, Mark Derbyshire
Research Fellow, School of Molecular and Life Sciences, Curtin University
kristina.gagalova@curtin.edu.au
