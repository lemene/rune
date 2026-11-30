# rune — Runs Uncover Nucleotide Errors

**rune** is a reference-free, alignment-free tool for quantifying sequencing
errors in long reads. Reads are encoded as binary sequences where each position
marks whether its k-mer is low-frequency (0, putatively erroneous) or not (1).
The length of each run of zeros geometrically encodes the number of sequencing
errors inside it; per-run predictions are aggregated into per-read and
dataset-level error rates.

## Repository layout

```
rune/
├── src/                      # Main C++ implementation (single binary, five subcommands)
│   ├── rune.cpp              # main + subcommand dispatch + training/inference
│   ├── dataset.hpp           # gen-x / gen-y dataset construction
│   ├── format.hpp            # v2 block format writer/readers (+ v1 flat compatibility)
│   ├── kmer.hpp              # k-mer encoding, count table, depth estimation
│   ├── options.hpp           # CLI argument parsing
│   └── sequence.hpp          # FASTA/FASTQ/gz reading, faidx fetch
├── docs/
│   └── format-v2.md         # v2 block output format (native; export-tsv converts to flat TSV)
├── scripts/                  # Python reference implementations (cross-validation)
│   ├── build_feature_X.py    # Python mirror of gen-x (per-segment aligned)
│   ├── build_label_Y.py      # Python mirror of gen-y (pysam)
│   ├── train_and_save_model.py  # sklearn RF training (grouped split + Covered filter)
│   ├── export_rf.py          # sklearn model -> C++-compatible model text
│   └── predict_dataset.py    # inference with the sklearn model (rf_error_model.pkl)
└── .codebuddy/rules/rune-project.md   # coding constraints + fixed-bug list
```

## Build

```bash
g++ -O3 -std=c++17 -pthread -DRUNE_HAVE_ZLIB src/rune.cpp -o rune -lz    # or: make (auto-detects zlib)
```

Still no mandatory third-party dependency: gzipped inputs go through a
`gzip` pipe. **zlib is optional but recommended** — with it, BAM is decoded
natively (BGZF inflate + binary record parsing, `src/bam.hpp`); without it,
BAM falls back to a `samtools view` pipe. The Makefile probes zlib
automatically on POSIX (`ZLIB=1` / `ZLIB=0` to override).

## Pipeline

### 0. Counting and mapping

The former `scripts/01_count.sh` and `scripts/map.sh` are merged here and no
longer exist as separate files:

```bash
# 0.1 k-mer counting (-C is mandatory: canonical form, aligned with all lookups)
zcat ../badread-r10/data/reads.fastq.gz | \
  ~/tool/kmer-counter/jellyfish-2.3.1/bin/jellyfish count \
    -s 2G -m 19 -C -t 8 -o rd_k19.jf /dev/stdin

# 0.2 Dump the count table (-c count column, -t TAB separator; -L 2 drops
#     singletons and saves ~80% disk — downstream treats missing k-mers as
#     count=0, results are unchanged)
jellyfish dump -c -t -L 2 rd_k19.jf > rd_k19.tsv

# 0.3 Alignment (needed by gen-y: SAM/BAM + reference FASTA)
minimap2 -t 8 -ax map-ont ../ref/ref.fna.gz ../badread-r10/data/reads.fastq \
  | samtools sort -@ 8 -o rd_2_ref.sorted.bam /dev/stdin \
  && samtools index rd_2_ref.sorted.bam
```

### 1. Generate features X

```bash
# C++ (recommended; threshold/strong_cov are estimated automatically from the
# kmer count histogram — peak c*, median fallback, --global-cov to override)
rune gen-x -i reads.fastq -c rd_k19.tsv -k 19 -o X.block
#   optional: --global-cov C   --t-ratio 0.5   --min-len 1
#             --strong-cov N   --max-gap 3    -t N (threads)
# gzipped input is supported directly (-i reads.fastq.gz)
# output is the v2 block format (see docs/format-v2.md)

# Python reference (output should match the C++ version byte-for-byte,
# up to 4th-decimal float rounding in a few lines)
python scripts/build_feature_X.py -i reads.fastq -k rd_k19.tsv --kmer_len 19 > X_py.block
```

### 2. Generate labels Y (requires alignment)

```bash
rune gen-y -b rd_2_ref.sorted.bam -x X.block -r ref.fna -k 19 -o Y.block
#   -b accepts .sam / .bam / - (stdin stream); BAM decoded natively (zlib)
#      or via a samtools pipe fallback when built without zlib
#   -x accepts v2 blocks and v1 flat TSVs

python scripts/build_label_Y.py -b rd_2_ref.sorted.bam -x X.block -r ref.fna -k 19 > Y_py.block
```

### 3. Train

```bash
# C++ (random forest, tree-level parallelism, model stored as text)
rune train -x X.block -y Y.block -m model.txt --trees 100

# sklearn route (optional, for comparison)
python scripts/train_and_save_model.py -x X.tsv -y Y.tsv    # -> rf_error_model.pkl
python scripts/export_rf.py                                  # -> rf_model.txt (C++-readable)
```

### 4. Predict

```bash
# from an X file (v2 block or v1 flat TSV)
rune predict -m model.txt -x X.block -r reads.fastq -o out_
# directly from reads (runs gen-x internally)
rune predict -m model.txt -i reads.fastq -c rd_k19.tsv -k 19 -o out_
# outputs: out_predicted_regions.block (v2) / out_predicted_per_read.tsv / global report
```

### 5. Convert blocks to flat TSV

```bash
rune export-tsv -i X.block -o X.tsv     # v1 schema: Read_Name + Read_Zero_Ratio rebuilt from block headers
rune export-tsv -i Y.block > Y.tsv      # stdout works too; v1 input passes through
```

## Parallel architecture

All heavy subcommands are multithreaded (`-t N` / `--threads N`, default:
auto-detected hardware concurrency):

- **gen-x** — producer-consumer. The main thread reads FASTQ records (plain or
  gzipped) and pushes them into a bounded queue; worker threads pop one read at
  a time, look up k-mer counts (the count table is loaded once and is
  read-only — no locks needed on lookups) and emit feature rows. Each worker
  buffers output locally and merges into the shared buffer in large chunks
  under a mutex, so lock contention is negligible.
- **gen-y** — producer-consumer. The main thread streams SAM/BAM records
  (native BAM decode via zlib, or a `samtools view` pipe fallback) into a
  bounded queue (capacity 4096,
  condition-variable synchronised). Each worker independently looks up the
  read's X regions, fetches reference slices through a **per-thread** faidx
  file handle (a shared `FILE*` has seek races — see fixed bugs below), and
  counts errors from the CIGAR. Structured rows are finally sorted by
  (read name, region start) in a single pass and written as v2 blocks; the
  final sort/write stage is single-threaded because the block format requires
  per-read grouping.
- **train** — random forest parallelism at **tree level**: each tree is an
  independent task over the full sample set.
- **predict** — `-i` (from-reads) mode runs the gen-x producer-consumer
  pipeline internally; RF inference and per-read aggregation are
  single-threaded.

Dispatch is a strict producer-consumer queue, never row-index modulo threading
(a modulo dispatch silently drops rows under a shared reader — see fixed bugs).

## Key conventions

**Output format v2 (block)**: per-region tables are FASTA-style blocks — a `>`
header per read carries the read name plus read-level attributes (`length`,
`zero_ratio`), followed by region rows that repeat neither the read name nor
any read-level value. Metadata lines start with `##` (file type, columns,
params). gen-y outputs one block per X read, including explicit empty blocks
for reads whose alignments produced no usable regions. Spec:
`docs/format-v2.md`. train / `predict -x` / gen-y auto-detect v1 (flat) and
v2 (block) inputs; `export-tsv` converts v2 back to v1 (rebuilding
`Read_Name` and `Read_Zero_Ratio` columns from the block header).

**Coordinate join**: X's `(Start, Length)` corresponds to Y's
`(Start, Start+Length+k-1)` (the physical window extends by k-1; with k=19 the
Y interval is 18 longer than the X interval). Training joins on
`(Read_Name, X.Start) == Y.Region_Start` — do not mistake the +18 for a mismatch.

**The Covered field** (last region column of Y; 7th column in v1 flat exports):
1 = region fully inside the aligned block; 0 = region partially extends into a
soft clip (Y is systematically underestimated there). Regions entirely outside
the alignment are **not emitted**. Training on both sides discards `Covered=0`
rows.

**Reverse strand**: in SAM/BAM, reverse-strand alignments (flag 0x10) store SEQ
in reference orientation. gen-y transforms regions via `[s,e) -> [L-e, L-s)`
internally for counting but **outputs original X coordinates** (so the join
works).

## Parameter alignment (Python reference ⇄ C++)

| Meaning | C++ | Python |
|---|---|---|
| Depth d | `--global-cov` (default: histogram peak c*, median fallback) | `--global_cov` (same estimator) |
| Threshold T | `max(2, floor(d·t_ratio))`, t_ratio default 0.5 | same |
| Strong-signal cutoff | `--strong-cov` (default `max(10, floor(0.3·d))`) | `--strong_cov` (same) |
| Min physical length | `--min-len` default 1 (m=1 short runs contain real events; do not drop) | `--min_len` default 1 |
| Merge gap | `--max-gap` default 3 (no merge if the gap contains count ≥ strong_cov) | `--max_gap` |

**Automatic threshold (histogram peak)**: by default T is derived from the
k-mer count table histogram — smooth it (moving sum, window 3) and take the
first local maximum that passes the guards: position ≥ 3 (skips the count-1
error spike); the search **skips the initial monotone decay** after the spike
(on noisy reads ~90% of distinct k-mers sit at count 1 and their smoothing
shoulder forms a large fake bump right next to the cliff); the significance
baseline is the max smoothed height among bins ≥ 3 (not the global max, which
the count-1 spike would suppress); height ≥ 10% of that baseline; LEFT support
(min of the 3 bins before the peak ≥ 2% of the peak — rejects shoulders
rising straight out of a spike cliff) and RIGHT support (min of the 3 bins
after ≥ 5% — coverage peaks decay smoothly, error-tail bumps collapse).
T = floor(c* · t_ratio); c* also feeds the strong_cov heuristic. If no peak
qualifies (degenerate or heavily contaminated tables), the estimator falls
back to the median window count over the first 4000 reads. `--global-cov`
overrides everything (t_src=manual). The threshold source is recorded in the
`## params:` line (`t_src=peak|median|manual`, plus `peak=<c*>` when a peak
was found).

## Critical fixed bugs (do not regress; see .codebuddy/rules/rune-project.md)
1. **Canonical lookup**: jellyfish `-C` tables store the lexicographically
   smaller of kmer/revcomp; every lookup must canonicalize first.
2. **Y coordinates**: physical interval is half-open `[s, s+m+k-1)`; reverse
   strands must be transformed before counting.
3. **min_len**: 68–90% of m=1 isolated short runs contain real events — mark
   them, never drop them.
4. **Multithreaded dispatch**: a shared reader plus row-index modulo filtering
   silently drops rows (the cause of "gen-y produced too few rows"); use a
   producer-consumer queue.
5. **Thread safety**: reference-sequence fetches need a per-thread file handle.
6. **Histogram peak estimation**: the count-1 error spike's smoothing shoulder
   forms a large fake local max (observed on Badread R10: a 6M-tall bump at
   count 3 next to a 90M spike, while the true coverage peak at 18 has only
   1.1M). The significance baseline must be computed over bins ≥ 3, and the
   initial monotone decay must be skipped before searching for the peak.

