# rune output format v2 (block)

Status: **implemented** (2026-11-28). gen-x, gen-y and predict write v2 natively;
`rune export-tsv` converts v2 back to flat TSV. train, `predict -x` and gen-y
read both v1 (flat) and v2 (auto-detected by the first line).

## Motivation

v1 repeats the read name (40+ chars) and read-level attributes in every row of
the per-region tables. v2 separates read-level and region-level information:

- read name and read attributes are written once per read;
- region rows carry only region-level columns;
- a read with zero regions is represented explicitly (header with no rows),
  instead of being implicitly absent from the file.

## Grammar

```
file       := prologue block*
prologue   := '##' ' ' file-type ' ' 'v2' '\n'
              '##' ' columns: ' col-name ('\t' col-name)* '\n'
              ['##' ' params: ' key '=' value ('\t'? ' ' key '=' value)* '\n']
block      := block-header region-row*
block-hdr  := '>' read-name ['\t' key '=' value ...] '\n'
region-row := field ('\t' field)* '\n'
```

Rules:

1. Lines starting with `##` are metadata; the columns line is authoritative for
   the region rows that follow in that file. The optional params line records
   global parameters (gen-x writes `k`, `d`, `T`, `strong_cov`, `max_gap`,
   `min_len`; gen-y writes `k`).
2. A block header starts with `>` in column 0. Everything after the read name is
   `key=value` read-level attributes (tab separated). Unknown keys must be
   preserved when re-writing and ignored when parsing.
3. Region rows until the next `>` line belong to the current read.
4. An empty block (header immediately followed by another header or EOF) means
   "this read has no regions" and is legal.
5. Region rows carry no read name and no read-level values.
6. Readers must NOT assume that two v2 files list reads in the same order.
   Joins between X and Y are keyed on the read name from the block header.

## File types

### rune-x v2 (per-window features, gen-x output)

```
## rune-x v2
## columns: Start	Length	Boundary_Cov_Ratio	Region_Rel_Cov	Threshold_Rel_Pos
## params: k=19 d=24 T=12 t_src=peak peak=24 strong_cov=10 max_gap=3 min_len=1
>0001f84f-...	length=4821	zero_ratio=0.2369
1007	21	0.85	0.92	0.62
2310	18	0.91	0.88	0.55
```

Blocks are sorted by (read name, start). Read-level attributes (`length`,
`zero_ratio` = fraction of 0-windows in the read, identical for every row of
the block) live in the block header; global parameters (k, d, T, ...) go in
the `## params:` line. The region-row columns are the v1 columns minus
`Read_Name` and `Read_Zero_Ratio`; `rune export-tsv` rebuilds both from the
block name and header when converting to the v1 flat schema.

### rune-y v2 (per-region labels, gen-y output)

```
## rune-y v2
## columns: Region_Start	Region_End	Mismatch	Insertion	Deletion	Covered
## params: k=19
>0001f84f-...
1007	1027	0	0	0	1
>0002a91c-...
```

gen-y emits exactly one block per read that has regions in the X file (same
read set as the v2 X file, sorted the same way). The second block above has no
region rows: this read's alignments yielded no usable regions. Alignment-level
diagnostics stay in the stderr diagnostics summary, not in the file.

### predicted regions v2 (predict output, `*_predicted_regions.block`)

```
## rune-regions v2
## columns: Start	Length	Predicted_Errors
>0001f84f-...	length=4821
1007	21	2.14
```

`length` is included when read lengths are available (`-r reads` or data mode).
`predicted_per_read.tsv` stays flat (it already has one row per read).

## Conversion

`rune export-tsv -i file.block [-o out.tsv]` converts any v2 file back to the
v1 flat schema (read name prepended to every region row) for pandas/awk/R
workflows. A v1 input is passed through unchanged.

## Compatibility notes

- v1 (flat TSV) remains readable by `rune predict -x`, `rune train` and
  `rune gen-y` (-x); the format is detected by the first line (`##` vs a header
  row containing `Read_Name`). The v1 readers live in `src/format.hpp`.
- v1 native output is gone; use `export-tsv` when a flat file is needed.
