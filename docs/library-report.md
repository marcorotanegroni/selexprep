# LibraryReport reference

`detect` writes a `LibraryReport` (JSON): the primers it found, how confident
the call is, and what to do next. Three groups of fields are read together:
`extraction_mode` says what the library looks like, `required_action` what you
must do, and `read_source` how the reads are laid out in files. How to load
the report from Python, and the manifest that carries a copy of it, are in the
[API reference](api.md); worked real examples are in
[`02_library_report_interpretation.ipynb`](examples.md).

## Fields

### Primers
- `primer_5p`, `primer_3p` — inferred constants (`null` if not recoverable).
  Each is the part of the flank that **every round shares**: the flank is
  called on the earliest round, then its outer edge is trimmed back to the
  sequence all rounds agree on, so a run-specific inline tag, a base that
  differs between rounds or a heterogeneous base ahead of the construct is
  left out. The boundary with the random region never moves.
- Both are written as they read in the FASTQ, left to right. `primer_3p` is
  the 3' constant that follows the random region in the read: for a library
  read from the forward primer, your reverse primer as ordered,
  reverse-complemented. In `PAIRED_END_SPLIT_PRIMERS` mode `primer_3p` is
  still given in this forward orientation; in the R2 FASTQ it appears
  reverse-complemented at the start of the read.
- `variants_5p`, `variants_3p` — top candidates with read counts.

### Biology — `extraction_mode`
- `BOTH_PRIMERS_SINGLE_READ` — both flanks in one read (full insert). With
  `--paired-r2`, `extract` trims R1 only in this mode: R2 is hashed in the
  manifest but not used.
- `FIVE_PRIME_ONLY` / `THREE_PRIME_ONLY` — one flank; N bounded on one side.
- `PAIRED_END_SPLIT_PRIMERS` — 5' on R1, 3' on R2: the primers are on
  different mates (needs merging; see [Paired-end reads](own-reads.md#paired-end-reads)).
- `UNABLE_TO_EXTRACT` — neither flank usable.

`full_insert_recovered` (bool) is `True` only for `BOTH_PRIMERS_SINGLE_READ`.

### Workflow — `required_action`
- `NONE` — proceed.
- `MANUAL_PRIMERS_REQUIRED` — pass `--override-primer-5p` / `--override-primer-3p` to `extract`.
- `READ_MERGING_RECOMMENDED` — paired split; full-insert recovery needs read merging, which `selexprep` does not do.

### File layout — `read_source`
- `R1` — `detect` read single FASTQs (no `--paired-r2`).
- `R1_AND_R2` — `detect` was also given the R2 mates with `--paired-r2`.
- `R2`, `INTERLEAVED`, `UNKNOWN` — allowed by the schema but not written by
  this version. An interleaved FASTQ is not split into mates: `detect` reads
  every record as a single-end read, so split it into R1 and R2 files first.

### Adapters — `known_adapter_hits`
Sequencing adapters seen (TruSeq, Nextera, …), recorded as counts and never
used to discard reads. A primer candidate that **starts with** a known adapter
is dropped. When the reads run past the construct, a called constant can still
end in the adapter, or be the adapter after a base or two of the real constant;
`detect` prints a warning when a called primer shares 13 or more bases with a
known adapter. Check the call against your design all the same: an
`n_length_mode` longer than your random region also means the reads run into
the adapter. A large `known_adapter_hits` means the same.

### Quality + N-region
- `match_rate_5p/3p`, `position_consistency_5p/3p` — how cleanly each constant
  sits at its flank, measured where the constant sits even when a run-specific
  tag shifts it from the read edge.
- `n_length_mode`, `n_length_distribution`, `n_length_confidence`.

### Confidence + reproducibility
- `confidence` (0–1) and `status`: `HIGH` / `MEDIUM` / `LOW` / `UNABLE_TO_INFER`
  (see [Status](#status)).
- `failure_reason` — set when inference is refused.
- `read_fraction_used_for_inference`, `sampling_seed`.

## Status

`confidence` is a weighted sum of the evidence for the call. Each signal is
between 0 and 1, and a signal that cannot be measured counts as 0:

| Signal | Weight, 2+ rounds | Weight, 1 round |
|---|---|---|
| `match_rate_5p`, `match_rate_3p` (each) | 0.15 | 0.225 |
| `position_consistency_5p`, `position_consistency_3p` (each) | 0.15 | 0.225 |
| persistence: how evenly the constants are found at their flank across rounds | 0.25 | – |
| `n_length_confidence` | 0.10 | 0.05 |
| no primer candidate was dropped as an adapter | 0.05 | 0.05 |

`status` follows from `confidence` with these cut-offs:

| `status` | `confidence` | What to do |
|---|---|---|
| `HIGH` | 0.85 or more, with 2 or more rounds | The reads support the call strongly. It is still not a verified boundary: check `primer_5p`, `primer_3p` and `n_length_mode` against your design. |
| `MEDIUM` | 0.60 to under 0.85, or 0.85 or more with a single round | Weaker support, or one round. Compare the call with your design; if it differs, pass `--override-primer-5p` / `--override-primer-3p` to `extract`. |
| `LOW` | 0.30 to under 0.60 | Weak support. `extract` still runs on a `LOW` report, so supply your primers rather than rely on the call. |
| `UNABLE_TO_INFER` | under 0.30, or no usable constant (see the table below) | `extract` refuses until you supply primers. |

A primer override does not raise `status`: the report `extract` writes into
the manifest keeps the status of `library_report.json`, except that
`UNABLE_TO_INFER` becomes `MEDIUM`. Its match rates (on the earliest round)
and, in single-read modes, its random-region lengths are measured for your
primers. Your primers are recorded under `parameters` in the manifest.

## How detection maps to mode + action

The numbers are match rates on the earliest round (the fraction of reads that
contain the constant with at most one mismatch) and `n_length_confidence`.
"Both match rates < 0.4" is checked first and wins over every other row; the
paired-end split is checked next.

| Detection result | `extraction_mode` | `full_insert_recovered` | `required_action` | `status` |
|---|---|---|---|---|
| 5' + 3' both > 0.7, same read | `BOTH_PRIMERS_SINGLE_READ` | `True` | `NONE` | from `confidence` |
| 5' > 0.7, N-length conf > 0.8 | `FIVE_PRIME_ONLY` | `False` | `NONE` | from `confidence` |
| 5' > 0.7, N-length conf ≤ 0.8 | `UNABLE_TO_EXTRACT` | `False` | `MANUAL_PRIMERS_REQUIRED` | `UNABLE_TO_INFER` |
| 3' > 0.7, N-length conf > 0.8 | `THREE_PRIME_ONLY` | `False` | `NONE` | from `confidence` |
| 3' > 0.7, N-length conf ≤ 0.8 | `UNABLE_TO_EXTRACT` | `False` | `MANUAL_PRIMERS_REQUIRED` | `UNABLE_TO_INFER` |
| 5' on R1, 3' on R2 (primers on different mates) | `PAIRED_END_SPLIT_PRIMERS` | `False` | `READ_MERGING_RECOMMENDED` | from `confidence` |
| neither rate > 0.7, not both < 0.4 | `UNABLE_TO_EXTRACT` | `False` | `MANUAL_PRIMERS_REQUIRED` | `UNABLE_TO_INFER` |
| both match rates < 0.4 | `UNABLE_TO_EXTRACT` | `False` | `MANUAL_PRIMERS_REQUIRED` | `UNABLE_TO_INFER` |

`detect` also returns `UNABLE_TO_INFER` when the earliest round has fewer than
500 reads, and when the two constants meet (a random region of 0 nt, as in a
pool of one sequence).

## Safe failure

When `status == UNABLE_TO_INFER` or `extraction_mode == UNABLE_TO_EXTRACT`,
downstream `extract` refuses without an explicit `--override-primer-*`, rather
than cutting where it cannot place the boundary.
Refusal covers the cases `detect` recognises; the limits below are cases it
does not.

`extract` also warns when an input FASTQ keeps less than half of its reads, or
less than half the yield of the best input (`trim_reports.json` holds every input's reads in and out): the
primers fit that run's reads badly, for example because it carries a different
construct or its reads are in the opposite orientation.

## Known limits

`detect` finds the boundary from how conserved each position is across the
reads of the earliest round. Sequence that is conserved in the random region
itself can therefore be taken for constant, and the call then reaches into the
random region: by 1 nt, or in the worst cases by almost all of it. `status`
rates how well the reads support the inferred primers, not whether the boundary
is right, so such a call can carry `status` `HIGH`. The semi-synthetic
benchmark shows two such cases (run counts in
[`benchmarks/synthetic/DESIGN.md`](https://github.com/marcorotanegroni/selexprep/blob/main/benchmarks/synthetic/DESIGN.md)):

- **One sequence dominating every round, the earliest included.** At 70% of
  every round the boundary was rarely misplaced. At 80% most calls reached 1–5
  nt into the random region (a few almost all of it), all with `status` `HIGH`.
  From 90% on, `detect` refused.
- **Only a late round provided, with a motif next to the constant.** The motif
  enters the call (`status` `MEDIUM`, since one round caps it).

A high extraction yield does not show that the boundary is right: a call a few
bases into the random region still trims almost every read.

To avoid a wrong boundary:

- **Provide an early round in which no sequence dominates.** In the benchmark
  this gave a correct boundary in every run; without it, most runs were wrong
  or refused. It protects the call only if that round is diverse next to the
  constants: a motif conserved there is taken for constant in the same way.
- **Pass the published constants** with `--override-primer-5p` /
  `--override-primer-3p`. In the benchmark this recovered the random region
  exactly as the true constants do, in every run of both cases above.

When the called constants matter, check them against the publication.
