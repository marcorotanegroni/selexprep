# LibraryReport reference

`detect` emits a `LibraryReport` (JSON) — the heart of `selexprep`. It records
what primers were found, how confident the call is, and what to do next. The key
design choice: **biology, workflow, and file layout are separate axes**, read
together. The full pydantic schema is in the [API reference](api.md); worked
real examples are in [`02_library_report_interpretation.ipynb`](examples.md).

## Fields

### Primers
- `primer_5p`, `primer_3p` — inferred constants (`null` if not recoverable).
  Each is the part of the flank that **every round shares**: the flank is
  called on the earliest round, then its outer edge is trimmed back to the
  sequence all rounds agree on, so a run-specific inline tag, a base that
  differs between rounds or a heterogeneous base ahead of the construct is
  left out. The boundary with the random region never moves.
- `variants_5p`, `variants_3p` — top candidates with read counts.

### Biology — `extraction_mode`
- `BOTH_PRIMERS_SINGLE_READ` — both flanks in one read (full insert).
- `FIVE_PRIME_ONLY` / `THREE_PRIME_ONLY` — one flank; N bounded on one side.
- `PAIRED_END_SPLIT_PRIMERS` — 5' on R1, 3' on R2, no overlap (needs merging).
- `UNABLE_TO_EXTRACT` — neither flank usable.

`full_insert_recovered` (bool) is `True` only for `BOTH_PRIMERS_SINGLE_READ`.

### Workflow — `required_action`
- `NONE` — proceed.
- `MANUAL_PRIMERS_REQUIRED` — supply `--override-primer-*` (or hand-edit the report).
- `READ_MERGING_RECOMMENDED` — paired split; full-insert recovery needs read merging, not yet implemented.

### File layout — `read_source`
`R1` / `R2` / `R1_AND_R2` / `INTERLEAVED` / `UNKNOWN`.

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
  sits at its flank, measured where it actually is (a run-specific tag outside
  the constant shifts it away from the read edge).
- `n_length_mode`, `n_length_distribution`, `n_length_confidence`.

With `--override-primer-*`, the report in the manifest carries the evidence of
the supplied primers: their match rates on the earliest round and, in
single-read modes, the random-region lengths after trimming.

### Confidence + reproducibility
- `confidence` (0–1) and `status`: `HIGH` / `MEDIUM` / `LOW` / `UNABLE_TO_INFER`.
- `failure_reason` — set when inference is refused.
- `read_fraction_used_for_inference`, `sampling_seed`.

## How detection maps to mode + action

| Detection result | `extraction_mode` | `full_insert_recovered` | `required_action` |
|---|---|---|---|
| 5' + 3' both > 0.7, same read | `BOTH_PRIMERS_SINGLE_READ` | `True` | `NONE` |
| 5' > 0.7, N-length conf > 0.8 | `FIVE_PRIME_ONLY` | `False` | `NONE` |
| 5' > 0.7, N-length conf ≤ 0.8 | `UNABLE_TO_EXTRACT` | `False` | `MANUAL_PRIMERS_REQUIRED` |
| 3' > 0.7, N-length conf > 0.8 | `THREE_PRIME_ONLY` | `False` | `NONE` |
| 3' > 0.7, N-length conf ≤ 0.8 | `UNABLE_TO_EXTRACT` | `False` | `MANUAL_PRIMERS_REQUIRED` |
| 5' on R1, 3' on R2, no overlap | `PAIRED_END_SPLIT_PRIMERS` | `False` | `READ_MERGING_RECOMMENDED` |
| both match rates < 0.4 | `UNABLE_TO_EXTRACT` | `False` | `MANUAL_PRIMERS_REQUIRED` (`status = UNABLE_TO_INFER`) |

## Safe failure

When `status == UNABLE_TO_INFER` or `extraction_mode == UNABLE_TO_EXTRACT`,
downstream `extract` refuses without an explicit `--override-primer-*` or a
hand-edited report, rather than cutting where it cannot place the boundary.
Refusal covers the cases `detect` recognises; the limits below are cases it
does not.

`extract` also warns when an input FASTQ keeps less than half of its reads, or
less than half the yield of the best input (`trim_reports.json` holds every input's reads in and out): the
primers fit that run's reads badly, for example because it carries a different
construct or its reads are in the opposite orientation.

!!! note
    Single-round deposits cap `status` at `MEDIUM` (cross-round persistence is
    unavailable). Below 500 sequences in the earliest round, `detect` refuses
    outright.

## Known limits

`detect` finds the boundary from how conserved each position is across the
reads of the earliest round. Sequence that is conserved in the random region
itself can therefore be taken for constant, and the call then reaches into the
random region: by 1 nt, or in the worst cases by almost all of it. `status`
rates how well the reads support the inferred primers, not whether the boundary
is right, so such a call can carry `status` `HIGH`. Seen in the semi-synthetic
benchmark (`benchmarks/synthetic/`):

- **One sequence dominating every round, the earliest included.** At 70% of
  every round, 1 of 24 development runs and none of 30 test runs placed the
  boundary inside the random region; at 80%, 17 of 24 and 19 of 30, all with
  `status` `HIGH`, the calls reaching 1–5 nt into it and, in three runs, 37 of
  its 40 nt. From 90% on, every run was refused. With a single sequence and no
  outside information the boundary cannot be told from the reads at all; at
  70–80% the other reads carry information the current method does not use.
- **Only a late round provided, with a motif next to the constant.** The motif
  enters the call (`status` `MEDIUM`, since one round caps it).

A high extraction yield does not show that the boundary is right: a call a few
bases into the random region still trims almost every read.

Two remedies, each measured on the same simulated deposits:

- **Provide an early round in which no sequence dominates.** With the dominant
  sequence at 80% and 90% of the two later rounds, providing the donor's
  earliest round gave a correct boundary in 30 of 30 runs; leaving it out, 9
  correct, 4 refused and 17 wrong. An early round protects the call only if it
  is diverse next to the constants: a motif conserved there is taken for
  constant in the same way.
- **Pass the published constants** with `--override-primer-5p` /
  `--override-primer-3p`. On all 60 runs of the two conditions above (49 of
  them wrong and 3 refused), this recovered the random region exactly as the
  true constants do.

When the called constants matter, check them against the publication.
