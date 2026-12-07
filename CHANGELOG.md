# Changelog

All notable changes to `selexprep` are documented here.

Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Versioning: [SemVer](https://semver.org/).

## [Unreleased]

The default outputs are the same as in 0.4.8: `library_report.json`,
`selexprep_manifest.json`, the extracted FASTAs, `counts.parquet`,
`flags.yaml`, `rounds.tsv` and `fetch_metadata.json`. The one exception is the
free-text `note` of the `requires_read_merging_for_full_insert` flag in
`flags.yaml`, which no longer promises read merging in v0.2; the flag itself,
its severity and when it is raised are unchanged. This release makes
selexprep easier to use for someone outside the lab that wrote it: clearer
messages, progress lines, and documentation that answers the questions outside
testers had.

### Changed

- **One-line errors and exit 2 for input problems.** A missing input file
  (FASTQ, round map, library report, sample sheet, `count` input, `qc`
  manifest, `run` accessions TSV), a malformed round map or sample sheet, and
  an earlier extraction in `--outdir` without `--rebuild` now stop with one
  line on stderr and exit 2. Before, most of these stopped with a traceback and
  exit 1. The message for an earlier extraction names the files in the way.
- **`inspect` and `fetch` explain ENA failures in one line.** They exit 1 when
  ENA cannot be reached or its service keeps failing (an ENA service error
  exited 2 before), and 2 when ENA rejects the accession.
- **`extract` refuses to overwrite `trim_reports.json` or
  `selexprep_manifest.json` without `--rebuild`**, as it already did for the
  per-round FASTAs. A second extraction into the same `--outdir`, with other
  rounds or another mode, used to rewrite the manifest silently. In a workflow
  manager, declare both files as outputs of the `extract` rule.
- **`run --stop-on-error` exits 1 when it stops.** It halted at the first
  failed accession but exited 0. Without the flag, `run` still exits 0 once
  `run_summary.tsv` is written.
- **Progress on stderr.** `run` prints one line per accession and stage, and
  `fetch` one line per downloaded run. A download retry says which attempt it
  is and why.
- **`inspect` prints the total size; `fetch --dry-run` prints the plan**: the
  round and size of each run, the runs it would skip, and the total to
  download. A dry run no longer creates empty `round_NN/` folders.
- **`detect` prints what to check**: the called primers, the most common
  random-region length and the orientation, next to the status.
- **The `notes` column of `run_summary.tsv` is reworded.** A `FETCH_FAILED`
  note states the ENA problem in one sentence, or, when only unassigned runs
  were downloaded, how to build a round map from `manual_review.tsv`. An
  `EXTRACT_REFUSED` note ends with the `extract` command to run with your own
  primers. Columns and status values are unchanged.

### Added

- **New warnings, none of which changes an output or an exit code:**
  - `fetch`: one round pools runs with different library names (for example
    the simulated runs of PRJNA321551 next to the real ones).
  - `extract`: the folder it really wrote (`out/overridden` after an
    override), and, after `--rebuild`, each `counts.parquet` left from the
    previous extraction.
  - `count`: `--round` disagrees with the `round_NN/` folder of the input; the
    input has no sequences; the input is one half of a split-primer pair, or a
    one-sided extraction that keeps a constant.
  - `qc`: an extracted round has no `counts.parquet`, with the `count` command
    to run, or its extraction holds no sequences.
  - Round map errors say the file must be tab-separated with the columns
    `file` and `round_number`.

### Fixed

- **No false "primer is not in the reads" warning for degenerate primers.**
  In 0.4.8 `extract` warned that a supplied primer with two or more IUPAC
  ambiguity codes was in 0% of the reads, while cutadapt trimmed it in every
  read: the rate behind the warning compares letters, so each code counts as a
  mismatch. The warning now skips primers that carry ambiguity codes. Outputs
  are unchanged.
- **The adapter warning of `detect` also covers a call that starts inside the
  adapter.** With reads longer than the construct, the 3' call could begin a
  few bases into the TruSeq adapter (`CGGAAGAGCACACGTCTG…`) and get `HIGH`
  without a warning, because only the first 13 bases of each adapter were
  checked. The check now looks for any 13 bases of the full TruSeq and Nextera
  adapters. Only the warning changes: `known_adapter_hits` and the QC flags
  use the same probes as before.
- **The first `selexprep --help` no longer takes about 20 seconds.** matplotlib
  is now imported only when `qc` draws its plots.
- **`--help` texts** no longer show reStructuredText markup or internal
  wording, and the message for a missing cutadapt no longer suggests `uv add`.
  The notes in `flags.yaml` and `run_summary.tsv` for split-primer reads no
  longer promise read merging in v0.2; they say to merge overlapping pairs
  first.
- **The tests pass with typer 0.26 and later**, which no longer install click.

### Documentation

- README: what input selexprep expects; Install with Python 3.10 or newer in a
  virtual environment, Bioconda, the BioContainers image and a pointer to
  selexprepR; links to the documentation pages; absolute links, so the PyPI
  page works; citation of the concept DOI and of the reanalysed deposit.
- README: what to check after `detect` (status table, `primer_3p`, adapter
  read-through); where outputs go after an override, with and without
  `--rebuild`; an enrichment example that finds the rounds by itself; feeding
  the counts to downstream tools; merging paired reads first when the primers
  are on different mates; what to do when `fetch` finds no round numbers or
  `detect` cannot infer the primers after `run`. A single-round override keeps
  status `MEDIUM`; the README said the cap no longer applied.
- README: preview an accession with `inspect` before `run`; the size of the
  quick-start deposit; large deposits and the limits of `catalog list
  --target`; PRJNA321551 mixes simulated runs with real ones.
- `docs/own-reads.md` (new): what to check after `detect`, reads that run into
  the adapter, both orientations, QC flags, paired-end merging, a single round,
  `UNABLE_TO_INFER`, and feeding the counts to downstream tools. It starts with
  the local-FASTQ commands, so the documentation site has them too; the README
  keeps the main path and links there.
- The README is shorter. The full output layout and the curated-metadata
  details moved to `docs/api.md`, the PRJNA321551 note to
  `docs/limitations.md`, and how to read the benchmark scorecard to
  `benchmarks/README.md`. Each instruction is written out in full once, with
  links elsewhere.
- `--rebuild` overwrites only files with the same names: the docs now say to
  delete a `partial_*` FASTA left by an earlier one-sided extraction before
  counting, since the `count` loop would count it too.
- README: a "Getting help" section; the local-FASTQ recipe stops after
  `detect` to check the call before `extract`; benchmark numbers in the
  headline.
- `docs/batch.md`: the columns and status values of `run_summary.tsv`.
  `docs/api.md`: `trim_reports.json`. `docs/quickstart.md`: how to check
  the result of `run`.
- `docs/cli.md`: every option of every command, the round map and sample sheet
  formats, the catalog columns, exit codes and output streams.
  `docs/batch.md`: calling the stages from Snakemake or Nextflow.
  `docs/api.md`: the manifest fields and `counts.parquet` columns, in plain
  Markdown. `docs/library-report.md`: status thresholds.
- Notebook 01 ends with the enrichment table and runs without an activated
  environment.

### Packaging

- CI and the PyPI classifiers include Python 3.13.
- The Dockerfile and `selexprep.def` install a compiler while building, so they
  should build on arm64, where cutadapt has no wheel (not tested here).

## [0.4.8] - 2026-11-21

On correct inputs the outputs are the same as in 0.4.7
(`benchmarks/release_checks/v0.4.7_vs_0.4.8.txt`). This release is about running
selexprep on your own FASTQ files: it fixes two failures and adds warnings where
a result could be wrong without a message.

### Fixed

- **Primer overrides work on uncompressed FASTQ.** `extract` with
  `--override-primer-5p/3p` stopped with `BadGzipFile` on a `.fastq` file that
  `detect` and plain `extract` accepted. Every reader of the extract path now
  takes gzip-compressed and uncompressed files, decided by the file's content.
- **A truncated or corrupt gzip is named.** `detect` printed only `Aborted.`;
  it now exits with the file name and the `gzip -t` check to run. `extract`
  reports a cutadapt failure in one line with the file name, without a traceback.
- **`detect` and `extract` refuse R1/R2 files that do not pair one to one.**
  `--paired-r2` takes one file per flag; written as `--paired-r2 A B`, `B` was
  read as another R1 file, which lowered the confidence of `detect` and made
  `extract` keep no reads from it. The mismatch now stops both commands with a
  message that shows the right syntax.
- **Documentation matches the code.** The paired-end example in the README
  repeats `--paired-r2` and lists the R2 files in the round map; the README
  describes inference as in the paper (boundary from positional conservation in
  the earliest round, checked across rounds); `inspect` and `fetch` help and
  docs say what the commands do; `catalog show` uses an accession that exists;
  the README says when `extract_diff.tsv` is written and that the hash of
  `trim_reports.json` depends on the output path. `fetch` labels its skipped
  runs as skipped.

### Added

- **`detect` warns when a called primer contains a sequencing adapter.** When
  the reads are longer than the construct they run into the adapter, and the
  call can be the adapter after a base or two of constant, or the constant with
  adapter appended. The report is unchanged; the warning says to check the call
  against the library design.
- **`detect` says what a one-sided mode leaves in the output.** With
  `FIVE_PRIME_ONLY` or `THREE_PRIME_ONLY` it notes that the
  `partial_*_extracted.fasta.gz` sequences keep the other side of the read.
- **`extract --extraction-mode`.** Sets the mode to extract in, in place of the
  report's (`BOTH_PRIMERS_SINGLE_READ`, `FIVE_PRIME_ONLY`, `THREE_PRIME_ONLY`,
  `PAIRED_END_SPLIT_PRIMERS`), as the `extraction_mode` argument of selexprepR
  does. Until now the only way was to edit `library_report.json` by hand. It is
  an override like the primers: outputs go to `overridden/` unless `--rebuild`.
- **`extract` warns when both primers are set but only one is trimmed.** A
  primer override replaces a primer and keeps the report's `extraction_mode`;
  with a one-sided mode the second primer was ignored for trimming without a
  message. The warning names the option to add.
- **`extract` warns when a supplied primer is not in the reads.** A supplied
  primer found in under 5% of the earliest round's reads is reported, and when
  its reverse complement is there (a reverse primer typed as ordered) the
  warning says so.
- README section "Using your own reads: what to check": reads longer than the
  construct, how to write the primers, reads in both orientations, replicates,
  reading `counts.parquet` across rounds, and what each QC flag means.
  `--override-primer-5p/3p` have help text.
- `CITATION.cff` and a Citation section in the README with the Zenodo DOIs.
- CI executes the two example notebooks.

### Changed

- `docs/library-report.md` no longer says an adapter is never called as a
  primer: a candidate that starts with a known adapter is dropped, one that
  contains it further in is called and now warned about.
- The package author's e-mail address in `pyproject.toml`.

## [0.4.7] - 2026-11-04

Ported from selexprepR (commits 820e5d9 and c640797), with the same behaviour.

### Fixed

- **Primer overrides report the evidence of the supplied primers.** `extract`
  with `--override-primer-5p/3p` kept the match rates and random-region lengths
  that detection had reported for the primers it inferred (for example 150 nt
  at confidence 1 when the real insert is 39 nt). The match rate of each
  supplied primer is now measured on the earliest round, in the orientation
  used for extraction, with the detection definition (the read contains the
  primer with at most one substitution, fully inside it; reads shorter than the
  primer are left out); in paired split mode the 3' primer is measured on R2 as
  its reverse complement. Only overridden sides are measured. In single-read
  modes the random-region mode, distribution and confidence are measured on the
  earliest round's extracted reads.
- **One IUPAC reverse complement.** `count`'s `reverse_complement`, the read
  reorientation and the canonical k-mers of the QC consistency check now
  complement IUPAC ambiguity codes (R/Y, K/M, B/V, D/H; S, W and N unchanged),
  keep case, map U to A and keep any other symbol (the read
  reorientation used to turn unknown symbols into N). The primer complement
  accepts IUPAC codes instead of refusing them (a supplied primer may be
  degenerate) and still rejects symbols that are not nucleotides. Counting
  changes only for reads that carry IUPAC codes other than N.
- **A side without a candidate flank is named as such.** When both match rates
  fall below 0.40, the failure reason no longer prints 0.00 for a side that had
  no candidate: "No candidate 5' or 3' flank found in the earliest round" when
  neither has one, otherwise for example "5'=0.30, 3'=no candidate".
- **The low-yield warning names reads in the opposite orientation** among the
  possible causes.

### Documentation

- The README lists the semi-synthetic benchmark; README and docs no longer
  refer to the features of early versions (v0.1, v0.2).
- The `LibraryReport` notebook reads reports produced by 0.4.7 on four deposits
  (`examples/regenerate_reports.sh`); its PRJEB62495 example had been produced
  before the shared-constant rule and no longer matched the scorecard.

## [0.4.6] - 2026-10-02

### Fixed

- **`fetch` retries when ENA's filereport service answers with an error.** The
  service sometimes answers HTTP 200 with "ERROR occurred. Not all results may
  have been written" in place of the records, intermittently for the same
  query. `fetch` read that answer as a run without FASTQ (TSV) or failed on the
  malformed JSON, and gave up after one try; in the 0.4.5 corpus audit this
  failed PRJNA1244796 three times on one run whose files are intact. Both
  queries now go through `get_ena_filereport`, which retries up to four times
  with growing waits and then raises `EnaServiceError`, whose message names the
  archive's service, not the data.

- **Catalogue: PRJEB114397 `target_class` is `small molecule`.** The layer held
  the source's descriptive phrase ("toxic, bioaccumulative chemical") instead of
  a class. Both extractions agree in substance (Claude quoted the phrase, Codex
  read "chemical"); PFOA is a small molecule, the class the layer uses for
  chemical targets. The cell stays concordant and carries a note; no count in
  the layer changes.
- **Catalogue provenance: both raw arms for the two deposits added in 0.2.1.**
  PRJEB114397 and PRJNA1481083 were extracted by both arms on 2026-07-03, but the
  raw outputs were not in the repository and their 12 concordant cells lacked
  `codex_concurs`. The outputs are now in `benchmarks/dual_extraction/`
  (`*_extractions_new4.json`, unchanged), and the 12 cells carry the value the
  second arm read; every concordant cell now has it.

## [0.4.5] - 2026-09-30

### Added

- **Benchmark: round-assignment coverage of the release**
  (`benchmarks/round_validation/coverage.{py,sh}`). For every run of the 127
  INSDC deposits in the catalogue it records the round `fetch` assigns, with its
  confidence, source field and notes, and reports how many runs receive a round
  and how many are left unassigned, and the agreement with the curated round
  maps on the runs both cover. Descriptive and in-sample, as fixed in
  `benchmarks/round_validation/PROTOCOL.md` (Amendment 1): an assignment is never
  counted as correct.
- **Benchmark: the deposit excluded after inference is scored as a sensitivity
  analysis.** PRJNA1244358 was excluded from the recovery arm after `detect`
  had refused it (v0.4.0), which `benchmarks/README.md` now discloses. It is back
  in `ground_truth.tsv` with `read_state` `excluded_after_inference`: out of
  every arm and every distribution, and scored only in a new
  `excluded_after_inference` block of `metrics.json`, which recomputes the
  recovery arm with it counted in, whatever its result with this version.
  `table_1.md` shows it in a separate sensitivity section, never as a control.

- **`detect` and `run` say what `status` means.** Whenever a status is shown
  next to inferred primers, a note says that it rates how well the reads
  support them, not a verified boundary, and points to the new "Known limits"
  section of the LibraryReport reference. The semi-synthetic benchmark found
  the case: one sequence making up 80% of every round, the earliest included,
  is taken for constant with status HIGH, and the call reaches 1 nt to almost
  the whole random region into it (19 of 30 test runs). The inference is
  unchanged; the README no longer promises "no silent miscalls".
- **Semi-synthetic benchmark** (`benchmarks/synthetic/`): a pre-registered
  design, a donor screen, a generator that builds libraries around real
  random regions with the truth in every read name, an evaluator independent
  of `selexprep`, and development and test results.

- **`fetch` now says when one round label covers runs of different
  BioSamples.** Deposits with parallel selections often number each one's
  rounds from 1 (`SELEX S1 Round 04`, `SELEX S2 Round 04`), so both runs get
  round 4 and `count` merges them into one pool. That is right for replicates
  of one selection and wrong for separate selections, and the metadata cannot
  tell which. The assignment is unchanged; `fetch` logs a warning naming the
  rounds and runs, and `fetch_metadata.json` records them under
  `rounds_with_several_samples`. Lanes of one BioSample are not flagged.
- **Benchmark: all-read verification of every deposit's read state**
  (`benchmarks/verify_read_state.{py,sh}`, results in
  `benchmarks/read_state_full.tsv`). It streams every read of every fetched
  FASTQ and reports, per file, the length distribution, where the published
  constants sit, adapter probes and a positional conservation profile.
  `read_state_evidence.tsv` is now built from it instead of spot-checks of the
  leading reads.
- **Benchmark: per-run extraction yield for the recovery arm.** `detect`
  infers the constants from the earliest round; the Tier-1 workflow now also
  runs `extract` on every round and writes `results/extraction_yield.tsv`
  (reads in / kept per input FASTQ, modal extracted length per round), so a
  run the called constants do not fit is visible instead of hidden behind a
  correct random-region length.

### Fixed

- **`fetch` reads the round from the sample's attributes, and no longer reads
  ArrayExpress sample numbers as rounds.** The round parser has always ranked
  structured sample attributes first, but `fetch` never passed any: the ENA
  filereport carries none. It now reads them from ENA's sample records, where
  ArrayExpress writes the SDRF's `selex cycle` and GEO its `round`. An
  attribute key names a round when it has one round word (round, cycle,
  iteration, r) and its other words come from a fixed vocabulary (selex,
  selection, enrichment, of, number, pcr); this covers the spellings found in
  the catalogue (`selex cycle`, `Characteristics[selex cycle]`,
  `Selection cycle` with values such as `Cycle3`, `selex round`,
  `round of selex enrichment`, `round_selection`) and keeps out keys such as
  `cell cycle` or `cycle threshold`. `pcr cycle` is read at MEDIUM confidence:
  PRJEB38961 uses it for the selection cycle, but it can also mean
  amplification cycles. The pattern that read `RV01`…`RV39` as rounds 1–39 is
  removed: in PRJEB51212, PRJEB51473 and PRJEB38961 those are sample numbers,
  and the attributes give cycles 0, 1, 3 and 6. An attribute outranks a title
  that reads as another round, and the conflict is named in the parser notes.
  Every round attribute is weighed before deciding, so the result does not
  depend on the order the archive lists them: unambiguous attributes that
  disagree leave the run unassigned, and `pcr cycle` never overrides a round
  that another attribute or a text field gives.
  The attributes are kept in `fetch_metadata.json`; if the sample records
  cannot be fetched, `fetch` warns and parses the text fields as before.
  Across the 25,435 runs of the 127 INSDC deposits in the catalogue: 117 runs
  in those three deposits move from rounds 1–39 to their documented cycles;
  4,105 runs that were unassigned get a round from their attributes, 4,080 of
  them in PRJEB76622 and PRJEB61115, whose titles were ambiguous (`CPXCR1`, a
  replicate suffix `_R1`); no run loses its round. Against the ten
  hand-curated round maps in `benchmarks/round_maps/`, no run receives a round
  that differs from the map, and PRJEB49150 goes from 0 to 9 of 9 runs
  assigned.
- **`detect` reports the library constant every round shares, not the earliest
  round's whole flank.** The flank is called on the earliest round from the read
  edge inward, so it took in whatever that round's reads carried outside the
  library constant. Where that sequence changes between runs, the call did not
  fit the other runs: on PRJNA809588, whose runs each carry their own inline
  tags, `extract` kept under 1% of the reads of seven of its ten runs, while
  `detect` and `extract` both reported success. `detect` now aligns every round
  on the flank's inner core (the 12 nt next to the random region) and keeps an
  outer position only if every round agrees on its base with at least 55%
  support, the floor the boundary search already uses for "constant". The inner
  boundary cannot move, so the random-region length is unchanged; position
  consistency, persistence and variants are measured where each round actually
  carries the constant. The same rule drops a heterogeneous base ahead of the
  construct when there is only one round (PRJNA1395820). Found by the
  benchmark's per-run extraction yield; it changes the Tier-1 calls for
  PRJNA809588, PRJEB62495 and PRJNA1395820. A read in which the core occurs
  more than once — a copy in the outer sequence, or a copy inside the random
  region of a later round — is anchored where the round's single-copy reads
  agree, or left out when they do not; a trimmed constant that would occur
  twice in the flank is not used. Found in code review, before any benchmark
  used it: anchoring on the outermost copy placed the constant on an outer
  repeat, and anchoring on the innermost copy let a copy of the core inside the
  random region shorten the constant to the bare core, after which `extract`
  cut inside the random region.
- **`extract` warns when an input's yield collapses.** An input FASTQ keeping
  less than half of its reads, or less than half the yield of the best input,
  is named in a warning with its counts, instead of passing silently.

### Changed

- **PRJEB70964 moved from the adapter-control arm to the specificity arm**
  (arms are now 7 recovery / 8 specificity / 6 adapter-control). It had been
  filed as an adapter-collision control on a spot-check recording 81-nt reads
  with both constants; the all-read check shows every read is the N35 region
  alone. Its outcome (no call) is unchanged. The adapter-control description in
  the benchmark README, `metrics.py` and the library-report example notebook is
  corrected to what those deposits actually carry.

## [0.4.1] - 2026-09-04

### Fixed

- **The curated metadata now reads in English.** The 47 adjudication notes -- the
  record of how each disagreement between the two independent extractions was
  settled -- were written in Italian, as was one `adjudication_rule` value and,
  more consequentially, one `n_random` value exposed by both the JSON and the
  flat CSV. They ship inside the wheel and the Zenodo archive, so a reader could
  not check an entry against its source, which is the whole point of shipping
  the provenance. Translated literally: accessions, field names, quoted evidence
  and method names are carried over verbatim, and the data itself is unchanged --
  240 records, 1920 cells, 1206 concordant / 236 single-source / 47 adjudicated /
  2 verified / 429 not stated, with both extraction arms retained on every
  adjudicated cell. `METADATA_VERSION` is bumped to
  `v0.3.2-dual-extraction-adjudicated-en-2026-09-04`.

## [0.4.0] - 2026-08-10

### Fixed

- **`detect` no longer reports a library where there is none.** When one
  sequence dominates a pool — a monoclonal small-RNA library, an adapter-dimer
  pool, an already-collapsed deposit — every position is conserved, so the
  positional-consensus walk finds no constant/random boundary, consumes the
  whole read from both ends, and infers a random region of zero nucleotides.
  `detect` used to emit that as a healthy two-sided library
  (`full_insert_recovered=True`, `required_action="NONE"`), which carried `run`
  through to `count` and wrote a table of zero-length sequences without raising
  anything. It now returns `UNABLE_TO_INFER` / `MANUAL_PRIMERS_REQUIRED` with a
  `failure_reason` that explains the cause and points at
  `--override-primer-5p/-3p`. Paired split-primer deposits are unaffected: they
  report `n_length_mode=None`, not `0`, and keep asking for read merging.
  Found by the benchmark's adapter-control arm on PRJDB7022.

  The refusal deliberately claims only that no variable region is present, not
  that the input is not SELEX: a late-round pool that has converged onto a
  single winner has a randomised region as conserved as its primers and
  produces the same signal, and `detect` cannot separate the two from reads
  alone. `MANUAL_PRIMERS_REQUIRED` is the right instruction in both cases —
  the user who knows the construct supplies the primers and extraction
  proceeds.
- **Outer-edge core rescue in flank detection.** Constant technical sequence
  sitting between the read edge and the library constant (a truncated
  sequencing adapter, an index remnant) was absorbed into the called flank,
  collapsing the whole-primer match rate below the primer-found threshold and
  downgrading a two-sided library to one-sided extraction. `detect` now retries
  with the well-supported core of the flank when — and only when — the
  full-length match rate has already failed. The trim span is unchanged, so the
  random-region boundary cannot move. On PRJEB62495 this turns
  `FIVE_PRIME_ONLY` (65 nt output) into `BOTH_PRIMERS_SINGLE_READ` (40 nt, the
  published length).

### Changed

- **Tier-1 benchmark rebalanced to three arms of seven** (21 source-verified
  deposits, up from 11): four pre-trimmed deposits added to the specificity arm
  and six non-SELEX small-RNA deposits to the adapter-control arm, both selected
  from archive metadata before any inference was run. PRJDB19098 (ground truth
  from patent WO2020204151) joins the recovery arm; PRJNA883192 leaves the
  scored set because its 3′ constant is resolvable only from the deposited
  reads, which makes it circular to score.
- **Curated metadata: the 47 cells where the two independent extractions
  disagreed are now adjudicated** (`v0.3.1-dual-extraction-adjudicated`), each
  carrying the resolved value, the rule applied, and the reasoning, with both
  arms preserved on record.

## [0.3.0] - 2026-07-03

### Changed

- **Development status is now Beta** (`Development Status :: 4 - Beta`). The core
  accession/local-FASTQ preprocessing pipeline is feature-complete and CI-tested,
  and the CLI commands and primary output schemas are treated as stable within
  the 0.x series.
- README status reads "beta" and points to the new stability policy; refreshed
  stale catalog/version wording.

### Added

- **`STABILITY.md`** — a stability policy declaring the stable public surface
  (the `inspect`/`fetch`/`detect`/`extract`/`count`/`qc`/`run`/`catalog` commands;
  the `library_report.json`, `selexprep_manifest.json`, `counts.parquet`, and
  `rounds.tsv` schemas; the enumerations; and the determinism guarantee) versus
  the experimental / not-yet-implemented features.
- **Schema-stability regression tests** (`tests/test_schema_stability.py`) that
  pin the `LibraryReport` and `SelexprepManifestV1` field sets, the enumerations,
  and the `counts.parquet` columns, so a breaking change to a public data
  contract fails CI and forces a deliberate schema-version bump.

## [0.2.1] - 2026-07-03

### Changed

- Refreshed the discovery catalog and curated metadata layer from **238 to 240
  deposits**. Two newly-deposited public ENA SELEX studies were curated in (each
  by the same two-independent-extraction method): `PRJEB114397` (an aptamer
  selection against perfluorooctanoic acid) and `PRJNA1481083` (automated SELEX
  against 96 protein targets). Two further new deposits were classified out of
  scope and recorded in the exclusion sidecar: `PRJEB88669` (genomic
  Helicase-SELEX) and `PRJNA860038` (a transcription-factor binding-motif
  SELEX-seq).
- Bumped `METADATA_VERSION` and `CATALOG_VERSION` to the `2026-07-03` snapshot.

### Fixed

- `catalog_version()` no longer returns a stale `v0.1.7-snapshot-2026-05-28`
  identifier — it had not been bumped through the catalog's 250 → 238 → 240
  changes.

## [0.2.0] - 2026-07-02

### Added

- **Curated metadata layer** (`selexprep.catalog.metadata`) — the annotated
  layer anticipated in v0.1. Each of the 238 bundled SELEX deposits now ships
  with curated experimental metadata: `study_type`, `target`, `target_class`,
  `chemistry`, `n_random`, `n_rounds`, `selection_format`, `counter_selection`.
  Built by **two independent LLM extractions** (Claude + Codex/GPT), reconciled,
  with per-value provenance (evidence quote + source + location). Where the two
  extractions genuinely disagreed, **both are kept** rather than silently
  picking one. This raises experimental-field coverage from ~4 to ~1479 filled,
  source-cited cells versus the discovery catalog alone.
- **New public API**: `load_metadata()` (flat `DataFrame`),
  `load_metadata_records()` (provenance-rich list of dicts), `metadata_version()`.
  Bundled as `curated_metadata.json` (canonical) + `curated_metadata.csv`
  (flat view). The extraction contract, both raw arms, and the reconciliation
  method live under `benchmarks/dual_extraction/` (not shipped on PyPI).

## [0.1.1] - 2026-06-16

### Fixed

- **cutadapt discovery**: `extract`, `count`, and the manifest's version
  capture now locate cutadapt next to the running Python interpreter when it is
  not on `$PATH`. This fixes "cutadapt not found on PATH" under `pipx install`
  (which exposes only selexprep's own entry point), absolute-path invocation,
  or a workflow runner with a sanitized PATH — cases where cutadapt is installed
  alongside selexprep but the environment isn't "activated".

## [0.1.0] - 2026-06-13

First public release: accession-first preprocessing for high-throughput SELEX
(HT-SELEX) sequencing deposits, with automatic primer / constant-region
inference. Give it an INSDC accession (ENA / SRA / DDBJ) and it fetches the
runs, infers the library's flanking constants from the reads, and extracts the
random regions — no manual primer entry required.

### Added

- **Command-line interface** (`selexprep <verb>`):
  - `inspect` — summarize an accession's runs and metadata.
  - `fetch` — download FASTQs for an accession (ENA-direct by default).
  - `detect` — infer the 5′/3′ constant regions (primers) from the reads.
  - `extract` — strip the inferred constants and emit the random-region reads.
  - `count` — collapse extracted reads to unique-sequence counts per round.
  - `qc` — quality-control flags and plots.
  - `run` — end-to-end fetch → detect → extract → count, with `--resume`.
  - `catalog` — browse the bundled discovery catalog of SELEX deposits.
- **Primer / constant-region inference** (`detect`): position-anchored
  consensus over the read pool, with a typed `LibraryReport` describing the
  inferred 5′/3′ constants, random-region length, match rates, read state
  (raw vs. pre-trimmed), and a confidence-graded status. Cross-round inference
  reconciles evidence across selection rounds.
- **Adapter awareness**: known Illumina sequencing adapters (e.g. TruSeq) are
  recorded where present and excluded from primer candidates, so adapter
  read-through is reported as diagnostic information rather than mistaken for a
  library constant.
- **`extract`**: paired-end handling, strand-orientation detection, and
  per-mode adapter handling. cutadapt is invoked as a subprocess (its CLI is
  the stable contract). Supports `--override-primer-{5p,3p}` to bypass
  inference, and a rebuild path for manually corrected primers.
- **Discovery catalog** (`catalog`): a bundled, refreshable index of public
  SELEX deposits built from INSDC `library_strategy="SELEX"` queries, with
  per-run and per-BioProject strategy filtering and manual exclusions for
  mislabelled deposits.
- **Quality control** (`qc`): diversity / rarefaction helpers and depth-aware
  flags (e.g. unexpected rarefied-diversity increase, modal-length spread,
  orientation skew, low read depth, adapter contamination).
- **Deterministic outputs**: all gzip writes are byte-identical across reruns
  (gzip header `mtime=0`) and JSON is written with sorted keys, so a
  `SelexprepManifestV1` run manifest carries reproducible `sha256` hashes.
- **Benchmark suite** (under `benchmarks/`, not shipped on PyPI): a Tier 1
  primer-recovery benchmark against paper-grounded ground truth and a Tier 2
  corpus-audit pipeline over the discovery catalog.

### Known limitations (v0.2 carry-forward)

- **Multiplexed (inline-barcoded) deposits** need a user-supplied sample sheet;
  automatic demultiplex detection is deferred.
- **Read merging** of overlapping mates is not implemented.
- **`qc.readiness`** (clustering / enrichment review) is a faithful library
  API but expects clustering artifacts that v0.1 does not produce; it is not
  wired into the `qc` verb.
- **`count.counter`** can still trim raw FASTQs inline; the clean split
  (`extract` strips, `count` only counts) is partial.
- **`--from-pretrimmed-fastq`** validates record completeness but not per-line
  FASTQ conformance — adequate for the power-user opt-in.
- **Network coverage**: the non-ENA fetch backends still lack offline mocked
  tests (carried into v0.2).

### Packaging

- MIT-licensed. A default `pip install selexprep` pulls only MIT-compatible
  dependencies (pydantic v2, Typer, pandas, numpy); cutadapt is invoked as a
  subprocess.
- `kingfisher` (GPL-3.0) is an optional, runtime-detected subprocess backend —
  not a declared dependency — so the default install stays MIT-only.

[Unreleased]: https://github.com/marcorotanegroni/selexprep/compare/v0.4.5...HEAD
[0.4.5]: https://github.com/marcorotanegroni/selexprep/compare/v0.4.1...v0.4.5
[0.4.1]: https://github.com/marcorotanegroni/selexprep/compare/v0.4.0...v0.4.1
[0.4.0]: https://github.com/marcorotanegroni/selexprep/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/marcorotanegroni/selexprep/compare/v0.2.1...v0.3.0
[0.2.1]: https://github.com/marcorotanegroni/selexprep/compare/v0.2.0...v0.2.1
[0.2.0]: https://github.com/marcorotanegroni/selexprep/compare/v0.1.1...v0.2.0
[0.1.1]: https://github.com/marcorotanegroni/selexprep/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/marcorotanegroni/selexprep/releases/tag/v0.1.0
