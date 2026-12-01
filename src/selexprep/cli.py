"""Typer command-line interface for selexprep.

Subcommands: inspect, fetch, detect, extract, count, qc, run, and catalog.
"""

from __future__ import annotations

import logging
import re
import shlex
from pathlib import Path
from typing import NoReturn

import pandas as pd
import typer

from selexprep import __version__
from selexprep._io import InputReadError, open_fastx_text
from selexprep.catalog.cli import app as catalog_app
from selexprep.count.counter import count_fasta, count_fastq_pretrimmed
from selexprep.extract import run_extract
from selexprep.extract.runner import _EXTRACTABLE_MODES
from selexprep.library import (
    compute_library_report,
    read_library_report_json,
    write_library_report_json,
)
from selexprep.library.adapters import known_adapter_within
from selexprep.library.report import LibraryReport
from selexprep.qc.runner import run_qc

logger = logging.getLogger(__name__)

# Printed wherever a status is shown next to inferred primers (detect, run).
# HIGH and MEDIUM rate how well the reads support the inferred primers, not a
# verified boundary: sequence conserved inside the random region itself (one
# sequence dominating every round, a motif next to the constant) can be taken
# for constant with status HIGH (benchmarks/synthetic, test run).
STATUS_NOTE = (
    "note: the primers are inferred from the reads; status rates how well the reads "
    "support them, not a verified boundary. Check the called constants against your "
    "library design or the publication, above all when an early, diverse round is "
    "missing (https://github.com/marcorotanegroni/selexprep/blob/main/docs/"
    "library-report.md#known-limits)."
)

# Appended to every message about a missing or malformed round map.
ROUND_MAP_FORMAT = (
    "A round map is a tab-separated file with the header columns 'file' and "
    "'round_number' and one line per FASTQ, for example r0.fastq.gz<TAB>0 "
    "(in Excel: Save As > Tab delimited text)."
)

app = typer.Typer(
    name="selexprep",
    help="Accession-first preprocessing for public HT-SELEX with primer auto-inference.",
    no_args_is_help=True,
    add_completion=False,
)
app.add_typer(catalog_app, name="catalog")


def _version_callback(value: bool) -> None:
    if value:
        typer.echo(f"selexprep {__version__}")
        raise typer.Exit()


@app.callback()
def main(
    version: bool = typer.Option(
        None,
        "--version",
        "-V",
        callback=_version_callback,
        is_eager=True,
        help="Show version and exit.",
    ),
) -> None:
    """Accession-first preprocessing for public HT-SELEX with primer auto-inference."""


@app.command()
def inspect(
    accession: str = typer.Argument(..., help="ENA / SRA / DDBJ accession."),
    outdir: Path | None = typer.Option(
        None, "--outdir", help="If given, also write inspect.json to this directory."
    ),
    timeout_s: int = typer.Option(30, "--timeout-s", help="HTTP timeout (seconds)."),
) -> None:
    """Preview accession metadata (runs, library_strategy, file sizes) without downloading."""
    import requests

    from selexprep.fetch.inspect import (
        EnaServiceError,
        describe_ena_error,
        format_size,
        inspect_accession,
        write_inspect_json,
    )

    try:
        report = inspect_accession(accession, timeout_s=timeout_s)
    except EnaServiceError as e:
        # ENA's service failed on every retry: transient, like a network error.
        typer.secho(f"inspect: {e}", fg=typer.colors.RED, err=True)
        raise typer.Exit(code=1) from e
    except ValueError as e:
        typer.secho(f"inspect: {e}", fg=typer.colors.RED, err=True)
        raise typer.Exit(code=2) from e
    except requests.RequestException as e:
        message, bad_accession = describe_ena_error(e, accession)
        typer.secho(f"inspect: {message}", fg=typer.colors.RED, err=True)
        raise typer.Exit(code=2 if bad_accession else 1) from e

    typer.echo(f"Accession:        {report.accession}")
    typer.echo(f"BioProject:       {report.bioproject_id or '-'}")
    typer.echo(f"Study title:      {report.study_title or '-'}")
    typer.echo(
        f"library_strategy: {report.library_strategy or '-'}  (SRA verbatim; not classified)"
    )
    typer.echo(f"library_source:   {report.library_source or '-'}")
    typer.echo(f"Runs ({len(report.runs)}):")
    for run in report.runs:
        size_str = ", ".join(f"{n} B" for n in run.fastq_size_bytes) or "-"
        typer.echo(
            f"  {run.run_accession}  reads={run.read_count}  bases={run.base_count}  "
            f"files=[{size_str}]"
        )
    n_pe = sum(1 for run in report.runs if len(run.fastq_size_bytes) >= 2)
    n_se = sum(1 for run in report.runs if len(run.fastq_size_bytes) == 1)
    n_none = len(report.runs) - n_pe - n_se
    if n_pe and n_se:
        layout = f"{n_pe} paired-end, {n_se} single-end"
    elif n_pe or n_se:
        layout = "paired-end" if n_pe else "single-end"
    else:
        layout = "no FASTQ listed"
    if n_none and (n_pe or n_se):
        layout += f", {n_none} without FASTQ"
    n_files = sum(len(run.fastq_size_bytes) for run in report.runs)
    total = sum(sum(run.fastq_size_bytes) for run in report.runs)
    typer.echo(
        f"Total: {format_size(total)} in {n_files} FASTQ file{'' if n_files == 1 else 's'} "
        f"({len(report.runs)} run{'' if len(report.runs) == 1 else 's'}, {layout})"
    )

    if outdir is not None:
        outdir.mkdir(parents=True, exist_ok=True)
        out_path = outdir / "inspect.json"
        write_inspect_json(report, out_path)
        typer.echo(f"\nwrote {out_path}")


@app.command()
def fetch(
    accession: str = typer.Argument(..., help="ENA / SRA / DDBJ accession."),
    outdir: Path = typer.Option(..., "--outdir", help="Output directory."),
    backend: str = typer.Option(
        "ena",
        "--backend",
        help=(
            "Download backend: ena (default), auto, kingfisher or sra. ena downloads "
            "from ENA only; a run ENA cannot serve fails. auto tries ENA, then "
            "kingfisher and then the SRA Toolkit (prefetch + fasterq-dump) when they "
            "are installed. kingfisher (GPL-3.0) and sra use only that tool."
        ),
    ),
    allow_manual_review: bool = typer.Option(
        False,
        "--allow-manual-review",
        help=(
            "Runs with no round number are downloaded to round_unknown/ and "
            "surfaced in manual_review.tsv; they NEVER enter rounds.tsv."
        ),
    ),
    dry_run: bool = typer.Option(
        False,
        "--dry-run",
        help="Print the round and size of each run; write rounds.tsv and "
        "fetch_metadata.json, download no FASTQ.",
    ),
    timeout_s: int = typer.Option(30, "--timeout-s", help="HTTP timeout (seconds)."),
) -> None:
    """Download FASTQ + metadata for an accession; round map auto-populated.

    Writes OUTDIR/rounds.tsv (the round of each FASTQ, for detect and
    extract), the FASTQs under OUTDIR/round_NN/, and fetch_metadata.json (the
    ENA metadata and how each round was read). Runs without a round number
    are skipped; the download is refused only when no run has one.
    --allow-manual-review downloads them into OUTDIR/round_unknown/.
    """
    import requests

    from selexprep.fetch import run_fetch as run_fetch_fn
    from selexprep.fetch.inspect import EnaServiceError, describe_ena_error, format_size

    allowed_backends = {"auto", "ena", "kingfisher", "sra"}
    if backend not in allowed_backends:
        typer.secho(
            f"fetch: invalid --backend {backend!r}; allowed: {sorted(allowed_backends)}",
            fg=typer.colors.RED,
            err=True,
        )
        raise typer.Exit(code=2)

    try:
        result = run_fetch_fn(
            accession,
            outdir,
            backend=backend,  # type: ignore[arg-type]
            allow_manual_review=allow_manual_review,
            dry_run=dry_run,
            timeout_s=timeout_s,
            progress=lambda line: typer.echo(line, err=True),
        )
    except EnaServiceError as e:
        typer.secho(f"fetch: {e}", fg=typer.colors.RED, err=True)
        raise typer.Exit(code=1) from e
    except ValueError as e:
        typer.secho(f"fetch: {e}", fg=typer.colors.RED, err=True)
        raise typer.Exit(code=2) from e
    except requests.RequestException as e:
        message, bad_accession = describe_ena_error(e, accession)
        typer.secho(f"fetch: {message}", fg=typer.colors.RED, err=True)
        raise typer.Exit(code=2 if bad_accession else 1) from e

    if result.refused_reason is not None:
        typer.secho(f"fetch: refused — {result.refused_reason}", fg=typer.colors.RED, err=True)
        raise typer.Exit(code=2)

    typer.echo(f"Accession:        {result.plan.accession}")
    typer.echo(f"BioProject:       {result.plan.bioproject_id or '-'}")
    typer.echo(f"Study title:      {result.plan.study_title or '-'}")
    if dry_run:
        # The plan, one run per line: assigned rounds first, in round order.
        present = set(result.present_srrs)
        n_get = 0
        bytes_get = 0
        typer.echo("Plan (dry run):")
        for run in sorted(
            result.plan.runs,
            key=lambda r: (
                r.round_record.is_unassigned,
                r.round_record.round_number if r.round_record.round_number is not None else -1,
                r.srr,
            ),
        ):
            rr = run.round_record
            size = format_size(sum(run.fastq_bytes))
            if rr.is_unassigned and not allow_manual_review:
                typer.echo(f"  {run.srr} -> unassigned, would skip ({size})")
                continue
            if rr.is_unassigned:
                where = "round_unknown/ (unassigned, for manual review)"
            else:
                where = f"round {rr.round_number} ({rr.confidence}, {rr.source_field})"
            if run.srr in present:
                typer.echo(f"  {run.srr} -> {where} {size}, already present")
                continue
            typer.echo(f"  {run.srr} -> {where} {size}")
            n_get += 1
            bytes_get += sum(run.fastq_bytes)
        typer.echo(
            f"would download: {n_get} run{'' if n_get == 1 else 's'}, {format_size(bytes_get)}"
        )
    typer.echo(f"Runs:             {len(result.plan.runs)}")
    typer.echo(f"  downloaded:     {len(result.downloaded_srrs)}")
    typer.echo(
        f"  skipped:        {len(result.skipped_srrs)}  (already present, unassigned or dry run)"
    )
    typer.echo(f"  failed:         {len(result.failed_srrs)}")
    typer.echo(f"  manual-review:  {len(result.manual_review_srrs)}")
    if result.rounds_tsv is not None:
        typer.echo(f"rounds.tsv -> {result.rounds_tsv}")
    if result.manual_review_tsv is not None:
        typer.echo(f"manual_review.tsv -> {result.manual_review_tsv}")
    typer.echo(f"fetch_metadata.json -> {result.fetch_metadata_json}")

    if result.failed_srrs:
        typer.secho(
            f"fetch: {len(result.failed_srrs)} run(s) failed: {', '.join(result.failed_srrs)}",
            fg=typer.colors.YELLOW,
            err=True,
        )
        raise typer.Exit(code=1)


def _check_paired_r2(cmd: str, fastq: list[Path], paired_r2: list[Path] | None) -> None:
    """Refuse when the R2 files do not pair one-to-one with the R1 files.

    ``--paired-r2`` takes one file per flag. Written as ``--paired-r2 A B``,
    ``B`` would be read as another R1, so a count mismatch is the usual sign.
    """
    if paired_r2 and len(paired_r2) != len(fastq):
        typer.secho(
            f"{cmd}: {len(fastq)} R1 file(s) but {len(paired_r2)} --paired-r2 file(s); "
            "give one R2 per R1 and repeat the flag for each file "
            "(--paired-r2 r0_R2.fastq.gz --paired-r2 r1_R2.fastq.gz).",
            fg=typer.colors.RED,
            err=True,
        )
        raise typer.Exit(code=2)


def _fail(message: str) -> NoReturn:
    """Print a one-line error and exit 2 (a usage or input problem)."""
    typer.secho(message, fg=typer.colors.RED, err=True)
    raise typer.Exit(code=2)


def _has_records(path: Path) -> bool:
    """True if a FASTA/FASTQ (gzipped or not) holds at least one record."""
    try:
        with open_fastx_text(path) as fh:
            return any(line.strip() for line in fh)
    except (OSError, InputReadError):
        return True  # unreadable: let the caller's normal advice stand


def _check_sample_sheet(sample_sheet: Path) -> None:
    """Refuse a sample sheet that ``extract`` could not demultiplex, in one line."""
    from selexprep.extract.demux import read_sample_sheet, validate_barcodes

    _require_inputs("extract", [sample_sheet])
    try:
        jobs = read_sample_sheet(sample_sheet)
    except KeyError as e:
        _fail(
            f"extract: sample sheet {sample_sheet} has no column {e}; it needs the "
            "tab-separated columns srr, r1_path, r2_path, round, barcode."
        )
    except ValueError as e:
        _fail(f"extract: sample sheet {sample_sheet}: {e}")
    if not jobs:
        _fail(f"extract: sample sheet {sample_sheet} has no rows with an srr.")
    _require_inputs(
        "extract", [p for job in jobs for p in (job.r1_path, job.r2_path) if p is not None]
    )
    for job in jobs:
        try:
            validate_barcodes(job.barcodes, 1)
        except ValueError as e:
            _fail(f"extract: sample sheet {sample_sheet}, srr {job.srr}: {e}")


def _require_inputs(cmd: str, paths: list[Path]) -> None:
    """Exit 2 with one line naming the first input path that does not exist."""
    for p in paths:
        if not p.exists():
            _fail(f"{cmd}: input not found: {p}")


def _load_round_map(path: Path, cmd: str) -> dict[str, int]:
    """Parse a 2-column TSV (``file<TAB>round_number``) → basename → round.

    Matching is by basename so relative/absolute path differences between the
    round map and the FASTQ arguments are tolerated. The TSV must have a
    header row with columns ``file`` and ``round_number``. Any problem exits 2
    with one line that says what the file should look like.
    """
    _require_inputs(cmd, [path])
    format_hint = (
        f"{cmd}: round map {path} must be tab-separated with header columns 'file' "
        "and 'round_number' (in Excel: Save As > Tab delimited text)"
    )
    try:
        df = pd.read_csv(path, sep="\t")
    except pd.errors.EmptyDataError:
        _fail(f"{format_hint}; the file is empty")
    if "file" not in df.columns or "round_number" not in df.columns:
        _fail(f"{format_hint}; found {list(df.columns)}")
    out: dict[str, int] = {}
    for _, row in df.iterrows():
        try:
            round_number = int(row["round_number"])
        except (TypeError, ValueError):
            _fail(
                f"{cmd}: round map {path}: round_number must be a whole number such as "
                f"0 or 6; found {row['round_number']!r} for {row['file']!r}"
            )
        out[Path(str(row["file"])).name] = round_number
    return out


def _read_fastq_sequences(path: Path) -> list[str]:
    """Read sequence lines (every 4th line, offset 1) from a FASTQ(.gz)."""
    seqs: list[str] = []
    with open_fastx_text(path) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                seqs.append(line.strip())
    return seqs


def _warn(message: str) -> None:
    typer.secho(message, fg=typer.colors.YELLOW, err=True)


def _warn_about_inferred_library(report: LibraryReport) -> None:
    """Say what a first-time user cannot see in the report's status alone.

    Two calls are valid for the reads but easy to misuse: a constant that
    contains a sequencing adapter (the reads run past the construct), and a
    one-sided extraction mode (the output keeps everything on the other side
    of the random region).
    """
    for side, primer in (("5'", report.primer_5p), ("3'", report.primer_3p)):
        adapter = known_adapter_within(primer)
        if adapter is not None:
            _warn(
                f"detect: warning: the inferred {side} primer ({primer}) contains the "
                f"{adapter} sequencing adapter. The reads run past the library construct "
                "into the adapter, so this call may be the adapter, or your constant with "
                "adapter appended. If the random-region length above is longer than your "
                "design, your 3' constant is probably inside it. Check it against your "
                "library design; if it is not your constant, give your own primers to "
                "`extract` with --override-primer-5p / "
                "--override-primer-3p (README: Using your own reads)."
            )
    one_sided = {
        "FIVE_PRIME_ONLY": (
            "5'",
            "partial_5p_extracted.fasta.gz",
            "after the random region in the read (the 3' constant, any adapter)",
        ),
        "THREE_PRIME_ONLY": (
            "3'",
            "partial_3p_extracted.fasta.gz",
            "before the random region in the read (the 5' constant)",
        ),
    }
    if report.extraction_mode in one_sided:
        side, name, kept = one_sided[report.extraction_mode]
        _warn(
            f"detect: note: only the {side} constant was found, so `extract` trims that "
            f"side only. {name} keeps whatever lies {kept}, so its sequences are longer "
            "than the random region. If you know both primers, see README: Using your "
            "own reads."
        )


def _warn_about_partial_input(name: str) -> None:
    """Say when `count` is given a partial extraction instead of extracted.fasta.gz.

    The file names are the ones `extract` writes for the one-sided and the
    split-primer modes; a renamed file is not recognised.
    """
    split = re.fullmatch(r"partial_(5p|3p)_extracted_(R1|R2)\.fasta(\.gz)?", name)
    if split is not None:
        _warn(
            f"count: warning: {name} is one mate of a split-primer pair "
            "(PAIRED_END_SPLIT_PRIMERS): its sequences are half-inserts, not "
            "full-insert counts. selexprep does not merge R1 and R2."
        )
        return
    one_sided = re.fullmatch(r"partial_(5p|3p)_extracted\.fasta(\.gz)?", name)
    if one_sided is not None:
        kept = (
            "the 3' constant and anything after it"
            if one_sided.group(1) == "5p"
            else "the 5' constant and anything before it"
        )
        _warn(
            f"count: note: {name} comes from a one-sided extraction: it keeps the "
            f"untrimmed side of the read ({kept}), so its sequences are longer than "
            "the random region."
        )


@app.command()
def detect(
    fastq: list[Path] = typer.Argument(..., help="Input FASTQ files."),
    round_map: Path | None = typer.Option(
        None,
        "--round-map",
        help="Tab-separated file with columns file and round_number (required).",
    ),
    paired_r2: list[Path] | None = typer.Option(
        None,
        "--paired-r2",
        help="R2 FASTQ file, one per R1 (repeat the flag); enables paired split-primer detection.",
    ),
    outdir: Path = typer.Option(..., "--outdir", help="Output directory."),
    sampling_seed: int = typer.Option(
        42, "--sampling-seed", help="Seed for primer-inference subsampling RNG."
    ),
    max_reads_per_round: int | None = typer.Option(
        None,
        "--max-reads-per-round",
        help="Subsample each round to at most N reads (default: use all).",
    ),
) -> None:
    """Auto-infer primers + library structure from FASTQ; emit LibraryReport JSON."""
    if round_map is None:
        _fail(
            "detect: --round-map is required for local FASTQs (the boundary is "
            "inferred on the earliest round and checked on the others). " + ROUND_MAP_FORMAT
        )

    _check_paired_r2("detect", fastq, paired_r2)
    _require_inputs("detect", list(fastq) + list(paired_r2 or []))
    all_input_paths: list[Path] = list(fastq) + list(paired_r2 or [])
    all_basenames = [p.name for p in all_input_paths]
    if len(set(all_basenames)) != len(all_basenames):
        from collections import Counter as _Counter

        dups = sorted(name for name, count in _Counter(all_basenames).items() if count > 1)
        typer.secho(
            "detect: duplicate FASTQ basenames in inputs: "
            f"{dups}. Round-map matching is by basename.",
            fg=typer.colors.RED,
            err=True,
        )
        raise typer.Exit(code=2)

    round_by_basename = _load_round_map(round_map, "detect")
    sequences_by_round: dict[int, list[str]] = {}
    paired_mate_streams: dict[int, list[str]] | None = None
    read_source = "R1"
    try:
        for fq in fastq:
            r = round_by_basename.get(fq.name)
            if r is None:
                typer.secho(
                    f"detect: FASTQ {fq.name!r} not in round map {round_map}",
                    fg=typer.colors.RED,
                    err=True,
                )
                raise typer.Exit(code=2)
            sequences_by_round.setdefault(r, []).extend(_read_fastq_sequences(fq))

        if paired_r2:
            paired_mate_streams = {}
            read_source = "R1_AND_R2"
            for fq in paired_r2:
                r = round_by_basename.get(fq.name)
                if r is None:
                    typer.secho(
                        f"detect: R2 FASTQ {fq.name!r} not in round map {round_map}",
                        fg=typer.colors.RED,
                        err=True,
                    )
                    raise typer.Exit(code=2)
                paired_mate_streams.setdefault(r, []).extend(_read_fastq_sequences(fq))
    except InputReadError as e:
        typer.secho(f"detect: {e}", fg=typer.colors.RED, err=True)
        raise typer.Exit(code=2) from e

    report = compute_library_report(
        sequences_by_round,
        read_source=read_source,  # type: ignore[arg-type]
        paired_mate_streams=paired_mate_streams,
        sampling_seed=sampling_seed,
        max_reads_per_round=max_reads_per_round,
    )

    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / "library_report.json"
    sha = write_library_report_json(report, out_path)

    typer.echo(f"library_report.json -> {out_path}")
    typer.echo(f"  sha256:          {sha[:12]}...")
    typer.echo(f"  extraction_mode: {report.extraction_mode}")
    typer.echo(f"  required_action: {report.required_action}")
    typer.echo(f"  status:          {report.status}")
    if report.failure_reason:
        typer.echo(f"  failure_reason:  {report.failure_reason}")
    if report.status != "UNABLE_TO_INFER":
        # What the user should check against the library design, so it does
        # not take opening the JSON to see it. n_length_mode is the read length
        # minus both constants, so it is the random region only when both
        # constants sit in the same read.
        if (
            report.extraction_mode == "BOTH_PRIMERS_SINGLE_READ"
            and report.n_length_mode is not None
        ):
            random_region = f"{report.n_length_mode} nt (most common length)"
        else:
            random_region = "- (measured only when both constants are in the same read)"
        typer.echo(f"  primer_5p:       {report.primer_5p or '-'}")
        typer.echo(f"  primer_3p:       {report.primer_3p or '-'}")
        typer.echo(f"  random region:   {random_region}")
        typer.echo(f"  orientation:     {report.orientation}")
    if report.status != "UNABLE_TO_INFER" and (report.primer_5p or report.primer_3p):
        typer.echo(STATUS_NOTE)
        _warn_about_inferred_library(report)


@app.command()
def extract(
    fastq: list[Path] = typer.Argument(..., help="Input FASTQ files (R1 or single-end)."),
    library_report: Path = typer.Option(
        ..., "--library-report", help="Path to LibraryReport JSON from `detect`."
    ),
    round_map: Path | None = typer.Option(
        None,
        "--round-map",
        help="Tab-separated file with columns file and round_number (required unless "
        "--sample-sheet).",
    ),
    sample_sheet: Path | None = typer.Option(
        None,
        "--sample-sheet",
        help="TSV with columns srr, r1_path, r2_path, round, barcode (5' R1 barcodes); "
        "replaces --round-map. See docs/cli.md.",
    ),
    paired_r2: list[Path] | None = typer.Option(
        None,
        "--paired-r2",
        help="R2 FASTQ file, one per R1 (repeat the flag); required for PAIRED_END_SPLIT_PRIMERS.",
    ),
    override_primer_5p: str | None = typer.Option(
        None,
        "--override-primer-5p",
        help="5' constant to trim in place of the inferred one, written as it reads "
        "right before the random region in the read.",
    ),
    override_primer_3p: str | None = typer.Option(
        None,
        "--override-primer-3p",
        help="3' constant to trim in place of the inferred one, written as it reads "
        "right after the random region in the read (a reverse primer as ordered is its "
        "reverse complement).",
    ),
    extraction_mode: str | None = typer.Option(
        None,
        "--extraction-mode",
        help="Extraction mode to use in place of the report's: "
        + ", ".join(_EXTRACTABLE_MODES)
        + ". With both primers given and a one-sided report, "
        "BOTH_PRIMERS_SINGLE_READ trims both.",
    ),
    rebuild: bool = typer.Option(
        False,
        "--rebuild",
        help="Overwrite existing outputs. counts.parquet files are not touched: re-run "
        "count and qc afterwards.",
    ),
    outdir: Path = typer.Option(..., "--outdir", help="Output directory."),
) -> None:
    """Trim primers and extract the random region per round.

    --override-primer-5p / --override-primer-3p replace the inferred primers,
    --extraction-mode the inferred mode; with any of them the outputs go to
    OUTDIR/overridden/. Add --rebuild to write into OUTDIR itself instead;
    over an earlier extraction it replaces it and writes extract_diff.tsv,
    which compares per-round read counts before and after.
    """
    if extraction_mode is not None and extraction_mode not in _EXTRACTABLE_MODES:
        typer.secho(
            f"extract: --extraction-mode {extraction_mode!r} is not one of "
            f"{', '.join(_EXTRACTABLE_MODES)}.",
            fg=typer.colors.RED,
            err=True,
        )
        raise typer.Exit(code=2)
    # Basename collision check: the round-map lookup is
    # basename-keyed, so two input FASTQs with the same name in different
    # directories would silently overwrite each other in the lookup dict.
    # Refuse early with a clear error rather than producing a wrong result.
    _check_paired_r2("extract", fastq, paired_r2)
    all_input_paths: list[Path] = list(fastq) + list(paired_r2 or [])
    all_basenames = [p.name for p in all_input_paths]
    if len(set(all_basenames)) != len(all_basenames):
        from collections import Counter as _Counter

        dups = sorted(name for name, count in _Counter(all_basenames).items() if count > 1)
        typer.secho(
            "extract: duplicate FASTQ basenames in --fastq + --paired-r2: "
            f"{dups}. Round-map matching is by basename — rename or "
            "stage inputs in non-colliding paths.",
            fg=typer.colors.RED,
            err=True,
        )
        raise typer.Exit(code=2)

    if sample_sheet is None and round_map is None:
        _fail(
            "extract: either --round-map or --sample-sheet is required "
            "(per-round routing of input FASTQs). " + ROUND_MAP_FORMAT
        )

    if not library_report.exists():
        _fail(
            f"extract: library report not found: {library_report}; run detect first "
            "(it writes library_report.json)."
        )
    if sample_sheet is not None:
        # The sample sheet names the FASTQs to demultiplex: check it, its files
        # and its barcodes before any output is written.
        _check_sample_sheet(sample_sheet)
    else:
        _require_inputs("extract", all_input_paths)

    lr = read_library_report_json(library_report)

    # Round-map assignment when not using sample-sheet demux.
    rm: dict[str, int] = {}
    if round_map is not None:
        rm = _load_round_map(round_map, "extract")
        # Sanity-check inputs are covered.
        for fq in fastq:
            if fq.name not in rm:
                typer.secho(
                    f"extract: FASTQ {fq.name!r} not in round map {round_map}",
                    fg=typer.colors.RED,
                    err=True,
                )
                raise typer.Exit(code=2)

    # Paired R2 grouping.
    paired_r2_inputs: dict[int, list[Path]] | None = None
    if paired_r2:
        if not round_map:
            typer.secho(
                "extract: --paired-r2 requires --round-map for round assignment.",
                fg=typer.colors.RED,
                err=True,
            )
            raise typer.Exit(code=2)
        paired_r2_inputs = {}
        for r2_fq in paired_r2:
            r = rm.get(r2_fq.name)
            if r is None:
                typer.secho(
                    f"extract: R2 FASTQ {r2_fq.name!r} not in round map.",
                    fg=typer.colors.RED,
                    err=True,
                )
                raise typer.Exit(code=2)
            paired_r2_inputs.setdefault(r, []).append(r2_fq)

    # Capture argv into the manifest's `parameters` field.
    parameters: dict[str, str] = {
        "fastq": ",".join(str(p) for p in fastq),
        "library_report": str(library_report),
        "round_map": str(round_map) if round_map else "",
        "sample_sheet": str(sample_sheet) if sample_sheet else "",
        "paired_r2": ",".join(str(p) for p in (paired_r2 or [])),
        "override_primer_5p": override_primer_5p or "",
        "override_primer_3p": override_primer_3p or "",
        "rebuild": str(rebuild),
        "outdir": str(outdir),
    }
    # Recorded only when given, so a manifest written without the option is the
    # same as before the option existed.
    if extraction_mode is not None:
        parameters["extraction_mode"] = extraction_mode

    try:
        result = run_extract(
            lr,
            fastq,
            outdir,
            round_map=rm,
            sample_sheet=sample_sheet,
            rebuild=rebuild,
            paired_r2_inputs=paired_r2_inputs,
            override_primer_5p=override_primer_5p,
            override_primer_3p=override_primer_3p,
            extraction_mode=extraction_mode,
            parameters=parameters,
        )
    except (InputReadError, RuntimeError) as e:
        # An unreadable input, or cutadapt stopping on one: one line naming the
        # file, not a traceback.
        typer.secho(f"extract: {e}", fg=typer.colors.RED, err=True)
        raise typer.Exit(code=2) from e
    except FileExistsError as e:
        # Outputs of an earlier extraction are in the way (the runner refuses
        # to overwrite them without --rebuild).
        if not outdir.is_dir():
            _fail(f"extract: {e}")
        in_the_way = (
            str(e)
            .removeprefix("Output already exists: ")
            .removesuffix(" Pass --rebuild to overwrite.")
        ).rstrip(".")
        has_override = (
            override_primer_5p is not None
            or override_primer_3p is not None
            or extraction_mode is not None
        )
        if has_override:
            _fail(
                f"extract: {outdir / 'overridden'}/ already holds an override extraction "
                f"({in_the_way}); remove it or choose another --outdir, or add --rebuild "
                f"to write into {outdir} itself (replacing any extraction there)."
            )
        _fail(
            f"extract: {outdir} already holds an extraction ({in_the_way}); add --rebuild "
            "to overwrite it, then re-run count and qc."
        )

    if result.skipped:
        typer.secho(f"extract: skipped - {result.skipped_reason}", fg=typer.colors.YELLOW, err=True)
        raise typer.Exit(code=2)

    # Overrides without --rebuild write to <outdir>/overridden/, next to the manifest.
    written_to = result.manifest_path.parent if result.manifest_path is not None else outdir
    typer.echo(f"extract: wrote {len(result.outputs)} files under {written_to}")
    for p in result.outputs:
        typer.echo(f"  {p}")

    # extract never writes counts.parquet, so any in a round folder it has just
    # written was made from the previous extraction.
    round_dirs = sorted(
        {p.parent for p in result.outputs if re.fullmatch(r"round_\d+", p.parent.name)}
    )
    for round_dir in round_dirs:
        stale = round_dir / "counts.parquet"
        if stale.exists():
            _warn(f"extract: note: {stale} is from the previous extraction; re-run count and qc.")


def _parse_round_label(label: str) -> int:
    """Parse ``--round R0`` / ``--round 0`` / ``--round 00`` -> integer 0.

    Accepts an optional leading ``R``/``r``/``round_`` prefix. Raises
    ``typer.BadParameter`` on anything else.
    """
    s = label.strip()
    for prefix in ("round_", "Round_", "R", "r"):
        if s.startswith(prefix):
            s = s[len(prefix) :]
            break
    try:
        r = int(s)
    except ValueError as e:
        raise typer.BadParameter(
            f"--round expects a non-negative integer (optionally R-prefixed); got {label!r}"
        ) from e
    if r < 0:
        raise typer.BadParameter(f"--round must be >= 0; got {label!r} (parsed as {r})")
    return r


@app.command()
def count(
    extracted: Path = typer.Argument(..., help="Extracted FASTA(.gz) file (output of `extract`)."),
    round_label: str = typer.Option(
        ..., "--round", help="Round number, e.g. 0 (R0 is also accepted)."
    ),
    outdir: Path = typer.Option(..., "--outdir", help="Output directory (round_NN/ subdir)."),
    from_pretrimmed_fastq: bool = typer.Option(
        False,
        "--from-pretrimmed-fastq",
        help=(
            "Count a FASTQ whose primers were already removed by another tool "
            "(AptaPLEX, EasyDIVER+, cutadapt). selexprep cannot check the trimming "
            "and prints a warning. Without this flag, FASTQ input is rejected, so "
            "every counts.parquet comes from an `extract` output."
        ),
    ),
) -> None:
    """Count unique sequences from an extracted FASTA -> counts.parquet."""
    # hard-reject FASTQ by default (selexprep count
    # accepts only EXTRACTED FASTA from `selexprep extract`, primer-stripped
    # and random-region-only). FASTQ inputs would silently get parsed as if
    # every other line is a sequence header. Power users with externally
    # pre-trimmed FASTQ can opt in via --from-pretrimmed-fastq, which routes
    # to count_fastq_pretrimmed and surfaces a loud "cannot verify trimming"
    # warning. FASTQ counting otherwise stays a library API
    # (selexprep.count.counter.count_round, used in the thesis pipeline).
    _require_inputs("count", [extracted])
    name_lower = extracted.name.lower()
    is_fastq = name_lower.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz"))

    if is_fastq and not from_pretrimmed_fastq:
        typer.secho(
            "count: expected extracted FASTA(.gz) from `selexprep extract`, "
            "got FASTQ.\n"
            "  - If you want selexprep's primer-aware extraction, run "
            "`selexprep extract` first, then count the emitted "
            "extracted.fasta.gz / partial_5p/3p_extracted.fasta.gz file.\n"
            "  - If your FASTQ is ALREADY primer-stripped by another tool "
            "(AptaPLEX, EasyDIVER+, external cutadapt), pass "
            "--from-pretrimmed-fastq to opt in. selexprep will not verify "
            "the trimming state.",
            fg=typer.colors.RED,
            err=True,
        )
        raise typer.Exit(code=2)

    if from_pretrimmed_fastq and not is_fastq:
        typer.secho(
            f"count: --from-pretrimmed-fastq passed but input is not FASTQ. got: {extracted.name}",
            fg=typer.colors.RED,
            err=True,
        )
        raise typer.Exit(code=2)

    r = _parse_round_label(round_label)
    round_dir = outdir / f"round_{r:02d}"
    out_parquet = round_dir / "counts.parquet"

    # `extract` writes round_NN/<file>; a different NN from --round is most
    # likely a typo that would overwrite another round's counts.
    folder = re.fullmatch(r"round_(\d+)", extracted.parent.name)
    if folder is not None and int(folder.group(1)) != r:
        _warn(
            f"count: warning: input is in {extracted.parent.name}/ but --round "
            f"{round_label} writes {round_dir.name}/counts.parquet; check --round."
        )
    _warn_about_partial_input(extracted.name)

    round_dir.mkdir(parents=True, exist_ok=True)
    if from_pretrimmed_fastq:
        typer.secho(
            "count: warning: --from-pretrimmed-fastq accepts the input as-is. "
            "selexprep cannot verify that primers/adapters have been "
            "stripped; if they remain in the input, unique-sequence "
            "counts will be inflated. For primer-aware extraction, run "
            "`selexprep extract` first and count the emitted FASTA.",
            fg=typer.colors.YELLOW,
            err=True,
        )
        stats = count_fastq_pretrimmed(extracted, out_parquet)
    else:
        stats = count_fasta(extracted, out_parquet)

    if stats["n_unique"] == 0:
        # count_fasta writes no parquet for an empty input.
        check = "the input" if from_pretrimmed_fastq else "the extract warnings"
        _warn(
            f"count: warning: {extracted} has no sequences, so no counts.parquet was "
            f"written; check {check}."
        )
        if out_parquet.exists():
            _warn(f"count: warning: {out_parquet} is from an earlier count and was not replaced.")
        return

    typer.echo(f"counts.parquet -> {out_parquet}")
    typer.echo(f"  unique sequences: {stats['n_unique']:,}")
    typer.echo(f"  total reads:      {stats['n_reads']:,}")
    typer.echo(
        f"  top sequence:     {stats['top_seq_reads']:,} reads ({stats['top_seq_rpm']:.0f} RPM)"
    )
    typer.echo(f"  Shannon entropy:  {stats['shannon_entropy_bits']:.2f} bits")


@app.command()
def qc(
    manifest: Path = typer.Argument(..., help="Path to selexprep_manifest.json."),
    counts_dir: Path | None = typer.Option(
        None,
        "--counts-dir",
        help="Directory containing round_*/counts.parquet (default: manifest's parent).",
    ),
    outdir: Path | None = typer.Option(
        None,
        "--outdir",
        help="Where to write flags.yaml + PNG plots (default: <manifest_parent>/qc/).",
    ),
) -> None:
    """Produce QC plots + depth-aware suspicion flags from a manifest."""
    _require_inputs("qc", [manifest])
    result = run_qc(manifest, counts_dir=counts_dir, outdir=outdir)
    typer.echo(
        f"qc: {result.n_flags_raised} flag(s) raised; {len(result.plot_paths)} plot(s) written"
    )
    if result.flags_yaml_path is not None:
        typer.echo(f"  flags.yaml: {result.flags_yaml_path}")
    for p in result.plot_paths:
        typer.echo(f"  plot: {p}")
    for f in result.flags:
        typer.echo(f"  [{f.severity.upper()}] {f.name}")

    # qc reads whatever round_*/counts.parquet it finds; a round extracted but
    # never counted is simply absent from the flags and plots, so say so.
    counts_root = counts_dir if counts_dir is not None else manifest.parent
    for r, extraction in result.rounds_without_counts:
        if not _has_records(extraction):
            _warn(
                f"qc: warning: round {r} has no counts because its extraction {extraction} "
                "holds no sequences; check the extract warnings and trim_reports.json."
            )
            continue
        command = shlex.join(
            ["selexprep", "count", str(extraction), "--round", str(r), "--outdir", str(counts_root)]
        )
        _warn(
            f"qc: warning: round {r} was extracted but has no counts.parquet, so the "
            f"counts-based flags and plots leave it out; run: {command}, then qc again."
        )


@app.command()
def run(
    accessions: Path = typer.Argument(..., help="TSV of accessions to batch-process."),
    outdir: Path = typer.Option(..., "--outdir", help="Output directory."),
    resume: bool = typer.Option(False, "--resume", help="Resume an interrupted batch."),
    stop_on_error: bool = typer.Option(
        False,
        "--stop-on-error",
        help="Halt the batch on first per-accession failure instead of logging+continuing.",
    ),
    backend: str = typer.Option(
        "ena",
        "--backend",
        help=(
            "Download backend: ena (default), auto, kingfisher or sra. ena downloads "
            "from ENA only; a run ENA cannot serve fails. auto tries ENA, then "
            "kingfisher and then the SRA Toolkit (prefetch + fasterq-dump) when they "
            "are installed. kingfisher (GPL-3.0) and sra use only that tool."
        ),
    ),
    allow_manual_review: bool = typer.Option(
        False,
        "--allow-manual-review",
        help=(
            "Runs with no round number are downloaded to round_unknown/ and "
            "surfaced in manual_review.tsv; they NEVER enter rounds.tsv."
        ),
    ),
    timeout_s: int = typer.Option(30, "--timeout-s", help="HTTP timeout (seconds)."),
) -> None:
    """Batch-process a list of accessions; emits per-dataset + corpus-level outputs."""
    from selexprep.run import run_batch

    _require_inputs("run", [accessions])
    allowed_backends = {"auto", "ena", "kingfisher", "sra"}
    if backend not in allowed_backends:
        typer.secho(
            f"run: invalid --backend {backend!r}; allowed: {sorted(allowed_backends)}",
            fg=typer.colors.RED,
            err=True,
        )
        raise typer.Exit(code=2)

    try:
        report = run_batch(
            accessions,
            outdir,
            resume=resume,
            stop_on_error=stop_on_error,
            backend=backend,  # type: ignore[arg-type]
            allow_manual_review=allow_manual_review,
            timeout_s=timeout_s,
            progress=lambda line: typer.echo(line, err=True),
        )
    except ValueError as e:
        typer.secho(f"run: {e}", fg=typer.colors.RED, err=True)
        raise typer.Exit(code=2) from e

    n_ok = sum(1 for r in report.rows if r.status == "OK")
    n_skipped = sum(1 for r in report.rows if r.status == "SKIPPED_READ_MERGING_RECOMMENDED")
    n_failed = sum(
        1 for r in report.rows if r.status not in ("OK", "SKIPPED_READ_MERGING_RECOMMENDED")
    )
    typer.echo(f"Accessions processed: {len(report.rows)}")
    typer.echo(f"  OK:                 {n_ok}")
    typer.echo(f"  skipped (merging):  {n_skipped}")
    typer.echo(f"  failed:             {n_failed}")
    if report.summary_tsv is not None:
        typer.echo(f"run_summary.tsv -> {report.summary_tsv}")
    if any(r.library_report_status not in (None, "UNABLE_TO_INFER") for r in report.rows):
        typer.echo(STATUS_NOTE)

    for row in report.rows:
        if row.status not in ("OK", "SKIPPED_READ_MERGING_RECOMMENDED"):
            typer.secho(
                f"  [{row.status}] {row.accession}: {row.notes}",
                fg=typer.colors.YELLOW,
                err=True,
            )

    # NOTE: ``selexprep run`` is a batch driver —
    # per-accession failures are first-class data captured in
    # ``run_summary.tsv``, which is the report. A non-zero exit here would
    # conflate "the runner did its job and recorded failures" (a normal
    # operational outcome for a noisy public corpus) with "the runner
    # itself crashed" (which is already handled separately by the outer
    # ``except ValueError`` → exit 2). The audit Snakefile + any
    # downstream automation (CI, monitoring, the Tier 2 ``rule run_corpus``
    # under ``set -e``) depends on a clean exit when the summary was
    # written. Users who want fail-fast can pass ``--stop-on-error``,
    # which also writes the summary before halting, then exits 1.
    #
    # An empty input TSV (zero accessions) DOES still need to fail loudly
    # — that's an operator error, not "the audited corpus is messy".
    if not report.rows:
        typer.secho(
            "run: accessions TSV produced zero rows after parsing — refusing "
            "to emit an empty summary.",
            fg=typer.colors.RED,
            err=True,
        )
        raise typer.Exit(code=2)
    if stop_on_error and n_failed:
        raise typer.Exit(code=1)


if __name__ == "__main__":
    app()
