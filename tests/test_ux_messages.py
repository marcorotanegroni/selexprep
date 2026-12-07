"""One-line messages for the mistakes first-time users make (usability review).

Each test pins a message an outside user sees on the terminal: where extract
wrote, stale counts after a re-extraction, a --round that disagrees with the
input folder, rounds qc has no counts for, empty or partial count inputs, a
missing input or round map, and what detect prints for checking. None of
these changes an output file or an exit code other than the ones noted.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
import typer
from typer.testing import CliRunner

from selexprep import cli
from selexprep._common import resolve_cutadapt
from selexprep.extract.runner import ExtractResult
from selexprep.library.report import LibraryReport
from selexprep.manifest import build_manifest_from_extract_result, write_manifest_json

runner = CliRunner()

P5 = "GGTAATACGACTCACTATAGGG"
P3 = "CCATGCATGCATGCATGCAT"


def _write_fastq_gz(path: Path, seqs: list[str]) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        for i, s in enumerate(seqs):
            fh.write(f"@read_{i}\n{s}\n+\n{'I' * len(s)}\n")


def _write_fasta_gz(path: Path, seqs: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        for i, s in enumerate(seqs):
            fh.write(f">r{i}\n{s}\n")


def _pool(n: int = 500, random_len: int = 30) -> list[str]:
    bases = "ACGT"
    return [
        P5 + "".join(bases[(i * 7 + j * 13) % 4] for j in range(random_len)) + P3 for i in range(n)
    ]


def _report(**overrides: object) -> LibraryReport:
    fields: dict[str, object] = {
        "primer_5p": P5,
        "primer_3p": P3,
        "variants_5p": [],
        "variants_3p": [],
        "known_adapter_hits": {},
        "extraction_mode": "BOTH_PRIMERS_SINGLE_READ",
        "full_insert_recovered": True,
        "read_source": "R1",
        "required_action": "NONE",
        "orientation": "FORWARD",
        "n_length_mode": 30,
        "n_length_distribution": {30: 100},
        "n_length_confidence": 1.0,
        "match_rate_5p": 0.95,
        "match_rate_3p": 0.95,
        "position_consistency_5p": 0.95,
        "position_consistency_3p": 0.95,
        "read_fraction_used_for_inference": 1.0,
        "sampling_seed": 42,
        "confidence": 0.85,
        "status": "HIGH",
        "failure_reason": None,
    }
    fields.update(overrides)
    return LibraryReport(**fields)  # type: ignore[arg-type]


def _write_report(path: Path) -> None:
    path.write_text(_report().model_dump_json(), encoding="utf-8")


def _extract_inputs(tmp_path: Path) -> tuple[Path, Path, Path]:
    fq = tmp_path / "r0.fastq.gz"
    _write_fastq_gz(fq, _pool())
    lr = tmp_path / "library_report.json"
    _write_report(lr)
    rounds = tmp_path / "rounds.tsv"
    rounds.write_text("file\tround_number\nr0.fastq.gz\t0\n", encoding="utf-8")
    return fq, lr, rounds


def _extract(fq: Path, lr: Path, rounds: Path, outdir: Path, *extra: str):
    args = ["extract", str(fq), "--library-report", str(lr), "--round-map", str(rounds)]
    return runner.invoke(cli.app, [*args, *extra, "--outdir", str(outdir)])


needs_cutadapt = pytest.mark.skipif(resolve_cutadapt() is None, reason="cutadapt not available")


# ---------------------------------------------------------------------------
# B2: extract names the directory it wrote to, and the counts it made stale
# ---------------------------------------------------------------------------


def test_extract_names_the_overridden_directory(tmp_path, monkeypatch):
    fq, lr, rounds = _extract_inputs(tmp_path)
    outdir = tmp_path / "out"
    written = outdir / "overridden"
    result_obj = ExtractResult(
        outputs=[written / "round_00" / "extracted.fasta.gz"],
        manifest_path=written / "selexprep_manifest.json",
    )
    monkeypatch.setattr(cli, "run_extract", lambda *a, **k: result_obj)
    result = _extract(fq, lr, rounds, outdir, "--override-primer-5p", P5)
    assert result.exit_code == 0, result.output
    assert f"extract: wrote 1 files under {written}\n" in result.stdout


@needs_cutadapt
def test_extract_rebuild_notes_each_round_with_old_counts(tmp_path):
    fq, lr, rounds = _extract_inputs(tmp_path)
    outdir = tmp_path / "out"
    assert _extract(fq, lr, rounds, outdir).exit_code == 0
    counts = outdir / "round_00" / "counts.parquet"
    counts.write_bytes(b"old")

    result = _extract(fq, lr, rounds, outdir, "--rebuild")
    assert result.exit_code == 0, result.output
    assert f"extract: wrote 3 files under {outdir}\n" in result.stdout
    assert (
        f"extract: note: {counts} is from the previous extraction; re-run count and qc."
        in result.stderr
    )
    # The counts are reported, not removed or renamed.
    assert counts.read_bytes() == b"old"


@needs_cutadapt
def test_extract_without_old_counts_prints_no_note(tmp_path):
    fq, lr, rounds = _extract_inputs(tmp_path)
    result = _extract(fq, lr, rounds, tmp_path / "out")
    assert result.exit_code == 0, result.output
    assert "previous extraction" not in result.stderr


# ---------------------------------------------------------------------------
# B6: an existing extraction is one line with a hint, exit 2
# ---------------------------------------------------------------------------


def _raise_exists(*a, **k):
    raise FileExistsError("Output already exists: x. Pass --rebuild to overwrite.")


def test_extract_existing_baseline_is_one_line(tmp_path, monkeypatch):
    fq, lr, rounds = _extract_inputs(tmp_path)
    outdir = tmp_path / "out"
    outdir.mkdir()
    monkeypatch.setattr(cli, "run_extract", _raise_exists)
    result = _extract(fq, lr, rounds, outdir)
    assert result.exit_code == 2
    assert result.stderr == (
        f"extract: {outdir} already holds an extraction (x); add --rebuild to overwrite it, "
        "then re-run count and qc.\n"
    )


def test_extract_existing_override_is_one_line(tmp_path, monkeypatch):
    fq, lr, rounds = _extract_inputs(tmp_path)
    outdir = tmp_path / "out"
    outdir.mkdir()
    monkeypatch.setattr(cli, "run_extract", _raise_exists)
    result = _extract(fq, lr, rounds, outdir, "--extraction-mode", "FIVE_PRIME_ONLY")
    assert result.exit_code == 2
    assert result.stderr == (
        f"extract: {outdir / 'overridden'}/ already holds an override extraction (x); remove "
        "it or choose another --outdir, or add --rebuild to write into "
        f"{outdir} itself (replacing any extraction there).\n"
    )


@needs_cutadapt
def test_extract_twice_without_rebuild_is_one_line(tmp_path):
    fq, lr, rounds = _extract_inputs(tmp_path)
    outdir = tmp_path / "out"
    assert _extract(fq, lr, rounds, outdir).exit_code == 0
    result = _extract(fq, lr, rounds, outdir)
    assert result.exit_code == 2
    assert "Traceback" not in result.output
    assert "already holds an extraction (" in result.stderr
    assert "selexprep_manifest.json" in result.stderr
    assert "add --rebuild" in result.stderr


def test_extract_missing_library_report_says_run_detect(tmp_path):
    fq, _, rounds = _extract_inputs(tmp_path)
    missing = tmp_path / "nope.json"
    result = _extract(fq, missing, rounds, tmp_path / "out")
    assert result.exit_code == 2
    assert result.stderr == (
        f"extract: library report not found: {missing}; run detect first "
        "(it writes library_report.json).\n"
    )


def test_extract_missing_fastq_is_one_line(tmp_path):
    _, lr, rounds = _extract_inputs(tmp_path)
    missing = tmp_path / "r0_typo.fastq.gz"
    result = _extract(missing, lr, rounds, tmp_path / "out")
    assert result.exit_code == 2
    assert result.stderr == f"extract: input not found: {missing}\n"
    assert not (tmp_path / "out").exists()


def test_detect_missing_input_is_one_line(tmp_path):
    rounds = tmp_path / "rounds.tsv"
    rounds.write_text("file\tround_number\nr0.fastq.gz\t0\n", encoding="utf-8")
    missing = tmp_path / "r0.fastq.gz"
    result = runner.invoke(
        cli.app,
        ["detect", str(missing), "--round-map", str(rounds), "--outdir", str(tmp_path / "o")],
    )
    assert result.exit_code == 2
    assert result.stderr == f"detect: input not found: {missing}\n"


def test_detect_missing_round_map_is_one_line(tmp_path):
    fq = tmp_path / "r0.fastq.gz"
    _write_fastq_gz(fq, _pool(10))
    missing = tmp_path / "rounds.tsv"
    result = runner.invoke(
        cli.app,
        ["detect", str(fq), "--round-map", str(missing), "--outdir", str(tmp_path / "o")],
    )
    assert result.exit_code == 2
    assert result.stderr == f"detect: input not found: {missing}\n"


def test_count_missing_input_is_one_line(tmp_path):
    missing = tmp_path / "round_00" / "extracted.fasta.gz"
    outdir = tmp_path / "out"
    result = runner.invoke(
        cli.app, ["count", str(missing), "--round", "0", "--outdir", str(outdir)]
    )
    assert result.exit_code == 2
    assert result.stderr == f"count: input not found: {missing}\n"
    assert not outdir.exists()


def test_qc_missing_manifest_is_one_line(tmp_path):
    missing = tmp_path / "selexprep_manifest.json"
    result = runner.invoke(cli.app, ["qc", str(missing)])
    assert result.exit_code == 2
    assert result.stderr == f"qc: input not found: {missing}\n"


# ---------------------------------------------------------------------------
# B3 and B5: count warnings
# ---------------------------------------------------------------------------


def test_count_warns_when_round_disagrees_with_the_folder(tmp_path):
    fa = tmp_path / "out" / "round_03" / "extracted.fasta.gz"
    _write_fasta_gz(fa, ["ACGT", "ACGT", "TTTT"])
    result = runner.invoke(
        cli.app, ["count", str(fa), "--round", "R6", "--outdir", str(tmp_path / "out")]
    )
    assert result.exit_code == 0, result.output
    assert result.stderr == (
        "count: warning: input is in round_03/ but --round R6 writes "
        "round_06/counts.parquet; check --round.\n"
    )
    # The warning does not stop the count.
    assert (tmp_path / "out" / "round_06" / "counts.parquet").exists()


@pytest.mark.parametrize("label", ["3", "R3", "03", "round_3"])
def test_count_is_quiet_when_round_matches_the_folder(tmp_path, label):
    fa = tmp_path / "out" / "round_03" / "extracted.fasta.gz"
    _write_fasta_gz(fa, ["ACGT"])
    result = runner.invoke(
        cli.app, ["count", str(fa), "--round", label, "--outdir", str(tmp_path / "out")]
    )
    assert result.exit_code == 0, result.output
    assert result.stderr == ""


def test_count_empty_input_says_so_and_writes_nothing(tmp_path):
    fa = tmp_path / "round_00" / "extracted.fasta.gz"
    _write_fasta_gz(fa, [])
    outdir = tmp_path / "out"
    result = runner.invoke(cli.app, ["count", str(fa), "--round", "0", "--outdir", str(outdir)])
    assert result.exit_code == 0
    assert result.stderr == (
        f"count: warning: {fa} has no sequences, so no counts.parquet was written; "
        "check the extract warnings.\n"
    )
    assert "counts.parquet ->" not in result.stdout
    assert not (outdir / "round_00" / "counts.parquet").exists()


def test_count_empty_input_points_at_counts_left_from_before(tmp_path):
    fa = tmp_path / "round_00" / "extracted.fasta.gz"
    _write_fasta_gz(fa, [])
    old = tmp_path / "round_00" / "counts.parquet"
    old.write_bytes(b"old")
    result = runner.invoke(cli.app, ["count", str(fa), "--round", "0", "--outdir", str(tmp_path)])
    assert result.exit_code == 0
    assert (
        f"count: warning: {old} is from an earlier count and was not replaced.\n" in result.stderr
    )


@pytest.mark.parametrize(
    "name", ["partial_5p_extracted_R1.fasta.gz", "partial_3p_extracted_R2.fasta.gz"]
)
def test_count_warns_on_split_primer_halves(tmp_path, name):
    fa = tmp_path / "round_02" / name
    _write_fasta_gz(fa, ["ACGT"])
    result = runner.invoke(
        cli.app, ["count", str(fa), "--round", "2", "--outdir", str(tmp_path / "c")]
    )
    assert result.exit_code == 0, result.output
    assert result.stderr == (
        f"count: warning: {name} is one mate of a split-primer pair "
        "(PAIRED_END_SPLIT_PRIMERS): its sequences are half-inserts, not full-insert "
        "counts. selexprep does not merge R1 and R2.\n"
    )


@pytest.mark.parametrize(
    ("name", "kept"),
    [
        ("partial_5p_extracted.fasta.gz", "the 3' constant and anything after it"),
        ("partial_3p_extracted.fasta.gz", "the 5' constant and anything before it"),
    ],
)
def test_count_notes_one_sided_extractions(tmp_path, name, kept):
    fa = tmp_path / "round_02" / name
    _write_fasta_gz(fa, ["ACGT"])
    result = runner.invoke(
        cli.app, ["count", str(fa), "--round", "2", "--outdir", str(tmp_path / "c")]
    )
    assert result.exit_code == 0, result.output
    assert result.stderr == (
        f"count: note: {name} comes from a one-sided extraction: it keeps the untrimmed "
        f"side of the read ({kept}), so its sequences are longer than the random region.\n"
    )


def test_count_fastq_refusal_names_the_partial_files(tmp_path):
    fq = tmp_path / "raw.fastq.gz"
    _write_fastq_gz(fq, ["ACGT"])
    result = runner.invoke(cli.app, ["count", str(fq), "--round", "0", "--outdir", str(tmp_path)])
    assert result.exit_code == 2
    assert "extracted.fasta.gz / partial_5p/3p_extracted.fasta.gz file" in result.stderr
    assert "partial_*" not in result.stderr


# ---------------------------------------------------------------------------
# B4: qc names the rounds it has no counts for
# ---------------------------------------------------------------------------


def _qc_dataset(tmp_path: Path, output_names: list[str]) -> Path:
    outdir = tmp_path / "ds"
    outputs = []
    for name in output_names:
        p = outdir / name
        _write_fasta_gz(p, ["ACGT"])
        outputs.append(p)
    manifest = build_manifest_from_extract_result(
        library_report=_report(),
        input_paths=[],
        output_paths=outputs,
        output_root=outdir,
        accession=None,
        bioproject_id=None,
        runs=[],
        parameters={},
    )
    manifest_path = outdir / "selexprep_manifest.json"
    write_manifest_json(manifest, manifest_path)
    return manifest_path


def _write_counts(round_dir: Path) -> None:
    round_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        {"sequence": ["ACGT"], "reads": [5], "rank": [1], "rpm": [1_000_000.0]}
    ).to_parquet(round_dir / "counts.parquet", index=False)


def test_qc_warns_for_each_round_without_counts(tmp_path):
    manifest = _qc_dataset(tmp_path, ["round_00/extracted.fasta.gz", "round_01/extracted.fasta.gz"])
    ds = manifest.parent
    _write_counts(ds / "round_01")
    result = runner.invoke(cli.app, ["qc", str(manifest)])
    assert result.exit_code == 0, result.output
    extraction = ds / "round_00" / "extracted.fasta.gz"
    assert result.stderr == (
        "qc: warning: round 0 was extracted but has no counts.parquet, so the "
        "counts-based flags and plots leave it out; run: selexprep count "
        f"{extraction} --round 0 --outdir {ds}, then qc again.\n"
    )
    # Nothing about it goes into flags.yaml.
    assert "counts.parquet" not in (ds / "qc" / "flags.yaml").read_text(encoding="utf-8")


def test_qc_missing_counts_command_uses_counts_dir(tmp_path):
    manifest = _qc_dataset(tmp_path, ["round_02/partial_5p_extracted.fasta.gz"])
    counts_dir = tmp_path / "counts"
    counts_dir.mkdir()
    result = runner.invoke(cli.app, ["qc", str(manifest), "--counts-dir", str(counts_dir)])
    assert result.exit_code == 0, result.output
    extraction = manifest.parent / "round_02" / "partial_5p_extracted.fasta.gz"
    assert (
        f"run: selexprep count {extraction} --round 2 --outdir {counts_dir}, then qc again."
        in result.stderr
    )


def test_qc_ignores_split_primer_halves_and_counted_rounds(tmp_path):
    manifest = _qc_dataset(
        tmp_path,
        [
            "round_00/extracted.fasta.gz",
            "round_01/partial_5p_extracted_R1.fasta.gz",
            "round_01/partial_3p_extracted_R2.fasta.gz",
        ],
    )
    _write_counts(manifest.parent / "round_00")
    result = runner.invoke(cli.app, ["qc", str(manifest)])
    assert result.exit_code == 0, result.output
    assert "no counts.parquet" not in result.stderr


# ---------------------------------------------------------------------------
# B9: detect prints what to check
# ---------------------------------------------------------------------------


def _detect_with(tmp_path: Path, monkeypatch, report: LibraryReport):
    fq = tmp_path / "r0.fastq.gz"
    _write_fastq_gz(fq, ["ACGT"])
    rounds = tmp_path / "rounds.tsv"
    rounds.write_text("file\tround_number\nr0.fastq.gz\t0\n", encoding="utf-8")
    monkeypatch.setattr(cli, "compute_library_report", lambda *a, **k: report)
    return runner.invoke(
        cli.app,
        ["detect", str(fq), "--round-map", str(rounds), "--outdir", str(tmp_path / "o")],
    )


def test_detect_prints_primers_length_and_orientation(tmp_path, monkeypatch):
    result = _detect_with(tmp_path, monkeypatch, _report(n_length_mode=40))
    assert result.exit_code == 0, result.output
    assert f"  primer_5p:       {P5}\n" in result.stdout
    assert f"  primer_3p:       {P3}\n" in result.stdout
    assert "  random region:   40 nt (most common length)\n" in result.stdout
    assert "  orientation:     FORWARD\n" in result.stdout


def test_detect_one_sided_does_not_call_the_length_a_random_region(tmp_path, monkeypatch):
    report = _report(
        primer_3p=None,
        extraction_mode="FIVE_PRIME_ONLY",
        full_insert_recovered=False,
        n_length_mode=75,
        status="MEDIUM",
    )
    result = _detect_with(tmp_path, monkeypatch, report)
    assert result.exit_code == 0, result.output
    assert "  primer_3p:       -\n" in result.stdout
    assert (
        "  random region:   - (measured only when both constants are in the same read)\n"
        in result.stdout
    )


def test_detect_unable_prints_no_primer_lines(tmp_path, monkeypatch):
    report = _report(
        primer_5p=None,
        primer_3p=None,
        extraction_mode="UNABLE_TO_EXTRACT",
        full_insert_recovered=False,
        required_action="MANUAL_PRIMERS_REQUIRED",
        status="UNABLE_TO_INFER",
        failure_reason="no primer",
    )
    result = _detect_with(tmp_path, monkeypatch, report)
    assert result.exit_code == 0, result.output
    assert "primer_5p:" not in result.stdout
    assert "random region:" not in result.stdout


def test_status_note_names_the_library_design_and_a_full_url():
    assert "against your library design or the publication" in cli.STATUS_NOTE
    assert (
        "https://github.com/marcorotanegroni/selexprep/blob/main/docs/library-report.md"
        "#known-limits" in cli.STATUS_NOTE
    )
    assert "(docs: Known limits)" not in cli.STATUS_NOTE


# ---------------------------------------------------------------------------
# B12: round map messages
# ---------------------------------------------------------------------------


def test_comma_separated_round_map_says_tab_separated(tmp_path):
    fq = tmp_path / "r0.fastq.gz"
    _write_fastq_gz(fq, ["ACGT"])
    rounds = tmp_path / "rounds.csv"
    rounds.write_text("file,round_number\nr0.fastq.gz,0\n", encoding="utf-8")
    result = runner.invoke(
        cli.app,
        ["detect", str(fq), "--round-map", str(rounds), "--outdir", str(tmp_path / "o")],
    )
    assert result.exit_code == 2
    assert result.stderr == (
        f"detect: round map {rounds} must be tab-separated with header columns 'file' and "
        "'round_number' (in Excel: Save As > Tab delimited text); found "
        "['file,round_number']\n"
    )


def test_round_map_with_a_round_label_names_the_row(tmp_path):
    fq, lr, _ = _extract_inputs(tmp_path)
    rounds = tmp_path / "rounds.tsv"
    rounds.write_text("file\tround_number\nr0.fastq.gz\tR1\n", encoding="utf-8")
    result = _extract(fq, lr, rounds, tmp_path / "out")
    assert result.exit_code == 2
    assert result.stderr == (
        f"extract: round map {rounds}: round_number must be a whole number such as 0 or 6; "
        "found 'R1' for 'r0.fastq.gz'\n"
    )


def test_empty_round_map_says_what_it_should_hold(tmp_path):
    fq = tmp_path / "r0.fastq.gz"
    _write_fastq_gz(fq, ["ACGT"])
    rounds = tmp_path / "rounds.tsv"
    rounds.write_text("", encoding="utf-8")
    result = runner.invoke(
        cli.app,
        ["detect", str(fq), "--round-map", str(rounds), "--outdir", str(tmp_path / "o")],
    )
    assert result.exit_code == 2
    assert result.stderr.endswith("(in Excel: Save As > Tab delimited text); the file is empty\n")


def test_missing_round_map_option_shows_the_format(tmp_path):
    fq = tmp_path / "r0.fastq.gz"
    _write_fastq_gz(fq, ["ACGT"])
    detect = runner.invoke(cli.app, ["detect", str(fq), "--outdir", str(tmp_path / "o")])
    assert detect.exit_code == 2
    assert detect.stderr == (
        "detect: --round-map is required for local FASTQs (the boundary is inferred on the "
        f"earliest round and checked on the others). {cli.ROUND_MAP_FORMAT}\n"
    )
    lr = tmp_path / "lr.json"
    _write_report(lr)
    extract = runner.invoke(
        cli.app,
        ["extract", str(fq), "--library-report", str(lr), "--outdir", str(tmp_path / "o")],
    )
    assert extract.exit_code == 2
    assert cli.ROUND_MAP_FORMAT in extract.stderr


# ---------------------------------------------------------------------------
# B13: --help text
# ---------------------------------------------------------------------------


def _command(name: str) -> Any:
    # Typer 0.26+ vendors click, so read the commands without importing click.
    commands = getattr(typer.main.get_command(cli.app), "commands", None)
    assert commands is not None
    return commands[name]


def _help_texts(name: str) -> list[str]:
    cmd = _command(name)
    texts = [cmd.help or ""]
    texts += [getattr(p, "help", None) or "" for p in cmd.params]
    return texts


@pytest.mark.parametrize("name", ["detect", "extract", "count", "qc"])
def test_help_has_no_rst_markup_or_internal_wording(name):
    for text in _help_texts(name):
        assert "``" not in text
        assert "v0.1" not in text
        assert "→" not in text


def _option_help(command: str, option: str) -> str:
    for p in _command(command).params:
        if option in getattr(p, "opts", []):
            return getattr(p, "help", "") or ""
    raise AssertionError(f"{command} has no {option}")


def test_override_primer_help_says_where_the_primer_reads():
    assert "right before the random region in the read" in _option_help(
        "extract", "--override-primer-5p"
    )
    assert "right after the random region in the read" in _option_help(
        "extract", "--override-primer-3p"
    )


def test_sample_sheet_help_lists_the_columns():
    assert _option_help("extract", "--sample-sheet") == (
        "TSV with columns srr, r1_path, r2_path, round, barcode (5' R1 barcodes); "
        "replaces --round-map. See docs/cli.md."
    )


def test_pretrimmed_help_says_why_fastq_is_rejected():
    text = _option_help("count", "--from-pretrimmed-fastq")
    assert "every counts.parquet comes from an `extract` output" in text
    assert "contract" not in text


def test_library_report_and_manifest_docstrings_drop_plan_wording():
    from selexprep import manifest as manifest_module
    from selexprep.manifest import SelexprepManifestV1

    for doc in (LibraryReport.__doc__, SelexprepManifestV1.__doc__, manifest_module.__doc__):
        assert doc is not None
        assert "v0.1" not in doc
        assert "the plan" not in doc
        assert "the design spec" not in doc


def test_detect_json_is_unchanged_by_the_new_lines(tmp_path, monkeypatch):
    report = _report(n_length_mode=40)
    result = _detect_with(tmp_path, monkeypatch, report)
    assert result.exit_code == 0
    payload = json.loads((tmp_path / "o" / "library_report.json").read_text())
    assert set(payload) == set(LibraryReport.model_fields)


# ---------------------------------------------------------------------------
# Review follow-ups: empty extraction in qc, sample sheet, run input
# ---------------------------------------------------------------------------


def test_qc_empty_extraction_does_not_ask_to_count_it(tmp_path):
    manifest = _qc_dataset(tmp_path, ["round_00/extracted.fasta.gz"])
    extraction = manifest.parent / "round_00" / "extracted.fasta.gz"
    _write_fasta_gz(extraction, [])
    result = runner.invoke(cli.app, ["qc", str(manifest)])
    assert result.exit_code == 0, result.output
    assert "holds no sequences" in result.stderr
    assert "run: selexprep count" not in result.stderr


def _sheet(tmp_path: Path, header: str, rows: list[str]) -> Path:
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text("\n".join([header, *rows]) + "\n", encoding="utf-8")
    return sheet


def _extract_with_sheet(tmp_path: Path, sheet: Path):
    lr = tmp_path / "lr.json"
    _write_report(lr)
    pooled = tmp_path / "pooled.fastq.gz"
    _write_fastq_gz(pooled, _pool(10))
    return runner.invoke(
        cli.app,
        [
            "extract",
            str(pooled),
            "--library-report",
            str(lr),
            "--sample-sheet",
            str(sheet),
            "--outdir",
            str(tmp_path / "out"),
        ],
    )


def test_sample_sheet_missing_column_is_one_line(tmp_path):
    pooled = tmp_path / "pooled.fastq.gz"
    sheet = _sheet(tmp_path, "srr\tr1_path\tround", [f"S1\t{pooled}\t0"])
    result = _extract_with_sheet(tmp_path, sheet)
    assert result.exit_code == 2
    assert "Traceback" not in result.output
    assert "has no column 'barcode'" in result.stderr
    assert not (tmp_path / "out").exists()


def test_sample_sheet_close_barcodes_are_one_line(tmp_path):
    pooled = tmp_path / "pooled.fastq.gz"
    header = "srr\tr1_path\tr2_path\tround\tbarcode"
    sheet = _sheet(tmp_path, header, [f"S1\t{pooled}\t\t0\tAAAAA", f"S1\t{pooled}\t\t1\tAAAAT"])
    result = _extract_with_sheet(tmp_path, sheet)
    assert result.exit_code == 2
    assert "Traceback" not in result.output
    assert "srr S1" in result.stderr and "AAAAA" in result.stderr


def test_sample_sheet_missing_fastq_is_one_line(tmp_path):
    header = "srr\tr1_path\tr2_path\tround\tbarcode"
    sheet = _sheet(tmp_path, header, [f"S1\t{tmp_path / 'nope.fastq.gz'}\t\t0\tAAAAA"])
    result = _extract_with_sheet(tmp_path, sheet)
    assert result.exit_code == 2
    assert "input not found" in result.stderr and "nope.fastq.gz" in result.stderr


def test_run_missing_accessions_tsv_is_one_line(tmp_path):
    result = runner.invoke(
        cli.app, ["run", str(tmp_path / "nope.tsv"), "--outdir", str(tmp_path / "out")]
    )
    assert result.exit_code == 2
    assert "run: input not found" in result.stderr
    assert not (tmp_path / "out").exists()
