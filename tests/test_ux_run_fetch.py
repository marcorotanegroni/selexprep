"""Messages of inspect, fetch and run for outside users, and extract's no-clobber guard.

Network calls are mocked; the extract tests need cutadapt.
"""

from __future__ import annotations

import json
import logging
import re
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
import requests
from typer.testing import CliRunner

from selexprep._common import resolve_cutadapt
from selexprep.cli import app
from selexprep.extract.runner import ExtractResult, run_extract
from selexprep.fetch import build_fetch_plan, run_fetch
from selexprep.fetch.download import stream_download
from selexprep.fetch.inspect import describe_ena_error
from selexprep.run import run_batch
from tests.test_extract_runner import PRIMER_3P, PRIMER_5P, _make_library_report, _make_round_fastq
from tests.test_fetch_cli import _row
from tests.test_run_runner import (
    _make_lr,
    _mock_response,
    _stub_dl_paired,
    _stub_dl_single,
    _stub_extract_success,
    _stub_qc_success,
    _write_accessions_tsv,
)

ENA_GET = "selexprep.fetch.inspect.requests.get"
needs_cutadapt = pytest.mark.skipif(resolve_cutadapt() is None, reason="cutadapt not available")


def _http_error(status: int, payload: dict | None = None) -> requests.HTTPError:
    response = MagicMock(spec=requests.Response)
    response.status_code = status
    if payload is None:
        response.json.side_effect = ValueError("no JSON")
    else:
        response.json.return_value = payload
    return requests.HTTPError(f"{status} Error", response=response)


# ---------------------------------------------------------------------------
# B6: network and ENA errors are one line
# ---------------------------------------------------------------------------


def test_describe_ena_error_unreachable() -> None:
    message, bad_accession = describe_ena_error(requests.ConnectionError("down"), "PRJNA1")
    assert message == (
        "cannot reach ENA (www.ebi.ac.uk): ConnectionError. Check your network/proxy "
        "(HTTPS_PROXY). Local FASTQs need no network."
    )
    assert bad_accession is False


def test_describe_ena_error_refused_accession_keeps_first_sentence() -> None:
    exc = _http_error(
        400,
        {"message": "Accession(s) XYZ1 not valid for search requests. Supported types are: ..."},
    )
    message, bad_accession = describe_ena_error(exc, "XYZ1")
    assert message == (
        "ENA refused accession 'XYZ1' (HTTP 400): Accession(s) XYZ1 not valid for "
        "search requests. Check the accession."
    )
    assert bad_accession is True


def test_describe_ena_error_server_error_says_retry_later() -> None:
    message, bad_accession = describe_ena_error(_http_error(503), "PRJNA1")
    assert "HTTP 503" in message and "retry later" in message
    assert bad_accession is False


@pytest.mark.parametrize("command", ["inspect", "fetch"])
def test_cli_unreachable_ena_is_one_line_exit_1(tmp_path: Path, command: str) -> None:
    outdir = tmp_path / "out"
    args = [command, "PRJNA1"] + (["--outdir", str(outdir)] if command == "fetch" else [])
    with patch(ENA_GET, side_effect=requests.ConnectionError("no route")):
        result = CliRunner().invoke(app, args)
    assert result.exit_code == 1
    assert result.stderr.strip().splitlines() == [
        f"{command}: cannot reach ENA (www.ebi.ac.uk): ConnectionError. Check your "
        "network/proxy (HTTPS_PROXY). Local FASTQs need no network."
    ]
    assert not outdir.exists()  # fetch makes its directory only once ENA answered


def test_cli_refused_accession_exit_2() -> None:
    response = MagicMock(spec=requests.Response)
    response.raise_for_status.side_effect = _http_error(400, {"message": "Not valid. More."})
    with patch(ENA_GET, return_value=response):
        result = CliRunner().invoke(app, ["inspect", "XYZ1"])
    assert result.exit_code == 2
    assert "inspect: ENA refused accession 'XYZ1' (HTTP 400): Not valid." in result.stderr


def test_run_fetch_network_error_is_a_warning_without_traceback(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    tsv = tmp_path / "accs.tsv"
    _write_accessions_tsv(tsv, ["PRJ_NET"])
    with (
        caplog.at_level(logging.WARNING),
        patch(ENA_GET, side_effect=requests.ConnectionError("no route")),
    ):
        report = run_batch(tsv, tmp_path / "out")
    row = report.rows[0]
    assert row.status == "FETCH_FAILED"
    assert row.notes.startswith("ConnectionError: cannot reach ENA (www.ebi.ac.uk)")
    fetch_records = [r for r in caplog.records if "fetch failed" in r.getMessage()]
    assert len(fetch_records) == 1
    assert fetch_records[0].levelno == logging.WARNING
    assert fetch_records[0].exc_info is None


# ---------------------------------------------------------------------------
# B7: refusal once, plain wording; notes in run that say what to do
# ---------------------------------------------------------------------------


def test_extract_refusal_wording_and_no_warning(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    lr = _make_library_report(status="UNABLE_TO_INFER", failure_reason="no constant")
    with caplog.at_level(logging.WARNING):
        result = run_extract(lr, [], tmp_path, round_map={})
    assert result.skipped_reason is not None
    assert "extract then treats the report as MEDIUM" in result.skipped_reason
    assert "runner will promote" not in result.skipped_reason
    assert not [r for r in caplog.records if "Refusing to extract" in r.getMessage()]


def test_extract_cli_prints_refusal_once(tmp_path: Path) -> None:
    lr = _make_library_report(status="UNABLE_TO_INFER", failure_reason="no constant")
    report = tmp_path / "library_report.json"
    report.write_text(lr.model_dump_json(), encoding="utf-8")
    fq = _make_round_fastq(tmp_path, 0, PRIMER_5P, PRIMER_3P)
    round_map = tmp_path / "rounds.tsv"
    round_map.write_text(f"file\tround_number\n{fq.name}\t0\n", encoding="utf-8")
    result = CliRunner().invoke(
        app,
        [
            "extract",
            str(fq),
            "--library-report",
            str(report),
            "--round-map",
            str(round_map),
            "--outdir",
            str(tmp_path / "out"),
        ],
    )
    assert result.exit_code == 2
    assert result.output.count("UNABLE_TO_INFER") == 1


def _refused(*args, **kwargs) -> ExtractResult:
    return ExtractResult(skipped_reason="LibraryReport status is UNABLE_TO_INFER (reason: x).")


def test_run_extract_refused_note_has_the_extract_command(tmp_path: Path) -> None:
    tsv = tmp_path / "accs.tsv"
    _write_accessions_tsv(tsv, ["PRJ_PE"])
    rows = [_row("SRR1", sample_title="Round 0", paired=True)]
    with (
        patch(ENA_GET, return_value=_mock_response(rows)),
        patch("selexprep.fetch.runner.download_srr", side_effect=_stub_dl_paired),
        patch("selexprep.run.runner.compute_library_report", return_value=_make_lr()),
        patch("selexprep.run.runner.run_extract", side_effect=_refused),
    ):
        report = run_batch(tsv, tmp_path / "out")
    row = report.rows[0]
    acc = tmp_path / "out" / "PRJ_PE"
    assert row.status == "EXTRACT_REFUSED"
    assert row.notes.startswith("LibraryReport status is UNABLE_TO_INFER (reason: x). ")
    assert (
        f"selexprep extract {acc}/round_[0-9]*/*_1.fastq.gz "
        f"--paired-r2 {acc}/round_00/SRR1_2.fastq.gz "
        f"--library-report {acc}/library_report.json --round-map {acc}/rounds.tsv "
        f"--override-primer-5p SEQ --override-primer-3p SEQ --rebuild --outdir {acc}"
    ) in row.notes


def test_run_manual_review_only_note_says_what_was_downloaded(tmp_path: Path) -> None:
    tsv = tmp_path / "accs.tsv"
    _write_accessions_tsv(tsv, ["PRJ_MR"])
    rows = [_row("SRR9", sample_title="no round here")]
    with (
        patch(ENA_GET, return_value=_mock_response(rows)),
        patch("selexprep.fetch.runner.download_srr", side_effect=_stub_dl_single),
    ):
        report = run_batch(tsv, tmp_path / "out", allow_manual_review=True)
    row = report.rows[0]
    acc = tmp_path / "out" / "PRJ_MR"
    assert row.status == "FETCH_FAILED"
    assert "No R1 FASTQs discovered" not in row.notes
    assert f"Downloaded 1 run(s) to {acc / 'round_unknown'}/ for manual review." in row.notes
    assert f"Copy the file column of {acc / 'manual_review.tsv'} into a round map" in row.notes


# ---------------------------------------------------------------------------
# B8: progress lines, and the retry message
# ---------------------------------------------------------------------------


def test_run_progress_lines(tmp_path: Path) -> None:
    tsv = tmp_path / "accs.tsv"
    _write_accessions_tsv(tsv, ["PRJ_OK"])
    rows = [_row("SRR1", sample_title="Round 0"), _row("SRR2", sample_title="Round 1")]
    lines: list[str] = []
    with (
        patch(ENA_GET, return_value=_mock_response(rows)),
        patch("selexprep.fetch.runner.download_srr", side_effect=_stub_dl_single),
        patch("selexprep.run.runner.compute_library_report", return_value=_make_lr()),
        patch("selexprep.run.runner.run_extract", side_effect=_stub_extract_success),
        patch("selexprep.run.runner.run_qc", side_effect=_stub_qc_success),
        patch("selexprep.run.runner.count_fasta"),
    ):
        report = run_batch(tsv, tmp_path / "out", progress=lines.append)
    assert report.rows[0].status == "OK"
    assert lines == [
        "[PRJ_OK] accession 1/1",
        "[PRJ_OK] fetch",
        "[PRJ_OK] fetch 1/2 SRR1 (0.0 MB)",
        "[PRJ_OK] fetch 2/2 SRR2 (0.0 MB)",
        "[PRJ_OK] detect",
        "[PRJ_OK] extract",
        "[PRJ_OK] count",
        "[PRJ_OK] qc",
        "[PRJ_OK] OK",
    ]


def test_run_cli_prints_progress_to_stderr(tmp_path: Path) -> None:
    tsv = tmp_path / "accs.tsv"
    _write_accessions_tsv(tsv, ["PRJ_NET"])
    with patch(ENA_GET, side_effect=requests.ConnectionError("no route")):
        result = CliRunner().invoke(app, ["run", str(tsv), "--outdir", str(tmp_path / "out")])
    assert result.exit_code == 0
    assert "[PRJ_NET] fetch\n" in result.stderr
    assert "[PRJ_NET] FETCH_FAILED\n" in result.stderr
    assert "[PRJ_NET]" not in result.stdout


def test_retry_message_names_attempt_status_and_file(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    response = MagicMock(spec=requests.Response)
    response.raise_for_status.side_effect = _http_error(403)
    head = MagicMock(ok=False)
    with (
        caplog.at_level(logging.WARNING),
        patch("selexprep.fetch.download.requests.head", return_value=head),
        patch("selexprep.fetch.download.requests.get", return_value=response),
        patch("selexprep.fetch.download.time.sleep"),
    ):
        ok = stream_download("https://x/SRR1_1.fastq.gz", tmp_path / "SRR1_1.fastq.gz")
    assert ok is False
    messages = [r.getMessage() for r in caplog.records]
    assert "retrying download (attempt 2/3) after HTTP 403: SRR1_1.fastq.gz" in messages
    assert "retrying download (attempt 3/3) after HTTP 403: SRR1_1.fastq.gz" in messages
    assert "download failed after 3 attempts (last: HTTP 403): SRR1_1.fastq.gz" in messages


# ---------------------------------------------------------------------------
# B10: inspect total, fetch --dry-run plan
# ---------------------------------------------------------------------------


def test_inspect_total_line() -> None:
    rows = [_row("SRR1", sample_title="R0", paired=True), _row("SRR2", sample_title="R1")]
    with patch(ENA_GET, return_value=_mock_response(rows)):
        result = CliRunner().invoke(app, ["inspect", "PRJ"])
    assert result.exit_code == 0
    assert "Total: 0.0 MB in 3 FASTQ files (2 runs, 1 paired-end, 1 single-end)" in result.stdout


def test_fetch_dry_run_prints_plan_and_makes_no_round_dirs(tmp_path: Path) -> None:
    rows = [
        _row("SRR1", sample_title="Round 3"),
        _row("SRR2", sample_title="nothing"),
        _row("SRR3", sample_title="Round 1"),
    ]
    rows[0]["fastq_bytes"] = "2500000"
    outdir = tmp_path / "out"
    with patch(ENA_GET, return_value=_mock_response(rows)):
        result = CliRunner().invoke(app, ["fetch", "PRJ", "--outdir", str(outdir), "--dry-run"])
    assert result.exit_code == 0
    out = result.stdout
    assert "  SRR3 -> round 1 (HIGH, sample_title) 0.0 MB\n" in out
    assert "  SRR1 -> round 3 (HIGH, sample_title) 2.5 MB\n" in out
    assert "  SRR2 -> unassigned, would skip (0.0 MB)\n" in out
    assert out.index("SRR3 ->") < out.index("SRR1 ->") < out.index("SRR2 ->")
    assert "would download: 2 runs, 2.5 MB\n" in out
    assert sorted(p.name for p in outdir.iterdir()) == ["fetch_metadata.json", "rounds.tsv"]


# ---------------------------------------------------------------------------
# B11: one round, different library names
# ---------------------------------------------------------------------------


def _plan(rows: list[dict]):
    with patch(ENA_GET, return_value=_mock_response(rows)):
        return build_fetch_plan("PRJ")


def test_library_names_pooled_in_a_round_are_reported() -> None:
    # PRJNA321551: real (hela_roundN) and simulated (aptasim_roundN) reads in one BioSample.
    rows = [
        _row("SRR35", sample_title="x", library_name="hela_round0"),
        _row("SRR43", sample_title="x", library_name="aptasim_round0"),
        _row("SRR36", sample_title="x", library_name="hela_round1"),
        _row("SRR46", sample_title="x", library_name="aptasim_round2"),
    ]
    for r in rows:
        r["sample_accession"] = "SAMN1"
    plan = _plan(rows)
    assert plan.rounds_with_several_samples == {}
    assert plan.rounds_with_several_library_names == {
        0: {"aptasim_round0": ["SRR43"], "hela_round0": ["SRR35"]}
    }


def test_library_names_differing_only_by_round_and_illumina_suffix_are_not_reported() -> None:
    # PRJNA615076: one run per round, names R04_S3, R11_S10 ...; and lanes of one library.
    rows = [
        _row("SRR70", sample_title="x", library_name="R04_S3"),
        _row("SRR72", sample_title="x", library_name="R11_S10"),
        _row("SRR74", sample_title="x", library_name="R00_S1"),
        _row("SRR80", sample_title="x", library_name="lib_R5_S1_L001"),
        _row("SRR81", sample_title="x", library_name="lib_R5_S2_L002"),
    ]
    plan = _plan(rows)
    assert [r.round_record.round_number for r in plan.runs] == [4, 11, 0, 5, 5]
    assert plan.rounds_with_several_library_names == {}


def test_fetch_warns_once_and_keeps_assignments_and_json(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    rows = [
        _row("SRR35", sample_title="x", library_name="hela_round0"),
        _row("SRR43", sample_title="x", library_name="aptasim_round0"),
    ]
    with caplog.at_level(logging.WARNING), patch(ENA_GET, return_value=_mock_response(rows)):
        result = run_fetch("PRJ", tmp_path, dry_run=True)
    warnings = [
        r.getMessage() for r in caplog.records if "different library names" in r.getMessage()
    ]
    assert len(warnings) == 1
    assert "round 0: aptasim_round0 (SRR43); hela_round0 (SRR35)" in warnings[0]
    assert {r.round_record.round_number for r in result.plan.runs} == {0}
    payload = json.loads((tmp_path / "fetch_metadata.json").read_text())
    assert "rounds_with_several_library_names" not in json.dumps(payload)


# ---------------------------------------------------------------------------
# B12, B13
# ---------------------------------------------------------------------------


def test_run_says_when_given_a_round_map(tmp_path: Path) -> None:
    tsv = tmp_path / "rounds.tsv"
    tsv.write_text("file\tround_number\nr0.fastq.gz\t0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="looks like a round map for local FASTQs"):
        run_batch(tsv, tmp_path / "out")


@pytest.mark.parametrize("command", ["fetch", "run"])
def test_backend_help_lists_every_backend(command: str) -> None:
    result = CliRunner().invoke(app, [command, "--help"], terminal_width=200)
    # On GitHub Actions typer forces a Rich terminal, so the help carries ANSI codes.
    plain = re.sub(r"\x1b\[[0-9;]*m", "", result.output)
    text = " ".join(plain.replace("│", " ").split())
    assert "Download backend: ena (default), auto, kingfisher or sra." in text


# ---------------------------------------------------------------------------
# D2: no clobber of selexprep_manifest.json and trim_reports.json
# ---------------------------------------------------------------------------


@needs_cutadapt
def test_second_extract_with_other_rounds_refuses_without_rebuild(tmp_path: Path) -> None:
    lr = _make_library_report()
    out = tmp_path / "out"
    r0 = _make_round_fastq(tmp_path, 0, PRIMER_5P, PRIMER_3P)
    r1 = _make_round_fastq(tmp_path, 1, PRIMER_5P, PRIMER_3P)
    run_extract(lr, [r0], out, round_map={r0.name: 0})
    manifest_before = (out / "selexprep_manifest.json").read_bytes()

    with pytest.raises(FileExistsError, match=r"selexprep_manifest\.json"):
        run_extract(lr, [r1], out, round_map={r1.name: 1})
    assert (out / "selexprep_manifest.json").read_bytes() == manifest_before
    assert not (out / "round_01").exists()

    result = run_extract(lr, [r1], out, round_map={r1.name: 1}, rebuild=True)
    assert result.manifest_path == out / "selexprep_manifest.json"


@needs_cutadapt
def test_override_path_still_works_and_refuses_a_second_override(tmp_path: Path) -> None:
    lr = _make_library_report()
    out = tmp_path / "out"
    r0 = _make_round_fastq(tmp_path, 0, PRIMER_5P, PRIMER_3P)
    run_extract(lr, [r0], out, round_map={r0.name: 0})

    first = run_extract(lr, [r0], out, round_map={r0.name: 0}, override_primer_5p=PRIMER_5P)
    assert first.manifest_path == out / "overridden" / "selexprep_manifest.json"
    with pytest.raises(FileExistsError):
        run_extract(lr, [r0], out, round_map={r0.name: 0}, override_primer_5p=PRIMER_5P)

    rebuilt = run_extract(
        lr, [r0], out, round_map={r0.name: 0}, override_primer_5p=PRIMER_5P, rebuild=True
    )
    assert rebuilt.manifest_path == out / "selexprep_manifest.json"
    assert rebuilt.extract_diff_path == out / "extract_diff.tsv"


def test_run_existing_extraction_note_points_to_resume(tmp_path: Path) -> None:
    tsv = tmp_path / "accs.tsv"
    _write_accessions_tsv(tsv, ["PRJ_AGAIN"])
    rows = [_row("SRR1", sample_title="Round 0")]
    with (
        patch(ENA_GET, return_value=_mock_response(rows)),
        patch("selexprep.fetch.runner.download_srr", side_effect=_stub_dl_single),
        patch("selexprep.run.runner.compute_library_report", return_value=_make_lr()),
        patch(
            "selexprep.run.runner.run_extract",
            side_effect=FileExistsError("Output already exists: x. Pass --rebuild to overwrite."),
        ),
    ):
        report = run_batch(tsv, tmp_path / "out")
    row = report.rows[0]
    assert row.status == "EXTRACT_FAILED"
    assert "--rebuild" not in row.notes
    assert row.notes == (
        f"FileExistsError: {tmp_path / 'out' / 'PRJ_AGAIN'} already holds an extraction and "
        "run does not overwrite it. Add --resume to continue the earlier run, or choose a "
        "new --outdir."
    )


def test_run_resume_over_an_unfinished_extraction_does_not_say_add_resume(tmp_path: Path) -> None:
    tsv = tmp_path / "accs.tsv"
    _write_accessions_tsv(tsv, ["PRJ_HALF"])
    rows = [_row("SRR1", sample_title="Round 0")]
    with (
        patch(ENA_GET, return_value=_mock_response(rows)),
        patch("selexprep.fetch.runner.download_srr", side_effect=_stub_dl_single),
        patch("selexprep.run.runner.compute_library_report", return_value=_make_lr()),
        patch(
            "selexprep.run.runner.run_extract",
            side_effect=FileExistsError("Output already exists: x. Pass --rebuild to overwrite."),
        ),
    ):
        report = run_batch(tsv, tmp_path / "out", resume=True)
    notes = report.rows[0].notes
    assert "Add --resume" not in notes
    assert "unfinished extraction" in notes and "run --resume again" in notes


@pytest.mark.parametrize("command", ["inspect", "fetch"])
def test_ena_service_error_exits_1_like_a_network_failure(tmp_path: Path, command: str) -> None:
    from selexprep.fetch.inspect import EnaServiceError

    target = (
        "selexprep.fetch.inspect.inspect_accession"
        if command == "inspect"
        else "selexprep.fetch.run_fetch"
    )
    args = [command, "PRJNA1"] + (["--outdir", str(tmp_path / "o")] if command == "fetch" else [])
    with patch(target, side_effect=EnaServiceError("ENA's filereport service failed; retry later")):
        result = CliRunner().invoke(app, args)
    assert result.exit_code == 1
    assert "retry later" in result.output
