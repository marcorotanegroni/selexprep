"""Accession preview - ENA filereport REST without download.

the design: ``selexprep inspect <accession>`` fetches ENA/SRA
metadata only. Prints round count, ``library_strategy``,
``library_source``, per-run file sizes + MD5s. **The library_strategy
field is reported verbatim from SRA - it is NOT interpreted as a
DNA/RNA classification** (that's v0.2's `library-type-classifier`).

The ENA Portal filereport endpoint accepts study- (``PRJ*``/``SRP*``/
``ERP*``/``DRP*``) and run-level (``SRR*``/``ERR*``/``DRR*``) accessions
and returns one row per run.

Public API:

- :class:`InspectReport`, :class:`RunFileInfo` - typed result dataclasses.
- :func:`inspect_accession` - hit ENA, parse JSON, return ``InspectReport``.
- :func:`write_inspect_json` - emit a deterministic JSON sidecar when
  ``selexprep inspect --outdir`` is given.
"""

from __future__ import annotations

import json
import logging
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import requests

logger = logging.getLogger(__name__)


ENA_FILEREPORT_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"

# Fields requested in the ENA filereport response. Each is a column in the
# returned JSON; per-row, columns with multiple values (``fastq_md5``,
# ``fastq_bytes``, ``fastq_ftp``) are semicolon-delimited.
_ENA_FIELDS = (
    "run_accession,study_accession,study_title,library_strategy,"
    "library_source,read_count,base_count,fastq_md5,fastq_bytes,fastq_ftp"
)


# ---------------------------------------------------------------------------
# Shared HTTP helper (used by inspect + fetch.plan)
# ---------------------------------------------------------------------------


def query_ena_filereport(
    accession: str,
    *,
    fields: str,
    timeout_s: int = 30,
) -> list[dict]:
    """Hit ENA's filereport REST API; return raw row dicts.

    Single source of truth for the HTTP call shape so callers
    (``inspect_accession``, ``fetch.plan.build_fetch_plan``) don't
    duplicate the wire format / error handling.

    Raises:
        requests.HTTPError on non-2xx (network / 404 unknown accession).
        ValueError if ENA returns an empty record set.
    """
    params = {
        "accession": accession,
        "result": "read_run",
        "fields": fields,
        "format": "json",
    }
    rows = get_ena_filereport(params, timeout_s=timeout_s, as_json=True) or []
    if not rows:
        raise ValueError(f"ENA returned no records for accession {accession!r}")
    return rows


# ENA's filereport service sometimes answers HTTP 200 with this message in place
# of (part of) the records, intermittently for the same query: the run's files
# exist, the service failed. Read as data, a TSV answer looks like a run without
# FASTQ and a JSON answer does not parse.
ENA_ERROR_MARKER = "ERROR occurred"
FILEREPORT_ATTEMPTS = 4


class EnaServiceError(ValueError):
    """ENA's filereport service answered with an error on every attempt."""


def get_ena_filereport(
    params: dict[str, str],
    *,
    timeout_s: int,
    as_json: bool,
    attempts: int = FILEREPORT_ATTEMPTS,
):
    """GET the filereport service, retrying when it answers with an error.

    Returns the parsed JSON (``as_json``) or the text. Raises
    ``requests.HTTPError`` on a non-2xx status, and ``EnaServiceError`` when
    every attempt carried ENA's error message or, for JSON, did not parse.
    """
    for attempt in range(1, attempts + 1):
        logger.info("ENA filereport: GET %s params=%s", ENA_FILEREPORT_URL, params)
        response = requests.get(ENA_FILEREPORT_URL, params=params, timeout=timeout_s)
        response.raise_for_status()
        text = response.text if isinstance(response.text, str) else ""
        if ENA_ERROR_MARKER not in text:
            if not as_json:
                return text
            try:
                return response.json()
            except ValueError:
                pass
        logger.warning(
            "ENA filereport answered with an error for %s (attempt %d/%d)",
            params.get("accession"),
            attempt,
            attempts,
        )
        if attempt < attempts:
            time.sleep(2 ** (attempt - 1))
    raise EnaServiceError(
        f"ENA's filereport service answered with an error {attempts} times for "
        f"{params.get('accession')!r}; this is the archive's service, not the data: retry later"
    )


ENA_HOST = "www.ebi.ac.uk"


def describe_ena_error(exc: requests.RequestException, accession: str) -> tuple[str, bool]:
    """Say in one line why a request to ENA failed, for the CLI and ``run``.

    Returns the line and whether ENA refused the accession itself (HTTP 400 or
    404: a bad argument, not a failure of the network or of the archive).
    """
    response = exc.response if isinstance(exc, requests.HTTPError) else None
    if response is not None:
        status = response.status_code
        if status in (400, 404):
            detail = _ena_error_message(response)
            return (
                f"ENA refused accession {accession!r} (HTTP {status})"
                + (f": {detail}" if detail else "")
                + ". Check the accession.",
                True,
            )
        return (
            f"ENA answered HTTP {status} for {accession!r}; this is the archive's "
            "service, not the data: retry later.",
            False,
        )
    if isinstance(exc, requests.HTTPError):
        return f"ENA request for {accession!r} failed: {exc}", False
    return (
        f"cannot reach ENA ({ENA_HOST}): {_network_reason(exc)}. Check your "
        "network/proxy (HTTPS_PROXY). Local FASTQs need no network.",
        False,
    )


def _ena_error_message(response: requests.Response) -> str:
    """The ``message`` of ENA's JSON error body, shortened; empty if there is none."""
    try:
        payload = response.json()
    except ValueError:
        return ""
    message = payload.get("message") if isinstance(payload, dict) else None
    if not isinstance(message, str):
        return ""
    # ENA's first sentence names the problem; the rest lists accession patterns.
    message = " ".join(message.split()).split(". ")[0].rstrip(".")
    return message if len(message) <= 160 else message[:157] + "..."


def _network_reason(exc: requests.RequestException) -> str:
    """Name the failure: the requests class, and the urllib3 cause when it adds one."""
    if isinstance(exc, requests.Timeout):
        return f"{type(exc).__name__}: no answer within --timeout-s"
    names = [type(exc).__name__]
    inner = exc.args[0] if exc.args else None
    cause = getattr(inner, "reason", None)
    if cause is not None and type(cause).__name__ not in names:
        names.append(type(cause).__name__)
    return names[0] + (f" ({names[1]})" if len(names) > 1 else "")


def format_size(n_bytes: int) -> str:
    """Bytes as MB, or GB from 1 GB up (decimal units, one decimal)."""
    if n_bytes >= 1_000_000_000:
        return f"{n_bytes / 1e9:.1f} GB"
    return f"{n_bytes / 1e6:.1f} MB"


ENA_BROWSER_XML_URL = "https://www.ebi.ac.uk/ena/browser/api/xml/"
# Sample accessions per XML request; keeps the URL short.
_SAMPLE_XML_BATCH = 50


def query_ena_sample_attributes(
    sample_accessions: list[str],
    *,
    timeout_s: int = 30,
) -> dict[str, dict[str, str]]:
    """Custom attributes (tag -> value) of each sample, from ENA's sample XML.

    The filereport rows carry no sample attributes, yet that is where
    ArrayExpress (``selex cycle`` from the SDRF) and GEO (``round`` from the
    sample characteristics) put the round. ENA's own bookkeeping tags
    (``ENA-FIRST-PUBLIC`` ...) are left out; a repeated tag keeps its first
    value. Samples missing from the response are missing from the result.

    Raises:
        requests.HTTPError on non-2xx; xml.etree.ElementTree.ParseError on a
        malformed response.
    """
    from xml.etree import ElementTree

    def get(batch: list[str]) -> bytes | None:
        url = ENA_BROWSER_XML_URL + ",".join(batch)
        logger.info("query_ena_sample_attributes: GET %s", url)
        response = requests.get(url, timeout=timeout_s)
        if response.status_code == 404 and len(batch) == 1:
            return None  # a sample ENA does not serve (some DDBJ SAMD records)
        response.raise_for_status()
        return response.content

    accessions = sorted({a.strip() for a in sample_accessions if a and a.strip()})
    out: dict[str, dict[str, str]] = {}
    for start in range(0, len(accessions), _SAMPLE_XML_BATCH):
        batch = accessions[start : start + _SAMPLE_XML_BATCH]
        try:
            contents = [get(batch)]
        except requests.HTTPError as exc:
            # One sample ENA does not serve fails the whole batch: ask one by one.
            if exc.response is None or exc.response.status_code != 404:
                raise
            contents = [get([accession]) for accession in batch]
        for content in contents:
            if content is not None:
                _collect_sample_attributes(ElementTree.fromstring(content), set(batch), out)
    return out


def _collect_sample_attributes(root, wanted: set[str], out: dict[str, dict[str, str]]) -> None:
    """Custom attributes of every ``SAMPLE`` under ``root`` whose id is wanted."""
    for sample in root.iter("SAMPLE"):
        attrs: dict[str, str] = {}
        for attribute in sample.iter("SAMPLE_ATTRIBUTE"):
            tag = (attribute.findtext("TAG") or "").strip()
            if tag and not tag.startswith("ENA-"):
                attrs.setdefault(tag, (attribute.findtext("VALUE") or "").strip())
        names = {sample.get("accession", "")}
        names |= {(e.text or "").strip() for e in sample.iter("PRIMARY_ID")}
        names |= {(e.text or "").strip() for e in sample.iter("EXTERNAL_ID")}
        for name in names & wanted:
            out[name] = attrs


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class RunFileInfo:
    """One sequencing run inside a study (one ENA filereport row)."""

    run_accession: str
    read_count: int
    base_count: int
    fastq_size_bytes: list[int]
    fastq_md5: list[str]


@dataclass(frozen=True)
class InspectReport:
    """Result of :func:`inspect_accession`.

    Study-level metadata + per-run file info. ``library_strategy`` /
    ``library_source`` are verbatim SRA strings; do NOT treat as a
    DNA/RNA hint.
    """

    accession: str
    bioproject_id: str | None
    study_title: str
    library_strategy: str
    library_source: str
    runs: list[RunFileInfo]


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------


def split_semicolon_list(value: object) -> list[str]:
    """Parse a semicolon-delimited string from ENA into a clean list.

    ENA returns columns like ``fastq_md5`` as ``"abc;def"`` for paired-end
    runs and ``""`` when absent. Some rows return numeric types; coerce
    defensively.
    """
    if not value:
        return []
    s = str(value)
    return [p for p in (chunk.strip() for chunk in s.split(";")) if p]


def inspect_accession(accession: str, *, timeout_s: int = 30) -> InspectReport:
    """Hit ENA filereport REST for `accession`; return parsed `InspectReport`.

    Accepts study- or run-level accessions. Raises:

    - ``requests.HTTPError`` on non-2xx (network / 404 unknown accession)
    - ``ValueError`` if ENA returns an empty record set
    """
    from selexprep.catalog.filter import is_discovery_only

    if is_discovery_only(accession):
        raise ValueError(
            f"{accession!r} is a discovery-only catalog pointer (non-INSDC: "
            "figshare/zenodo/utexas) and cannot be fetched as raw FASTQ in v0.1. "
            "Only INSDC accessions (PRJNA/PRJDB/PRJEB/SRP/ERP/DRP) are retrievable."
        )

    rows = query_ena_filereport(accession, fields=_ENA_FIELDS, timeout_s=timeout_s)

    runs: list[RunFileInfo] = []
    for row in rows:
        size_strs = split_semicolon_list(row.get("fastq_bytes"))
        sizes: list[int] = []
        for s in size_strs:
            try:
                sizes.append(int(s))
            except ValueError:
                logger.warning("inspect_accession: bad fastq_bytes entry %r in %s", s, accession)
        runs.append(
            RunFileInfo(
                run_accession=str(row.get("run_accession", "")),
                read_count=int(row.get("read_count") or 0),
                base_count=int(row.get("base_count") or 0),
                fastq_size_bytes=sizes,
                fastq_md5=split_semicolon_list(row.get("fastq_md5")),
            )
        )

    first = rows[0]
    return InspectReport(
        accession=accession,
        bioproject_id=(str(first.get("study_accession")) if first.get("study_accession") else None),
        study_title=str(first.get("study_title") or ""),
        library_strategy=str(first.get("library_strategy") or ""),
        library_source=str(first.get("library_source") or ""),
        runs=runs,
    )


def write_inspect_json(report: InspectReport, path: Path) -> None:
    """Write an InspectReport as deterministic JSON (sort_keys + trailing newline).

    Useful for batch / scripted pipelines that consume the inspect
    output downstream of an interactive ``selexprep inspect`` call.
    """
    payload = {
        "accession": report.accession,
        "bioproject_id": report.bioproject_id,
        "study_title": report.study_title,
        "library_strategy": report.library_strategy,
        "library_source": report.library_source,
        "runs": [asdict(r) for r in report.runs],
    }
    text = json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    path.write_text(text, encoding="utf-8")
