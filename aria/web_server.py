"""Zero-dependency local browser server for ARIA (`aria web`).

Exposes a localhost HTTP control plane over ARIA's exact ``OrchestratorAgent``,
``MessageBus``, ``experiment_view.build_snapshot``, and ``init_cli`` modules —
zero duplicated scientific logic, zero new pip dependencies, strict
localhost-by-default security with session token + ``Host``/``Origin``/CSRF
validation, bounded streaming uploads with exclusive writes, and
path-traversal/symlink protection.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass, field
from datetime import datetime, timezone
import hmac
from http import HTTPStatus
from http.cookies import CookieError, SimpleCookie
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import mimetypes
import os
from pathlib import Path
import re
import secrets
import socket
import threading
import time
from typing import Any
from urllib.parse import parse_qs, quote, unquote, urlencode, urlparse
import uuid
import webbrowser

from aria.demo_cli import CHECKPOINT_PLAIN_EXPLANATIONS, stage_builtin_demo_dataset
from aria.init_cli import (
    detect_ollama_models,
    get_provider_status,
    test_provider_connection,
    write_provider_config,
)
from aria.ui.web_app import render_token_login_html, render_web_app_html
from aria.utils.environment_manager import EnvironmentManager, env_manager
from aria.version import __version__

DEFAULT_WEB_HOST = "127.0.0.1"
DEFAULT_WEB_PORT = 8765
MAX_UPLOAD_BYTES = 250 * 1024 * 1024  # 250 MiB safety cap per browser upload
MAX_JSON_BODY_BYTES = 2 * 1024 * 1024  # 2 MiB cap for JSON control-plane payloads
UPLOAD_CHUNK_BYTES = 64 * 1024
MIN_TOKEN_LENGTH = 16
TOKEN_COOKIE_NAME = "aria_web_token"
_LOOPBACK_HOSTS = frozenset({"127.0.0.1", "localhost", "::1"})
_SESSION_ID_RE = re.compile(r"^up-[0-9a-f]{16}$")
_O_NOFOLLOW = getattr(os, "O_NOFOLLOW", 0)
_ALLOWED_MODES = frozenset({"upload", "demo", "geo", "local_path"})
_ALLOWED_BIO_DECLARATIONS = frozenset({"all_independent", "shared_or_paired"})
# Mirrors ``MODALITY_VALIDATION`` keys without importing heavy LLM dependencies at module load.
ALLOWED_DATA_TYPES: tuple[str, ...] = (
    "bulk_RNA",
    "bulk_RNA_raw",
    "scRNA",
    "scATAC",
    "bulk_ATAC",
    "ChIP",
    "CUT_AND_RUN",
    "CUT_AND_TAG",
    "HiC",
)
_APP_CSP = (
    "default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; "
    "img-src 'self' data:; connect-src 'self'; form-action 'self'; "
    "frame-ancestors 'none'; base-uri 'none'"
)
_REPORT_CSP = (
    "default-src 'none'; script-src 'none'; style-src 'unsafe-inline'; "
    "img-src 'self' data: blob:; font-src 'self' data:; connect-src 'none'; "
    "frame-ancestors 'none'; base-uri 'none'; form-action 'none'"
)
_API_CSP = "default-src 'none'; frame-ancestors 'none'"
SAMPLE_SHEET_TEMPLATE = (
    "sample_id,condition,donor_id,batch\n"
    "donor01_ctrl,control,donor01,batch1\n"
    "donor02_ctrl,control,donor02,batch1\n"
    "donor03_ctrl,control,donor03,batch1\n"
    "donor04_treat,treated,donor04,batch1\n"
    "donor05_treat,treated,donor05,batch1\n"
    "donor06_treat,treated,donor06,batch1\n"
)


class PayloadTooLargeError(ValueError):
    """Raised when an uploaded file or JSON request exceeds its byte limit."""


class _ChunkedBodyReader:
    """Bounded streaming decoder for HTTP/1.1 ``Transfer-Encoding: chunked``."""

    def __init__(self, rfile: Any) -> None:
        self._rfile = rfile
        self._chunk_remaining = 0
        self._eof = False

    def read(self, size: int = -1) -> bytes:
        if self._eof or size == 0:
            return b""
        if self._chunk_remaining == 0:
            line = self._rfile.readline(256)
            if not line or not line.endswith(b"\n"):
                raise ValueError("Malformed chunked upload stream.")
            size_token = line.split(b";", 1)[0].strip()
            try:
                chunk_len = int(size_token, 16)
            except ValueError as exc:
                raise ValueError("Invalid chunk size in upload stream.") from exc
            if chunk_len < 0:
                raise ValueError("Negative chunk size in upload stream.")
            if chunk_len == 0:
                for _ in range(64):
                    trailer = self._rfile.readline(1024)
                    if trailer in {b"", b"\r\n", b"\n"}:
                        break
                self._eof = True
                return b""
            self._chunk_remaining = chunk_len
        to_read = self._chunk_remaining if size < 0 else min(size, self._chunk_remaining)
        data = self._rfile.read(to_read)
        if not data:
            raise ValueError("Unexpected EOF inside chunked upload stream.")
        self._chunk_remaining -= len(data)
        if self._chunk_remaining == 0:
            if self._rfile.read(2) != b"\r\n":
                raise ValueError("Missing CRLF terminator after chunk.")
        return data


def is_loopback_host(host: str) -> bool:
    """Return True only for canonical loopback bind addresses."""
    return str(host or "").strip().lower().strip("[]") in _LOOPBACK_HOSTS


def _is_safe_token_chars(tok: str) -> bool:
    return bool(tok) and all(33 <= ord(ch) <= 126 and ch not in {";", ","} for ch in tok)


def _resolve_web_token(explicit_token: str | None = None) -> tuple[str, bool]:
    """Return ``(token, ignored_short_env)`` using a CSPRNG fallback when unset/short."""
    if explicit_token is not None:
        tok = str(explicit_token).strip()
        if len(tok) < MIN_TOKEN_LENGTH or not _is_safe_token_chars(tok):
            raise ValueError(
                f"Explicit web token must be at least {MIN_TOKEN_LENGTH} printable ASCII characters without spaces, ';', or ','."
            )
        return tok, False
    env_tok = os.environ.get("ARIA_WEB_TOKEN", "").strip()
    if len(env_tok) >= MIN_TOKEN_LENGTH and _is_safe_token_chars(env_tok):
        return env_tok, False
    return secrets.token_urlsafe(32), bool(env_tok)


def _parse_host_header(raw_host: str) -> tuple[str, int | None] | None:
    """Parse an HTTP ``Host`` or URL netloc into ``(lowercase_host, port_or_None)``."""
    val = str(raw_host or "").strip().lower()
    if not val or any(ch.isspace() for ch in val) or "/" in val or "@" in val or "\\" in val:
        return None
    if val.startswith("["):
        end = val.find("]")
        if end < 0:
            return None
        hostname = val[1:end]
        rest = val[end + 1 :]
        if not hostname:
            return None
        if not rest:
            return hostname, None
        if rest.startswith(":") and rest[1:].isdigit():
            return hostname, int(rest[1:])
        return None
    if ":" in val:
        hostname, port_s = val.rsplit(":", 1)
        if not hostname or ":" in hostname or not port_s.isdigit():
            return None
        return hostname, int(port_s)
    return val, None


def _is_allowed_host(
    raw_host: str,
    *,
    bind_host: str,
    bound_port: int,
    extra_allowed: tuple[str, ...],
) -> bool:
    """Validate ``Host`` / ``Origin`` / ``Referer`` netloc against DNS rebinding."""
    parsed = _parse_host_header(raw_host)
    if parsed is None:
        return False
    hostname, port = parsed
    effective_port = port if port is not None else 80
    if hostname in _LOOPBACK_HOSTS and effective_port == bound_port:
        return True
    norm_bind = bind_host.strip().lower().strip("[]")
    if norm_bind and norm_bind not in {"0.0.0.0", "::"} and norm_bind not in _LOOPBACK_HOSTS:
        if hostname == norm_bind and effective_port == bound_port:
            return True
    for entry in extra_allowed:
        ep = _parse_host_header(entry)
        if ep is None:
            continue
        ehost, eport = ep
        if eport is not None:
            if hostname == ehost and effective_port == eport:
                return True
        elif hostname == ehost and (port is None or port == bound_port):
            return True
    return False


def _collect_allowed_hosts(
    extra: list[str] | tuple[str, ...] | set[str] | None = None,
) -> tuple[str, ...]:
    items: list[str] = []
    env_val = os.environ.get("ARIA_WEB_ALLOWED_HOSTS", "")
    for part in env_val.split(","):
        cleaned = part.strip()
        if cleaned:
            items.append(cleaned)
    for part in extra or ():
        cleaned = str(part).strip()
        if cleaned:
            items.append(cleaned)
    return tuple(dict.fromkeys(items))


def _open_exclusive(path: Path, flags: int, mode: int = 0o600) -> int:
    """Atomically create a new regular file without overwriting or following symlinks."""
    return os.open(
        str(path),
        os.O_CREAT | os.O_EXCL | flags | _O_NOFOLLOW,
        mode,
    )


def _sanitize_upload_filename(raw_name: str) -> str:
    raw = str(raw_name or "")
    if "\x00" in raw or any(ord(ch) < 32 for ch in raw) or "/" in raw or "\\" in raw:
        raise ValueError(f"Invalid upload filename: {raw_name!r}")
    base = raw.strip()
    if not base or base in {".", ".."} or base.startswith("."):
        raise ValueError(f"Invalid upload filename: {raw_name!r}")
    return base


def _resolve_contained_path(
    root: Path,
    *segments: str,
    expect_dir: bool = False,
    expect_file: bool = False,
) -> Path | None:
    """Resolve ``root / segments`` strictly inside ``root`` while rejecting any symlink."""
    root_res = root.resolve()
    cur = root_res
    for seg in segments:
        if not seg or seg in {".", ".."} or "/" in seg or "\\" in seg or "\x00" in seg:
            return None
        cur = cur / seg
        if cur.is_symlink():
            return None
    resolved = cur.resolve()
    if resolved == root_res or not resolved.is_relative_to(root_res):
        return None
    if expect_dir and not resolved.is_dir():
        return None
    if expect_file and not resolved.is_file():
        return None
    return resolved


def _detect_matrix_samples(file_path: Path) -> list[str]:
    """Inspect a tabular count matrix header and return candidate sample columns."""
    if file_path.suffix.lower() not in {".tsv", ".csv", ".txt"}:
        return []
    try:
        with file_path.open("r", encoding="utf-8", errors="replace") as fh:
            first_line = fh.readline().rstrip("\r\n")
    except OSError:
        return []
    if not first_line:
        return []
    delim = "\t" if "\t" in first_line else ","
    cols = [c.strip().strip('"') for c in next(csv.reader([first_line], delimiter=delim))]
    if len(cols) < 3:
        return []
    # Drop leading gene/feature identifier column and obvious non-sample metadata columns.
    non_sample = {"gene", "genes", "gene_id", "gene_symbol", "symbol", "ensembl", "ensemblid", "feature", "id", ""}
    if cols[0].lower() in non_sample or len(cols) >= 3:
        candidates = [c for c in cols[1:] if c and c.lower() not in non_sample]
    else:
        candidates = [c for c in cols if c]
    return candidates[:200]


@dataclass
class _WebRunRecord:
    run_id: str
    experiment_id: str
    status: str = "starting"
    reproducible_mode: bool = True
    started_unix: float = field(default_factory=time.time)
    report_path: str | None = None
    capsule_zip: str | None = None
    error: str | None = None
    orchestrator: Any = None
    memory: Any = None
    cp1_updates: dict[str, Any] = field(default_factory=dict)
    lock: threading.Lock = field(default_factory=threading.Lock)


class ARIAWebState:
    """Thread-safe manager for browser upload sessions and live ARIA runs."""

    def __init__(
        self,
        *,
        uploads_root: Path | None = None,
        reports_root: Path | None = None,
        config_dir: Path | None = None,
    ):
        self.uploads_root = (uploads_root or (Path.home() / ".aria" / "web_uploads")).expanduser().resolve()
        self.reports_root = (reports_root or (Path.home() / ".aria" / "reports")).expanduser().resolve()
        self.config_dir = config_dir
        self.uploads_root.mkdir(parents=True, exist_ok=True)
        self.reports_root.mkdir(parents=True, exist_ok=True)
        self._runs: dict[str, _WebRunRecord] = {}
        self._upload_sessions: set[str] = set()
        self._lock = threading.Lock()

    def _mint_upload_session(self) -> tuple[str, Path]:
        for _ in range(8):
            sid = f"up-{secrets.token_hex(8)}"
            candidate = self.uploads_root / sid
            try:
                candidate.mkdir(mode=0o700, exist_ok=False)
            except FileExistsError:
                continue
            resolved = candidate.resolve()
            if not resolved.is_relative_to(self.uploads_root) or candidate.is_symlink():
                raise ValueError("Invalid upload session path.")
            with self._lock:
                self._upload_sessions.add(sid)
            return sid, resolved
        raise RuntimeError("Could not allocate a unique upload session directory.")

    def _resolve_upload_session(self, session_id: str) -> Path:
        sid = str(session_id or "").strip()
        if not _SESSION_ID_RE.match(sid):
            raise ValueError("Unknown upload session.")
        with self._lock:
            known = sid in self._upload_sessions
        if not known:
            raise ValueError("Unknown upload session.")
        resolved = _resolve_contained_path(self.uploads_root, sid, expect_dir=True)
        if resolved is None:
            raise ValueError("Unknown upload session.")
        return resolved

    def save_upload(
        self,
        *,
        session_id: str | None,
        filename: str,
        stream: Any,
        content_length: int | None = None,
        max_bytes: int | None = None,
    ) -> dict[str, Any]:
        """Stream an uploaded file into a server-minted session without overwriting."""
        limit = MAX_UPLOAD_BYTES if max_bytes is None else int(max_bytes)
        clean_name = _sanitize_upload_filename(filename)
        if content_length is not None:
            if content_length < 0:
                raise ValueError("Invalid Content-Length header.")
            if content_length > limit:
                raise PayloadTooLargeError(
                    f"File exceeds {limit} byte browser upload limit."
                )

        sid_in = str(session_id or "").strip()
        minted = False
        if sid_in:
            dest_dir = self._resolve_upload_session(sid_in)
            sid = sid_in
        else:
            sid, dest_dir = self._mint_upload_session()
            minted = True

        dest_file = dest_dir / clean_name
        created_file = False
        total = 0
        try:
            fd = _open_exclusive(dest_file, os.O_WRONLY, 0o600)
            created_file = True
            with os.fdopen(fd, "wb") as fh:
                if content_length is not None:
                    while total < content_length:
                        chunk = stream.read(min(UPLOAD_CHUNK_BYTES, content_length - total))
                        if not chunk:
                            raise ValueError(
                                "Upload stream ended before Content-Length bytes were received."
                            )
                        total += len(chunk)
                        if total > limit:
                            raise PayloadTooLargeError(
                                f"File exceeds {limit} byte browser upload limit."
                            )
                        fh.write(chunk)
                else:
                    while True:
                        to_read = min(UPLOAD_CHUNK_BYTES, limit - total + 1)
                        chunk = stream.read(to_read)
                        if not chunk:
                            break
                        total += len(chunk)
                        if total > limit:
                            raise PayloadTooLargeError(
                                f"File exceeds {limit} byte browser upload limit."
                            )
                        fh.write(chunk)
        except BaseException:  # aria: allow-broad-except clean up partial upload file before re-raising
            if created_file:
                try:
                    dest_file.unlink()
                except OSError:
                    pass
            if minted:
                try:
                    dest_dir.rmdir()
                except OSError:
                    pass
                else:
                    with self._lock:
                        self._upload_sessions.discard(sid)
            raise

        detected = _detect_matrix_samples(dest_file)
        return {
            "session_id": sid,
            "filename": clean_name,
            "size_bytes": total,
            "detected_samples": detected,
        }

    def list_reports(self) -> list[dict[str, Any]]:
        if not self.reports_root.is_dir():
            return []
        items: list[dict[str, Any]] = []
        for entry in self.reports_root.iterdir():
            if entry.is_symlink() or not entry.is_dir():
                continue
            html_file = _resolve_contained_path(self.reports_root, entry.name, "report.html", expect_file=True)
            if html_file is None:
                continue
            mtime = html_file.stat().st_mtime
            items.append(
                {
                    "dir_name": entry.name,
                    "updated_unix": mtime,
                    "updated_utc": datetime.fromtimestamp(mtime, tz=timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
                    "report_url": f"/api/reports/{quote(entry.name, safe='')}/report.html",
                    "has_methodology": (entry / "methodology.json").is_file() and not (entry / "methodology.json").is_symlink(),
                    "has_rocrate": (entry / "ro-crate-metadata.json").is_file() and not (entry / "ro-crate-metadata.json").is_symlink(),
                }
            )
        items.sort(key=lambda r: r["updated_unix"], reverse=True)
        return items[:50]

    def resolve_report_file(self, dir_name: str, rel_path: str) -> Path | None:
        base_dir = _resolve_contained_path(self.reports_root, dir_name, expect_dir=True)
        if base_dir is None:
            return None
        parts = [p for p in rel_path.split("/") if p]
        if not parts or rel_path.startswith("/") or "\\" in rel_path:
            return None
        return _resolve_contained_path(base_dir, *parts, expect_file=True)

    def start_run(self, payload: dict[str, Any]) -> dict[str, Any]:
        mode = str(payload.get("mode") or "upload").strip().lower()
        question = str(payload.get("question") or "").strip() or (
            "Compare experimental conditions and report quality-controlled findings."
        )
        reproducible = bool(payload.get("reproducible_mode", True))
        offline_no_llm = bool(payload.get("offline_no_llm", False))
        organism_str = str(payload.get("organism") or "Homo sapiens (hg38)")
        organism, genome = self._parse_organism(organism_str)

        run_id = f"web-{uuid.uuid4().hex[:8]}"
        experiment_id = run_id

        data_dir, extra_ctx, cp1_updates = self._prepare_run_inputs(
            mode=mode,
            run_id=run_id,
            payload=payload,
            question=question,
            organism=organism,
            genome=genome,
        )

        # If no AI provider is configured, fall back cleanly to deterministic mode rather than crashing.
        if not offline_no_llm:
            pstat = get_provider_status(self.config_dir, probe_ollama=False)
            if not pstat.get("ready"):
                offline_no_llm = True

        context: dict[str, Any] = {
            "data_dir": str(data_dir),
            "user_question": question,
            "reproducible_mode": reproducible,
            "zero_llm_replay": offline_no_llm,
            "enable_hypotheses": False,
            **extra_ctx,
        }

        rec = _WebRunRecord(
            run_id=run_id,
            experiment_id=experiment_id,
            status="starting",
            reproducible_mode=reproducible,
            cp1_updates=cp1_updates,
        )
        with self._lock:
            self._runs[run_id] = rec

        worker = threading.Thread(
            target=self._launch_orchestrator_thread,
            args=(rec, context),
            daemon=True,
        )
        worker.start()
        return {"run_id": run_id, "experiment_id": experiment_id, "status": "starting"}

    @staticmethod
    def _parse_organism(label: str) -> tuple[str, str]:
        if "(" in label and label.endswith(")"):
            org, gen = label.rsplit("(", 1)
            return org.strip(), gen[:-1].strip()
        return "Homo sapiens", "hg38"

    def _prepare_run_inputs(
        self,
        *,
        mode: str,
        run_id: str,
        payload: dict[str, Any],
        question: str,
        organism: str,
        genome: str,
    ) -> tuple[Path, dict[str, Any], dict[str, Any]]:
        if mode == "demo":
            scenario = str(payload.get("demo_scenario") or "independent_donors")
            staged = stage_builtin_demo_dataset(self.uploads_root / f"{run_id}_demo", scenario=scenario)
            sample_sheet = [{"sample_id": sid, **m} for sid, m in staged["sample_metadata"].items()]
            extra = {
                "comparisons": staged["comparisons"],
                "library_types": {staged["counts_path"]: "bulk_RNA"},
                "geo_metadata": {
                    "accession": f"DEMO-{scenario.upper()}",
                    "data_type": "bulk_RNA",
                    "organism": "Homo sapiens",
                    "inferred_design": {
                        "source": f"Built-in ARIA demo ({staged['title']})",
                        "confidence": "high",
                        "reasoning": staged["question"],
                        "organism": "Homo sapiens",
                        "genome": "hg38",
                        "groups": staged["groups"],
                        "main_factor": staged["condition_col"],
                        "condition_col": staged["condition_col"],
                        "replicate_col": staged["replicate_col"],
                        "pseudobulk": {
                            "condition_col": staged["condition_col"],
                            "replicate_col": staged["replicate_col"],
                            "comparisons": staged["comparisons"],
                        },
                        "sample_sheet": sample_sheet,
                        "covariates": [],
                        "confounded_covariates": [],
                        "unresolved_confounding": False,
                    },
                },
            }
            cp1 = {
                "organism": "Homo sapiens",
                "genome": "hg38",
                "condition_col": staged["condition_col"],
                "replicate_col": staged["replicate_col"],
                "comparisons": staged["comparisons"],
                "sample_ids": staged["sample_ids"],
                "sample_metadata": staged["sample_metadata"],
            }
            return Path(staged["data_dir"]), extra, cp1

        if mode == "geo":
            acc = str(payload.get("geo_accession") or "").strip().upper()
            if not acc:
                raise ValueError("GEO accession is required.")
            from aria.connectors.geo_connector import GEOConnector

            conn = GEOConnector()
            dl_dir, geo_meta = conn.download(acc)
            return Path(dl_dir), {"geo_metadata": geo_meta}, {}

        if mode == "local_path":
            raw_path = str(payload.get("local_path") or "").strip()
            p = Path(raw_path).expanduser().resolve()
            if not p.exists():
                raise ValueError(f"Local path does not exist: {p}")
            return (p if p.is_dir() else p.parent), {}, {}

        if mode not in _ALLOWED_MODES:
            raise ValueError(f"Unsupported run mode: {mode!r}")

        # Default: mode == "upload"
        sid = str(payload.get("session_id") or "").strip()
        if not sid:
            raise ValueError("Upload session not found; please drop a file first.")
        up_dir = self._resolve_upload_session(sid)

        raw_data_type = str(payload.get("data_type") or "").strip()
        if raw_data_type and raw_data_type not in ALLOWED_DATA_TYPES:
            raise ValueError(
                f"Unsupported data_type {raw_data_type!r}; expected one of: {', '.join(ALLOWED_DATA_TYPES)}."
            )

        raw_sample_rows = payload.get("sample_rows")
        if raw_sample_rows is not None and not isinstance(raw_sample_rows, list):
            raise ValueError("sample_rows must be a list of objects.")
        sample_rows = raw_sample_rows or []

        extra_ctx: dict[str, Any] = {}
        cp1_updates: dict[str, Any] = {}
        if raw_data_type:
            extra_ctx["data_type"] = raw_data_type
        if sample_rows:
            extra_ctx, cp1_updates = self._build_upload_sample_sheet(
                sid=sid,
                up_dir=up_dir,
                sample_rows=sample_rows,
                data_type=raw_data_type,
                payload=payload,
                question=question,
                organism=organism,
                genome=genome,
            )
        return up_dir, extra_ctx, cp1_updates

    @staticmethod
    def _build_upload_sample_sheet(
        *,
        sid: str,
        up_dir: Path,
        sample_rows: list[Any],
        data_type: str,
        payload: dict[str, Any],
        question: str,
        organism: str,
        genome: str,
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        if not data_type:
            raise ValueError("Explicit data_type (assay modality) is required when submitting sample_rows.")

        included_rows: list[dict[str, str]] = []
        excluded_rows: list[dict[str, str]] = []
        missing_sid_idx: list[int] = []
        missing_cond_ids: list[str] = []
        missing_reason_ids: list[str] = []
        seen_ids: set[str] = set()
        dup_ids: list[str] = []

        for idx, row in enumerate(sample_rows, start=1):
            if not isinstance(row, dict):
                raise ValueError(f"sample_rows entry #{idx} must be an object.")
            sample_id = str(row.get("sample_id") or "").strip()
            if not sample_id:
                missing_sid_idx.append(idx)
                continue
            if sample_id in seen_ids:
                dup_ids.append(sample_id)
            seen_ids.add(sample_id)
            cond = str(row.get("condition") or "").strip()
            donor = str(row.get("donor_id") or "").strip()
            batch = str(row.get("batch") or "").strip()
            excluded = bool(row.get("excluded", False))
            exclude_reason = str(row.get("exclude_reason") or "").strip()
            if excluded:
                if not exclude_reason:
                    missing_reason_ids.append(sample_id)
                else:
                    excluded_rows.append(
                        {
                            "sample_id": sample_id,
                            "condition": cond,
                            "donor_id": donor,
                            "batch": batch,
                            "exclude_reason": exclude_reason,
                        }
                    )
                continue
            if not cond:
                missing_cond_ids.append(sample_id)
                continue
            included_rows.append(
                {
                    "sample_id": sample_id,
                    "condition": cond,
                    "donor_id": donor,
                    "batch": batch,
                }
            )

        if missing_sid_idx:
            raise ValueError(f"Missing sample_id on sample_rows row(s): {missing_sid_idx}.")
        if dup_ids:
            raise ValueError(f"Duplicate sample_id(s) in sample_rows: {', '.join(sorted(set(dup_ids)))}.")
        if missing_reason_ids:
            raise ValueError(
                f"Excluded sample(s) require a non-empty exclude_reason: {', '.join(missing_reason_ids)}."
            )
        if missing_cond_ids:
            raise ValueError(
                f"Missing condition on non-excluded sample(s): {', '.join(missing_cond_ids)}."
            )
        if not included_rows:
            raise ValueError("At least one non-excluded sample row is required.")

        bio_decl = str(payload.get("biological_unit_declaration") or "").strip()
        if bio_decl and bio_decl not in _ALLOWED_BIO_DECLARATIONS:
            raise ValueError(f"Invalid biological_unit_declaration: {bio_decl!r}.")
        design_confirmed = payload.get("design_confirmed") is True

        missing_donor_ids = [r["sample_id"] for r in included_rows if not r["donor_id"]]
        if missing_donor_ids:
            if bio_decl == "all_independent" and design_confirmed:
                for r in included_rows:
                    if not r["donor_id"]:
                        r["donor_id"] = r["sample_id"]
                donor_id_source = "user_declared_all_independent"
            else:
                raise ValueError(
                    f"Missing donor_id on included sample(s): {', '.join(missing_donor_ids)}. "
                    "Provide an explicit donor_id on every row or explicitly declare "
                    "biological_unit_declaration='all_independent' with design_confirmed=True."
                )
        elif bio_decl == "all_independent" and design_confirmed:
            donor_id_source = "user_declared_all_independent"
        else:
            donor_id_source = "user_provided"

        if bio_decl == "all_independent":
            unique_donors = {r["donor_id"] for r in included_rows}
            if len(unique_donors) < len(included_rows):
                raise ValueError(
                    "biological_unit_declaration='all_independent' conflicts with shared donor_id values; "
                    "declare 'shared_or_paired' instead."
                )

        groups: dict[str, list[str]] = {}
        smeta: dict[str, dict[str, str]] = {}
        has_batch = any(r["batch"] for r in included_rows)
        for r in included_rows:
            s = r["sample_id"]
            c = r["condition"]
            d = r["donor_id"]
            groups.setdefault(c, []).append(s)
            meta_row = {"condition": c, "donor_id": d}
            if has_batch and r["batch"]:
                meta_row["batch"] = r["batch"]
            smeta[s] = meta_row

        raw_comps = payload.get("comparisons")
        if not isinstance(raw_comps, list) or not raw_comps:
            raise ValueError("Explicit directed contrast (test vs reference) is required.")
        comps: list[list[str]] = []
        for pair in raw_comps:
            if not isinstance(pair, (list, tuple)) or len(pair) != 2:
                raise ValueError("Explicit directed contrast (test vs reference) is required.")
            test_g = str(pair[0] or "").strip()
            ref_g = str(pair[1] or "").strip()
            if not test_g or not ref_g:
                raise ValueError("Explicit directed contrast (test vs reference) is required.")
            if test_g == ref_g:
                raise ValueError(f"Explicit directed contrast requires distinct groups (got {test_g!r} vs {ref_g!r}).")
            if test_g not in groups or ref_g not in groups:
                raise ValueError(
                    f"Contrast references unknown group(s): {test_g!r} vs {ref_g!r}. "
                    f"Known groups: {', '.join(sorted(groups))}."
                )
            comps.append([test_g, ref_g])

        sheet_path = up_dir / "sample_sheet.csv"
        if sheet_path.is_symlink() or sheet_path.exists():
            raise FileExistsError(
                "sample_sheet.csv already exists in this upload session. "
                "Start a new upload session without duplicating sample_sheet.csv."
            )
        fd = _open_exclusive(sheet_path, os.O_WRONLY, 0o600)
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as fh:
            cols = ["sample_id", "condition", "donor_id"] + (["batch"] if has_batch else [])
            writer = csv.DictWriter(fh, fieldnames=cols)
            writer.writeheader()
            for r in included_rows:
                row_out = {
                    "sample_id": r["sample_id"],
                    "condition": r["condition"],
                    "donor_id": r["donor_id"],
                }
                if has_batch:
                    row_out["batch"] = r["batch"]
                writer.writerow(row_out)

        extra_ctx: dict[str, Any] = {
            "data_type": data_type,
            "comparisons": comps,
            "donor_id_source": donor_id_source,
            "biological_unit_declaration": bio_decl or None,
            "design_confirmed": design_confirmed,
            "excluded_samples": excluded_rows,
            "geo_metadata": {
                "accession": f"UPLOAD-{sid}",
                "data_type": data_type,
                "organism": organism,
                "inferred_design": {
                    "source": "Browser sample sheet",
                    "confidence": "high",
                    "reasoning": question,
                    "organism": organism,
                    "genome": genome,
                    "groups": groups,
                    "main_factor": "condition",
                    "condition_col": "condition",
                    "replicate_col": "donor_id",
                    "donor_id_source": donor_id_source,
                    "biological_unit_declaration": bio_decl or None,
                    "design_confirmed": design_confirmed,
                    "excluded_samples": excluded_rows,
                    "sample_sheet": [{"sample_id": k, **v} for k, v in smeta.items()],
                    "covariates": ["batch"] if has_batch else [],
                    "confounded_covariates": [],
                    "unresolved_confounding": False,
                },
            },
        }
        cp1_updates: dict[str, Any] = {
            "organism": organism,
            "genome": genome,
            "data_type": data_type,
            "condition_col": "condition",
            "replicate_col": "donor_id",
            "donor_id_source": donor_id_source,
            "excluded_samples": excluded_rows,
            "comparisons": comps,
            "sample_ids": [r["sample_id"] for r in included_rows],
            "sample_metadata": smeta,
        }
        return extra_ctx, cp1_updates

    def _launch_orchestrator_thread(self, rec: _WebRunRecord, context: dict[str, Any]) -> None:
        from aria.agents.orchestrator_agent import OrchestratorAgent
        from aria.memory.memory import ARIAMemory

        try:
            mem_db = self.uploads_root / f"{rec.run_id}_memory.sqlite"
            memory = ARIAMemory(db_path=str(mem_db))
            orch = OrchestratorAgent(memory)
            with rec.lock:
                rec.memory = memory
                rec.orchestrator = orch
            started = orch.run(rec.experiment_id, context)
            if started.get("status") != "started":
                with rec.lock:
                    rec.status = "error"
                    rec.error = f"Orchestrator failed to start: {started!r}"
                return
            audit_res = orch.run_audit(rec.experiment_id)
            if isinstance(audit_res, dict) and audit_res.get("status") == "error":
                with rec.lock:
                    rec.status = "error"
                    rec.error = str(audit_res.get("message") or audit_res)
                return
            with rec.lock:
                rec.status = "running"
        except Exception as exc:  # aria: allow-broad-except surface background launch failure cleanly in web UI
            with rec.lock:
                rec.status = "error"
                rec.error = str(exc)

    def get_run_state(self, run_id: str) -> dict[str, Any] | None:
        with self._lock:
            rec = self._runs.get(run_id)
        if rec is None:
            return None

        from aria.bus.message_bus import bus
        from aria.headless import _find_report_on_disk
        from aria.runtime.experiment_view import build_snapshot

        snap = build_snapshot(rec.experiment_id)
        pending_msgs = [
            m
            for m in bus.get_pending_checkpoints(experiment_id=rec.experiment_id)
            if not m.payload.get("resolved")
        ]
        pending_cp: dict[str, Any] | None = None
        if pending_msgs:
            msg = pending_msgs[0]
            cp_num = msg.payload.get("checkpoint", "?")
            if cp_num == 1 and rec.cp1_updates:
                exp_ctx = msg.payload.get("context", {}).get("exp_context")
                if isinstance(exp_ctx, dict):
                    exp_ctx.update(rec.cp1_updates)
            title = snap.pending_checkpoint.title if snap.pending_checkpoint else f"Checkpoint {cp_num}"
            pending_cp = {
                "message_id": msg.id,
                "number": cp_num,
                "title": title,
                "guide": CHECKPOINT_PLAIN_EXPLANATIONS.get(cp_num, ""),
                "question": str(msg.payload.get("question") or ""),
                "options": list(msg.payload.get("options") or ["Continue", "Cancel"]),
            }

        report_path = rec.report_path or snap.report_path or _find_report_on_disk(
            rec.experiment_id,
            reproducible_mode=rec.reproducible_mode,
            min_mtime=rec.started_unix - 5.0,
            reports_root=self.reports_root,
        )
        if report_path:
            with rec.lock:
                rec.report_path = report_path
                if rec.status not in {"cancelled", "blocked", "error"}:
                    rec.status = "completed"

        report_url: str | None = None
        capsule_url: str | None = None
        if report_path and Path(report_path).is_file():
            rdir_name = Path(report_path).parent.name
            report_url = f"/api/reports/{quote(rdir_name, safe='')}/report.html"
            capsule_url = f"/api/runs/{quote(rec.run_id, safe='')}/capsule.zip"

        status = rec.status
        if status == "running" and pending_cp is not None:
            status = "awaiting_checkpoint"

        raw_events = list(snap.agent_progress or [])
        if not raw_events and snap.last_status is not None:
            raw_events = [snap.last_status]
        events = [
            {"sender": ev.sender, "text": ev.text, "progress": ev.progress}
            for ev in raw_events[-30:]
        ]
        ledger = [
            {
                "node_id": n.node_id,
                "label": n.label,
                "status": n.status,
            }
            for n in (snap.ledger or [])
        ]
        return {
            "run_id": rec.run_id,
            "experiment_id": rec.experiment_id,
            "status": status,
            "phase": snap.phase,
            "progress": float(snap.progress or 0.0),
            "pending_checkpoint": pending_cp,
            "events": events,
            "ledger": ledger,
            "report_url": report_url,
            "capsule_url": capsule_url,
            "error": rec.error,
        }

    def resolve_checkpoint(self, run_id: str, *, message_id: str, decision: str) -> dict[str, Any]:
        with self._lock:
            rec = self._runs.get(run_id)
        if rec is None or rec.orchestrator is None:
            raise KeyError(f"Unknown or uninitialized run: {run_id}")
        res = rec.orchestrator.on_checkpoint_resolved(
            message_id=message_id,
            user_decision=decision,
            experiment_id=rec.experiment_id,
        )
        if res.get("status") == "cancelled":
            with rec.lock:
                is_block = "resolve confounding" in decision.lower() or "sample sheet" in decision.lower()
                rec.status = "blocked" if is_block else "cancelled"
            if rec.memory is not None:
                try:
                    rec.memory.close()
                except OSError:
                    pass
        return {"status": str(res.get("status") or "ok")}

    def build_capsule_for_run(self, run_id: str) -> Path | None:
        with self._lock:
            rec = self._runs.get(run_id)
        if rec is None or not rec.report_path:
            return None
        rdir = Path(rec.report_path).parent
        if not rdir.is_dir():
            return None
        if rec.capsule_zip and Path(rec.capsule_zip).is_file():
            return Path(rec.capsule_zip)
        from aria.agents.narrative.ledger_export import write_reproducible_capsule

        out_zip = self.uploads_root / f"{run_id}_capsule.zip"
        write_reproducible_capsule(rdir, out_zip)
        with rec.lock:
            rec.capsule_zip = str(out_zip)
        return out_zip


class _ARIAWebHandler(BaseHTTPRequestHandler):
    """Hardened HTTP handler for ``aria web``."""

    web_state: ARIAWebState
    auth_token: str
    bind_host: str
    require_auth_all: bool
    allowed_hosts: tuple[str, ...]
    app_html_bytes: bytes

    def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
        return  # Keep terminal clean unless debugging

    def _bound_port(self) -> int:
        return int(self.server.server_address[1])

    def _send_security_headers(self, *, csp: str | None = None, no_store: bool = False) -> None:
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("X-Frame-Options", "DENY")
        if csp:
            self.send_header("Content-Security-Policy", csp)
        if no_store:
            self.send_header("Cache-Control", "no-store")

    def _send_json(self, payload: Any, status: int = HTTPStatus.OK, *, extra_headers: dict[str, str] | None = None) -> None:
        body = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self._send_security_headers(csp=_API_CSP, no_store=True)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        for k, v in (extra_headers or {}).items():
            self.send_header(k, v)
        self.end_headers()
        self.wfile.write(body)

    def _send_html(
        self,
        body: bytes | str,
        *,
        status: int = HTTPStatus.OK,
        csp: str = _APP_CSP,
        extra_headers: dict[str, str] | None = None,
    ) -> None:
        raw = body.encode("utf-8") if isinstance(body, str) else body
        self.send_response(status)
        self._send_security_headers(csp=csp, no_store=True)
        self.send_header("Content-Type", "text/html; charset=utf-8")
        self.send_header("Content-Length", str(len(raw)))
        for k, v in (extra_headers or {}).items():
            self.send_header(k, v)
        self.end_headers()
        self.wfile.write(raw)

    def _send_redirect(self, location: str, *, status: int = HTTPStatus.FOUND, set_cookie: bool = False) -> None:
        self.send_response(status)
        self._send_security_headers(no_store=True)
        if set_cookie:
            self.send_header("Set-Cookie", self._build_auth_cookie())
        self.send_header("Location", location)
        self.send_header("Content-Length", "0")
        self.end_headers()

    def _build_auth_cookie(self) -> str:
        return f"{TOKEN_COOKIE_NAME}={self.auth_token}; HttpOnly; SameSite=Strict; Path=/"

    def _token_matches(self, candidate: str) -> bool:
        if not candidate:
            return False
        return hmac.compare_digest(candidate.encode("utf-8"), self.auth_token.encode("utf-8"))

    def _has_valid_header_token(self) -> bool:
        tok = (self.headers.get("X-ARIA-Token") or "").strip()
        return self._token_matches(tok)

    def _has_valid_get_auth(self) -> bool:
        if self._has_valid_header_token():
            return True
        auth = (self.headers.get("Authorization") or "").strip()
        if auth.lower().startswith("bearer "):
            if self._token_matches(auth[7:].strip()):
                return True
        raw_cookie = self.headers.get("Cookie")
        if raw_cookie:
            jar = SimpleCookie()
            try:
                jar.load(raw_cookie)
            except CookieError:
                return False
            morsel = jar.get(TOKEN_COOKIE_NAME)
            if morsel is not None and self._token_matches(morsel.value.strip()):
                return True
        return False

    def _check_host_and_origin(self, *, is_post: bool) -> bool:
        def _reject(msg: str) -> bool:
            if is_post:
                self.close_connection = True
            self._send_json({"error": msg}, HTTPStatus.FORBIDDEN)
            return False

        host_hdr = self.headers.get("Host") or ""
        if not _is_allowed_host(
            host_hdr,
            bind_host=self.bind_host,
            bound_port=self._bound_port(),
            extra_allowed=self.allowed_hosts,
        ):
            return _reject("Forbidden Host header.")

        origin = self.headers.get("Origin")
        if origin is not None:
            parsed_origin = urlparse(origin.strip())
            if parsed_origin.scheme not in {"http", "https"} or not _is_allowed_host(
                parsed_origin.netloc,
                bind_host=self.bind_host,
                bound_port=self._bound_port(),
                extra_allowed=self.allowed_hosts,
            ):
                return _reject("Forbidden Origin header.")
        elif is_post:
            referer = self.headers.get("Referer")
            if referer is not None:
                parsed_ref = urlparse(referer.strip())
                if parsed_ref.scheme not in {"http", "https"} or not _is_allowed_host(
                    parsed_ref.netloc,
                    bind_host=self.bind_host,
                    bound_port=self._bound_port(),
                    extra_allowed=self.allowed_hosts,
                ):
                    return _reject("Forbidden Referer header.")
        return True

    def _parse_content_length(self) -> int | None:
        raw = self.headers.get("Content-Length")
        if raw is None or not raw.strip():
            return None
        try:
            length = int(raw.strip())
        except ValueError as exc:
            raise ValueError("Invalid Content-Length header.") from exc
        if length < 0:
            raise ValueError("Invalid Content-Length header.")
        return length

    def _read_bounded_body(self, max_bytes: int) -> bytes:
        length = self._parse_content_length()
        if length is None:
            return b""
        if length > max_bytes:
            self.close_connection = True
            raise PayloadTooLargeError(f"Request body exceeds {max_bytes} byte limit.")
        return self.rfile.read(length) if length > 0 else b""

    def _read_json(self) -> dict[str, Any]:
        raw = self._read_bounded_body(MAX_JSON_BODY_BYTES)
        if not raw:
            return {}
        try:
            parsed = json.loads(raw.decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError) as exc:
            raise ValueError(f"Invalid JSON payload: {exc}") from exc
        if not isinstance(parsed, dict):
            raise ValueError("JSON object expected.")
        return parsed

    def _handle_token_query_bootstrap(self, parsed: Any) -> bool:
        qs = parse_qs(parsed.query, keep_blank_values=True)
        if "token" not in qs:
            return False
        presented = (qs.get("token") or [""])[-1].strip()
        if self._token_matches(presented):
            remaining = {k: v for k, v in qs.items() if k != "token"}
            clean_query = urlencode(remaining, doseq=True)
            target = parsed.path + (f"?{clean_query}" if clean_query else "")
            if not target.startswith("/") or target.startswith("//") or target.startswith("/\\"):
                target = "/"
            self._send_redirect(target, status=HTTPStatus.FOUND, set_cookie=True)
            return True
        if parsed.path in {"/", "/index.html"}:
            self._send_html(
                render_token_login_html(__version__, error="Invalid access token."),
                status=HTTPStatus.UNAUTHORIZED,
            )
        else:
            self._send_json({"error": "Invalid authentication token."}, HTTPStatus.UNAUTHORIZED)
        return True

    def do_GET(self) -> None:  # noqa: N802
        if not self._check_host_and_origin(is_post=False):
            return
        parsed = urlparse(self.path)
        path = parsed.path
        if self._handle_token_query_bootstrap(parsed):
            return
        if self.require_auth_all and not self._has_valid_get_auth():
            if path in {"/", "/index.html"}:
                self._send_html(render_token_login_html(__version__), status=HTTPStatus.UNAUTHORIZED)
            else:
                self._send_json({"error": "Authentication required."}, HTTPStatus.UNAUTHORIZED)
            return

        state = self.web_state
        if path in {"/", "/index.html"}:
            self._send_html(self.app_html_bytes, status=HTTPStatus.OK, csp=_APP_CSP)
            return

        if path == "/api/status":
            envs = env_manager.check_environments()
            image_kind = EnvironmentManager.sealed_image_kind()
            self._send_json(
                {
                    "version": __version__,
                    "provider": get_provider_status(state.config_dir, probe_ollama=True),
                    "environments": envs,
                    "image_kind": image_kind,
                    "bulk_rna_ready": bool(envs.get("rna", False) or image_kind == "bulk"),
                }
            )
            return

        if path == "/api/settings/ollama":
            qs = parse_qs(parsed.query)
            base = (qs.get("api_base") or [""])[0]
            self._send_json(detect_ollama_models(base or "http://localhost:11434"))
            return

        if path == "/api/sample-sheet-template":
            body = SAMPLE_SHEET_TEMPLATE.encode("utf-8")
            self.send_response(HTTPStatus.OK)
            self._send_security_headers(csp=_API_CSP, no_store=True)
            self.send_header("Content-Type", "text/csv; charset=utf-8")
            self.send_header("Content-Disposition", 'attachment; filename="sample_sheet_template.csv"')
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
            return

        if path == "/api/reports":
            self._send_json({"reports": state.list_reports()})
            return

        if path.startswith("/api/reports/"):
            rest = unquote(path[len("/api/reports/") :])
            parts = rest.split("/", 1)
            if len(parts) != 2:
                self._send_json({"error": "Invalid report path"}, HTTPStatus.BAD_REQUEST)
                return
            target = state.resolve_report_file(parts[0], parts[1])
            if target is None:
                self._send_json({"error": "Report file not found"}, HTTPStatus.NOT_FOUND)
                return
            ctype, _ = mimetypes.guess_type(str(target))
            data = target.read_bytes()
            self.send_response(HTTPStatus.OK)
            csp = _REPORT_CSP if (ctype == "text/html" or target.suffix.lower() in {".html", ".htm"}) else _API_CSP
            self._send_security_headers(csp=csp, no_store=True)
            self.send_header("Content-Type", ctype or "application/octet-stream")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
            return

        if path.startswith("/api/runs/") and path.endswith("/capsule.zip"):
            run_id = unquote(path[len("/api/runs/") : -len("/capsule.zip")])
            zpath = state.build_capsule_for_run(run_id)
            if zpath is None or not zpath.is_file():
                self._send_json({"error": "Capsule not ready"}, HTTPStatus.NOT_FOUND)
                return
            data = zpath.read_bytes()
            safe_dl = re.sub(r"[^A-Za-z0-9._-]", "_", run_id)
            self.send_response(HTTPStatus.OK)
            self._send_security_headers(csp=_API_CSP, no_store=True)
            self.send_header("Content-Type", "application/zip")
            self.send_header("Content-Disposition", f'attachment; filename="{safe_dl}_capsule.zip"')
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
            return

        if path.startswith("/api/runs/"):
            run_id = unquote(path[len("/api/runs/") :].strip("/"))
            rstate = state.get_run_state(run_id)
            if rstate is None:
                self._send_json({"error": "Run not found"}, HTTPStatus.NOT_FOUND)
                return
            self._send_json(rstate)
            return

        self._send_json({"error": "Not found"}, HTTPStatus.NOT_FOUND)

    def _handle_auth_login(self) -> None:
        ctype = (self.headers.get("Content-Type") or "").split(";", 1)[0].strip().lower()
        try:
            raw = self._read_bounded_body(4096)
        except PayloadTooLargeError as exc:
            self._send_json({"error": str(exc)}, HTTPStatus.REQUEST_ENTITY_TOO_LARGE)
            return
        except ValueError as exc:
            self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
            return

        is_json = ctype == "application/json"
        if is_json:
            try:
                parsed = json.loads(raw.decode("utf-8") or "{}")
            except (UnicodeDecodeError, json.JSONDecodeError) as exc:
                self._send_json({"error": f"Invalid JSON payload: {exc}"}, HTTPStatus.BAD_REQUEST)
                return
            presented = str(parsed.get("token") or "").strip() if isinstance(parsed, dict) else ""
        else:
            qs = parse_qs(raw.decode("utf-8", errors="replace"), keep_blank_values=True)
            presented = (qs.get("token") or [""])[-1].strip()

        if not self._token_matches(presented):
            if is_json:
                self._send_json({"error": "Invalid authentication token."}, HTTPStatus.UNAUTHORIZED)
            else:
                self._send_html(
                    render_token_login_html(__version__, error="Invalid access token."),
                    status=HTTPStatus.UNAUTHORIZED,
                )
            return

        if is_json:
            self._send_json({"ok": True}, extra_headers={"Set-Cookie": self._build_auth_cookie()})
        else:
            self._send_redirect("/", status=HTTPStatus.SEE_OTHER, set_cookie=True)

    def _handle_upload_post(self, parsed: Any) -> None:
        ctype = (self.headers.get("Content-Type") or "").split(";", 1)[0].strip().lower()
        if ctype in {"application/json", "multipart/form-data"}:
            self.close_connection = True
            self._send_json(
                {"error": "Raw binary upload (application/octet-stream) is required; base64 JSON uploads are not accepted."},
                HTTPStatus.UNSUPPORTED_MEDIA_TYPE,
            )
            return

        qs = parse_qs(parsed.query, keep_blank_values=False)
        filename = (qs.get("filename") or [unquote(self.headers.get("X-ARIA-Filename") or "")])[0]
        session_id = (qs.get("session_id") or [self.headers.get("X-ARIA-Session-Id") or ""])[0].strip() or None

        transfer_enc = (self.headers.get("Transfer-Encoding") or "").strip().lower()
        try:
            content_length = self._parse_content_length()
        except ValueError as exc:
            self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
            return

        if transfer_enc and content_length is not None:
            self.close_connection = True
            self._send_json(
                {"error": "Specify either Content-Length or Transfer-Encoding, not both."},
                HTTPStatus.BAD_REQUEST,
            )
            return
        if transfer_enc:
            if transfer_enc != "chunked":
                self.close_connection = True
                self._send_json(
                    {"error": f"Unsupported Transfer-Encoding: {transfer_enc}."},
                    HTTPStatus.NOT_IMPLEMENTED,
                )
                return
            stream: Any = _ChunkedBodyReader(self.rfile)
        elif content_length is None:
            self.close_connection = True
            self._send_json({"error": "Content-Length header is required."}, HTTPStatus.LENGTH_REQUIRED)
            return
        else:
            stream = self.rfile

        try:
            res = self.web_state.save_upload(
                session_id=session_id,
                filename=filename,
                stream=stream,
                content_length=content_length,
            )
            self._send_json(res)
        except PayloadTooLargeError as exc:
            self.close_connection = True
            self._send_json({"error": str(exc)}, HTTPStatus.REQUEST_ENTITY_TOO_LARGE)
        except FileExistsError as exc:
            self.close_connection = True
            self._send_json({"error": f"File already exists in this upload session: {exc.filename or filename}"}, HTTPStatus.CONFLICT)
        except ValueError as exc:
            self.close_connection = True
            self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
        except Exception as exc:  # aria: allow-broad-except return structured HTTP 500 JSON instead of dropping connection
            self.close_connection = True
            self._send_json({"error": str(exc)}, HTTPStatus.INTERNAL_SERVER_ERROR)

    def do_POST(self) -> None:  # noqa: N802
        if not self._check_host_and_origin(is_post=True):
            return
        parsed = urlparse(self.path)
        path = parsed.path
        if path == "/api/auth/login":
            self._handle_auth_login()
            return
        if not self._has_valid_header_token():
            self.close_connection = True
            self._send_json({"error": "Missing or invalid X-ARIA-Token header."}, HTTPStatus.FORBIDDEN)
            return
        if path == "/api/uploads":
            self._handle_upload_post(parsed)
            return

        try:
            body = self._read_json()
        except PayloadTooLargeError as exc:
            self._send_json({"error": str(exc)}, HTTPStatus.REQUEST_ENTITY_TOO_LARGE)
            return
        except ValueError as exc:
            self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
            return

        state = self.web_state
        try:
            if path == "/api/settings/provider":
                saved = write_provider_config(
                    str(body.get("provider") or "offline"),
                    model=body.get("model"),
                    api_key=body.get("api_key"),
                    api_base=body.get("api_base"),
                    config_dir=state.config_dir,
                )
                test_res = (
                    test_provider_connection(state.config_dir)
                    if body.get("test_connection", False)
                    else None
                )
                self._send_json({"saved": saved, "test": test_res})
                return

            if path == "/api/runs/start":
                res = state.start_run(body)
                self._send_json(res)
                return

            if path.startswith("/api/runs/") and path.endswith("/checkpoint"):
                run_id = unquote(path[len("/api/runs/") : -len("/checkpoint")])
                res = state.resolve_checkpoint(
                    run_id,
                    message_id=str(body.get("message_id") or ""),
                    decision=str(body.get("decision") or ""),
                )
                self._send_json(res)
                return

            self._send_json({"error": "Not found"}, HTTPStatus.NOT_FOUND)
        except FileExistsError as exc:
            self._send_json({"error": str(exc)}, HTTPStatus.CONFLICT)
        except (ValueError, KeyError, FileNotFoundError) as exc:
            self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
        except Exception as exc:  # aria: allow-broad-except return structured HTTP 500 JSON instead of dropping connection
            self._send_json({"error": str(exc)}, HTTPStatus.INTERNAL_SERVER_ERROR)


class _IPv6ThreadingHTTPServer(ThreadingHTTPServer):
    address_family = socket.AF_INET6


def _make_handler(
    state: ARIAWebState,
    *,
    auth_token: str,
    bind_host: str,
    require_auth_all: bool,
    allowed_hosts: tuple[str, ...],
) -> type[BaseHTTPRequestHandler]:
    app_html_bytes = render_web_app_html(__version__, auth_token=auth_token).encode("utf-8")
    return type(
        "_BoundARIAWebHandler",
        (_ARIAWebHandler,),
        {
            "web_state": state,
            "auth_token": auth_token,
            "bind_host": bind_host,
            "require_auth_all": require_auth_all,
            "allowed_hosts": allowed_hosts,
            "app_html_bytes": app_html_bytes,
        },
    )


def create_web_server(
    host: str = DEFAULT_WEB_HOST,
    port: int = DEFAULT_WEB_PORT,
    *,
    state: ARIAWebState | None = None,
    token: str | None = None,
    allowed_hosts: list[str] | tuple[str, ...] | set[str] | None = None,
) -> ThreadingHTTPServer:
    """Create a configured, security-hardened ``ThreadingHTTPServer`` (CLI and tests)."""
    web_state = state or ARIAWebState()
    auth_token, ignored_short_env = _resolve_web_token(token)
    require_auth_all = not is_loopback_host(host)
    extra_hosts = _collect_allowed_hosts(allowed_hosts)
    handler_cls = _make_handler(
        web_state,
        auth_token=auth_token,
        bind_host=host,
        require_auth_all=require_auth_all,
        allowed_hosts=extra_hosts,
    )
    server_cls = _IPv6ThreadingHTTPServer if ":" in host else ThreadingHTTPServer
    server = server_cls((host.strip("[]"), int(port)), handler_cls)
    server.auth_token = auth_token  # type: ignore[attr-defined]
    server.require_auth_all = require_auth_all  # type: ignore[attr-defined]
    server.ignored_short_env_token = ignored_short_env  # type: ignore[attr-defined]
    return server


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="aria web",
        description="Launch ARIA's local drag-and-drop browser interface (no terminal commands needed).",
    )
    ap.add_argument(
        "--host",
        default=DEFAULT_WEB_HOST,
        help="Bind address (default: 127.0.0.1; inside Docker use 0.0.0.0 with -p 127.0.0.1:8765:8765).",
    )
    ap.add_argument("--port", type=int, default=DEFAULT_WEB_PORT, help="Port to listen on (default: 8765).")
    ap.add_argument(
        "--public-host",
        action="append",
        default=[],
        help=(
            "Additional allowed HTTP Host header value (host or host:port) for Docker port mapping "
            "or LAN access. May also be set via comma-separated ARIA_WEB_ALLOWED_HOSTS."
        ),
    )
    ap.add_argument("--no-open", action="store_true", help="Do not open a browser window automatically.")
    args = ap.parse_args(argv)

    server = create_web_server(host=args.host, port=args.port, allowed_hosts=args.public_host)
    bound_host, bound_port = server.server_address[:2]
    auth_token: str = server.auth_token  # type: ignore[attr-defined]
    require_auth_all: bool = server.require_auth_all  # type: ignore[attr-defined]
    display_host = "127.0.0.1" if bound_host in {"0.0.0.0", "127.0.0.1", "::"} else (
        f"[{bound_host}]" if ":" in bound_host else bound_host
    )
    base_url = f"http://{display_host}:{bound_port}"
    url = f"{base_url}/?token={auth_token}" if require_auth_all else base_url

    print(f"\n=== ARIA Local Web Workspace (v{__version__}) ===")
    if getattr(server, "ignored_short_env_token", False):
        print(
            f"  WARNING: ARIA_WEB_TOKEN was shorter than {MIN_TOKEN_LENGTH} characters "
            "and was ignored; using a generated random token."
        )
    if require_auth_all:
        print(f"  WARNING: Bound to non-loopback address ({bound_host}).")
        print("  Token authentication is REQUIRED on all routes (including GET /, /api/..., /reports/...).")
        print("  Inside Docker, publish only to loopback: -p 127.0.0.1:8765:8765")
        if bound_host in {"0.0.0.0", "::"}:
            print("  If connecting via another hostname/port, pass --public-host or set ARIA_WEB_ALLOWED_HOSTS.")
        print(f"  Open in your browser (includes one-time bootstrap token): {url}")
    else:
        print(f"  Open in your browser: {url}")
        print("  Security: loopback-only bind with CSRF token and Host/Origin validation enabled.")
    print("  Press Ctrl+C to stop.\n")

    if not args.no_open:
        try:
            webbrowser.open(url)
        except webbrowser.Error:
            pass

    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nARIA web workspace stopped.")
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
