"""Zero-dependency local browser server for ARIA (`aria web`).

Exposes a localhost HTTP control plane over ARIA's exact ``OrchestratorAgent``,
``MessageBus``, ``experiment_view.build_snapshot``, and ``init_cli`` modules —
zero duplicated scientific logic, zero new pip dependencies, and strict
localhost-by-default security with path-traversal protection.
"""

from __future__ import annotations

import argparse
import base64
import csv
from dataclasses import dataclass, field
from datetime import datetime, timezone
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import io
import json
import mimetypes
from pathlib import Path
import threading
import time
from typing import Any
from urllib.parse import parse_qs, unquote, urlparse
import uuid
import webbrowser

from aria.demo_cli import CHECKPOINT_PLAIN_EXPLANATIONS, stage_builtin_demo_dataset
from aria.init_cli import (
    detect_ollama_models,
    get_provider_status,
    test_provider_connection,
    write_provider_config,
)
from aria.ui.web_app import render_web_app_html
from aria.utils.environment_manager import env_manager
from aria.version import __version__

DEFAULT_WEB_HOST = "127.0.0.1"
DEFAULT_WEB_PORT = 8765
MAX_UPLOAD_BYTES = 250 * 1024 * 1024  # 250 MiB safety cap per browser upload
SAMPLE_SHEET_TEMPLATE = (
    "sample_id,condition,donor_id,batch\n"
    "donor01_ctrl,control,donor01,batch1\n"
    "donor02_ctrl,control,donor02,batch1\n"
    "donor03_ctrl,control,donor03,batch1\n"
    "donor04_treat,treated,donor04,batch1\n"
    "donor05_treat,treated,donor05,batch1\n"
    "donor06_treat,treated,donor06,batch1\n"
)


def _sanitize_upload_filename(raw_name: str) -> str:
    base = Path(str(raw_name or "")).name.strip()
    if not base or base in {".", ".."} or base.startswith("."):
        raise ValueError(f"Invalid upload filename: {raw_name!r}")
    return base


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
        self._lock = threading.Lock()

    def save_upload(
        self,
        *,
        session_id: str | None,
        filename: str,
        content_base64: str,
    ) -> dict[str, Any]:
        sid = (session_id or "").strip()
        if not sid or not sid.replace("-", "").isalnum():
            sid = f"up-{uuid.uuid4().hex[:10]}"
        clean_name = _sanitize_upload_filename(filename)
        try:
            raw = base64.b64decode(content_base64, validate=True)
        except (ValueError, TypeError) as exc:
            raise ValueError(f"Invalid base64 upload payload: {exc}") from exc
        if len(raw) > MAX_UPLOAD_BYTES:
            raise ValueError(f"File exceeds {MAX_UPLOAD_BYTES // (1024 * 1024)} MiB browser upload limit.")
        dest_dir = (self.uploads_root / sid).resolve()
        if not dest_dir.is_relative_to(self.uploads_root):
            raise ValueError("Invalid upload session path.")
        dest_dir.mkdir(parents=True, exist_ok=True)
        dest_file = dest_dir / clean_name
        dest_file.write_bytes(raw)
        detected = _detect_matrix_samples(dest_file)
        return {
            "session_id": sid,
            "filename": clean_name,
            "size_bytes": len(raw),
            "detected_samples": detected,
        }

    def list_reports(self) -> list[dict[str, Any]]:
        if not self.reports_root.is_dir():
            return []
        items: list[dict[str, Any]] = []
        for entry in self.reports_root.iterdir():
            if not entry.is_dir():
                continue
            html_file = entry / "report.html"
            if not html_file.is_file():
                continue
            mtime = html_file.stat().st_mtime
            items.append(
                {
                    "dir_name": entry.name,
                    "updated_unix": mtime,
                    "updated_utc": datetime.fromtimestamp(mtime, tz=timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
                    "report_url": f"/api/reports/{entry.name}/report.html",
                    "has_methodology": (entry / "methodology.json").is_file(),
                    "has_rocrate": (entry / "ro-crate-metadata.json").is_file(),
                }
            )
        items.sort(key=lambda r: r["updated_unix"], reverse=True)
        return items[:50]

    def resolve_report_file(self, dir_name: str, rel_path: str) -> Path | None:
        base_dir = (self.reports_root / dir_name).resolve()
        if not base_dir.is_relative_to(self.reports_root) or not base_dir.is_dir():
            return None
        target = (base_dir / rel_path).resolve()
        if not target.is_relative_to(base_dir) or not target.is_file():
            return None
        return target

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

        # Default: mode == "upload"
        sid = str(payload.get("session_id") or "").strip()
        up_dir = (self.uploads_root / sid).resolve()
        if not sid or not up_dir.is_relative_to(self.uploads_root) or not up_dir.is_dir():
            raise ValueError("Upload session not found; please drop a file first.")

        extra_ctx: dict[str, Any] = {}
        cp1_updates: dict[str, Any] = {}
        sample_rows = payload.get("sample_rows") or []
        valid_rows = [
            r for r in sample_rows
            if isinstance(r, dict) and str(r.get("sample_id") or "").strip() and str(r.get("condition") or "").strip()
        ]
        if valid_rows:
            sheet_path = up_dir / "sample_sheet.csv"
            has_batch = any(str(r.get("batch") or "").strip() for r in valid_rows)
            with sheet_path.open("w", encoding="utf-8", newline="") as fh:
                cols = ["sample_id", "condition", "donor_id"] + (["batch"] if has_batch else [])
                writer = csv.DictWriter(fh, fieldnames=cols)
                writer.writeheader()
                for r in valid_rows:
                    row_out = {
                        "sample_id": str(r["sample_id"]).strip(),
                        "condition": str(r["condition"]).strip(),
                        "donor_id": str(r.get("donor_id") or r["sample_id"]).strip(),
                    }
                    if has_batch:
                        row_out["batch"] = str(r.get("batch") or "").strip()
                    writer.writerow(row_out)

            groups: dict[str, list[str]] = {}
            smeta: dict[str, dict[str, str]] = {}
            for r in valid_rows:
                s = str(r["sample_id"]).strip()
                c = str(r["condition"]).strip()
                d = str(r.get("donor_id") or s).strip()
                groups.setdefault(c, []).append(s)
                meta_row = {"condition": c, "donor_id": d}
                if has_batch and str(r.get("batch") or "").strip():
                    meta_row["batch"] = str(r["batch"]).strip()
                smeta[s] = meta_row

            comps = payload.get("comparisons") or []
            if not comps and len(groups) == 2:
                glist = list(groups.keys())
                comps = [[glist[1], glist[0]]]

            if comps:
                extra_ctx["comparisons"] = comps
            extra_ctx["geo_metadata"] = {
                "accession": f"UPLOAD-{sid}",
                "data_type": "bulk_RNA",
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
                    "sample_sheet": [{"sample_id": k, **v} for k, v in smeta.items()],
                    "covariates": ["batch"] if has_batch else [],
                    "confounded_covariates": [],
                    "unresolved_confounding": False,
                },
            }
            cp1_updates = {
                "organism": organism,
                "genome": genome,
                "condition_col": "condition",
                "replicate_col": "donor_id",
                "comparisons": comps,
                "sample_ids": [str(r["sample_id"]).strip() for r in valid_rows],
                "sample_metadata": smeta,
            }
        return up_dir, extra_ctx, cp1_updates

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
            report_url = f"/api/reports/{rdir_name}/report.html"
            capsule_url = f"/api/runs/{rec.run_id}/capsule.zip"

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


def _make_handler(state: ARIAWebState) -> type[BaseHTTPRequestHandler]:
    html_bytes = render_web_app_html(__version__).encode("utf-8")

    class _ARIAWebHandler(BaseHTTPRequestHandler):
        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            return  # Keep terminal clean unless debugging

        def _send_json(self, payload: Any, status: int = HTTPStatus.OK) -> None:
            body = json.dumps(payload).encode("utf-8")
            self.send_response(status)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def _read_json(self) -> dict[str, Any]:
            length = int(self.headers.get("Content-Length") or 0)
            raw = self.rfile.read(length) if length > 0 else b"{}"
            parsed = json.loads(raw.decode("utf-8"))
            if not isinstance(parsed, dict):
                raise ValueError("JSON object expected.")
            return parsed

        def do_GET(self) -> None:  # noqa: N802
            parsed = urlparse(self.path)
            path = parsed.path

            if path in {"/", "/index.html"}:
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(html_bytes)))
                self.end_headers()
                self.wfile.write(html_bytes)
                return

            if path == "/api/status":
                self._send_json(
                    {
                        "version": __version__,
                        "provider": get_provider_status(state.config_dir, probe_ollama=True),
                        "environments": env_manager.check_environments(),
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
                self.send_header("Content-Type", ctype or "application/octet-stream")
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)
                return

            if path.startswith("/api/runs/") and path.endswith("/capsule.zip"):
                run_id = path[len("/api/runs/") : -len("/capsule.zip")]
                zpath = state.build_capsule_for_run(run_id)
                if zpath is None or not zpath.is_file():
                    self._send_json({"error": "Capsule not ready"}, HTTPStatus.NOT_FOUND)
                    return
                data = zpath.read_bytes()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "application/zip")
                self.send_header("Content-Disposition", f'attachment; filename="{run_id}_capsule.zip"')
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)
                return

            if path.startswith("/api/runs/"):
                run_id = path[len("/api/runs/") :].strip("/")
                rstate = state.get_run_state(run_id)
                if rstate is None:
                    self._send_json({"error": "Run not found"}, HTTPStatus.NOT_FOUND)
                    return
                self._send_json(rstate)
                return

            self._send_json({"error": "Not found"}, HTTPStatus.NOT_FOUND)

        def do_POST(self) -> None:  # noqa: N802
            path = urlparse(self.path).path
            try:
                body = self._read_json()
            except ValueError as exc:
                self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
                return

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

                if path == "/api/uploads":
                    res = state.save_upload(
                        session_id=body.get("session_id"),
                        filename=str(body.get("filename") or ""),
                        content_base64=str(body.get("content_base64") or ""),
                    )
                    self._send_json(res)
                    return

                if path == "/api/runs/start":
                    res = state.start_run(body)
                    self._send_json(res)
                    return

                if path.startswith("/api/runs/") and path.endswith("/checkpoint"):
                    run_id = path[len("/api/runs/") : -len("/checkpoint")]
                    res = state.resolve_checkpoint(
                        run_id,
                        message_id=str(body.get("message_id") or ""),
                        decision=str(body.get("decision") or ""),
                    )
                    self._send_json(res)
                    return

                self._send_json({"error": "Not found"}, HTTPStatus.NOT_FOUND)
            except (ValueError, KeyError, FileNotFoundError) as exc:
                self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
            except Exception as exc:  # aria: allow-broad-except return structured HTTP 500 JSON instead of dropping connection
                self._send_json({"error": str(exc)}, HTTPStatus.INTERNAL_SERVER_ERROR)

    return _ARIAWebHandler


def create_web_server(
    host: str = DEFAULT_WEB_HOST,
    port: int = DEFAULT_WEB_PORT,
    *,
    state: ARIAWebState | None = None,
) -> ThreadingHTTPServer:
    """Create a configured ``ThreadingHTTPServer`` (used by CLI and tests)."""
    web_state = state or ARIAWebState()
    handler_cls = _make_handler(web_state)
    return ThreadingHTTPServer((host, int(port)), handler_cls)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="aria web",
        description="Launch ARIA's local drag-and-drop browser interface (no terminal commands needed).",
    )
    ap.add_argument("--host", default=DEFAULT_WEB_HOST, help="Bind address (default: 127.0.0.1; use 0.0.0.0 inside Docker).")
    ap.add_argument("--port", type=int, default=DEFAULT_WEB_PORT, help="Port to listen on (default: 8765).")
    ap.add_argument("--no-open", action="store_true", help="Do not open a browser window automatically.")
    args = ap.parse_args(argv)

    server = create_web_server(host=args.host, port=args.port)
    bound_host, bound_port = server.server_address[:2]
    display_host = "localhost" if bound_host in {"0.0.0.0", "127.0.0.1"} else bound_host
    url = f"http://{display_host}:{bound_port}"

    print(f"\n=== ARIA Local Web Workspace (v{__version__}) ===")
    print(f"  Open in your browser: {url}")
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
