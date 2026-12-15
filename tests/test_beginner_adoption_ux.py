"""Tests for beginner-friendly adoption surfaces: aria init, aria demo, aria web,
and sealed single-stack Docker container dispatch."""

from __future__ import annotations

import http.client
import io
import json
from pathlib import Path
import re
import sys
import threading
import time
import urllib.error
from urllib.parse import quote, urlencode
import urllib.request

import pytest
import yaml

from aria.demo_cli import run_demo_workflow, stage_builtin_demo_dataset
from aria.init_cli import get_provider_status, write_provider_config
from aria.ui.web_app import render_token_login_html, render_web_app_html
from aria.utils.environment_manager import EnvironmentManager, MissingEnvironment
import aria.web_server as web_server
from aria.web_server import ARIAWebState, PayloadTooLargeError, create_web_server


# ── 1. aria init ─────────────────────────────────────────────────────────────


def test_init_writes_config_and_private_env_without_leaking_keys(tmp_path, monkeypatch):
    for var in ("ANTHROPIC_API_KEY", "OPENAI_API_KEY", "GEMINI_API_KEY", "GOOGLE_API_KEY"):
        monkeypatch.delenv(var, raising=False)

    res = write_provider_config(
        "openai",
        model="gpt-4o",
        api_key="test-openai-dummy-token-001",
        config_dir=tmp_path,
    )
    assert res["provider"] == "openai"
    assert res["saved_key"] is True

    cfg = yaml.safe_load((tmp_path / "config.yaml").read_text(encoding="utf-8"))
    assert cfg["llm"]["heavy"]["provider"] == "openai"
    assert cfg["llm"]["heavy"]["model"] == "gpt-4o"

    env_path = tmp_path / ".env"
    assert env_path.is_file()
    assert (env_path.stat().st_mode & 0o777) == 0o600
    assert "OPENAI_API_KEY=test-openai-dummy-token-001" in env_path.read_text(encoding="utf-8")

    status = get_provider_status(tmp_path, probe_ollama=False)
    assert status["configured_provider"] == "openai"
    assert status["keys_present"]["openai"] is True
    assert status["ready"] is True
    # Raw API key must never appear anywhere in status payload.
    assert "test-openai-dummy-token-001" not in json.dumps(status)


def test_init_ollama_prefixes_model_and_preserves_api_base(tmp_path):
    res = write_provider_config(
        "ollama",
        model="qwen2.5:14b",
        api_base="http://127.0.0.1:11434",
        config_dir=tmp_path,
    )
    assert res["heavy_model"] == "ollama/qwen2.5:14b"
    cfg = yaml.safe_load((tmp_path / "config.yaml").read_text(encoding="utf-8"))
    assert cfg["llm"]["heavy"]["provider"] == "ollama"
    assert cfg["llm"]["heavy"]["model"] == "ollama/qwen2.5:14b"
    assert cfg["llm"]["heavy"]["api_base"] == "http://127.0.0.1:11434"


# ── 2. aria demo ─────────────────────────────────────────────────────────────


def test_demo_staging_produces_clean_independent_donor_matrix(tmp_path):
    staged = stage_builtin_demo_dataset(tmp_path / "demo_in", scenario="independent_donors")
    counts_p = Path(staged["counts_path"])
    sheet_p = Path(staged["sample_sheet_path"])
    assert counts_p.is_file() and sheet_p.is_file()

    lines = counts_p.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    assert header[0] == "gene"
    assert len(header) == 9  # gene + 8 donors
    assert len(lines) == 251  # header + 250 neutral genes
    assert set(staged["groups"]["control"]).isdisjoint(set(staged["groups"]["treated"]))


def test_demo_staging_refuses_non_empty_or_symlink_and_preserves_files(tmp_path):
    existing = tmp_path / "inputs"
    existing.mkdir()
    user_file = existing / "real_counts.tsv"
    user_file.write_text("precious-user-data", encoding="utf-8")

    with pytest.raises(FileExistsError, match="non-empty"):
        stage_builtin_demo_dataset(existing)

    assert user_file.read_text(encoding="utf-8") == "precious-user-data"
    assert not (existing / "demo_counts.tsv").exists()

    # Symlink destination must also be rejected without touching its target.
    target = tmp_path / "real_target"
    target.mkdir()
    target_file = target / "keep.txt"
    target_file.write_text("intact", encoding="utf-8")
    link = tmp_path / "link_inputs"
    link.symlink_to(target, target_is_directory=True)
    with pytest.raises(FileExistsError, match="symlink"):
        stage_builtin_demo_dataset(link)
    assert target_file.read_text(encoding="utf-8") == "intact"

    # A pre-existing empty directory succeeds once, then refuses overwrite.
    empty_dir = tmp_path / "empty_in"
    empty_dir.mkdir()
    stage_builtin_demo_dataset(empty_dir)
    assert (empty_dir / "demo_counts.tsv").is_file()
    with pytest.raises(FileExistsError, match="non-empty"):
        stage_builtin_demo_dataset(empty_dir)


def test_demo_workflow_creates_fresh_run_subdir_and_preserves_existing_inputs(tmp_path):
    pytest.importorskip("litellm")
    out_dir = tmp_path / "user_project"
    preexisting_inputs = out_dir / "inputs"
    preexisting_inputs.mkdir(parents=True)
    user_file = preexisting_inputs / "real_counts.tsv"
    user_file.write_text("precious-user-data", encoding="utf-8")
    user_db = out_dir / "demo_memory.sqlite"
    user_db.write_text("existing-db", encoding="utf-8")

    res1 = run_demo_workflow(
        scenario="technical_replicates",
        auto=True,
        output_dir=out_dir,
        open_browser=False,
        timeout_s=30.0,
    )
    res2 = run_demo_workflow(
        scenario="technical_replicates",
        auto=True,
        output_dir=out_dir,
        open_browser=False,
        timeout_s=30.0,
    )

    assert res1["status"] == "blocked_fail_closed"
    assert res2["status"] == "blocked_fail_closed"
    assert res1["run_dir"] != res2["run_dir"]
    assert Path(res1["run_dir"]).parent == out_dir.resolve()
    assert Path(res2["run_dir"]).parent == out_dir.resolve()
    assert Path(res1["data_dir"]) != preexisting_inputs.resolve()
    assert user_file.read_text(encoding="utf-8") == "precious-user-data"
    assert user_db.read_text(encoding="utf-8") == "existing-db"


def test_demo_pseudorep_blocks_fail_closed_at_cp26(tmp_path):
    pytest.importorskip("litellm")
    res = run_demo_workflow(
        scenario="technical_replicates",
        auto=True,
        output_dir=tmp_path / "demo_pseudo",
        open_browser=False,
        timeout_s=30.0,
    )
    assert res["status"] == "blocked_fail_closed"
    assert "insufficient_biological_replicates" in res["blocking_summary"]
    assert "Nominal residual df: 0" in res["blocking_summary"]


# ── 3. aria web ──────────────────────────────────────────────────────────────


def _http_json(
    url: str,
    *,
    method: str = "GET",
    body: dict | None = None,
    headers: dict[str, str] | None = None,
) -> tuple[int, dict]:
    data = json.dumps(body).encode("utf-8") if body is not None else None
    req_headers = dict(headers or {})
    if data is not None and "Content-Type" not in req_headers:
        req_headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=req_headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=10) as resp:
            return resp.status, json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as err:
        return err.code, json.loads(err.read().decode("utf-8"))


def _http_raw(
    port: int,
    path: str,
    *,
    method: str = "GET",
    body: bytes | None = None,
    headers: dict[str, str] | None = None,
    connect_host: str = "127.0.0.1",
) -> tuple[int, dict[str, str], bytes]:
    conn = http.client.HTTPConnection(connect_host, port, timeout=10)
    try:
        req_headers = dict(headers or {})
        skip_host = any(k.lower() == "host" for k in req_headers)
        conn.putrequest(method, path, skip_host=skip_host)
        for k, v in req_headers.items():
            conn.putheader(k, v)
        if body is not None and not any(k.lower() in {"content-length", "transfer-encoding"} for k in req_headers):
            conn.putheader("Content-Length", str(len(body)))
        conn.endheaders(body)
        resp = conn.getresponse()
        raw = resp.read()
        hdrs = {k.lower(): v for k, v in resp.getheaders()}
        return resp.status, hdrs, raw
    finally:
        conn.close()


def _http_chunked(
    port: int,
    path: str,
    chunks: list[bytes],
    *,
    headers: dict[str, str],
) -> tuple[int, bytes]:
    conn = http.client.HTTPConnection("127.0.0.1", port, timeout=10)
    try:
        conn.putrequest("POST", path)
        for k, v in headers.items():
            conn.putheader(k, v)
        conn.putheader("Transfer-Encoding", "chunked")
        conn.endheaders()
        for ch in chunks:
            conn.send(f"{len(ch):x}\r\n".encode("ascii") + ch + b"\r\n")
        conn.send(b"0\r\n\r\n")
        resp = conn.getresponse()
        return resp.status, resp.read()
    finally:
        conn.close()


def _extract_meta_token(html_txt: str) -> str:
    m = re.search(r'<meta\s+name="aria-token"\s+content="([^"]*)"', html_txt)
    assert m is not None, "Missing aria-token meta tag"
    return m.group(1)


def test_web_app_html_has_no_silent_defaults_and_escapes_html():
    rendered = render_web_app_html("4.9.7", auth_token='tok"quote<tag>&amp')
    # Zero silent guessing or base64-in-JSON upload code.
    assert "guessCondition" not in rendered
    assert "readAsDataURL" not in rendered
    assert "content_base64" not in rendered
    assert "donor_id: s," not in rendered
    assert 'condition: ""' in rendered
    assert 'donor_id: ""' in rendered
    assert "excluded: false" in rendered
    assert 'exclude_reason: ""' in rendered

    # Biological unit declaration radios exist and start unchecked.
    m_ind = re.search(r'<input\b[^>]*name="bio-unit-declaration"[^>]*value="all_independent"[^>]*>', rendered)
    m_shr = re.search(r'<input\b[^>]*name="bio-unit-declaration"[^>]*value="shared_or_paired"[^>]*>', rendered)
    assert m_ind is not None and "checked" not in m_ind.group(0)
    assert m_shr is not None and "checked" not in m_shr.group(0)

    # Contrast pickers start empty, never preselect conds[0]/conds[1], and escape option values.
    assert '<option value="">-- Select --</option>' in rendered
    assert "conds[1]" not in rendered and "conds[0]" not in rendered
    assert '<option value="${esc(c)}">${esc(c)}</option>' in rendered

    # Assay selector starts with empty placeholder (no silent bulk_RNA default).
    dt_block = re.search(r'<select id="data-type-select"[^>]*>(.*?)</select>', rendered, re.S)
    assert dt_block is not None
    assert dt_block.group(1).lstrip().startswith('<option value="">')
    assert "selected" not in dt_block.group(1)

    # Confirmation checkbox starts unchecked; Run Analysis starts disabled.
    m_chk = re.search(r'<input id="design-confirm-chk"[^>]*>', rendered)
    assert m_chk is not None and "checked" not in m_chk.group(0)
    m_btn = re.search(r'<button id="start-btn"[^>]*>', rendered)
    assert m_btn is not None and "disabled" in m_btn.group(0)

    # XSS escaping on dynamic interpolations and injected auth token.
    assert 'content="tok&quot;quote&lt;tag&gt;&amp;amp"' in rendered
    assert "${esc(f.filename)}" in rendered
    assert "${esc(r.sample_id)}" in rendered
    assert "${esc(r.condition)}" in rendered
    assert "${esc(r.dir_name)}" in rendered
    assert '${esc(run.error || "Unknown error")}' in rendered
    assert "X-ARIA-Token" in rendered
    assert "application/octet-stream" in rendered

    login = render_token_login_html("4.9.7", error="<script>alert(1)</script>")
    assert "<script>alert(1)</script>" not in login
    assert "&lt;script&gt;alert(1)&lt;/script&gt;" in login


def test_web_server_upload_sample_detection_settings_and_security(tmp_path, monkeypatch):
    monkeypatch.delenv("ANTHROPIC_API_KEY", raising=False)
    monkeypatch.delenv("ARIA_WEB_TOKEN", raising=False)
    state = ARIAWebState(
        uploads_root=tmp_path / "uploads",
        reports_root=tmp_path / "reports",
        config_dir=tmp_path / "cfg",
    )
    # Place one safe report fixture plus a symlink outside reports_root.
    rep_dir = tmp_path / "reports" / "aria_2026_demo"
    rep_dir.mkdir(parents=True)
    (rep_dir / "report.html").write_text("<html><body>ok</body></html>", encoding="utf-8")
    outside = tmp_path / "secret.txt"
    outside.write_text("top-secret", encoding="utf-8")
    (rep_dir / "leak.txt").symlink_to(outside)

    server = create_web_server("127.0.0.1", 0, state=state)
    token = server.auth_token
    port = server.server_address[1]
    base = f"http://127.0.0.1:{port}"
    th = threading.Thread(target=server.serve_forever, daemon=True)
    th.start()
    try:
        # 1. Landing HTML page & defensive headers
        status, hdrs, raw_html = _http_raw(port, "/")
        html_txt = raw_html.decode("utf-8")
        assert status == 200
        assert "Drag &amp; drop your data files here" in html_txt
        assert "Configure AI / Ollama" in html_txt
        assert _extract_meta_token(html_txt) == token
        assert hdrs["x-content-type-options"] == "nosniff"
        assert hdrs["referrer-policy"] == "no-referrer"
        assert hdrs["x-frame-options"] == "DENY"
        assert "no-store" in hdrs["cache-control"]
        assert "frame-ancestors 'none'" in hdrs["content-security-policy"]

        # 2. Sample-sheet template download
        with urllib.request.urlopen(f"{base}/api/sample-sheet-template", timeout=5) as resp:
            csv_txt = resp.read().decode("utf-8")
            assert "sample_id,condition,donor_id,batch" in csv_txt

        # 3. Raw binary streaming upload & auto-detect sample columns
        tsv = b"gene\tctrl_1\tctrl_2\ttreat_1\ttreat_2\nG1\t10\t12\t50\t60\n"
        st_code, _, up_raw = _http_raw(
            port,
            "/api/uploads?filename=my_counts.tsv",
            method="POST",
            body=tsv,
            headers={
                "Content-Type": "application/octet-stream",
                "X-ARIA-Token": token,
            },
        )
        assert st_code == 200
        up = json.loads(up_raw.decode("utf-8"))
        assert re.match(r"^up-[0-9a-f]{16}$", up["session_id"])
        assert up["filename"] == "my_counts.tsv"
        assert up["size_bytes"] == len(tsv)
        assert up["detected_samples"] == ["ctrl_1", "ctrl_2", "treat_1", "treat_2"]
        assert ((tmp_path / "uploads" / up["session_id"]).stat().st_mode & 0o777) == 0o700

        # Legacy base64-in-JSON upload is rejected.
        legacy_code, _ = _http_json(
            f"{base}/api/uploads?filename=legacy.tsv",
            method="POST",
            body={"filename": "legacy.tsv", "content_base64": "eA=="},
            headers={"X-ARIA-Token": token},
        )
        assert legacy_code == 415

        # Hidden and path-separator filenames rejected.
        for bad_name in (".secret", "../evil.tsv", r"sub\evil.tsv"):
            bad_code, _, _ = _http_raw(
                port,
                f"/api/uploads?filename={quote(bad_name)}",
                method="POST",
                body=b"x",
                headers={"Content-Type": "application/octet-stream", "X-ARIA-Token": token},
            )
            assert bad_code == 400

        # 4. Reports listing, strict CSP on report.html, traversal & symlink rejection
        code, reps = _http_json(f"{base}/api/reports")
        assert code == 200
        assert any(r["dir_name"] == "aria_2026_demo" for r in reps["reports"])

        rep_code, rep_hdrs, _ = _http_raw(port, "/api/reports/aria_2026_demo/report.html")
        assert rep_code == 200
        assert "script-src 'none'" in rep_hdrs["content-security-policy"]
        assert "connect-src 'none'" in rep_hdrs["content-security-policy"]

        trav_code, _ = _http_json(f"{base}/api/reports/..%2F..%2Fetc/passwd")
        assert trav_code in (400, 404)
        sym_code, _ = _http_json(f"{base}/api/reports/aria_2026_demo/leak.txt")
        assert sym_code == 404

        # 5. Settings save (offline) & secret-free status
        code, saved = _http_json(
            f"{base}/api/settings/provider",
            method="POST",
            body={"provider": "ollama", "model": "llama3.1:8b", "test_connection": False},
            headers={"X-ARIA-Token": token},
        )
        assert code == 200
        assert saved["saved"]["heavy_model"] == "ollama/llama3.1:8b"

        code, st = _http_json(f"{base}/api/status")
        assert code == 200
        assert st["provider"]["configured_provider"] == "ollama"
    finally:
        server.shutdown()
        server.server_close()


def test_web_start_run_rejects_silent_defaults_and_preserves_exclusions(tmp_path, monkeypatch):
    state = ARIAWebState(
        uploads_root=tmp_path / "uploads",
        reports_root=tmp_path / "reports",
        config_dir=tmp_path / "cfg",
    )
    launched: list[dict] = []
    monkeypatch.setattr(state, "_launch_orchestrator_thread", lambda rec, ctx: launched.append(ctx))

    class _ImmediateThread:
        def __init__(self, target, args=(), daemon=True):
            self._target = target
            self._args = args

        def start(self):
            self._target(*self._args)

    monkeypatch.setattr(web_server.threading, "Thread", _ImmediateThread)

    up = state.save_upload(
        session_id=None,
        filename="counts.tsv",
        stream=io.BytesIO(b"gene\ts1\ts2\ts3\ts4\ts5\nG1\t1\t2\t3\t4\t5\n"),
    )
    sid = up["session_id"]
    up_dir = tmp_path / "uploads" / sid

    base_rows = [
        {"sample_id": "s1", "condition": "control", "donor_id": ""},
        {"sample_id": "s2", "condition": "control", "donor_id": ""},
        {"sample_id": "s3", "condition": "treated", "donor_id": ""},
        {"sample_id": "s4", "condition": "treated", "donor_id": "custom_d4"},
        {"sample_id": "s5", "condition": "", "donor_id": "", "excluded": True, "exclude_reason": "Failed QC RIN 2.1"},
    ]

    # Unknown session rejected.
    with pytest.raises(ValueError, match="Unknown upload session"):
        state.start_run({"mode": "upload", "session_id": "up-0123456789abcdef"})

    # Missing data_type rejected when sample_rows are supplied.
    with pytest.raises(ValueError, match="data_type"):
        state.start_run({
            "mode": "upload",
            "session_id": sid,
            "sample_rows": base_rows,
            "biological_unit_declaration": "all_independent",
            "design_confirmed": True,
            "comparisons": [["treated", "control"]],
        })

    # Unsupported data_type rejected.
    with pytest.raises(ValueError, match="Unsupported data_type"):
        state.start_run({
            "mode": "upload",
            "session_id": sid,
            "data_type": "proteomics_magic",
            "sample_rows": base_rows,
            "biological_unit_declaration": "all_independent",
            "design_confirmed": True,
            "comparisons": [["treated", "control"]],
        })

    # Missing condition on non-excluded row rejected (never silently dropped) and lists sample ID.
    bad_cond = [dict(r) for r in base_rows]
    bad_cond[1]["condition"] = ""
    with pytest.raises(ValueError, match="s2"):
        state.start_run({
            "mode": "upload",
            "session_id": sid,
            "data_type": "bulk_RNA",
            "sample_rows": bad_cond,
            "biological_unit_declaration": "all_independent",
            "design_confirmed": True,
            "comparisons": [["treated", "control"]],
        })

    # Excluded row without exclude_reason rejected.
    bad_excl = [dict(r) for r in base_rows]
    bad_excl[4]["exclude_reason"] = ""
    with pytest.raises(ValueError, match="exclude_reason"):
        state.start_run({
            "mode": "upload",
            "session_id": sid,
            "data_type": "bulk_RNA",
            "sample_rows": bad_excl,
            "biological_unit_declaration": "all_independent",
            "design_confirmed": True,
            "comparisons": [["treated", "control"]],
        })

    # Missing donor_id rejected unless all_independent AND design_confirmed is strictly True.
    for extra in (
        {},
        {"biological_unit_declaration": "shared_or_paired", "design_confirmed": True},
        {"biological_unit_declaration": "all_independent", "design_confirmed": False},
        {"biological_unit_declaration": "all_independent", "design_confirmed": "true"},
    ):
        with pytest.raises(ValueError, match="donor_id"):
            state.start_run({
                "mode": "upload",
                "session_id": sid,
                "data_type": "bulk_RNA",
                "sample_rows": base_rows,
                "comparisons": [["treated", "control"]],
                **extra,
            })

    # all_independent conflicts with duplicate donor_id.
    dup_donor = [dict(r) for r in base_rows]
    dup_donor[0]["donor_id"] = "shared_d"
    dup_donor[1]["donor_id"] = "shared_d"
    with pytest.raises(ValueError, match="conflicts with shared donor_id"):
        state.start_run({
            "mode": "upload",
            "session_id": sid,
            "data_type": "bulk_RNA",
            "sample_rows": dup_donor,
            "biological_unit_declaration": "all_independent",
            "design_confirmed": True,
            "comparisons": [["treated", "control"]],
        })

    # Missing, empty, identical, or unknown-group comparisons rejected (never invented).
    for bad_comp in (None, [], [["control", "control"]], [["treated", "ghost"]]):
        payload = {
            "mode": "upload",
            "session_id": sid,
            "data_type": "bulk_RNA",
            "sample_rows": base_rows,
            "biological_unit_declaration": "all_independent",
            "design_confirmed": True,
        }
        if bad_comp is not None:
            payload["comparisons"] = bad_comp
        with pytest.raises(ValueError, match="contrast|Contrast"):
            state.start_run(payload)

    # None of the rejected submissions should have created sample_sheet.csv.
    assert not (up_dir / "sample_sheet.csv").exists()

    # Valid submission with all_independent + design_confirmed=True + explicit exclusion.
    state.start_run({
        "mode": "upload",
        "session_id": sid,
        "data_type": "bulk_RNA",
        "sample_rows": base_rows,
        "biological_unit_declaration": "all_independent",
        "design_confirmed": True,
        "comparisons": [["treated", "control"]],
    })
    assert len(launched) == 1
    ctx = launched[0]
    assert ctx["data_type"] == "bulk_RNA"
    assert ctx["geo_metadata"]["data_type"] == "bulk_RNA"
    assert ctx["donor_id_source"] == "user_declared_all_independent"
    assert ctx["geo_metadata"]["inferred_design"]["donor_id_source"] == "user_declared_all_independent"
    assert ctx["comparisons"] == [["treated", "control"]]
    assert ctx["excluded_samples"] == [{
        "sample_id": "s5",
        "condition": "",
        "donor_id": "",
        "batch": "",
        "exclude_reason": "Failed QC RIN 2.1",
    }]
    sheet_text = (up_dir / "sample_sheet.csv").read_text(encoding="utf-8")
    assert "s1,control,s1" in sheet_text
    assert "s4,treated,custom_d4" in sheet_text
    assert "s5," not in sheet_text

    # Re-submitting into the same session refuses to overwrite sample_sheet.csv.
    with pytest.raises(FileExistsError, match="sample_sheet.csv"):
        state.start_run({
            "mode": "upload",
            "session_id": sid,
            "data_type": "bulk_RNA",
            "sample_rows": base_rows,
            "biological_unit_declaration": "all_independent",
            "design_confirmed": True,
            "comparisons": [["treated", "control"]],
        })
    assert (up_dir / "sample_sheet.csv").read_text(encoding="utf-8") == sheet_text

    # Pre-uploaded sample_sheet.csv must not be overwritten either.
    up2 = state.save_upload(
        session_id=None,
        filename="sample_sheet.csv",
        stream=io.BytesIO(b"sample_id,condition,donor_id\nkeep,control,d1\n"),
    )
    with pytest.raises(FileExistsError, match="sample_sheet.csv"):
        state.start_run({
            "mode": "upload",
            "session_id": up2["session_id"],
            "data_type": "bulk_RNA",
            "sample_rows": [
                {"sample_id": "a", "condition": "c1", "donor_id": "d1"},
                {"sample_id": "b", "condition": "c2", "donor_id": "d2"},
            ],
            "comparisons": [["c2", "c1"]],
        })
    assert (tmp_path / "uploads" / up2["session_id"] / "sample_sheet.csv").read_text(encoding="utf-8").startswith(
        "sample_id,condition,donor_id\nkeep,"
    )


def test_web_streaming_upload_limits_sessions_and_no_overwrite(tmp_path, monkeypatch):
    monkeypatch.setattr(web_server, "MAX_UPLOAD_BYTES", 64)
    state = ARIAWebState(
        uploads_root=tmp_path / "uploads",
        reports_root=tmp_path / "reports",
        config_dir=tmp_path / "cfg",
    )
    server = create_web_server("127.0.0.1", 0, state=state)
    token = server.auth_token
    port = server.server_address[1]
    th = threading.Thread(target=server.serve_forever, daemon=True)
    th.start()
    try:
        # Oversized upload with Content-Length returns 413 and leaves no partial file/dir.
        code, _, _ = _http_raw(
            port,
            "/api/uploads?filename=big.tsv",
            method="POST",
            body=b"A" * 100,
            headers={"Content-Type": "application/octet-stream", "X-ARIA-Token": token},
        )
        assert code == 413
        assert list((tmp_path / "uploads").iterdir()) == []

        # Oversized chunked upload (no Content-Length) returns 413 and leaves no partial file/dir.
        code, _ = _http_chunked(
            port,
            "/api/uploads?filename=big_chunked.tsv",
            [b"B" * 40, b"C" * 40],
            headers={"Content-Type": "application/octet-stream", "X-ARIA-Token": token},
        )
        assert code == 413
        assert list((tmp_path / "uploads").iterdir()) == []

        # Direct API check for oversized unbounded stream.
        with pytest.raises(PayloadTooLargeError):
            state.save_upload(session_id=None, filename="huge.bin", stream=io.BytesIO(b"Z" * 80))
        assert list((tmp_path / "uploads").iterdir()) == []

        # Unknown caller-invented session_id rejected without creating directory.
        code, _, raw = _http_raw(
            port,
            "/api/uploads?filename=a.tsv&session_id=up-deadbeefcafebabe",
            method="POST",
            body=b"ok",
            headers={"Content-Type": "application/octet-stream", "X-ARIA-Token": token},
        )
        assert code == 400
        assert "Unknown upload session" in json.loads(raw.decode("utf-8"))["error"]
        assert not (tmp_path / "uploads" / "up-deadbeefcafebabe").exists()

        # Valid chunked upload succeeds and duplicate filename returns 409 preserving original bytes.
        code, raw = _http_chunked(
            port,
            "/api/uploads?filename=keep.txt",
            [b"hello ", b"world"],
            headers={"Content-Type": "application/octet-stream", "X-ARIA-Token": token},
        )
        assert code == 200
        sid = json.loads(raw.decode("utf-8"))["session_id"]

        dup_code, _, _ = _http_raw(
            port,
            f"/api/uploads?filename=keep.txt&session_id={sid}",
            method="POST",
            body=b"OVERWRITE",
            headers={"Content-Type": "application/octet-stream", "X-ARIA-Token": token},
        )
        assert dup_code == 409
        assert (tmp_path / "uploads" / sid / "keep.txt").read_bytes() == b"hello world"
    finally:
        server.shutdown()
        server.server_close()


def test_web_security_host_origin_csrf_and_non_loopback_auth(tmp_path, monkeypatch):
    monkeypatch.setenv("ARIA_WEB_TOKEN", "short")
    state = ARIAWebState(
        uploads_root=tmp_path / "uploads",
        reports_root=tmp_path / "reports",
        config_dir=tmp_path / "cfg",
    )
    rep_dir = tmp_path / "reports" / "r1"
    rep_dir.mkdir(parents=True)
    (rep_dir / "report.html").write_text("<html>report</html>", encoding="utf-8")

    # 1. Loopback server: short env token ignored, DNS rebinding / Origin / CSRF blocked.
    srv = create_web_server("127.0.0.1", 0, state=state)
    assert srv.auth_token != "short" and len(srv.auth_token) >= 32
    assert srv.ignored_short_env_token is True
    port = srv.server_address[1]
    tok = srv.auth_token
    th = threading.Thread(target=srv.serve_forever, daemon=True)
    th.start()
    try:
        for bad_host in (f"evil.example:{port}", f"127.0.0.1.evil.example:{port}", "127.0.0.1:9999"):
            code, _, _ = _http_raw(port, "/", headers={"Host": bad_host})
            assert code == 403
            code, _, _ = _http_raw(
                port,
                "/api/runs/start",
                method="POST",
                body=b"{}",
                headers={"Host": bad_host, "X-ARIA-Token": tok},
            )
            assert code == 403

        ok_code, _, _ = _http_raw(port, "/", headers={"Host": f"localhost:{port}"})
        assert ok_code == 200

        # Missing or wrong X-ARIA-Token on POST -> 403.
        code, _, _ = _http_raw(port, "/api/runs/start", method="POST", body=b"{}")
        assert code == 403
        code, _, _ = _http_raw(
            port, "/api/runs/start", method="POST", body=b"{}", headers={"X-ARIA-Token": "wrong"}
        )
        assert code == 403

        # Cross-origin Origin / null Origin / cross-origin Referer -> 403.
        for bad_origin in ("http://evil.example", "null"):
            code, _, _ = _http_raw(
                port,
                "/api/runs/start",
                method="POST",
                body=b"{}",
                headers={"X-ARIA-Token": tok, "Origin": bad_origin},
            )
            assert code == 403
        code, _, _ = _http_raw(
            port,
            "/api/runs/start",
            method="POST",
            body=b"{}",
            headers={"X-ARIA-Token": tok, "Referer": "http://evil.example/attack"},
        )
        assert code == 403
        code, _, _ = _http_raw(port, "/api/status", headers={"Origin": "http://evil.example"})
        assert code == 403
    finally:
        srv.shutdown()
        srv.server_close()

    # 2. Non-loopback server (0.0.0.0): honors valid env token and gates ALL routes.
    env_tok = "a" * 24 + "_valid_token"
    monkeypatch.setenv("ARIA_WEB_TOKEN", env_tok)
    monkeypatch.setenv("ARIA_WEB_ALLOWED_HOSTS", "lab.internal")
    srv2 = create_web_server("0.0.0.0", 0, state=state)
    assert srv2.auth_token == env_tok
    assert srv2.require_auth_all is True
    port2 = srv2.server_address[1]
    th2 = threading.Thread(target=srv2.serve_forever, daemon=True)
    th2.start()
    try:
        # Unauthenticated GET routes rejected without leaking token.
        code, _, body = _http_raw(port2, "/")
        assert code == 401
        assert env_tok.encode("utf-8") not in body
        for path in ("/api/status", "/api/reports", "/api/reports/r1/report.html", "/reports/r1/report.html"):
            code, _, _ = _http_raw(port2, path)
            assert code == 401

        # Unauthenticated POST rejected.
        code, _, _ = _http_raw(port2, "/api/runs/start", method="POST", body=b"{}")
        assert code == 403

        # Wrong query token -> 401; valid query token -> 302 stripping token + HttpOnly SameSite=Strict cookie.
        code, _, _ = _http_raw(port2, "/?token=wrong")
        assert code == 401
        code, hdrs, _ = _http_raw(port2, f"/?token={quote(env_tok)}")
        assert code == 302
        assert hdrs["location"] == "/"
        cookie_hdr = hdrs["set-cookie"]
        assert f"aria_web_token={env_tok}" in cookie_hdr
        assert "HttpOnly" in cookie_hdr and "SameSite=Strict" in cookie_hdr

        # Cookie authenticates GET / and GET /api/status, but does NOT bypass X-ARIA-Token on POST.
        code, _, home_body = _http_raw(port2, "/", headers={"Cookie": f"aria_web_token={env_tok}"})
        assert code == 200
        assert _extract_meta_token(home_body.decode("utf-8")) == env_tok
        code, _, _ = _http_raw(port2, "/api/status", headers={"Cookie": f"aria_web_token={env_tok}"})
        assert code == 200
        code, _, _ = _http_raw(port2, "/api/status", headers={"X-ARIA-Token": env_tok})
        assert code == 200
        code, _, _ = _http_raw(
            port2,
            "/api/settings/provider",
            method="POST",
            body=json.dumps({"provider": "offline"}).encode("utf-8"),
            headers={"Cookie": f"aria_web_token={env_tok}", "Content-Type": "application/json"},
        )
        assert code == 403

        # Form login sets cookie and redirects.
        code, hdrs, _ = _http_raw(
            port2,
            "/api/auth/login",
            method="POST",
            body=urlencode({"token": env_tok}).encode("ascii"),
            headers={"Content-Type": "application/x-www-form-urlencoded"},
        )
        assert code == 303 and hdrs["location"] == "/" and "HttpOnly" in hdrs["set-cookie"]

        # Allowed host from ARIA_WEB_ALLOWED_HOSTS works; unknown host still returns 403.
        code, _, _ = _http_raw(
            port2,
            "/api/settings/provider",
            method="POST",
            body=json.dumps({"provider": "offline"}).encode("utf-8"),
            headers={
                "Host": f"lab.internal:{port2}",
                "X-ARIA-Token": env_tok,
                "Content-Type": "application/json",
            },
        )
        assert code == 200
        code, _, _ = _http_raw(
            port2,
            "/api/status",
            headers={"Host": f"attacker.example:{port2}", "X-ARIA-Token": env_tok},
        )
        assert code == 403
    finally:
        srv2.shutdown()
        srv2.server_close()


def test_web_server_live_pseudorep_checkpoint_flow(tmp_path):
    pytest.importorskip("litellm")
    state = ARIAWebState(
        uploads_root=tmp_path / "uploads",
        reports_root=tmp_path / "reports",
        config_dir=tmp_path / "cfg",
    )
    server = create_web_server("127.0.0.1", 0, state=state)
    auth_hdr = {"X-ARIA-Token": server.auth_token}
    port = server.server_address[1]
    base = f"http://127.0.0.1:{port}"
    th = threading.Thread(target=server.serve_forever, daemon=True)
    th.start()
    try:
        code, started = _http_json(
            f"{base}/api/runs/start",
            method="POST",
            body={
                "mode": "demo",
                "demo_scenario": "technical_replicates",
                "offline_no_llm": True,
            },
            headers=auth_hdr,
        )
        assert code == 200
        run_id = started["run_id"]

        final_status = None
        for _ in range(80):
            _, rstate = _http_json(f"{base}/api/runs/{run_id}")
            if rstate["status"] in {"blocked", "cancelled", "completed", "error"}:
                final_status = rstate["status"]
                break
            cp = rstate.get("pending_checkpoint")
            if cp:
                opts = cp["options"]
                num = cp["number"]
                if num == 2.5:
                    pick = next(o for o in opts if "technical replicates" in o.lower())
                elif num == 2.3:
                    pick = next(o for o in opts if o.strip().lower() == "condition")
                else:
                    pick = opts[0]
                _http_json(
                    f"{base}/api/runs/{run_id}/checkpoint",
                    method="POST",
                    body={"message_id": cp["message_id"], "decision": pick},
                    headers=auth_hdr,
                )
            time.sleep(0.1)

        assert final_status == "blocked"
    finally:
        server.shutdown()
        server.server_close()


# ── 4. Sealed Docker container EnvironmentManager contract ───────────────────


def test_sealed_container_stack_matches_only_its_own_kind_and_fails_closed(monkeypatch):
    monkeypatch.setenv("ARIA_IMAGE_KIND", "rna")
    mgr = EnvironmentManager.__new__(EnvironmentManager)
    mgr._conda_ok = False
    mgr._env_cache = None
    mgr._env_cache_key = None
    mgr._named_conda_envs = set()

    envs = mgr.check_environments()
    assert envs["rna"] is True
    assert envs["hic"] is False
    assert envs["chromatin"] is False

    assert mgr._resolve_env("rna") == "aria-rna-env"
    cmd = mgr._build_stack_command(
        stack="rna",
        env_name="aria-rna-env",
        resolved_script=Path("/opt/aria/aria/scripts/rna_bulk_de.py"),
        input_file=Path("/tmp/in.json"),
        output_file=Path("/tmp/out.json"),
    )
    assert cmd[0] == sys.executable

    with pytest.raises(MissingEnvironment, match="aria-hic-env"):
        mgr._resolve_env("hic")


def test_sealed_bulk_container_allows_only_bulk_de_and_fails_closed(monkeypatch, tmp_path):
    from aria.agents.scrna.agent import scRNAAgent
    from aria.agents.setup_agent import SetupAgent
    from aria.utils import environment_manager as em

    root = Path(__file__).resolve().parents[1]
    monkeypatch.setenv("ARIA_IMAGE_KIND", "bulk")
    mgr = EnvironmentManager.__new__(EnvironmentManager)
    mgr.workspace = tmp_path / "ws"
    mgr.workspace.mkdir()
    (mgr.workspace / "failed").mkdir()
    mgr._conda_ok = False
    mgr._env_cache = None
    mgr._env_cache_key = None
    mgr._named_conda_envs = set()

    # Lean bulk image must NOT claim full aria-rna-env (with scanpy) is installed.
    envs = mgr.check_environments()
    assert envs["rna"] is False
    assert all(ok is False for ok in envs.values())
    assert mgr.is_bulk_rna_ready() is True
    assert mgr.get_status_report()["bulk_rna_ready"] is True
    assert mgr.get_status_report()["sealed_image_kind"] == "bulk"

    for stack in EnvironmentManager.STACKS:
        with pytest.raises(MissingEnvironment):
            mgr._resolve_env(stack)

    bulk_script = root / "aria" / "scripts" / "rna_bulk_de.py"
    assert mgr._sealed_container_allows_script("rna", bulk_script) is True
    cmd = mgr._build_stack_command(
        stack="rna",
        env_name="aria-rna-env",
        resolved_script=bulk_script,
        input_file=tmp_path / "in.json",
        output_file=tmp_path / "out.json",
    )
    assert cmd[0] == sys.executable

    # Spoofed script with the same basename outside aria/scripts/ is rejected.
    spoof = tmp_path / "rna_bulk_de.py"
    spoof.write_text("# spoof\n", encoding="utf-8")
    assert mgr._sealed_container_allows_script("rna", spoof) is False

    # Every non-bulk RNA script and every other stack fails closed without Popen.
    monkeypatch.setattr(em, "contract_for_script", lambda _p: None)
    monkeypatch.setattr(
        em.subprocess,
        "Popen",
        lambda *a, **k: pytest.fail("blocked script/stack must not launch subprocess"),
    )
    for bad_script in (
        "aria/scripts/rna_qc.py",
        "aria/scripts/rna_clustering.py",
        "aria/scripts/rna_pseudobulk_de.py",
        "aria/scripts/chromatin_bulk_diffacc.py",
        "aria/scripts/cross_modal_concordance.py",
        str(spoof),
    ):
        res = mgr.run_in_stack("rna", bad_script, {}, timeout=120)
        assert res["status"] == "error", bad_script
        assert res["error_type"] == "MissingEnvironment", bad_script
        assert "ARIA_IMAGE_KIND=bulk" in res["details"], bad_script
        assert "Dockerfile.rna" in res["details"], bad_script

    for other_stack in ("rnaseq", "chromatin", "hic", "integration", "tobias", "ingestion", "atacseq", "benchmark", "spatial"):
        res = mgr.run_in_stack(other_stack, str(bulk_script), {}, timeout=120)
        assert res["status"] == "error", other_stack
        assert res["error_type"] == "MissingEnvironment", other_stack

    # SetupAgent accepts bulk_RNA count matrix without conda or downloading genomes,
    # and fails closed on scRNA or raw FASTQ when conda/mamba are absent.
    import aria.agents.setup_agent as sa_mod

    sa = SetupAgent.__new__(SetupAgent)
    sa.genomes_dir = tmp_path / "genomes"
    sa.publish_status = lambda *a, **k: None
    sa.publish_finding = lambda *a, **k: None
    sa._ensure_conda = lambda *a, **k: pytest.fail("_ensure_conda must not run for bulk matrix in bulk image")
    sa._ensure_genome = lambda *a, **k: pytest.fail("_ensure_genome must not download FASTA in bulk image")
    ok_res = sa.run(
        "exp_bulk_ok",
        {
            "exp_context": {
                "organism": "Homo sapiens",
                "genome": "hg38",
                "modalities": {"bulk_RNA": [str(tmp_path / "counts.tsv")]},
            },
            "biological_intent": {},
        },
    )
    assert ok_res["status"] == "done"

    monkeypatch.setattr(sa_mod.shutil, "which", lambda _cmd: None)
    for bad_mods in (
        {"scRNA": [str(tmp_path / "pbmc.h5ad")]},
        {"bulk_RNA": [str(tmp_path / "s1_R1.fastq.gz")]},
        {"bulk_RNA_raw": [str(tmp_path / "s1_R1.fastq.gz")]},
        {"bulk_RNA": [str(tmp_path / "counts.tsv")], "scRNA": [str(tmp_path / "pbmc.h5ad")]},
    ):
        bad_res = sa.run(
            "exp_bulk_bad",
            {"exp_context": {"modalities": bad_mods}, "biological_intent": {}},
        )
        assert bad_res["status"] == "error", bad_mods
        assert bad_res["error_type"] == "SetupFailed", bad_mods
        assert "Dockerfile.rna" in bad_res["details"], bad_mods

    # scRNAAgent fails closed immediately inside ARIA_IMAGE_KIND=bulk.
    sc_agent = scRNAAgent.__new__(scRNAAgent)
    sc_agent.env = mgr
    sc_agent.publish_status = lambda *a, **k: None
    sc_res = sc_agent.run(
        "exp_sc",
        {"exp_context": {"modalities": {"scRNA": [str(tmp_path / "pbmc.h5ad")]}}, "biological_intent": {}},
    )
    assert sc_res["status"] == "failed"
    assert sc_res["reason"] == "unsupported_in_bulk_image"
    assert sc_res["error_type"] == "MissingEnvironment"

    # Allowlisted rna_bulk_de.py dispatches via sys.executable through run_in_stack.
    launched: list[list[str]] = []

    class _FakeProc:
        returncode = 0

        def __init__(self, out_path: str):
            self._out_path = out_path

        def communicate(self, timeout=None):
            Path(self._out_path).write_text('{"status": "success"}', encoding="utf-8")
            return ("", "")

    def _fake_popen(cmd_arg, *a, **k):
        launched.append(list(cmd_arg))
        return _FakeProc(cmd_arg[-1])

    monkeypatch.setattr(em.subprocess, "Popen", _fake_popen)
    bulk_run_res = mgr.run_in_stack("rna", "aria/scripts/rna_bulk_de.py", {}, timeout=120)
    assert bulk_run_res["status"] == "success"
    assert launched and launched[0][0] == sys.executable
    assert Path(launched[0][1]).name == "rna_bulk_de.py"


def test_aria_cli_version_flag_exits_cleanly(monkeypatch, capsys):
    from aria import tui
    from aria.version import __version__

    monkeypatch.setattr(sys, "argv", ["aria", "--version"])
    tui.main()
    out = capsys.readouterr().out.strip()
    assert out == f"aria-omics {__version__}"


def test_docker_compose_and_publish_workflow_exist():
    root = Path(__file__).resolve().parents[1]
    compose = (root / "docker-compose.yml").read_text(encoding="utf-8")
    assert "127.0.0.1:" in compose and "8765" in compose and "aria" in compose and "web" in compose
    wf = (root / ".github" / "workflows" / "publish-docker.yml").read_text(encoding="utf-8")
    assert "ghcr.io" in wf and "Dockerfile.bulk" in wf and "Dockerfile.rna" in wf
