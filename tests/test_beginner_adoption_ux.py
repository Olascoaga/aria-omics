"""Tests for beginner-friendly adoption surfaces: aria init, aria demo, aria web,
and sealed single-stack Docker container dispatch."""

from __future__ import annotations

import base64
import json
from pathlib import Path
import sys
import threading
import time
import urllib.error
import urllib.request

import pytest
import yaml

from aria.demo_cli import run_demo_workflow, stage_builtin_demo_dataset
from aria.init_cli import get_provider_status, write_provider_config
from aria.utils.environment_manager import EnvironmentManager, MissingEnvironment
from aria.web_server import ARIAWebState, create_web_server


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


def _http_json(url: str, *, method: str = "GET", body: dict | None = None) -> tuple[int, dict]:
    data = json.dumps(body).encode("utf-8") if body is not None else None
    headers = {"Content-Type": "application/json"} if data is not None else {}
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=10) as resp:
            return resp.status, json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as err:
        return err.code, json.loads(err.read().decode("utf-8"))


def test_web_server_upload_sample_detection_settings_and_security(tmp_path, monkeypatch):
    monkeypatch.delenv("ANTHROPIC_API_KEY", raising=False)
    state = ARIAWebState(
        uploads_root=tmp_path / "uploads",
        reports_root=tmp_path / "reports",
        config_dir=tmp_path / "cfg",
    )
    # Place one safe report fixture to verify report listing and traversal blocking.
    rep_dir = tmp_path / "reports" / "aria_2026_demo"
    rep_dir.mkdir(parents=True)
    (rep_dir / "report.html").write_text("<html><body>ok</body></html>", encoding="utf-8")

    server = create_web_server("127.0.0.1", 0, state=state)
    port = server.server_address[1]
    base = f"http://127.0.0.1:{port}"
    th = threading.Thread(target=server.serve_forever, daemon=True)
    th.start()
    try:
        # 1. Landing HTML page
        with urllib.request.urlopen(f"{base}/", timeout=5) as resp:
            html_txt = resp.read().decode("utf-8")
            assert resp.status == 200
            assert "Drag &amp; drop your data files here" in html_txt
            assert "Configure AI / Ollama" in html_txt

        # 2. Sample-sheet template download
        with urllib.request.urlopen(f"{base}/api/sample-sheet-template", timeout=5) as resp:
            csv_txt = resp.read().decode("utf-8")
            assert "sample_id,condition,donor_id,batch" in csv_txt

        # 3. Upload TSV & auto-detect sample columns
        tsv = "gene\tctrl_1\tctrl_2\ttreat_1\ttreat_2\nG1\t10\t12\t50\t60\n"
        code, up = _http_json(
            f"{base}/api/uploads",
            method="POST",
            body={
                "filename": "my_counts.tsv",
                "content_base64": base64.b64encode(tsv.encode("utf-8")).decode("ascii"),
            },
        )
        assert code == 200
        assert up["filename"] == "my_counts.tsv"
        assert up["detected_samples"] == ["ctrl_1", "ctrl_2", "treat_1", "treat_2"]

        # Hidden / traversal filename rejected
        bad_code, _ = _http_json(
            f"{base}/api/uploads",
            method="POST",
            body={"filename": ".secret", "content_base64": base64.b64encode(b"x").decode("ascii")},
        )
        assert bad_code == 400

        # 4. Reports listing & traversal protection
        code, reps = _http_json(f"{base}/api/reports")
        assert code == 200
        assert any(r["dir_name"] == "aria_2026_demo" for r in reps["reports"])

        trav_code, _ = _http_json(f"{base}/api/reports/..%2F..%2Fetc/passwd")
        assert trav_code in (400, 404)

        # 5. Settings save (offline) & secret-free status
        code, saved = _http_json(
            f"{base}/api/settings/provider",
            method="POST",
            body={"provider": "ollama", "model": "llama3.1:8b", "test_connection": False},
        )
        assert code == 200
        assert saved["saved"]["heavy_model"] == "ollama/llama3.1:8b"

        code, st = _http_json(f"{base}/api/status")
        assert code == 200
        assert st["provider"]["configured_provider"] == "ollama"
    finally:
        server.shutdown()
        server.server_close()


def test_web_server_live_pseudorep_checkpoint_flow(tmp_path):
    pytest.importorskip("litellm")
    state = ARIAWebState(
        uploads_root=tmp_path / "uploads",
        reports_root=tmp_path / "reports",
        config_dir=tmp_path / "cfg",
    )
    server = create_web_server("127.0.0.1", 0, state=state)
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


def test_docker_compose_and_publish_workflow_exist():
    root = Path(__file__).resolve().parents[1]
    compose = (root / "docker-compose.yml").read_text(encoding="utf-8")
    assert "8765" in compose and "aria" in compose and "web" in compose
    wf = (root / ".github" / "workflows" / "publish-docker.yml").read_text(encoding="utf-8")
    assert "ghcr.io" in wf and "Dockerfile.rna" in wf
