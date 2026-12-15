"""Golden equivalence guard against the immutable ARIA ``v4.9.7`` core (P0.4).

Verifies that:
  1. ``aria/utils/stage_manifest.py`` and
     ``docs/benchmark_results/preprint_v1/human/*.csv`` retain their exact
     ``v4.9.7`` SHA-256 digests (always checked via pinned hashes, and also
     cross-checked against ``git show v4.9.7:<path>`` when the tag exists in a
     non-shallow checkout).
  2. ``aria/scripts/`` has zero diff relative to ``v4.9.7``, and
     ``aria/agents/narrative/reporting/`` diffs are bounded strictly to the
     HTML/CSS presentation polish commit (``27d6418``).
  3. ``stage_builtin_demo_dataset(..., seed=42)`` produces exact reproducible
     SHA-256 digests for ``demo_counts.tsv`` and ``sample_sheet.csv``.
  4. Running ``aria/scripts/rna_bulk_de.py`` (``pyDESeq2``) twice on the
     ``seed=42`` ``independent_donors`` matrix produces identical DEG counts and
     LFC/padj parity (gated for pure-Python CI lanes without ``pydeseq2``).
  5. ``run_demo_workflow(scenario="technical_replicates")`` remains blocked
     fail-closed along ``CP 2.5 -> CP 2.6`` without dispatching DE.
"""

from __future__ import annotations

import hashlib
import importlib.util
from pathlib import Path
import subprocess
from typing import Any

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
V497_TAG = "v4.9.7"
V497_COMMIT = "451642d550e0371d724a3a0b8f4a2fd0b8376f30"
REPORTING_POLISH_COMMIT = "27d641882ecffaedb4a0cbdf21a8568003a21e4e"

FROZEN_V497_SHA256: dict[str, str] = {
    "aria/utils/stage_manifest.py": (
        "c8c207d9cc9c1d00c08155b348523a8674872bcdfd335522c3511ae4c2553365"
    ),
    "docs/benchmark_results/preprint_v1/human/design_gold_TEMPLATE.csv": (
        "cac8ba5c05fda30af9ce703e8a307c5d25be279268e4c87af82040424d46e9fa"
    ),
    "docs/benchmark_results/preprint_v1/human/report_faithfulness_TEMPLATE.csv": (
        "17193803d6a2745045cc0c3b47b2ac945dc13550de4198c9662987ce28134a9d"
    ),
}

ALLOWED_REPORTING_DIFF_FILES: frozenset[str] = frozenset(
    {
        "aria/agents/narrative/reporting/methodology.py",
        "aria/agents/narrative/reporting/render.py",
        "aria/agents/narrative/reporting/sections.py",
        "aria/agents/narrative/reporting/styles.py",
    }
)

DEMO_SEED42_COUNTS_SHA256 = (
    "8fa28d4ed8482b154d2fa32e7eb65fff5ad226d59c817a151aad6d93ca2ae3e4"
)
DEMO_SEED42_SHEET_SHA256 = (
    "78b310683b9085e61e3eda5c60d2238995daae761ea2516cbfb77ae88a1fb67d"
)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _git_has_v497() -> bool:
    if not (REPO_ROOT / ".git").exists():
        return False
    try:
        proc = subprocess.run(
            ["git", "rev-parse", "--verify", "--quiet", f"{V497_TAG}^{{commit}}"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return False
    return proc.returncode == 0 and bool(proc.stdout.strip())


def _run_git(args: list[str], *, binary: bool = False) -> subprocess.CompletedProcess[Any]:
    return subprocess.run(
        ["git", *args],
        cwd=REPO_ROOT,
        capture_output=True,
        text=not binary,
        timeout=15,
        check=True,
    )


def test_frozen_v497_manifest_and_human_gold_hashes_unchanged() -> None:
    human_dir = REPO_ROOT / "docs" / "benchmark_results" / "preprint_v1" / "human"
    discovered_human = sorted(
        p.relative_to(REPO_ROOT).as_posix() for p in human_dir.glob("*.csv")
    )
    expected_human = sorted(
        rel for rel in FROZEN_V497_SHA256 if rel.startswith("docs/benchmark_results/preprint_v1/human/")
    )
    assert discovered_human == expected_human

    for rel, expected_sha in FROZEN_V497_SHA256.items():
        path = REPO_ROOT / rel
        assert path.is_file(), f"Missing frozen v4.9.7 file: {rel}"
        assert _sha256_file(path) == expected_sha, f"SHA-256 drift detected in {rel}"

    if _git_has_v497():
        resolved = _run_git(["rev-parse", f"{V497_TAG}^{{commit}}"]).stdout.strip()
        assert resolved == V497_COMMIT, (
            f"Tag {V497_TAG} must remain pinned to {V497_COMMIT}, found {resolved}"
        )
        for rel in FROZEN_V497_SHA256:
            tagged_bytes = _run_git(["show", f"{V497_TAG}:{rel}"], binary=True).stdout
            assert (REPO_ROOT / rel).read_bytes() == tagged_bytes, (
                f"Working tree bytes of {rel} differ from {V497_TAG}"
            )


def test_analytical_scripts_unchanged_since_v497() -> None:
    if not _git_has_v497():
        pytest.skip(f"Git tag {V497_TAG} not available (shallow clone or archive export)")

    diff = _run_git(
        [
            "diff",
            "--name-only",
            V497_TAG,
            "--",
            "aria/scripts/",
            "aria/utils/stage_manifest.py",
            "docs/benchmark_results/preprint_v1/human/",
        ]
    ).stdout.strip()
    assert diff == "", f"Unexpected analytical/frozen diff vs {V497_TAG}:\n{diff}"


def test_reporting_diff_since_v497_is_bounded_to_html_layout() -> None:
    if not _git_has_v497():
        pytest.skip(f"Git tag {V497_TAG} not available (shallow clone or archive export)")

    changed_raw = _run_git(
        ["diff", "--name-only", V497_TAG, "--", "aria/agents/narrative/reporting/"]
    ).stdout.splitlines()
    changed = {line.strip() for line in changed_raw if line.strip()}
    unexpected = sorted(changed - ALLOWED_REPORTING_DIFF_FILES)
    assert not unexpected, (
        f"Unexpected reporting file(s) changed vs {V497_TAG}: {unexpected}"
    )

    commits_raw = _run_git(
        ["log", "--format=%H", f"{V497_TAG}..HEAD", "--", "aria/agents/narrative/reporting/"]
    ).stdout.splitlines()
    commits = [line.strip() for line in commits_raw if line.strip()]
    assert commits == [REPORTING_POLISH_COMMIT], (
        f"Expected only presentation polish commit {REPORTING_POLISH_COMMIT} to touch "
        f"aria/agents/narrative/reporting/, found {commits}"
    )


def test_demo_dataset_seed42_exact_sha256_digests(tmp_path: Path) -> None:
    pytest.importorskip("numpy")
    pytest.importorskip("pydantic")
    from aria.demo_cli import stage_builtin_demo_dataset

    run_a = stage_builtin_demo_dataset(
        tmp_path / "ind_a", scenario="independent_donors", seed=42
    )
    run_b = stage_builtin_demo_dataset(
        tmp_path / "ind_b", scenario="independent_donors", seed=42
    )

    for staged in (run_a, run_b):
        assert _sha256_file(Path(staged["counts_path"])) == DEMO_SEED42_COUNTS_SHA256
        assert _sha256_file(Path(staged["sample_sheet_path"])) == DEMO_SEED42_SHEET_SHA256

    pr_a = stage_builtin_demo_dataset(
        tmp_path / "pr_a", scenario="technical_replicates", seed=42
    )
    pr_b = stage_builtin_demo_dataset(
        tmp_path / "pr_b", scenario="technical_replicates", seed=42
    )
    assert _sha256_file(Path(pr_a["counts_path"])) == _sha256_file(Path(pr_b["counts_path"]))
    assert _sha256_file(Path(pr_a["sample_sheet_path"])) == _sha256_file(
        Path(pr_b["sample_sheet_path"])
    )


def _load_de_table(pd: Any, contrast: dict[str, Any], out_dir: Path) -> Any:
    candidate = contrast.get("full_results_csv")
    table_path = (
        Path(candidate)
        if candidate and Path(candidate).is_file()
        else out_dir / "treated_vs_control" / "tables" / "de_all_genes.tsv"
    )
    assert table_path.is_file(), f"Missing DE results table at {table_path}"
    sep = "\t" if table_path.suffix == ".tsv" else ","
    df = pd.read_csv(table_path, sep=sep)
    assert "gene_id" in df.columns and "log2FoldChange" in df.columns and "padj" in df.columns
    return df.sort_values("gene_id").reset_index(drop=True)


def test_bulk_de_seed42_reproducible_deg_and_lfc_parity(
    tmp_path: Path, require_aria_stack: Any
) -> None:
    pytest.importorskip("numpy")
    pd = pytest.importorskip("pandas")
    pytest.importorskip("pydantic")

    use_in_process = importlib.util.find_spec("pydeseq2") is not None
    if not use_in_process:
        require_aria_stack("rna")

    from aria.demo_cli import stage_builtin_demo_dataset

    staged = stage_builtin_demo_dataset(
        tmp_path / "inputs", scenario="independent_donors", seed=42
    )
    meta_tsv = tmp_path / "metadata.tsv"
    pd.read_csv(staged["sample_sheet_path"]).set_index("sample_id").to_csv(
        meta_tsv, sep="\t"
    )

    if use_in_process:
        from aria.scripts.rna_bulk_de import bulk_rna_de

        def _execute(params: dict[str, Any]) -> dict[str, Any]:
            return bulk_rna_de(params)
    else:
        from aria.utils.environment_manager import EnvironmentManager

        mgr = EnvironmentManager(workspace_dir=str(tmp_path / "aria_ws"))

        def _execute(params: dict[str, Any]) -> dict[str, Any]:
            return mgr.run_in_stack("rna", "aria/scripts/rna_bulk_de.py", params, timeout=180)

    contrasts_out: list[dict[str, Any]] = []
    tables: list[Any] = []
    for idx in (1, 2):
        out_dir = tmp_path / f"de_run_{idx}"
        out_dir.mkdir()
        res = _execute(
            {
                "files": [staged["counts_path"]],
                "metadata_file": str(meta_tsv),
                "design_factor": "condition",
                "contrasts": [
                    {
                        "numerator": "treated",
                        "denominator": "control",
                        "name": "treated vs control",
                    }
                ],
                "organism": "Homo sapiens",
                "output_dir": str(out_dir),
                "run_pathways": False,
                "padj_threshold": 0.05,
                "lfc_threshold": 1.0,
                "n_cpus": 1,
            }
        )
        assert res.get("status") == "success", f"Run {idx} failed: {res}"
        c0 = (res.get("contrasts") or [{}])[0]
        assert c0.get("status") == "success", f"Contrast failed on run {idx}: {c0}"
        contrasts_out.append(c0)
        tables.append(_load_de_table(pd, c0, out_dir))

    c1, c2 = contrasts_out
    assert c1["n_genes_tested"] == c2["n_genes_tested"] == 250
    assert c1["n_significant"] == c2["n_significant"]
    assert c1["n_upregulated"] == c2["n_upregulated"]
    assert c1["n_downregulated"] == c2["n_downregulated"]
    assert set(c1["all_sig_gene_ids"]) == set(c2["all_sig_gene_ids"])

    df1, df2 = tables
    assert list(df1["gene_id"]) == list(df2["gene_id"])
    max_lfc_diff = float((df1["log2FoldChange"] - df2["log2FoldChange"]).abs().max())
    max_padj_diff = float((df1["padj"].fillna(1.0) - df2["padj"].fillna(1.0)).abs().max())
    assert max_lfc_diff <= 1e-12, f"Non-reproducible LFC drift: {max_lfc_diff}"
    assert max_padj_diff <= 1e-12, f"Non-reproducible padj drift: {max_padj_diff}"

    # Verify scientific recovery on the 40 planted genes (1..20 up, 21..40 down).
    assert c1["n_upregulated"] >= 10
    assert c1["n_downregulated"] >= 10
    planted_up = {f"GENE_{i:04d}" for i in range(1, 21)}
    planted_down = {f"GENE_{i:04d}" for i in range(21, 41)}
    up_ids = {str(g) for g in c1["up_gene_ids"]}
    down_ids = {str(g) for g in c1["down_gene_ids"]}
    assert up_ids.isdisjoint(planted_down), f"Sign flip into up_gene_ids: {up_ids & planted_down}"
    assert down_ids.isdisjoint(planted_up), f"Sign flip into down_gene_ids: {down_ids & planted_up}"
    unplanted_sig = (up_ids | down_ids) - (planted_up | planted_down)
    assert len(unplanted_sig) <= 2, f"Unexpected unplanted DEGs: {sorted(unplanted_sig)}"


def test_demo_technical_replicates_blocks_fail_closed_cp25_to_cp26(tmp_path: Path) -> None:
    pytest.importorskip("numpy")
    pytest.importorskip("pydantic")
    pytest.importorskip("litellm")
    from aria.demo_cli import run_demo_workflow

    res = run_demo_workflow(
        scenario="technical_replicates",
        auto=True,
        output_dir=tmp_path / "demo_pseudo",
        open_browser=False,
        quiet=True,
        timeout_s=30.0,
    )
    assert res["status"] == "blocked_fail_closed"
    assert res["report_html"] is None
    assert "insufficient_biological_replicates" in res["blocking_summary"]
    assert "Nominal residual df: 0" in res["blocking_summary"]

    cp_seq = [entry["checkpoint"] for entry in res["checkpoints"]]
    assert 2.5 in cp_seq and 2.6 in cp_seq
    assert cp_seq.index(2.5) < cp_seq.index(2.6)
    cp26 = next(entry for entry in res["checkpoints"] if entry["checkpoint"] == 2.6)
    assert cp26["status"] == "cancelled"
