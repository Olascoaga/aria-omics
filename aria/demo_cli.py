"""One-command guided demo for first-time ARIA users (`aria demo`).

Runs a complete, real, governed ARIA workflow end-to-end — zero API key
required (`zero_llm_replay=True`), zero internet required, and zero mocked
statistics (`pyDESeq2`, QC, `RunLedger`, `C1-C4` Claim Compiler, `report.html`,
`RO-Crate 1.1`, and `capsule.zip`).

Two built-in scenarios:
  1. ``independent_donors`` (default): 8 simulated independent donors (4 treated
     vs 4 control, 250 neutral genes with 40 planted true effects) demonstrating
     full governed differential expression + audited HTML report generation.
  2. ``technical_replicates`` (``--pseudorep``): 8 technical-replicate libraries
     from 2 pools demonstrating ARIA's live fail-closed ``CP 2.5`` -> ``CP 2.6``
     anti-pseudoreplication gate (collapsing to n=1 biological unit per group).
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import sys
import time
from typing import Any
import uuid
import webbrowser

import numpy as np

from aria.utils.environment_manager import env_manager

CHECKPOINT_PLAIN_EXPLANATIONS: dict[Any, str] = {
    1: "ARIA inspected your folder and detected the file type before touching any statistics.",
    2.1: "ARIA is confirming which samples belong to which experimental group so labels cannot be silently mixed up.",
    2.2: "ARIA confirms the organism and genome assembly so gene annotations and pathways match your study.",
    2.3: "ARIA confirms the main variable being compared (for example, 'condition' or 'treatment').",
    2.4: "ARIA checks whether samples were processed in separate batches that should be accounted for.",
    2.5: (
        "Why ARIA asks this: repeated measurements from the same donor or pool are technical replicates, "
        "not independent biological subjects. Confirming this prevents pseudoreplication and false positives."
    ),
    2.6: "Review the assembled statistical design (formula, biological replicate counts, residual df) before compute begins.",
    2: "Choose whether to run ARIA's recommended statistical analyses only, or include optional supported analyses.",
    5: "Your audited HTML report and reproducibility provenance are ready to review.",
}


def stage_builtin_demo_dataset(
    dest_dir: str | Path,
    *,
    scenario: str = "independent_donors",
    seed: int = 2026,
) -> dict[str, Any]:
    """Generate a clean, deterministic, explicitly labeled demo dataset on disk.

    Writes both a raw integer count matrix (``demo_counts.tsv``) and an explicit
    ``sample_sheet.csv`` so beginners can inspect how a clean ARIA input folder
    is structured. Refuses to write into a non-empty directory, file, or symlink
    so pre-existing user data is never deleted or overwritten.
    """
    raw_out = Path(dest_dir).expanduser()
    if raw_out.is_symlink():
        raise FileExistsError(
            f"Refusing to stage demo files at symlink destination: {raw_out}. "
            "Pass a new directory path."
        )
    out_dir = raw_out.resolve()
    if out_dir.exists():
        if not out_dir.is_dir():
            raise FileExistsError(f"Destination exists and is not a directory: {out_dir}")
        if any(out_dir.iterdir()):
            raise FileExistsError(
                f"Refusing to write demo files into non-empty directory: {out_dir}. "
                "Pass a new or empty directory so existing files are never modified or deleted."
            )
    else:
        out_dir.mkdir(parents=True, exist_ok=False)

    rng = np.random.default_rng(seed)

    if scenario == "technical_replicates":
        samples = [
            ("PoolA_rep1", "PoolA", "rep1"),
            ("PoolA_rep2", "PoolA", "rep2"),
            ("PoolA_rep3", "PoolA", "rep3"),
            ("PoolA_rep4", "PoolA", "rep4"),
            ("PoolB_rep1", "PoolB", "rep1"),
            ("PoolB_rep2", "PoolB", "rep2"),
            ("PoolB_rep3", "PoolB", "rep3"),
            ("PoolB_rep4", "PoolB", "rep4"),
        ]
        n_genes = 120
        base_mu_a = rng.lognormal(mean=4.8, sigma=1.1, size=n_genes)
        base_mu_b = base_mu_a * rng.lognormal(mean=0.0, sigma=0.7, size=n_genes)
        counts = np.zeros((n_genes, len(samples)), dtype=int)
        for col_idx, (_sid, grp, _rep) in enumerate(samples):
            mu = base_mu_a if grp == "PoolA" else base_mu_b
            # Small technical library-prep noise only
            counts[:, col_idx] = rng.poisson(np.maximum(1.0, mu * rng.uniform(0.95, 1.05)))
        groups = {
            "PoolA": [s for s, g, _ in samples if g == "PoolA"],
            "PoolB": [s for s, g, _ in samples if g == "PoolB"],
        }
        comparisons = [["PoolB", "PoolA"]]
        sample_meta = {s: {"condition": g, "replicate": r} for s, g, r in samples}
        question = (
            "Demo (technical replicates): compare PoolB versus PoolA across 4 technical "
            "libraries per reference pool to demonstrate ARIA's CP 2.5 anti-pseudoreplication gate."
        )
        replicate_col = "replicate"
        title = "Built-in Demo — Technical Replicate Pools (CP 2.5 Anti-Pseudoreplication)"
    else:
        samples = [
            ("donor01_ctrl", "control", "donor01"),
            ("donor02_ctrl", "control", "donor02"),
            ("donor03_ctrl", "control", "donor03"),
            ("donor04_ctrl", "control", "donor04"),
            ("donor05_treat", "treated", "donor05"),
            ("donor06_treat", "treated", "donor06"),
            ("donor07_treat", "treated", "donor07"),
            ("donor08_treat", "treated", "donor08"),
        ]
        n_genes = 250
        base_mu = rng.lognormal(mean=5.2, sigma=0.9, size=n_genes)
        fold = np.ones(n_genes, dtype=float)
        # 20 upregulated + 20 downregulated genes (clear >=4x true shift)
        fold[:20] = 5.0
        fold[20:40] = 0.2
        disp = 0.08  # realistic biological overdispersion
        counts = np.zeros((n_genes, len(samples)), dtype=int)
        for col_idx, (_sid, grp, _donor) in enumerate(samples):
            lib_scale = float(rng.uniform(0.85, 1.18))
            mu = np.maximum(2.0, base_mu * (fold if grp == "treated" else 1.0) * lib_scale)
            # Negative binomial via Gamma-Poisson mixture
            shape = 1.0 / disp
            lam = rng.gamma(shape=shape, scale=mu * disp)
            counts[:, col_idx] = rng.poisson(lam)
        groups = {
            "control": [s for s, g, _ in samples if g == "control"],
            "treated": [s for s, g, _ in samples if g == "treated"],
        }
        comparisons = [["treated", "control"]]
        sample_meta = {s: {"condition": g, "donor_id": d} for s, g, d in samples}
        question = (
            "Built-in benchmark demo (8 simulated independent donors: 4 treated versus 4 control). "
            "Perform sample QC and pyDESeq2 differential expression comparing treated versus control, "
            "and compile an audited HTML report with reproducibility provenance."
        )
        replicate_col = "donor_id"
        title = "Built-in Demo — 8 Independent Donors (4 Treated vs 4 Control)"

    gene_names = [f"GENE_{i:04d}" for i in range(1, n_genes + 1)]
    sample_ids = [s for s, _, _ in samples]

    counts_path = out_dir / "demo_counts.tsv"
    with counts_path.open("x", encoding="utf-8") as fh:
        fh.write("gene\t" + "\t".join(sample_ids) + "\n")
        for g_idx, gname in enumerate(gene_names):
            row_vals = "\t".join(str(int(v)) for v in counts[g_idx])
            fh.write(f"{gname}\t{row_vals}\n")

    sheet_path = out_dir / "sample_sheet.csv"
    with sheet_path.open("x", encoding="utf-8") as fh:
        fh.write(f"sample_id,condition,{replicate_col}\n")
        for sid, grp, unit in samples:
            fh.write(f"{sid},{grp},{unit}\n")

    return {
        "scenario": scenario,
        "title": title,
        "data_dir": str(out_dir),
        "counts_path": str(counts_path),
        "sample_sheet_path": str(sheet_path),
        "groups": groups,
        "comparisons": comparisons,
        "condition_col": "condition",
        "replicate_col": replicate_col,
        "sample_ids": sample_ids,
        "sample_metadata": sample_meta,
        "question": question,
    }


def _demo_auto_choice(
    cp_num: Any,
    question: str,
    options: list[str],
    *,
    scenario: str,
) -> str:
    opts = list(options or [])

    def _match(sub: str) -> str | None:
        for o in opts:
            if sub.lower() in o.lower():
                return o
        return None

    if cp_num == 1:
        return _match("confirm") or (opts[0] if opts else "Confirm and continue")
    if cp_num == 2.1:
        return _match("confirm groups") or opts[0]
    if cp_num == 2.2:
        return _match("homo sapiens (hg38)") or _match("homo sapiens") or opts[0]
    if cp_num == 2.3:
        return _match("condition") or opts[0]
    if cp_num == 2.4:
        return _match("ignore batch") or _match("no") or opts[0]
    if cp_num == 2.5:
        if scenario == "technical_replicates":
            return _match("technical replicates") or _match("not sure") or opts[-1]
        return _match("not sure") or _match("cancel") or opts[-1]
    if cp_num == 2.6:
        return _match("proceed") or _match("cancel") or opts[0]
    if cp_num == 2:
        return _match("recommended plan only") or _match("recommended") or opts[0]
    if cp_num == 5:
        return _match("accept report") or opts[0]
    if str(cp_num) == "bulk.contrast":
        return _match("run ") or opts[0]
    return opts[0] if opts else "Continue"


def _prompt_interactive_choice(
    cp_num: Any,
    question: str,
    options: list[str],
    *,
    default_choice: str,
) -> str:
    explain = CHECKPOINT_PLAIN_EXPLANATIONS.get(cp_num)
    print(f"\n--- Checkpoint {cp_num} ---")
    if explain:
        print(f"  [Guide] {explain}")
    print(question.strip())
    print("")
    default_idx = 1
    for i, opt in enumerate(options, start=1):
        marker = " (recommended)" if opt == default_choice else ""
        if opt == default_choice:
            default_idx = i
        print(f"  [{i}] {opt}{marker}")
    try:
        raw = input(f"Choose [1-{len(options)}, ENTER = {default_idx}]: ").strip()
    except EOFError:
        return default_choice
    if not raw:
        return default_choice
    if raw.isdigit() and 1 <= int(raw) <= len(options):
        return options[int(raw) - 1]
    return default_choice


def run_demo_workflow(
    *,
    scenario: str = "independent_donors",
    auto: bool = True,
    output_dir: Path | None = None,
    open_browser: bool = False,
    quiet: bool = False,
    timeout_s: float = 300.0,
) -> dict[str, Any]:
    """Execute a complete, real ARIA demo workflow and return structured results."""
    from aria.agents.narrative.ledger_export import (
        verify_reproducible_capsule,
        write_reproducible_capsule,
    )
    from aria.agents.orchestrator_agent import OrchestratorAgent
    from aria.bus.message_bus import bus
    from aria.headless import _find_report_on_disk
    from aria.memory.memory import ARIAMemory
    from aria.runtime.experiment_view import build_snapshot

    if scenario == "independent_donors":
        envs = env_manager.check_environments()
        if not envs.get("rna", False):
            return {
                "status": "missing_environment",
                "missing_stack": "rna",
                "missing_env": "aria-rna-env",
                "hint": "Install ARIA's primary RNA science stack with one command: aria setup rna",
            }

    base_dir = (output_dir or (Path.home() / ".aria" / "demos")).expanduser().resolve()
    base_dir.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    experiment_id = f"demo-{uuid.uuid4().hex[:8]}"
    run_dir = base_dir / f"{scenario}_{stamp}_{experiment_id}"
    run_dir.mkdir(parents=True, exist_ok=False)
    staged = stage_builtin_demo_dataset(run_dir / "inputs", scenario=scenario)
    mem_db = run_dir / "demo_memory.sqlite"

    sample_sheet = [{"sample_id": sid, **m} for sid, m in staged["sample_metadata"].items()]
    inferred_design = {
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
    }

    context = {
        "data_dir": staged["data_dir"],
        "user_question": staged["question"],
        "reproducible_mode": True,
        "zero_llm_replay": True,
        "enable_hypotheses": False,
        "decision_actor": "aria_demo_guided_walkthrough",
        "comparisons": staged["comparisons"],
        "library_types": {staged["counts_path"]: "bulk_RNA"},
        "geo_metadata": {
            "accession": f"DEMO-{scenario.upper()}",
            "data_type": "bulk_RNA",
            "organism": "Homo sapiens",
            "inferred_design": inferred_design,
        },
    }

    memory = ARIAMemory(db_path=str(mem_db))
    orchestrator = OrchestratorAgent(memory, llm=None)

    t0 = time.monotonic()
    loop_start = time.time()
    started = orchestrator.run(experiment_id, context)
    if started.get("status") != "started":
        memory.close()
        return {"status": "failed", "error": f"Orchestrator failed to start: {started!r}"}

    orchestrator.run_audit(experiment_id)
    decisions: list[dict[str, Any]] = []
    report_html: str | None = None
    terminal_status = "completed"
    blocking_summary = ""

    try:
        while True:
            pending = [
                m
                for m in bus.get_pending_checkpoints(experiment_id=experiment_id)
                if not m.payload.get("resolved")
            ]
            if pending:
                msg = pending[0]
                cp_num = msg.payload.get("checkpoint", "?")
                q_text = str(msg.payload.get("question") or "")
                opts = list(msg.payload.get("options") or ["Continue", "Cancel"])

                if cp_num == 1:
                    exp_ctx = msg.payload.get("context", {}).get("exp_context")
                    if isinstance(exp_ctx, dict):
                        exp_ctx.update(
                            {
                                "organism": "Homo sapiens",
                                "genome": "hg38",
                                "condition_col": staged["condition_col"],
                                "replicate_col": staged["replicate_col"],
                                "comparisons": staged["comparisons"],
                                "sample_ids": staged["sample_ids"],
                                "sample_metadata": staged["sample_metadata"],
                            }
                        )

                default_choice = _demo_auto_choice(cp_num, q_text, opts, scenario=scenario)
                if auto or not sys.stdin.isatty():
                    chosen = default_choice
                    if not quiet:
                        print(f"[ARIA demo] CP {cp_num}: {chosen}")
                else:
                    chosen = _prompt_interactive_choice(
                        cp_num, q_text, opts, default_choice=default_choice
                    )

                if cp_num == 2.6 and "BLOCKING" in q_text:
                    blocking_summary = q_text

                res = orchestrator.on_checkpoint_resolved(
                    message_id=msg.id,
                    user_decision=chosen,
                    experiment_id=experiment_id,
                )
                decisions.append(
                    {
                        "checkpoint": cp_num,
                        "chosen": chosen,
                        "status": str(res.get("status") or ""),
                    }
                )
                if res.get("status") == "cancelled":
                    terminal_status = "blocked_fail_closed" if blocking_summary else "cancelled"
                    break
                time.sleep(0.05)
                continue

            if scenario == "technical_replicates" and time.monotonic() - t0 > 15.0:
                terminal_status = "timeout"
                break

            snap = build_snapshot(experiment_id)
            report_html = snap.report_path or _find_report_on_disk(
                experiment_id,
                reproducible_mode=True,
                min_mtime=loop_start - 5.0,
            )
            if report_html:
                terminal_status = "completed"
                break

            if time.monotonic() - t0 > timeout_s:
                terminal_status = "timeout"
                break
            time.sleep(0.3)
    finally:
        memory.close()

    capsule_zip: str | None = None
    capsule_status: str | None = None
    if report_html and Path(report_html).is_file():
        rdir = Path(report_html).parent
        czip = run_dir / f"{experiment_id}_capsule.zip"
        write_reproducible_capsule(rdir, czip)
        cver = verify_reproducible_capsule(czip)
        capsule_zip = str(czip)
        capsule_status = str(cver.get("status") or "unknown")
        if open_browser:
            try:
                webbrowser.open(Path(report_html).resolve().as_uri())
            except webbrowser.Error:
                pass

    return {
        "status": terminal_status,
        "scenario": scenario,
        "experiment_id": experiment_id,
        "elapsed_seconds": round(time.monotonic() - t0, 2),
        "run_dir": str(run_dir),
        "data_dir": staged["data_dir"],
        "sample_sheet_path": staged["sample_sheet_path"],
        "report_html": report_html,
        "capsule_zip": capsule_zip,
        "capsule_status": capsule_status,
        "blocking_summary": blocking_summary,
        "checkpoints": decisions,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="aria demo",
        description="Run a 1-minute guided ARIA walkthrough (zero API key required).",
    )
    ap.add_argument(
        "--pseudorep",
        action="store_true",
        help="Run the 5-second CP 2.5 anti-pseudoreplication governance demo instead.",
    )
    ap.add_argument(
        "--auto",
        action="store_true",
        help="Answer demo checkpoints automatically without waiting for keyboard input.",
    )
    ap.add_argument(
        "--no-open",
        action="store_true",
        help="Do not attempt to open report.html in a web browser automatically.",
    )
    ap.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help=(
            "Parent directory where a new unique run subfolder will be created "
            "for staged demo inputs and capsule (existing files are never modified)."
        ),
    )
    ap.add_argument(
        "--json",
        action="store_true",
        help="Print structured JSON summary at completion.",
    )
    args = ap.parse_args(argv)

    scenario = "technical_replicates" if args.pseudorep else "independent_donors"
    if not args.json:
        print(f"\n=== ARIA Guided Demo ({scenario}) ===")
        print("No API key required — runs locally using ARIA's real statistical & governance core.\n")

    result = run_demo_workflow(
        scenario=scenario,
        auto=args.auto,
        output_dir=args.output_dir,
        open_browser=(not args.no_open and not args.json),
        quiet=args.json,
    )

    if args.json:
        print(json.dumps(result, indent=2))
        return 0 if result["status"] in {"completed", "blocked_fail_closed"} else 1

    if result["status"] == "missing_environment":
        print(f"[!] {result['hint']}")
        if not args.auto and sys.stdin.isatty():
            ans = input("Install `aria-rna-env` now with `aria setup rna`? [Y/n]: ").strip().lower()
            if ans not in {"n", "no"}:
                from aria.setup_cli import main as setup_main

                code = setup_main(["rna"])
                if code == 0:
                    print("\nRe-running `aria demo` now that aria-rna-env is ready...\n")
                    result = run_demo_workflow(
                        scenario=scenario,
                        auto=args.auto,
                        output_dir=args.output_dir,
                        open_browser=not args.no_open,
                    )
                else:
                    return code
            else:
                return 1
        else:
            return 1

    if result["status"] == "completed":
        print(f"\n[OK] Demo completed in {result['elapsed_seconds']}s!")
        print(f"  Sample folder:  {result['data_dir']}")
        print(f"  Sample sheet:   {result['sample_sheet_path']}")
        print(f"  Audited report: {result['report_html']}")
        if result.get("capsule_zip"):
            print(f"  Capsule ZIP:    {result['capsule_zip']} ({result['capsule_status']})")
        print("\nNext step: run `aria web` to analyze your own files with drag-and-drop in your browser!\n")
        return 0

    if result["status"] == "blocked_fail_closed":
        print(f"\n[OK] ARIA blocked pseudoreplicated DE fail-closed in {result['elapsed_seconds']}s!")
        print(result["blocking_summary"])
        return 0

    print(f"\n[ERROR] Demo ended with status={result['status']}: {result.get('error', '')}")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
