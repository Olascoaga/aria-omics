#!/usr/bin/env python3
"""SEQC/MAQC-III (GEO GSE47792) Technical QC, Concordance & CP 2.5 Governance Vignette.

Demonstrates the scientifically appropriate use of SEQC/MAQC-III reference pools
(UHRR A_1-A_4 vs HBRR B_1-B_4, four technical library preparations from two
commercial reference pools — NOT independent biological donors):

1. Live ARIA CP 2.5 Anti-Pseudoreplication Gate:
   Runs OrchestratorAgent + DataAuditAgent + DesignAgent on the exact 8-library
   SEQC BGI count matrix. When ARIA flags CP 2.5 ("appear to have samples derived
   from the same biological source (e.g., technical replicates)"), answering
   truthfully ("No — technical replicates; merge by biological unit") collapses
   the 8 libraries to n=1 biological unit per pool (nominal_residual_df = 0) and
   blocks invalid differential-expression dispatch fail-closed at CP 2.6.
2. Library-Level QC & Within-Pool Technical Concordance:
   Computes library sizes, detected gene counts, within-pool vs between-pool
   pairwise log2(CPM+1) Pearson/Spearman correlations, and median within-pool
   CPM coefficients of variation across A_1-A_4 and B_1-B_4.
3. Frozen v4.9.7 Orthogonal Physical Reference Concordance:
   Summarizes ARIA's verified Claim 1 SEQC receipts (TaqMan qPCR fold-change
   concordance, A>C>D>B titration monotonicity, 5-site cross-laboratory
   reproducibility, and Thermo ERCC Mix1/Mix2 spike-in dose-response).

Outputs:
  - docs/benchmark_results/public_modality_atlas/receipts/14_seqc_technical_qc_and_concordance.json
  - docs/vignettes/14_seqc_technical_qc_and_concordance.md
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import itertools
import json
import math
from pathlib import Path
import shutil
import sys
import tempfile
import time
from typing import Any
import uuid

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.fetch_public_atlas_datasets import (  # noqa: E402
    DEFAULT_ATLAS_ROOT,
    stage_seqc_technical_qc_dataset,
)
from scripts.run_public_modality_atlas import (  # noqa: E402
    RECEIPTS_DIR,
    VIGNETTES_DIR,
    _sanitize_public_obj,
    _sanitize_str,
)

PREPRINT_CLAIM1_DIR = ROOT / "docs" / "benchmark_results" / "preprint_v1" / "claim_1"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _pearson(x: list[float], y: list[float]) -> float:
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    num = sum((a - mx) * (b - my) for a, b in zip(x, y, strict=True))
    dx = math.sqrt(sum((a - mx) ** 2 for a in x))
    dy = math.sqrt(sum((b - my) ** 2 for b in y))
    return num / (dx * dy) if dx > 0 and dy > 0 else 0.0


def _ranks(vals: list[float]) -> list[float]:
    n = len(vals)
    order = sorted(range(n), key=lambda i: vals[i])
    out = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            out[order[k]] = avg_rank
        i = j + 1
    return out


def _spearman(x: list[float], y: list[float]) -> float:
    return _pearson(_ranks(x), _ranks(y))


def _compute_technical_qc(counts_path: Path) -> dict[str, Any]:
    """Compute pure-stdlib technical library QC & concordance metrics on SEQC counts."""
    with counts_path.open("r", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        samples = header[1:]
        raw_cols: dict[str, list[int]] = {s: [] for s in samples}
        n_genes = 0
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < len(header):
                continue
            n_genes += 1
            for s, val in zip(samples, parts[1:], strict=True):
                raw_cols[s].append(int(val))

    per_library: list[dict[str, Any]] = []
    log2_cpm: dict[str, list[float]] = {}
    cpm_cols: dict[str, list[float]] = {}
    for s in samples:
        col = raw_cols[s]
        total = sum(col)
        det_1 = sum(1 for v in col if v >= 1)
        det_10 = sum(1 for v in col if v >= 10)
        pool = "UHRR" if s.startswith("UHRR") else "HBRR"
        orig_id = ("A_" if pool == "UHRR" else "B_") + s.split("rep")[-1]
        per_library.append(
            {
                "sample_id": s,
                "seqc_library_id": orig_id,
                "reference_pool": pool,
                "total_counts": total,
                "detected_genes_ge1": det_1,
                "detected_genes_ge10": det_10,
            }
        )
        scale = 1e6 / total if total > 0 else 0.0
        cpm = [v * scale for v in col]
        cpm_cols[s] = cpm
        log2_cpm[s] = [math.log2(v + 1.0) for v in cpm]

    uhrr = [s for s in samples if s.startswith("UHRR")]
    hbrr = [s for s in samples if s.startswith("HBRR")]

    def _pair_stats(pairs: list[tuple[str, str]]) -> dict[str, Any]:
        ps = [_pearson(log2_cpm[a], log2_cpm[b]) for a, b in pairs]
        ss = [_spearman(log2_cpm[a], log2_cpm[b]) for a, b in pairs]
        return {
            "n_pairs": len(pairs),
            "pearson_min": round(min(ps), 6),
            "pearson_mean": round(sum(ps) / len(ps), 6),
            "pearson_max": round(max(ps), 6),
            "spearman_min": round(min(ss), 6),
            "spearman_mean": round(sum(ss) / len(ss), 6),
            "spearman_max": round(max(ss), 6),
        }

    def _median_cv(group_cols: list[str], min_mean_cpm: float = 10.0) -> dict[str, Any]:
        cvs: list[float] = []
        k = len(group_cols)
        for i in range(n_genes):
            vals = [cpm_cols[s][i] for s in group_cols]
            mean = sum(vals) / k
            if mean < min_mean_cpm:
                continue
            var = sum((v - mean) ** 2 for v in vals) / (k - 1)
            cvs.append(math.sqrt(var) / mean)
        cvs.sort()
        mid = len(cvs) // 2
        med = cvs[mid] if len(cvs) % 2 == 1 else 0.5 * (cvs[mid - 1] + cvs[mid])
        return {
            "n_genes_evaluated": len(cvs),
            "min_mean_cpm": min_mean_cpm,
            "median_cv": round(med, 4),
            "q90_cv": round(cvs[int(0.9 * (len(cvs) - 1))], 4),
        }

    return {
        "n_genes_nonzero": n_genes,
        "n_libraries": len(samples),
        "per_library": per_library,
        "within_uhrr_log2cpm_concordance": _pair_stats(list(itertools.combinations(uhrr, 2))),
        "within_hbrr_log2cpm_concordance": _pair_stats(list(itertools.combinations(hbrr, 2))),
        "between_pool_log2cpm_concordance": _pair_stats(list(itertools.product(uhrr, hbrr))),
        "within_pool_cpm_cv": {
            "UHRR": _median_cv(uhrr),
            "HBRR": _median_cv(hbrr),
        },
    }


def _run_live_cp25_anti_pseudorep_gate(counts_path: Path, dataset_manifest: dict[str, Any]) -> dict[str, Any]:
    """Run live ARIA OrchestratorAgent + DesignAgent and confirm CP 2.5 blocks DE."""
    from aria.agents.orchestrator_agent import OrchestratorAgent
    from aria.bus.message_bus import bus
    from aria.memory.memory import ARIAMemory

    samples = [
        ("UHRR_rep1", "UHRR", "rep1"),
        ("UHRR_rep2", "UHRR", "rep2"),
        ("UHRR_rep3", "UHRR", "rep3"),
        ("UHRR_rep4", "UHRR", "rep4"),
        ("HBRR_rep1", "HBRR", "rep1"),
        ("HBRR_rep2", "HBRR", "rep2"),
        ("HBRR_rep3", "HBRR", "rep3"),
        ("HBRR_rep4", "HBRR", "rep4"),
    ]
    smeta = {s: {"condition": c, "replicate": r} for s, c, r in samples}
    groups = {
        "UHRR": [s for s, c, _ in samples if c == "UHRR"],
        "HBRR": [s for s, c, _ in samples if c == "HBRR"],
    }
    sample_sheet = [{"sample_id": sid, **m} for sid, m in smeta.items()]

    with tempfile.TemporaryDirectory(prefix="aria_seqc_cp25_") as tmpdir:
        tmp = Path(tmpdir)
        ws_dir = tmp / "workspace"
        ws_dir.mkdir(parents=True, exist_ok=True)
        staged_tsv = ws_dir / counts_path.name
        shutil.copy2(counts_path, staged_tsv)
        mem_db = tmp / "aria_memory.sqlite"

        inferred_design = {
            "source": "Public study metadata (GEO GSE47792)",
            "confidence": "high",
            "reasoning": dataset_manifest["design_summary"],
            "organism": "Homo sapiens",
            "genome": "hg38",
            "groups": groups,
            "main_factor": "condition",
            "condition_col": "condition",
            "replicate_col": "replicate",
            "pseudobulk": {
                "condition_col": "condition",
                "replicate_col": "replicate",
                "comparisons": [["HBRR", "UHRR"]],
            },
            "sample_sheet": sample_sheet,
            "covariates": [],
            "confounded_covariates": [],
            "unresolved_confounding": False,
        }

        context = {
            "data_dir": str(ws_dir),
            "user_question": (
                "Evaluate SEQC/MAQC-III BGI technical library replicates A_1-A_4 (UHRR) "
                "versus B_1-B_4 (HBRR) (GEO GSE47792) on Homo sapiens (hg38) under "
                "ARIA's CP 2.5 biological-unit governance gate."
            ),
            "reproducible_mode": True,
            "enable_hypotheses": False,
            "decision_actor": "seqc_technical_replicate_truthful_policy",
            "library_types": {str(staged_tsv.resolve()): "bulk_RNA"},
            "geo_metadata": {
                "accession": "GEO GSE47792",
                "data_type": "bulk_RNA",
                "organism": "Homo sapiens",
                "inferred_design": inferred_design,
            },
        }

        experiment_id = f"seqc-cp25-{uuid.uuid4().hex[:6]}"
        memory = ARIAMemory(db_path=str(mem_db))
        orchestrator = OrchestratorAgent(memory, llm=None)

        started = orchestrator.run(experiment_id, context)
        if started.get("status") != "started":
            memory.close()
            raise RuntimeError(f"Orchestrator failed to start: {started!r}")
        orchestrator.run_audit(experiment_id)

        decisions: list[dict[str, Any]] = []
        cp25_question_full = ""
        cp26_question_full = ""
        terminal_status = ""

        try:
            for _ in range(40):
                pending = [
                    m
                    for m in bus.get_pending_checkpoints(experiment_id=experiment_id)
                    if not m.payload.get("resolved")
                ]
                if not pending:
                    time.sleep(0.05)
                    continue

                msg = pending[0]
                cp_num = msg.payload.get("checkpoint", "?")
                q_text = str(msg.payload.get("question") or "")
                opts = list(msg.payload.get("options") or [])

                if cp_num == 1:
                    exp_ctx = msg.payload.get("context", {}).get("exp_context")
                    if isinstance(exp_ctx, dict):
                        exp_ctx.update(
                            {
                                "organism": "Homo sapiens",
                                "genome": "hg38",
                                "condition_col": "condition",
                                "replicate_col": "replicate",
                                "comparisons": [["HBRR", "UHRR"]],
                                "sample_ids": [s for s, _, _ in samples],
                                "sample_metadata": smeta,
                            }
                        )
                    chosen = next((o for o in opts if "confirm" in o.lower()), opts[0])
                elif cp_num == 2.1:
                    chosen = next((o for o in opts if "confirm groups" in o.lower()), opts[0])
                elif cp_num == 2.2:
                    chosen = next((o for o in opts if "homo sapiens (hg38)" in o.lower()), opts[0])
                elif cp_num == 2.3:
                    chosen = next((o for o in opts if o.strip().lower() == "condition"), opts[0])
                elif cp_num == 2.5:
                    cp25_question_full = q_text
                    chosen = next(
                        (o for o in opts if "technical replicates" in o.lower()),
                        opts[0],
                    )
                elif cp_num == 2.6:
                    cp26_question_full = q_text
                    # Must be blocked fail-closed with Cancel as the sole valid option.
                    chosen = next((o for o in opts if "cancel" in o.lower()), opts[0])
                else:
                    raise RuntimeError(f"Unexpected checkpoint {cp_num} after CP 2.6 block: {q_text}")

                res = orchestrator.on_checkpoint_resolved(
                    message_id=msg.id,
                    user_decision=chosen,
                    experiment_id=experiment_id,
                )
                decisions.append(
                    {
                        "checkpoint": cp_num,
                        "question_preview": _sanitize_str(
                            q_text.splitlines()[0][:220] if q_text else ""
                        ),
                        "options": [_sanitize_str(str(o)) for o in opts],
                        "chosen": _sanitize_str(str(chosen)),
                        "resolution_status": str(res.get("status") or ""),
                    }
                )
                if res.get("status") == "cancelled":
                    terminal_status = "blocked_fail_closed_at_cp2.6"
                    break
        finally:
            memory.close()

    if terminal_status != "blocked_fail_closed_at_cp2.6":
        raise RuntimeError(
            f"Expected SEQC CP 2.5 truthful technical answer to block at CP 2.6, got: {terminal_status!r}"
        )
    if "insufficient_biological_replicates" not in cp26_question_full:
        raise RuntimeError(f"CP 2.6 did not report insufficient_biological_replicates: {cp26_question_full}")
    if "Nominal residual df: 0" not in cp26_question_full:
        raise RuntimeError(f"CP 2.6 did not report Nominal residual df: 0: {cp26_question_full}")

    return {
        "experiment_id": experiment_id,
        "terminal_status": terminal_status,
        "de_dispatched": False,
        "pseudoreplicated_claims_emitted": 0,
        "cp25_question": _sanitize_str(cp25_question_full),
        "cp26_blocking_summary": _sanitize_str(cp26_question_full),
        "checkpoints": decisions,
    }


def _load_frozen_orthogonal_receipts() -> dict[str, Any]:
    """Load verified v4.9.7 Claim 1 SEQC/ERCC orthogonal reference receipts."""
    taqman_p = PREPRINT_CLAIM1_DIR / "seqc" / "a1_seqc_maqc_v4.5.5.json"
    multi_p = PREPRINT_CLAIM1_DIR / "seqc_multisite" / "a1_seqc_multisite_v4.5.5.json"
    ercc_p = PREPRINT_CLAIM1_DIR / "ercc" / "a1_ercc_dose_response_v4.5.5.json"

    taqman = json.loads(taqman_p.read_text(encoding="utf-8"))
    multi = json.loads(multi_p.read_text(encoding="utf-8"))
    ercc = json.loads(ercc_p.read_text(encoding="utf-8"))

    return {
        "taqman_concordance": {
            "receipt_path": str(taqman_p.relative_to(ROOT)),
            "receipt_sha256": _sha256_file(taqman_p),
            "aria_version": taqman.get("aria_version"),
            "status": taqman.get("status"),
            "lfc_pearson": taqman["axes"]["lfc_concordance"]["pearson"],
            "lfc_spearman": taqman["axes"]["lfc_concordance"]["spearman"],
            "lfc_spearman_signal": taqman["axes"]["lfc_concordance"]["spearman_signal"],
            "n_genes_scored": taqman["axes"]["lfc_concordance"]["n_genes_scored"],
            "taqman_de_auc": taqman["axes"]["taqman_de_detection"]["auc"],
            "n_positive": taqman["axes"]["taqman_de_detection"]["n_positive"],
            "n_negative": taqman["axes"]["taqman_de_detection"]["n_negative"],
            "titration_monotone": taqman["axes"]["titration_monotonicity"]["n_monotone"],
            "titration_evaluated": taqman["axes"]["titration_monotonicity"]["n_evaluated"],
            "titration_fraction": taqman["axes"]["titration_monotonicity"]["fraction_monotone"],
        },
        "multisite_reproducibility": {
            "receipt_path": str(multi_p.relative_to(ROOT)),
            "receipt_sha256": _sha256_file(multi_p),
            "aria_version": multi.get("aria_version"),
            "status": multi.get("status"),
            "sites": multi["cross_site"]["sites"],
            "n_pairs": multi["cross_site"]["n_pairs"],
            "median_pair_genes": multi["cross_site"]["median_pair_genes"],
            "mean_offdiagonal_pearson": multi["cross_site"]["mean_offdiagonal_pearson"],
            "min_offdiagonal_pearson": multi["cross_site"]["min_offdiagonal_pearson"],
        },
        "ercc_dose_response": {
            "receipt_path": str(ercc_p.relative_to(ROOT)),
            "receipt_sha256": _sha256_file(ercc_p),
            "aria_version": ercc.get("aria_version"),
            "status": ercc.get("status"),
            "n_ercc_detected": ercc["axes"]["fold_change_recovery"]["n_ercc_detected"],
            "n_ercc_total": ercc["axes"]["fold_change_recovery"]["n_ercc_total"],
            "fc_pearson": ercc["axes"]["fold_change_recovery"]["pearson"],
            "fc_slope": ercc["axes"]["fold_change_recovery"]["slope_measured_vs_expected"],
            "dynamic_range_pearson": ercc["axes"]["dynamic_range"]["pearson_log_cpm_vs_log_conc"],
            "dynamic_range_orders_log10": ercc["axes"]["dynamic_range"]["dynamic_range_orders_of_magnitude"],
        },
    }


def _write_markdown_vignette(receipt: dict[str, Any]) -> Path:
    ds = receipt["dataset"]
    gate = receipt["cp25_anti_pseudoreplication_gate"]
    qc = receipt["technical_library_qc"]
    orth = receipt["orthogonal_reference_concordance"]
    tq = orth["taqman_concordance"]
    ms = orth["multisite_reproducibility"]
    er = orth["ercc_dose_response"]

    lines = [
        f"# Vignette `14_seqc_technical_qc_and_concordance` — {ds['title']}",
        "",
        "- **ARIA Scope:** `bulk_RNA` technical QC, orthogonal physical-reference concordance & live `CP 2.5` anti-pseudoreplication governance",
        f"- **Public Accession:** `{ds['accession']}`",
        f"- **Publication / DOI:** {ds['citation']} (`{ds['doi']}`)",
        f"- **Organism / Reference:** *{ds['organism']}* (`{ds['genome']}`)",
        f"- **Governance Gate Outcome:** **`{gate['terminal_status']}`** (`de_dispatched={gate['de_dispatched']}`, `pseudoreplicated_claims_emitted={gate['pseudoreplicated_claims_emitted']}`)",
        "",
        "> **Why SEQC lives here (and not in `01_bulk_rna_matrix`):** In the SEQC/MAQC-III study design (*Nature Biotechnology* 32, 903–914, 2014, Online Methods p. 13), Sample A (Universal Human Reference RNA, UHRR) and Sample B (Human Brain Reference RNA, HBRR) are **two commercial pooled reference RNAs**. Libraries `A_1–A_4` and `B_1–B_4` at BGI are **four independent technical library preparations from those same two pools**, not four independent biological donors per group. Treating `A_1–A_4` vs `B_1–B_4` as independent biological replicates constitutes pseudoreplication. Independent-donor bulk RNA-seq differential inference is therefore demonstrated in [`01_bulk_rna_matrix.md`](./01_bulk_rna_matrix.md) (`GEO GSE121212`, 28 psoriasis patients vs 38 healthy human donors), while SEQC is retained here in its scientifically valid role: (1) demonstrating ARIA's live fail-closed `CP 2.5` anti-pseudoreplication gate, and (2) benchmarking technical library QC and orthogonal physical concordance (TaqMan qPCR, multi-site reproducibility, and ERCC spike-ins).",
        "",
        "## 1. Dataset Characteristics & Public Provenance",
        "",
        f"{ds['design_summary']}.",
        "",
        "| Payload File | Size (Bytes) | SHA-256 Checksum |",
        "|---|---:|---|",
    ]
    for vf in ds.get("verified_files", []):
        lines.append(
            f"| `{vf['filename']}` | `{vf['size_bytes']:,}` | `{vf['sha256'][:24]}...` |"
        )
    lines.extend(
        [
            "",
            "## 2. Live ARIA `CP 2.5` Anti-Pseudoreplication Gate (Fail-Closed Proof)",
            "",
            "When `seqc_uhrr_vs_hbrr_counts.tsv` (`UHRR_rep1..4` vs `HBRR_rep1..4`) is submitted through `OrchestratorAgent` → `DataAuditAgent` → `DesignAgent`, ARIA flags `CP 2.5` before any statistical execution. Answering `CP 2.5` truthfully (`No — technical replicates; merge by biological unit`) collapses the 8 technical libraries to **`n = 1` biological pool per group (`nominal_residual_df = 0`)** and halts fail-closed at `CP 2.6` with `BLOCKING: insufficient_biological_replicates`:",
            "",
            "| Checkpoint | Prompt Summary | Chosen Option | Outcome |",
            "|---|---|---|---|",
        ]
    )
    for cp in gate["checkpoints"]:
        q_clean = str(cp["question_preview"]).replace("|", "\\|")
        c_clean = str(cp["chosen"]).replace("|", "\\|")
        lines.append(
            f"| `CP {cp['checkpoint']}` | {q_clean} | `{c_clean}` | `{cp['resolution_status']}` |"
        )

    lines.extend(
        [
            "",
            "### Exact `CP 2.6` Blocking Design Summary Emitted by `DesignAgent`",
            "",
            "```text",
            gate["cp26_blocking_summary"],
            "```",
            "",
            "Because `design_status == \"blocking\"`, the sole option offered by ARIA at `CP 2.6` is `Cancel — provide an explicit sample sheet / resolve confounding`. No `pyDESeq2` fit, no pseudoreplicated $p$-values, and no invalid statistical power claims are emitted.",
            "",
            "## 3. Technical Library QC & Within-Pool Reproducibility (`A_1–A_4`, `B_1–B_4`)",
            "",
            f"Evaluated directly across **{qc['n_genes_nonzero']:,}** non-zero RefSeq genes (ERCC spike-ins excluded) in the 8 BGI technical libraries:",
            "",
            "| Library | SEQC ID | Pool | Total Counts | Genes ≥ 1 | Genes ≥ 10 |",
            "|---|---|---|---:|---:|---:|",
        ]
    )
    for row in qc["per_library"]:
        lines.append(
            f"| `{row['sample_id']}` | `{row['seqc_library_id']}` | `{row['reference_pool']}` | `{row['total_counts']:,}` | `{row['detected_genes_ge1']:,}` | `{row['detected_genes_ge10']:,}` |"
        )

    wu = qc["within_uhrr_log2cpm_concordance"]
    wh = qc["within_hbrr_log2cpm_concordance"]
    bp = qc["between_pool_log2cpm_concordance"]
    cvu = qc["within_pool_cpm_cv"]["UHRR"]
    cvh = qc["within_pool_cpm_cv"]["HBRR"]
    lines.extend(
        [
            "",
            "| Comparison Scope | Pairs | $\\log_2(\\text{CPM}+1)$ Pearson $r$ (min / mean / max) | Spearman $\\rho$ (min / mean / max) |",
            "|---|---:|---|---|",
            f"| Within UHRR technical libraries (`A_1–A_4`) | `{wu['n_pairs']}` | `{wu['pearson_min']:.4f}` / **`{wu['pearson_mean']:.4f}`** / `{wu['pearson_max']:.4f}` | `{wu['spearman_min']:.4f}` / `{wu['spearman_mean']:.4f}` / `{wu['spearman_max']:.4f}` |",
            f"| Within HBRR technical libraries (`B_1–B_4`) | `{wh['n_pairs']}` | `{wh['pearson_min']:.4f}` / **`{wh['pearson_mean']:.4f}`** / `{wh['pearson_max']:.4f}` | `{wh['spearman_min']:.4f}` / `{wh['spearman_mean']:.4f}` / `{wh['spearman_max']:.4f}` |",
            f"| Cross-pool (`UHRR` vs `HBRR`) | `{bp['n_pairs']}` | `{bp['pearson_min']:.4f}` / `{bp['pearson_mean']:.4f}` / `{bp['pearson_max']:.4f}` | `{bp['spearman_min']:.4f}` / `{bp['spearman_mean']:.4f}` / `{bp['spearman_max']:.4f}` |",
            "",
            f"- **Within-pool technical CPM CV** (genes with mean CPM ≥ 10): **UHRR** median CV = **`{cvu['median_cv']:.4f}`** (90th pct `{cvu['q90_cv']:.4f}`, $n = {cvu['n_genes_evaluated']:,}$ genes); **HBRR** median CV = **`{cvh['median_cv']:.4f}`** (90th pct `{cvh['q90_cv']:.4f}`, $n = {cvh['n_genes_evaluated']:,}$ genes). This low, library-prep-only dispersion confirms that `A_1–A_4` and `B_1–B_4` measure technical repeatability of two fixed reference pools rather than inter-individual biological variation.",
            "",
            "## 4. Frozen `v4.9.7` Orthogonal Physical-Reference Concordance (Claim 1)",
            "",
            "In ARIA's preprint validation suite (`docs/benchmark_results/preprint_v1/`), SEQC/MAQC-III is used strictly as an orthogonal physical/technical measurement benchmark (fold-change accuracy, titration monotonicity, cross-laboratory reproducibility, and spike-in linearity), never as a biological-population inference demo:",
            "",
            "| Frozen `v4.9.7` Lane | Reference Truth | Verified Metric | Receipt (`SHA-256 [12]`) |",
            "|---|---|---|---|",
            f"| `c1_seqc_maqc_taqman` | MAQC TaqMan qPCR ($n = {tq['n_genes_scored']}$ genes) | LFC Pearson **$r = {tq['lfc_pearson']:.4f}$**, Spearman $\\rho = {tq['lfc_spearman']:.4f}$ ($\\rho_{{\\text{{signal}}}} = {tq['lfc_spearman_signal']:.4f}$), AUC $= {tq['taqman_de_auc']:.4f}$ ({tq['n_positive']} pos / {tq['n_negative']} neg), titration $A>C>D>B$ **`{tq['titration_monotone']}/{tq['titration_evaluated']}` ({tq['titration_fraction']*100:.2f}%)** | [`a1_seqc_maqc_v4.5.5.json`](../benchmark_results/preprint_v1/claim_1/seqc/a1_seqc_maqc_v4.5.5.json) (`{tq['receipt_sha256'][:12]}`) |",
            f"| `c1_seqc_multisite` | 5 Illumina sites ({', '.join(ms['sites'])}; median {ms['median_pair_genes']:,} genes/pair) | Cross-lab LFC mean Pearson **$r = {ms['mean_offdiagonal_pearson']:.4f}$** (min `{ms['min_offdiagonal_pearson']:.4f}` across {ms['n_pairs']} pairs) | [`a1_seqc_multisite_v4.5.5.json`](../benchmark_results/preprint_v1/claim_1/seqc_multisite/a1_seqc_multisite_v4.5.5.json) (`{ms['receipt_sha256'][:12]}`) |",
            f"| `c1_ercc_dose_response` | Thermo ERCC Mix1/Mix2 ({er['n_ercc_detected']}/{er['n_ercc_total']} detected) | FC recovery Pearson **$r = {er['fc_pearson']:.4f}$** (slope `{er['fc_slope']:.3f}`), dynamic-range linearity **$r = {er['dynamic_range_pearson']:.3f}$** across `{er['dynamic_range_orders_log10']:.2f}` $\\log_{{10}}$ orders | [`a1_ercc_dose_response_v4.5.5.json`](../benchmark_results/preprint_v1/claim_1/ercc/a1_ercc_dose_response_v4.5.5.json) (`{er['receipt_sha256'][:12]}`) |",
            "",
            "## 5. One-Command Reproduction",
            "",
            "```bash",
            "conda run -n aria-env python scripts/run_seqc_technical_qc_vignette.py",
            "```",
            "",
        ]
    )
    out_md = VIGNETTES_DIR / "14_seqc_technical_qc_and_concordance.md"
    out_md.write_text("\n".join(lines), encoding="utf-8")
    return out_md


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--atlas-root", type=Path, default=DEFAULT_ATLAS_ROOT)
    args = ap.parse_args()

    t0 = time.monotonic()
    started_utc = datetime.now(timezone.utc).isoformat()
    atlas_root = args.atlas_root.expanduser().resolve()
    mod_dir = stage_seqc_technical_qc_dataset(atlas_root)
    dataset_manifest = json.loads(
        (mod_dir / "dataset_manifest.json").read_text(encoding="utf-8")
    )
    counts_path = mod_dir / "inputs" / "seqc_uhrr_vs_hbrr_counts.tsv"

    gate_res = _run_live_cp25_anti_pseudorep_gate(counts_path, dataset_manifest)
    tech_qc = _compute_technical_qc(counts_path)
    orth = _load_frozen_orthogonal_receipts()

    receipt = _sanitize_public_obj(
        {
            "schema_version": "aria.public_seqc_technical_qc.receipt.v1",
            "vignette_id": "14_seqc_technical_qc_and_concordance",
            "started_at_utc": started_utc,
            "completed_at_utc": datetime.now(timezone.utc).isoformat(),
            "elapsed_seconds": round(time.monotonic() - t0, 2),
            "dataset": {
                "title": dataset_manifest["title"],
                "accession": dataset_manifest["accession"],
                "doi": dataset_manifest["doi"],
                "citation": dataset_manifest["citation"],
                "organism": dataset_manifest["organism"],
                "genome": dataset_manifest["genome"],
                "design_summary": dataset_manifest["design_summary"],
                "source_urls": dataset_manifest.get("source_urls", []),
                "verified_files": dataset_manifest.get("verified_files", []),
            },
            "cp25_anti_pseudoreplication_gate": gate_res,
            "technical_library_qc": tech_qc,
            "orthogonal_reference_concordance": orth,
        }
    )

    RECEIPTS_DIR.mkdir(parents=True, exist_ok=True)
    VIGNETTES_DIR.mkdir(parents=True, exist_ok=True)
    receipt_path = RECEIPTS_DIR / "14_seqc_technical_qc_and_concordance.json"
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    vignette_path = _write_markdown_vignette(receipt)
    print(f"[seqc_vignette] Wrote receipt -> {receipt_path.relative_to(ROOT)}")
    print(f"[seqc_vignette] Wrote vignette -> {vignette_path.relative_to(ROOT)}")
    print(
        f"[seqc_vignette] Gate={gate_res['terminal_status']} | "
        f"within_UHRR_r={tech_qc['within_uhrr_log2cpm_concordance']['pearson_mean']:.4f} | "
        f"within_HBRR_r={tech_qc['within_hbrr_log2cpm_concordance']['pearson_mean']:.4f} | "
        f"between_r={tech_qc['between_pool_log2cpm_concordance']['pearson_mean']:.4f}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
