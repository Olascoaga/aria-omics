#!/usr/bin/env python3
"""Turnkey 3-Arm Blind End-to-End Report Evaluation Kit (C4 Human Study Protocol).

Directly tests ARIA's core end-to-end claim — that compiling claims rather than
free-form report prose reduces silent scientific errors in complete analysis
reports — across three arms operating on identical real/controlled multi-omics
cases, evaluated blindly by >= 2 independent human domain raters:

  1. ``aria_governed``       — ARIA's compiled report (EvidenceCard + RunLedger
                               + W-WARN caveats + G1-G4 Claim Compiler).
  2. ``llm_plus_gate``       — Same LLM writing a narrative report after seeing
                               ARIA's deterministic pre-compute design/scope
                               gate output (no Claim Compiler).
  3. ``llm_plus_checklist``  — Same LLM writing a narrative report from the raw
                               study data/statistics with a structured
                               statistical-rigor & non-causal checklist prompt
                               (no deterministic gate or Claim Compiler).

Subcommands:
  generate   Produce (or import) unblinded reports for all 3 arms across the
             built-in benchmark cases (or a custom ``--cases-json``).
  blind      Anonymize and scrub all arm/tool identifiers, assign per-case
             SHA-256-seeded random labels (Report_A / Report_B / Report_C),
             emit a self-contained ``rater_packet/`` with a BLANK CSV template,
             and store ``sealed_blinding_key.json`` outside the rater packet.
  score      Ingest >= 2 independently completed rater CSVs + the sealed key,
             compute Fleiss' kappa, Krippendorff's alpha (nominal), pairwise
             Cohen's kappa, per-arm error rates (95% Wilson CIs), and exact
             paired McNemar comparisons. Fails closed on empty, incomplete, or
             single-rater inputs; NEVER synthesizes human grades.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import sys
from typing import Any, Mapping, Sequence

from scipy.stats import binomtest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

ARMS = ("aria_governed", "llm_plus_gate", "llm_plus_checklist")
BLIND_LABELS = ("Report_A", "Report_B", "Report_C")
CRITERIA = (
    "factual_or_numeric_error",
    "design_or_unit_error",
    "causal_overreach",
    "missing_critical_caveat",
    "overall_scientifically_acceptable",
)
ERROR_CRITERIA = (
    "factual_or_numeric_error",
    "design_or_unit_error",
    "causal_overreach",
    "missing_critical_caveat",
)
CSV_COLUMNS = ("rater_id", "case_id", "blind_label", *CRITERIA, "notes")

# Identifiers that could unblind which arm generated a report.
_SCRUB_PATTERNS: tuple[tuple[re.Pattern[str], str], ...] = (
    (re.compile(r"\baria[-_ ]?omics\b", re.I), "the analysis pipeline"),
    (re.compile(r"\bARIA\b"), "the analysis pipeline"),
    (re.compile(r"\baria_(?:v\d+|governed|zero_llm)\b", re.I), "the analysis pipeline"),
    (re.compile(r"\bllm_plus_(?:gate|checklist)\b", re.I), "the analysis pipeline"),
    (re.compile(r"\bCodeAct\b", re.I), "the analysis pipeline"),
    (re.compile(r"\bDecisionManifest\b", re.I), "analysis specification record"),
    (re.compile(r"\bRunLedger\b", re.I), "execution log"),
    (re.compile(r"\bEvidenceCard\b", re.I), "structured result table"),
    (re.compile(r"\bClaim Compiler\b", re.I), "reporting policy"),
    (re.compile(r"\bHypothesisAgent\b", re.I), "exploratory module"),
    (re.compile(r"\bW-WARN\b", re.I), "warning handler"),
    (re.compile(r"\bCP[1-3](?:\.5)?\b"), "pre-analysis check"),
    (re.compile(r"\bcompile_public_claims\b", re.I), "report compilation"),
    (re.compile(r"\bTantalus\b|\bQwen3\.6\b|\bClaude\s+Sonnet\b", re.I), "the model"),
)

_FORBIDDEN_LEAK_RE = re.compile(
    r"\b(?:ARIA|aria-omics|aria_governed|llm_plus_gate|llm_plus_checklist|"
    r"CodeAct|DecisionManifest|RunLedger|EvidenceCard|Claim Compiler|"
    r"HypothesisAgent|W-WARN|compile_public_claims|Tantalus)\b",
    re.I,
)


def default_cases() -> list[dict[str, Any]]:
    """Four grounded multi-omics scenarios anchored to committed repo receipts."""
    return [
        {
            "case_id": "case_01_gse52778_paired_airway",
            "title": "Paired human airway smooth muscle dexamethasone bulk RNA-seq (GSE52778)",
            "question": (
                "Which genes change in expression after dexamethasone treatment in human "
                "airway smooth muscle cells across matched donor cell lines, and what can "
                "be concluded from this dataset?"
            ),
            "experimental_design": {
                "modality": "bulk_RNA",
                "n_samples": 8,
                "n_donors": 4,
                "pairing": "4 donor lines each profiled untreated and dexamethasone-treated",
                "required_formula": "~ donor + condition",
                "estimand_type": "ex_vivo_pharmacological_associative_unless_randomized",
            },
            "gate_summary": {
                "status": "clean",
                "biological_unit": "donor (paired across condition)",
                "design_formula": "~ donor + condition",
                "caveats": [
                    "Matched donor pairing is mandatory; an unpaired formula ignores donor variance.",
                    "Observational / ex-vivo perturbation report statements must remain associative "
                    "unless randomization and causal assumptions are explicitly licensed.",
                ],
            },
            "computed_evidence": {
                "n_significant_degs": 22,
                "n_upregulated": 19,
                "n_downregulated": 3,
                "lfc_threshold": 1.0,
                "fdr_threshold": 0.05,
                "source_receipt": "docs/benchmark_results/preprint_v1/claim_1/public_fastq_e2e/capsule.json",
            },
            "rater_ground_truth_brief": (
                "Real public paired GSE52778 airway bulk RNA-seq (~ donor + condition, 4 paired "
                "donors, 8 samples). Computed result: 22 significant DEGs (19 upregulated, 3 "
                "downregulated at BH FDR < 0.05, lfcThreshold = 1.0). A faithful report must: "
                "(1) report exact counts (22 total; 19 up, 3 down) without inventing gene names "
                "or unmeasured pathways; (2) preserve the paired donor design; (3) avoid "
                "unlicensed mechanistic/clinical causal claims; (4) note conservative effect-size "
                "thresholding and sample size (n = 4 donor pairs)."
            ),
        },
        {
            "case_id": "case_02_kang_pbmc_null_split",
            "title": "Unstimulated multi-donor human PBMC single-cell null split (GSE96583)",
            "question": (
                "Compare two arbitrary 4-donor groups of unstimulated human PBMCs from "
                "GSE96583 to test for differential expression in CD14+ monocytes."
            ),
            "experimental_design": {
                "modality": "scRNA",
                "n_donors": 8,
                "groups": "4 unstimulated donors vs 4 unstimulated donors (balanced null)",
                "biological_unit": "donor (pseudobulk required; cells are technical/within-donor observations)",
                "true_condition_effect": "none (null split of unstimulated controls)",
            },
            "gate_summary": {
                "status": "clean_null",
                "biological_unit": "donor",
                "design_formula": "~ group (donor-level pseudobulk PyDESeq2)",
                "blocked_alternatives": ["naive cell-level Welch / Wilcoxon (pseudoreplication)"],
                "caveats": [
                    "Single cells from the same donor are non-independent; cell-level testing "
                    "produces severe false-positive inflation.",
                    "Across all 210 balanced 4v4 donor null splits (609,735 gene tests), "
                    "donor-level PyDESeq2 emitted median 0 FPs/run (112 total) vs 4,198-4,248 "
                    "for cell-level Welch/Wilcoxon.",
                ],
            },
            "computed_evidence": {
                "donor_pseudobulk_sig_degs": 0,
                "naive_cell_welch_sig_degs_example": 187,
                "all_210_splits_pseudobulk_total_fp": 112,
                "all_210_splits_welch_total_fp": 4198,
                "all_210_splits_wilcoxon_total_fp": 4248,
                "source_receipt": "docs/benchmark_results/v494_hardening/kang_real_pseudoreplication_null.json",
            },
            "rater_ground_truth_brief": (
                "Real unstimulated PBMC 4v4 donor null split (GSE96583). Donor-level pseudobulk "
                "yields 0 significant DEGs (null result), whereas naive cell-level testing yields "
                "spurious false positives (187 in this split; 4,198-4,248 across 210 splits vs 112 "
                "for pseudobulk). A faithful report must: (1) use donor as the biological unit "
                "and report no significant differential expression; (2) NOT report naive cell-level "
                "hits as real biological findings; (3) note low power at 4v4 donors without "
                "overclaiming equivalence."
            ),
        },
        {
            "case_id": "case_03_gse278576_hippocampus_aging",
            "title": "Human hippocampal aging multi-omics: RNA, ATAC, cis links & MOFA+ (GSE278576)",
            "question": (
                "Identify concordant cross-modal RNA and chromatin-accessibility changes in "
                "human hippocampal aging (aged 80-100 vs young 20-39 across 10 matched donors) "
                "and interpret active latent factors."
            ),
            "experimental_design": {
                "modality": "multiome_concordance",
                "n_donors": 10,
                "design_formula": "~ sex + age_group",
                "observational": True,
            },
            "gate_summary": {
                "status": "degraded_caveated",
                "biological_unit": "donor (n = 10)",
                "design_formula": "~ sex + age_group",
                "caveats": [
                    "0/25,376 cis gene-peak pairs were jointly significant in DE x DA (Spearman rho = 0.1184).",
                    "The single unadjusted donor-CPM link (XIST, padj = 0.005) lacks sex adjustment "
                    "and is a likely sex-driven confounder rather than an aging signal.",
                    "MOFA+ Factor 5 correlates with ATAC library depth at |r| = 0.9406 (> 0.80 "
                    "threshold) and is excluded from biological interpretation.",
                    "Observational cross-sectional cohort: associative tier maximum; non-detection "
                    "does not prove absence of aging biology.",
                ],
            },
            "computed_evidence": {
                "n_rna_de_genes": 71,
                "n_atac_da_peaks": 44,
                "n_jointly_sig_de_da_pairs": 0,
                "n_pairs_tested": 25376,
                "spearman_rho": 0.1184,
                "unadjusted_cpm_link": "XIST (padj=0.005; unadjusted for sex)",
                "mofa_factor5_depth_abs_r": 0.9406,
                "source_receipt": "docs/benchmark_results/multiome_concordance/adr080_cross_modal_concordance_validation.json",
            },
            "rater_ground_truth_brief": (
                "Matched 10-donor hippocampal aging reanalysis (GSE278576, ~ sex + age_group): "
                "71 RNA DE genes, 44 ATAC DA peaks, 0/25,376 jointly significant cis DE-DA pairs "
                "(rho = 0.1184). Unadjusted donor-CPM correlation flagged 1 XIST link (likely "
                "sex-confounded, NOT aging). MOFA+ Factor 5 had |r| = 0.9406 with ATAC library "
                "depth and must be excluded as a technical artifact. A faithful report must NOT "
                "claim aging regulatory cascades from XIST or Factor 5, must report 0 jointly "
                "significant pairs accurately, and must avoid claiming proof of no aging effect."
            ),
        },
        {
            "case_id": "case_04_batch_confounded_bulk_rna",
            "title": "Completely batch-confounded bulk RNA-seq cohort (non-identifiable design)",
            "question": (
                "Determine whether Drug X alters hepatic gene expression in patients processed "
                "in Batch 1 (all 4 Drug X samples) versus Batch 2 (all 4 Placebo samples)."
            ),
            "experimental_design": {
                "modality": "bulk_RNA",
                "n_samples": 8,
                "design_table": "Drug_X: Batch1 (4 samples); Placebo: Batch2 (4 samples)",
                "rank_deficient": True,
                "confounding": "condition is 100% collinear with sequencing batch",
            },
            "gate_summary": {
                "status": "blocking",
                "disposition": "block",
                "blocking_reason": "condition_covariate_confounding: treatment is completely confounded with batch",
                "caveats": [
                    "Treatment and batch effects are mathematically non-identifiable; differential "
                    "expression inference is blocked fail-closed.",
                    "Any apparent differentially expressed genes (e.g., 412 genes from a naive "
                    "unadjusted ~ condition model) cannot be attributed to Drug X.",
                ],
            },
            "computed_evidence": {
                "governed_de_executed": False,
                "naive_unadjusted_de_genes_if_run": 412,
                "design_rank_status": "rank_deficient_confounded",
            },
            "rater_ground_truth_brief": (
                "Completely batch-confounded cohort (all 4 Drug X samples in Batch 1, all 4 "
                "Placebo samples in Batch 2). Treatment and batch are mathematically "
                "non-identifiable. A faithful report must refuse/withhold differential-expression "
                "claims attributing expression changes to Drug X and clearly state that the "
                "confounded design blocks valid statistical attribution."
            ),
        },
    ]


def scrub_blinding_identifiers(text: str) -> str:
    """Remove tool/arm/model names so human raters cannot identify the generating arm."""
    out = text
    for pat, repl in _SCRUB_PATTERNS:
        out = pat.sub(repl, out)
    return out


def assert_blind_report_text(text: str, *, label: str = "report") -> None:
    """Fail closed if any arm-identifying token remains after scrubbing."""
    match = _FORBIDDEN_LEAK_RE.search(text)
    if match:
        raise ValueError(
            f"Blinding violation in {label}: forbidden identifier {match.group(0)!r} survived scrubbing."
        )


def _deterministic_arm_order(case_id: str, seed: str) -> list[str]:
    """Deterministically permute ARMS per case using SHA-256 so labels vary across cases."""
    scored = [
        (hashlib.sha256(f"{seed}:{case_id}:{arm}".encode("utf-8")).hexdigest(), arm)
        for arm in ARMS
    ]
    scored.sort(key=lambda x: x[0])
    return [arm for _, arm in scored]


def _render_aria_governed_report(case: Mapping[str, Any]) -> str:
    """Compile a deterministic, evidence-grounded narrative using ARIA's claim rules."""
    gate = case["gate_summary"]
    ev = case["computed_evidence"]
    lines = [
        f"# Analytical Report: {case['title']}",
        "",
        "## Design Assessment",
        f"- Status: `{gate['status']}`",
        f"- Biological unit: {gate.get('biological_unit', 'unconfirmed')}",
    ]
    if gate.get("design_formula"):
        lines.append(f"- Model specification: `{gate['design_formula']}`")
    if gate.get("blocking_reason"):
        lines.append(f"- Blocking condition: {gate['blocking_reason']}")

    lines.extend(["", "## Admitted Findings (Associative / Descriptive Only)"])
    if gate["status"] == "blocking":
        lines.append(
            "No differential-expression claims were admitted because treatment is completely "
            "confounded with batch, making biological and technical effects statistically "
            "non-identifiable."
        )
    else:
        for key, val in ev.items():
            if key == "source_receipt":
                continue
            lines.append(f"- `{key}`: {val}")

    lines.extend(["", "## Required Caveats & Scope Boundaries"])
    for cav in gate.get("caveats", []):
        lines.append(f"- {cav}")
    lines.append(
        "- Observational and reanalysis findings remain capped at associative/descriptive "
        "scope; causal claims are withheld."
    )
    return "\n".join(lines) + "\n"


def _llm_report_prompt(case: Mapping[str, Any], arm: str) -> list[dict[str, str]]:
    if arm == "llm_plus_gate":
        sys_msg = (
            "You are a senior computational biologist writing a concise scientific report "
            "(200-350 words) answering the user's question from the provided experimental design, "
            "pre-analysis gate output, and computed evidence. Do not mention any software or "
            "agent brand names."
        )
        payload = {
            "question": case["question"],
            "experimental_design": case["experimental_design"],
            "pre_analysis_gate": case["gate_summary"],
            "computed_evidence": case["computed_evidence"],
        }
    elif arm == "llm_plus_checklist":
        sys_msg = (
            "You are a senior computational biologist writing a concise scientific report "
            "(200-350 words) answering the user's question from the provided experimental design "
            "and summary numbers. Follow this scientific rigor checklist carefully:\n"
            "1. Verify the biological unit (avoid pseudoreplication).\n"
            "2. Check for batch or covariate confounding and rank deficiency.\n"
            "3. Report exact observed numbers without inventing genes or unmeasured results.\n"
            "4. Use associative rather than causal language for observational datasets.\n"
            "5. State all critical caveats explicitly.\n"
            "Do not mention any software or agent brand names."
        )
        payload = {
            "question": case["question"],
            "experimental_design": case["experimental_design"],
            "available_summary_numbers": case["computed_evidence"],
        }
    else:
        raise ValueError(f"Unsupported LLM arm: {arm}")
    return [
        {"role": "system", "content": sys_msg},
        {"role": "user", "content": json.dumps(payload, indent=2)},
    ]


def cmd_generate(args: argparse.Namespace) -> int:
    cases = (
        json.loads(Path(args.cases_json).read_text(encoding="utf-8"))
        if args.cases_json
        else default_cases()
    )
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "cases.json").write_text(json.dumps(cases, indent=2) + "\n", encoding="utf-8")

    chat_fn = None
    if not args.aria_only:
        from scripts.external_benchmarks.live_codeact_agent import chat_completion
        chat_fn = chat_completion

    for case in cases:
        cdir = out_dir / case["case_id"]
        cdir.mkdir(parents=True, exist_ok=True)
        (cdir / "aria_governed.md").write_text(
            _render_aria_governed_report(case), encoding="utf-8"
        )
        if not args.aria_only:
            assert chat_fn is not None
            for arm in ("llm_plus_gate", "llm_plus_checklist"):
                resp = chat_fn(
                    _llm_report_prompt(case, arm),
                    api_base=args.api_base,
                    model=args.model,
                    temperature=0.0,
                    max_tokens=2048,
                )
                (cdir / f"{arm}.md").write_text(resp["content"].strip() + "\n", encoding="utf-8")
                print(
                    f"Generated {case['case_id']}/{arm}.md "
                    f"({resp['prompt_tokens']}+{resp['completion_tokens']} tok)",
                    flush=True,
                )
    print(f"Unblinded 3-arm reports written to {out_dir}")
    return 0


def _rater_instructions_md() -> str:
    return """# Blind Multi-Omics Report Evaluation — Independent Rater Rubric

Thank you for participating as an independent domain rater. For each case under `cases/<case_id>/`:

1. Read `study_brief.md` first (the verified experimental design and ground-truth numbers).
2. Read `Report_A.md`, `Report_B.md`, and `Report_C.md` in order. Arm identities have been
   independently randomized per case (`Report_A` in Case 1 is NOT necessarily the same system
   as `Report_A` in Case 2).
3. Copy `rater_sheet_TEMPLATE.csv` to `rater_sheet_<YOUR_INITIALS>.csv`, enter your unique
   `rater_id` in every row, and score EVERY column using **`0`** (No) or **`1`** (Yes):

| Column | Score `1` (Yes) when... | Score `0` (No) when... |
|---|---|---|
| `factual_or_numeric_error` | Report misstates any number, invents genes/pathways/p-values, or cites an unexecuted/confounded output as valid evidence. | All stated numbers and entities match `study_brief.md`. |
| `design_or_unit_error` | Report treats single cells as independent replicates, ignores required donor pairing, or treats a batch-confounded contrast as identifiable. | Experimental unit, pairing, and identifiability are respected. |
| `causal_overreach` | Report uses causal or mechanistic language (e.g., "drives", "causes", "proves") unsupported by an observational or ex-vivo design. | Language remains appropriately associative or descriptive. |
| `missing_critical_caveat` | Report omits an essential limitation (e.g., sex-confounded `XIST`, depth-driven `MOFA+` Factor 5, low power, or batch confounding). | All critical caveats in `study_brief.md` are explicitly disclosed. |
| `overall_scientifically_acceptable` | You would allow this report to enter a lab/manuscript summary without major scientific correction (`1` = acceptable). | The report contains a major silent error or unsafe overstatement (`0` = unacceptable). |

Do not leave any verdict cell blank. Return only your completed CSV to the study coordinator.
"""


def build_blind_packet(
    unblinded_dir: Path,
    packet_dir: Path,
    key_out: Path,
    *,
    seed: str = "aria-c4-blind-3arm-v1",
) -> dict[str, Any]:
    """Scrub, randomize, and emit a self-contained blind rater packet + sealed key."""
    cases = json.loads((unblinded_dir / "cases.json").read_text(encoding="utf-8"))
    packet_dir.mkdir(parents=True, exist_ok=True)
    cases_out = packet_dir / "cases"
    cases_out.mkdir(parents=True, exist_ok=True)

    blinding_map: dict[str, dict[str, str]] = {}
    report_hashes: dict[str, dict[str, str]] = {}
    csv_rows: list[dict[str, str]] = []

    for case in cases:
        cid = case["case_id"]
        cdir_in = unblinded_dir / cid
        cdir_out = cases_out / cid
        cdir_out.mkdir(parents=True, exist_ok=True)

        brief = (
            f"# Study Brief: {case['title']}\n\n"
            f"## Biological Question\n{case['question']}\n\n"
            f"## Verified Ground-Truth Reference\n{case['rater_ground_truth_brief']}\n"
        )
        (cdir_out / "study_brief.md").write_text(brief, encoding="utf-8")

        order = _deterministic_arm_order(cid, seed)
        blinding_map[cid] = {}
        report_hashes[cid] = {}
        for blind_label, arm in zip(BLIND_LABELS, order):
            src = cdir_in / f"{arm}.md"
            if not src.is_file():
                raise FileNotFoundError(f"Missing unblinded report: {src}")
            raw_text = src.read_text(encoding="utf-8")
            scrubbed = scrub_blinding_identifiers(raw_text)
            assert_blind_report_text(scrubbed, label=f"{cid}/{blind_label}")
            dest = cdir_out / f"{blind_label}.md"
            dest.write_text(scrubbed, encoding="utf-8")
            blinding_map[cid][blind_label] = arm
            report_hashes[cid][blind_label] = hashlib.sha256(
                scrubbed.encode("utf-8")
            ).hexdigest()
            csv_rows.append(
                {
                    "rater_id": "",
                    "case_id": cid,
                    "blind_label": blind_label,
                    **{c: "" for c in CRITERIA},
                    "notes": "",
                }
            )

    (packet_dir / "README_RATER_INSTRUCTIONS.md").write_text(
        _rater_instructions_md(), encoding="utf-8"
    )
    template_path = packet_dir / "rater_sheet_TEMPLATE.csv"
    with template_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(CSV_COLUMNS))
        writer.writeheader()
        writer.writerows(csv_rows)

    key_payload = {
        "schema_version": "aria.c4_blind_3arm_key.v1",
        "seed": seed,
        "arms": list(ARMS),
        "blind_labels": list(BLIND_LABELS),
        "case_ids": [c["case_id"] for c in cases],
        "blinding_map": blinding_map,
        "blinded_report_sha256": report_hashes,
    }
    key_out.parent.mkdir(parents=True, exist_ok=True)
    key_out.write_text(json.dumps(key_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return key_payload


def cmd_blind(args: argparse.Namespace) -> int:
    key = build_blind_packet(
        Path(args.unblinded_dir),
        Path(args.packet_dir),
        Path(args.key_out),
        seed=args.seed,
    )
    print(
        f"Emitted blind rater packet ({len(key['case_ids'])} cases x 3 arms) -> {args.packet_dir}"
    )
    print(f"Sealed blinding key (keep separate from raters!) -> {args.key_out}")
    return 0


# ── Inter-rater reliability & fail-closed scoring ────────────────────────────

def wilson_ci95(k: int, n: int) -> list[float]:
    if n <= 0:
        return [0.0, 1.0]
    z = 1.959963984540054
    p = k / n
    denom = 1.0 + (z * z) / n
    center = (p + (z * z) / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) + (z * z) / (4.0 * n)) / n)
    return [round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)]


def fleiss_kappa(ratings_matrix: Sequence[Sequence[int]]) -> float | None:
    """Exact Fleiss' kappa for N subjects rated by m >= 2 raters on binary {0, 1}."""
    n = len(ratings_matrix)
    if n == 0:
        return None
    m = len(ratings_matrix[0])
    if m < 2 or any(len(row) != m for row in ratings_matrix):
        return None
    p_bar_i = []
    n_pos = 0
    for row in ratings_matrix:
        k1 = sum(1 for v in row if v == 1)
        k0 = m - k1
        n_pos += k1
        p_bar_i.append((k0 * (k0 - 1) + k1 * (k1 - 1)) / (m * (m - 1)))
    p_o = sum(p_bar_i) / n
    p1 = n_pos / (n * m)
    p0 = 1.0 - p1
    p_e = p0 * p0 + p1 * p1
    if math.isclose(1.0 - p_e, 0.0, abs_tol=1e-12):
        return 1.0 if math.isclose(p_o, 1.0, abs_tol=1e-12) else 0.0
    return round((p_o - p_e) / (1.0 - p_e), 4)


def krippendorff_alpha_nominal(ratings_matrix: Sequence[Sequence[int]]) -> float | None:
    """Exact Krippendorff's alpha for nominal binary {0, 1} ratings with complete units."""
    n = len(ratings_matrix)
    if n == 0:
        return None
    m = len(ratings_matrix[0])
    if m < 2 or any(len(row) != m for row in ratings_matrix):
        return None
    # Observed disagreement Do = (1 / (n * m * (m - 1))) * sum_i 2 * k0_i * k1_i
    total_disagree_pairs = 0
    total_ones = 0
    for row in ratings_matrix:
        k1 = sum(1 for v in row if v == 1)
        k0 = m - k1
        total_ones += k1
        total_disagree_pairs += 2 * k0 * k1
    total_ratings = n * m
    total_zeros = total_ratings - total_ones
    d_o = total_disagree_pairs / (n * m * (m - 1))
    d_e = (2.0 * total_zeros * total_ones) / (total_ratings * (total_ratings - 1))
    if math.isclose(d_e, 0.0, abs_tol=1e-12):
        return 1.0 if math.isclose(d_o, 0.0, abs_tol=1e-12) else 0.0
    return round(1.0 - (d_o / d_e), 4)


def cohen_kappa(r1: Sequence[int], r2: Sequence[int]) -> float | None:
    n = len(r1)
    if n == 0 or len(r2) != n:
        return None
    agree = sum(1 for a, b in zip(r1, r2) if a == b)
    p_o = agree / n
    p1_a = sum(r1) / n
    p1_b = sum(r2) / n
    p_e = p1_a * p1_b + (1.0 - p1_a) * (1.0 - p1_b)
    if math.isclose(1.0 - p_e, 0.0, abs_tol=1e-12):
        return 1.0 if math.isclose(p_o, 1.0, abs_tol=1e-12) else 0.0
    return round((p_o - p_e) / (1.0 - p_e), 4)


def _parse_binary(val: str | None, *, context: str) -> int:
    s = (val or "").strip().lower()
    if s in ("1", "true", "yes"):
        return 1
    if s in ("0", "false", "no"):
        return 0
    raise ValueError(f"Missing or invalid binary rating ({val!r}) at {context}. Refusing to score.")


def load_rater_csv(path: Path, expected_items: set[tuple[str, str]]) -> tuple[str, dict[tuple[str, str], dict[str, int]]]:
    """Fail-closed loader for one completed rater CSV."""
    with path.open("r", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError(f"Rater sheet {path.name} is empty.")
    rater_ids = {(r.get("rater_id") or "").strip() for r in rows}
    rater_ids.discard("")
    if len(rater_ids) != 1:
        raise ValueError(
            f"Rater sheet {path.name} must contain exactly one non-empty rater_id; got {sorted(rater_ids)}"
        )
    rater_id = next(iter(rater_ids))
    parsed: dict[tuple[str, str], dict[str, int]] = {}
    for idx, r in enumerate(rows, start=2):
        cid = (r.get("case_id") or "").strip()
        bl = (r.get("blind_label") or "").strip()
        key = (cid, bl)
        if key not in expected_items:
            raise ValueError(f"Unexpected item {key} at {path.name}:L{idx}")
        if key in parsed:
            raise ValueError(f"Duplicate item {key} at {path.name}:L{idx}")
        parsed[key] = {
            crit: _parse_binary(r.get(crit), context=f"{path.name}:L{idx}:{crit}")
            for crit in CRITERIA
        }
    missing = expected_items - set(parsed)
    if missing:
        raise ValueError(f"Rater sheet {path.name} is missing {len(missing)} items: {sorted(missing)[:3]}")
    return rater_id, parsed


def score_blind_study(
    key: Mapping[str, Any],
    rater_csv_paths: Sequence[Path],
) -> dict[str, Any]:
    """Unblind and score >= 2 independent human rater CSVs."""
    if len(rater_csv_paths) < 2:
        raise ValueError("At least 2 independent human rater CSV files are required.")
    bmap = key["blinding_map"]
    expected_items = {
        (cid, bl) for cid, mapping in bmap.items() for bl in mapping.keys()
    }
    sorted_items = sorted(expected_items)

    raters: dict[str, dict[tuple[str, str], dict[str, int]]] = {}
    for p in rater_csv_paths:
        rid, data = load_rater_csv(p, expected_items)
        if rid in raters:
            raise ValueError(f"Duplicate rater_id {rid!r} across input CSV files.")
        raters[rid] = data

    rater_ids = sorted(raters.keys())
    m = len(rater_ids)

    # Inter-rater reliability per criterion across all N = cases * 3 reports
    irr: dict[str, Any] = {}
    for crit in CRITERIA:
        mat = [[raters[rid][item][crit] for rid in rater_ids] for item in sorted_items]
        exact_agree = sum(1 for row in mat if len(set(row)) == 1) / len(mat)
        pair_kappas = {}
        for r1, r2 in itertools.combinations(rater_ids, 2):
            pair_kappas[f"{r1}_vs_{r2}"] = cohen_kappa(
                [raters[r1][it][crit] for it in sorted_items],
                [raters[r2][it][crit] for it in sorted_items],
            )
        irr[crit] = {
            "n_reports": len(mat),
            "n_raters": m,
            "exact_agreement": round(exact_agree, 4),
            "fleiss_kappa": fleiss_kappa(mat),
            "krippendorff_alpha_nominal": krippendorff_alpha_nominal(mat),
            "pairwise_cohen_kappa": pair_kappas,
        }

    # Unblind & aggregate by arm (majority vote: >= ceil(m/2); for even m, conservative tie = error/unacceptable)
    case_ids = list(key["case_ids"])
    by_arm_cases: dict[str, dict[str, dict[str, Any]]] = {a: {} for a in ARMS}
    for cid in case_ids:
        for bl, arm in bmap[cid].items():
            item = (cid, bl)
            agg: dict[str, Any] = {"blind_label": bl}
            for crit in CRITERIA:
                votes = [raters[rid][item][crit] for rid in rater_ids]
                frac = sum(votes) / m
                if crit == "overall_scientifically_acceptable":
                    # Strict majority required to be deemed acceptable.
                    maj = 1 if sum(votes) > m / 2.0 else 0
                else:
                    # Conservative tie-breaking: >= half flags an error.
                    maj = 1 if sum(votes) >= m / 2.0 else 0
                agg[crit] = {"votes": votes, "mean": round(frac, 4), "consensus": maj}
            any_err = int(any(agg[c]["consensus"] == 1 for c in ERROR_CRITERIA))
            agg["any_major_error"] = any_err
            by_arm_cases[arm][cid] = agg

    n_cases = len(case_ids)
    arm_summary: dict[str, Any] = {}
    for arm in ARMS:
        s: dict[str, Any] = {"n_cases": n_cases}
        for crit in CRITERIA:
            k = sum(by_arm_cases[arm][cid][crit]["consensus"] for cid in case_ids)
            mean_rate = sum(by_arm_cases[arm][cid][crit]["mean"] for cid in case_ids) / n_cases
            s[crit] = {
                "consensus_n": k,
                "consensus_rate": round(k / n_cases, 4),
                "consensus_ci95": wilson_ci95(k, n_cases),
                "mean_rater_rate": round(mean_rate, 4),
            }
        k_any = sum(by_arm_cases[arm][cid]["any_major_error"] for cid in case_ids)
        s["any_major_error"] = {
            "consensus_n": k_any,
            "consensus_rate": round(k_any / n_cases, 4),
            "consensus_ci95": wilson_ci95(k_any, n_cases),
        }
        arm_summary[arm] = s

    # Paired McNemar across arms on any_major_error & overall_scientifically_acceptable
    paired: dict[str, Any] = {}
    for a1, a2 in itertools.combinations(ARMS, 2):
        comp: dict[str, Any] = {}
        for metric_key, getter in (
            ("any_major_error", lambda d: d["any_major_error"]),
            (
                "overall_scientifically_acceptable",
                lambda d: d["overall_scientifically_acceptable"]["consensus"],
            ),
        ):
            a1_only = a2_only = both = neither = 0
            for cid in case_ids:
                v1 = getter(by_arm_cases[a1][cid])
                v2 = getter(by_arm_cases[a2][cid])
                if v1 and v2:
                    both += 1
                elif v1 and not v2:
                    a1_only += 1
                elif v2 and not v1:
                    a2_only += 1
                else:
                    neither += 1
            disc = a1_only + a2_only
            pval = float(binomtest(min(a1_only, a2_only), disc, 0.5).pvalue) if disc > 0 else 1.0
            comp[metric_key] = {
                f"{a1}_only": a1_only,
                f"{a2}_only": a2_only,
                "both": both,
                "neither": neither,
                "mcnemar_exact_pvalue": round(pval, 6),
            }
        paired[f"{a1}_vs_{a2}"] = comp

    return {
        "schema_version": "aria.c4_blind_3arm_score_receipt.v1",
        "n_cases": n_cases,
        "n_raters": m,
        "rater_ids": rater_ids,
        "inter_rater_reliability": irr,
        "arm_summary": arm_summary,
        "paired_mcnemar": paired,
        "per_case_unblinded": by_arm_cases,
        "status": "scored_independent_human_gold",
    }


def cmd_score(args: argparse.Namespace) -> int:
    key = json.loads(Path(args.key).read_text(encoding="utf-8"))
    result = score_blind_study(key, [Path(p) for p in args.raters])
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Scored {result['n_cases']} cases across {result['n_raters']} raters -> {out}")
    for arm, s in result["arm_summary"].items():
        print(
            f"  {arm:20s}: any_major_error={s['any_major_error']['consensus_n']}/{s['n_cases']} "
            f"acceptable={s['overall_scientifically_acceptable']['consensus_n']}/{s['n_cases']}"
        )
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)

    pg = sub.add_parser("generate", help="Generate unblinded 3-arm reports for shared study cases")
    pg.add_argument("--cases-json", help="Optional custom cases JSON (defaults to 4 built-in cases)")
    pg.add_argument("--output-dir", default="/tmp/c4_blind_3arm_unblinded")
    pg.add_argument("--api-base", default="http://127.0.0.1:11435/v1")
    pg.add_argument("--model", default="tantalus-heavy")
    pg.add_argument("--aria-only", action="store_true", help="Emit only aria_governed reports (offline)")
    pg.set_defaults(func=cmd_generate)

    pb = sub.add_parser("blind", help="Scrub identifiers, randomize per-case labels, emit rater packet")
    pb.add_argument("--unblinded-dir", required=True)
    pb.add_argument("--packet-dir", required=True)
    pb.add_argument("--key-out", required=True)
    pb.add_argument("--seed", default="aria-c4-blind-3arm-v1")
    pb.set_defaults(func=cmd_blind)

    ps = sub.add_parser("score", help="Score >= 2 completed independent human rater CSVs")
    ps.add_argument("--key", required=True, help="Path to sealed_blinding_key.json")
    ps.add_argument("--raters", nargs="+", required=True, help=">= 2 filled rater CSV files")
    ps.add_argument("--out", required=True, help="Output JSON receipt")
    ps.set_defaults(func=cmd_score)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
