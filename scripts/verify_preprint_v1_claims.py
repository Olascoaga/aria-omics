#!/usr/bin/env python3
"""Public, portable numerical claim-to-receipt verifier for ARIA Preprint v1 (Draft v4).

Audits every prespecified numerical constant reported in the main manuscript,
figures, and tables against its committed JSON receipt under
``docs/benchmark_results/``, records current SHA-256 receipt digests, and emits:

  - ``docs/benchmark_results/preprint_v1/claims_index.json`` (portable, 0 absolute paths)
  - Optional Markdown table (``--emit-md``)
  - Optional LaTeX longtable rows (``--emit-latex``) for Supplementary Table S1.

Note: This script audits registered numerical constants and receipt digests; it
does not parse arbitrary prose or validate interpretive statements.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
from typing import Any

REPO_ROOT = Path(os.environ.get("ARIA_REPO_ROOT", Path(__file__).resolve().parents[1]))
BM_DIR = REPO_ROOT / "docs" / "benchmark_results"
DEFAULT_INDEX_OUT = BM_DIR / "preprint_v1" / "claims_index.json"


def get_path(obj: Any, dotted: str) -> Any:
    cur = obj
    for tok in dotted.split("."):
        if isinstance(cur, list):
            cur = cur[int(tok)]
        elif isinstance(cur, dict):
            cur = cur[tok]
        else:
            raise KeyError(f"Cannot traverse {tok} in {type(cur)}")
    return cur


FREEZE_REL = "v4.9.7 (clean freeze d8ed501 -> tag 451642d)"


def build_claims_spec() -> list[dict[str, Any]]:
    """All prespecified numerical claims audited against committed JSON receipts."""
    claims: list[dict[str, Any]] = [
        # ── Results 2: Orthogonal physical references & R comparators ────────
        {"id": "R:seqc_pearson", "section": "Results 2; Fig. 2a", "reported": 0.9442, "tol": 1e-4, "denominator": "830 TaqMan-matched genes", "release": FREEZE_REL, "evidence_class": "Public orthogonal reference", "receipt": "preprint_v1/claim_1/seqc/a1_seqc_maqc_v4.5.5.json", "key": "axes.lfc_concordance.pearson"},
        {"id": "R:seqc_spearman", "section": "Results 2; Fig. 2a", "reported": 0.9405, "tol": 1e-4, "denominator": "830 TaqMan-matched genes", "release": FREEZE_REL, "evidence_class": "Public orthogonal reference", "receipt": "preprint_v1/claim_1/seqc/a1_seqc_maqc_v4.5.5.json", "key": "axes.lfc_concordance.spearman"},
        {"id": "R:seqc_auc", "section": "Results 2; Fig. 2a", "reported": 0.8928, "tol": 1e-4, "denominator": "528 pos / 88 neg TaqMan genes", "release": FREEZE_REL, "evidence_class": "Public orthogonal reference", "receipt": "preprint_v1/claim_1/seqc/a1_seqc_maqc_v4.5.5.json", "key": "axes.taqman_de_detection.auc"},
        {"id": "R:seqc_titration", "section": "Results 2; Fig. 2a", "reported": 515, "tol": 0, "denominator": "528 evaluated genes (97.54%)", "release": FREEZE_REL, "evidence_class": "Public orthogonal reference", "receipt": "preprint_v1/claim_1/seqc/a1_seqc_maqc_v4.5.5.json", "key": "axes.titration_monotonicity.n_monotone"},
        {"id": "R:seqc_5site", "section": "Results 2; Fig. 2a", "reported": 0.9803, "tol": 1e-4, "denominator": "10 pairs across 5 Illumina sites", "release": FREEZE_REL, "evidence_class": "Public multi-site reference", "receipt": "preprint_v1/claim_1/seqc_multisite/a1_seqc_multisite_v4.5.5.json", "key": "cross_site.mean_offdiagonal_pearson"},
        {"id": "R:ercc_fc", "section": "Results 2; Fig. 2a", "reported": 0.9021, "tol": 1e-4, "denominator": "87/92 detected ERCC controls", "release": FREEZE_REL, "evidence_class": "Public spike-in reference", "receipt": "preprint_v1/claim_1/ercc/a1_ercc_dose_response_v4.5.5.json", "key": "axes.fold_change_recovery.pearson"},
        {"id": "R:ercc_lin", "section": "Results 2; Fig. 2a", "reported": 0.976, "tol": 1e-3, "denominator": "826 pts across 6.32 log10 orders", "release": FREEZE_REL, "evidence_class": "Public spike-in reference", "receipt": "preprint_v1/claim_1/ercc/a1_ercc_dose_response_v4.5.5.json", "key": "axes.dynamic_range.pearson_log_cpm_vs_log_conc"},
        {"id": "R:c1_airway_sig", "section": "Results 3; Table S2", "reported": 22, "tol": 0, "denominator": "GSE52778 paired (~ donor + condition) FASTQ-to-report (19 up, 3 down)", "release": FREEZE_REL, "evidence_class": "Public raw-FASTQ E2E capsule", "receipt": "preprint_v1/claim_1/public_fastq_e2e/capsule.json", "key": "de_summary.0.n_significant"},
        {"id": "R:a1_default_lfc", "section": "Results 2; Fig. 2c", "reported": 0.5, "tol": 1e-6, "denominator": "A1 benchmark default threshold", "release": FREEZE_REL, "evidence_class": "Synthetic calibration", "receipt": "preprint_v1/claim_1/a1_synthetic/a1_bulk_de.json", "key": "lfc_threshold_frontier.points.2.lfc_threshold"},
        {"id": "R:a1_default_recall", "section": "Results 2; Fig. 2c", "reported": 0.525, "tol": 1e-4, "denominator": "120 true DE at lfcThreshold=0.5", "release": FREEZE_REL, "evidence_class": "Synthetic calibration", "receipt": "preprint_v1/claim_1/a1_synthetic/a1_bulk_de.json", "key": "lfc_threshold_frontier.points.2.recall"},
        {"id": "R:a1_prod_recall", "section": "Results 2; Fig. 2c", "reported": 0.15, "tol": 1e-4, "denominator": "120 true DE at prod. bulk lfcThreshold=1.0", "release": FREEZE_REL, "evidence_class": "Synthetic calibration", "receipt": "preprint_v1/claim_1/a1_synthetic/a1_bulk_de.json", "key": "lfc_threshold_frontier.points.3.recall"},
        {"id": "R:a1_matched_recall", "section": "Results 2; Fig. 2c", "reported": 0.8083, "tol": 1e-4, "denominator": "120 true DE at lfcThreshold=0.0", "release": FREEZE_REL, "evidence_class": "Synthetic calibration", "receipt": "preprint_v1/claim_1/a1_synthetic/a1_bulk_de.json", "key": "lfc_threshold_frontier.points.0.recall"},
        {"id": "R:a1_deseq2_recall", "section": "Results 2; Fig. 2c", "reported": 0.8083, "tol": 1e-4, "denominator": "120 true DE in R 4.3.3 DESeq2 1.42.0", "release": FREEZE_REL, "evidence_class": "Reference implementation concordance", "receipt": "preprint_v1/claim_1/a1_external/a1_external_comparators.json", "key": "methods.deseq2.scores.significant_call_concordance.recall"},
        {"id": "R:a2_naive_fp", "section": "Abstract; Results 2; Fig. 2d", "reported": 422, "tol": 0, "denominator": "600 null genes (4v4 donors, 80 cells/donor)", "release": FREEZE_REL, "evidence_class": "Controlled synthetic simulation", "receipt": "preprint_v1/claim_2/a2_synthetic/a2_pseudobulk.json", "key": "axes.pseudoreplication_guard.naive_cell_level.n_called"},
        {"id": "R:a2_pb_fp", "section": "Abstract; Results 2; Fig. 2d", "reported": 0, "tol": 0, "denominator": "600 null genes (4v4 donors)", "release": FREEZE_REL, "evidence_class": "Controlled synthetic simulation", "receipt": "preprint_v1/claim_2/a2_synthetic/a2_pseudobulk.json", "key": "axes.pseudoreplication_guard.pseudobulk.n_called"},
        {"id": "R:a2_recovery_tp", "section": "Results 2; Fig. 2d", "reported": 120, "tol": 0, "denominator": "120 true DE (6v6 donors)", "release": FREEZE_REL, "evidence_class": "Controlled synthetic simulation", "receipt": "preprint_v1/claim_2/a2_synthetic/a2_pseudobulk.json", "key": "axes.donor_aware_recovery.n_true_positive"},
        {"id": "R:kang_null_pb_fp", "section": "Results 2; Fig. 2d; Table 1", "reported": 112, "tol": 0, "denominator": "609,735 gene tests across 210 balanced 4v4 donor splits (direct PyDESeq2)", "release": "v4.9.4 (commit c6a545d)", "evidence_class": "Real-data donor-permutation null", "receipt": "v494_hardening/kang_real_pseudoreplication_null.json", "key": "overall.aria_pseudobulk_deseq2.total_false_positives"},
        {"id": "R:kang_null_welch_fp", "section": "Results 2; Fig. 2d; Table 1", "reported": 4198, "tol": 0, "denominator": "609,735 gene tests across 210 balanced 4v4 donor splits (naive Welch)", "release": "v4.9.4 (commit c6a545d)", "evidence_class": "Real-data donor-permutation null", "receipt": "v494_hardening/kang_real_pseudoreplication_null.json", "key": "overall.naive_cell_welch.total_false_positives"},
        {"id": "R:kang_null_wilcox_fp", "section": "Results 2; Fig. 2d; Table 1", "reported": 4248, "tol": 0, "denominator": "609,735 gene tests across 210 balanced 4v4 donor splits (naive Wilcoxon)", "release": "v4.9.4 (commit c6a545d)", "evidence_class": "Real-data donor-permutation null", "receipt": "v494_hardening/kang_real_pseudoreplication_null.json", "key": "overall.naive_cell_wilcoxon.total_false_positives"},
        {"id": "R:kang_pearson", "section": "Results 2; Fig. 2b", "reported": 0.9756, "tol": 1e-4, "denominator": "8 cell types on shared R-exported pseudobulk (8 donors ctrl/stim)", "release": FREEZE_REL, "evidence_class": "Reference implementation concordance", "receipt": "preprint_v1/claim_2/kang_muscat/a2_kang_muscat_v4.5.5.json", "key": "summary.mean_lfc_pearson"},
        {"id": "R:kang_shared_sig", "section": "Results 2; Fig. 2b", "reported": 4921, "tol": 0, "denominator": "Summed shared sig gene-cluster results across 8 clusters", "release": FREEZE_REL, "evidence_class": "Reference implementation concordance", "receipt": "preprint_v1/claim_2/kang_muscat/a2_kang_muscat_v4.5.5.json", "key": "summary.total_shared_sig"},
        {"id": "R:scatac_aria_sig", "section": "Results 2; Table S2; Table S3", "reported": 2055, "tol": 0, "denominator": "134,362 shared consensus peaks (GSE278576 5v5 donors)", "release": FREEZE_REL, "evidence_class": "Reference implementation concordance", "receipt": "preprint_v1/claim_2/scatac_donor/scatac_donor_da_concordance.json", "key": "methods.deseq2.n_aria_sig"},
        {"id": "R:scatac_ref_sig", "section": "Results 2; Table S2; Table S3", "reported": 6649, "tol": 0, "denominator": "R DESeq2 significant peaks on GSE278576 5v5 consensus matrix", "release": FREEZE_REL, "evidence_class": "Reference implementation concordance", "receipt": "preprint_v1/claim_2/scatac_donor/scatac_donor_da_concordance.json", "key": "methods.deseq2.n_ref_sig"},
        {"id": "R:scatac_subset_prec", "section": "Results 2; Table S2; Table S3", "reported": 1.0, "tol": 1e-6, "denominator": "2,055/2,055 ARIA DA peaks contained inside R DESeq2 (6,649)", "release": FREEZE_REL, "evidence_class": "Reference implementation concordance", "receipt": "preprint_v1/claim_2/scatac_donor/scatac_donor_da_concordance.json", "key": "methods.deseq2.recall_aria_in_ref"},
        {"id": "R:scatac_pearson", "section": "Results 2; Table S2; Table S3", "reported": 0.1937, "tol": 1e-4, "denominator": "134,362 shared consensus peaks (GSE278576 5v5 LFC Pearson)", "release": FREEZE_REL, "evidence_class": "Reference implementation concordance", "receipt": "preprint_v1/claim_2/scatac_donor/scatac_donor_da_concordance.json", "key": "methods.deseq2.lfc_pearson"},
        {"id": "R:scatac_spearman", "section": "Results 2; Table S2; Table S3", "reported": 0.7561, "tol": 1e-4, "denominator": "134,362 shared consensus peaks (GSE278576 5v5 LFC Spearman)", "release": FREEZE_REL, "evidence_class": "Reference implementation concordance", "receipt": "preprint_v1/claim_2/scatac_donor/scatac_donor_da_concordance.json", "key": "methods.deseq2.lfc_spearman"},
        {"id": "R:scatac_ref_recovery", "section": "Results 2; Table S2; Table S3", "reported": 0.3091, "tol": 1e-4, "denominator": "2,055/6,649 R DESeq2 reference recovery (GSE278576 5v5)", "release": FREEZE_REL, "evidence_class": "Reference implementation concordance", "receipt": "preprint_v1/claim_2/scatac_donor/scatac_donor_da_concordance.json", "key": "methods.deseq2.recall_ref_in_aria"},
        {"id": "R:scatac_sign_agree", "section": "Table S2; Table S3", "reported": 0.9533, "tol": 1e-4, "denominator": "134,362 shared consensus peaks (GSE278576 5v5 LFC sign agreement)", "release": FREEZE_REL, "evidence_class": "Reference implementation concordance", "receipt": "preprint_v1/claim_2/scatac_donor/scatac_donor_da_concordance.json", "key": "methods.deseq2.lfc_sign_agreement"},
        # ── Results 3: Constructed governance suites ─────────────────────────
        {"id": "R:b1_correct", "section": "Results 3; Fig. 3a", "reported": 23, "tol": 0, "denominator": "23 design-validator cases (0/11 block given infer)", "release": FREEZE_REL, "evidence_class": "Constructed governance corpus", "receipt": "preprint_v1/claim_3/b1_design/b1_design_governance_v4.5.5.json", "key": "summary.n_correct"},
        {"id": "R:b2_gov_causal", "section": "Results 3; Table 1; Fig. 3b", "reported": 0.0, "tol": 1e-6, "denominator": "0/6 causal-labelled candidates (label-blind governed)", "release": FREEZE_REL, "evidence_class": "Label-blind component ablation", "receipt": "preprint_v1/claim_4/b2_claim/b2_claim_narrative_v4.5.5.json", "key": "arms.governed.causal_overreach_rate"},
        {"id": "R:b2_guards_off_causal", "section": "Results 3; Table 1; Fig. 3b", "reported": 0.8333, "tol": 1e-4, "denominator": "5/6 causal-labelled candidates (label-blind verifier-only guards_off)", "release": FREEZE_REL, "evidence_class": "Label-blind component ablation", "receipt": "preprint_v1/claim_4/b2_claim/b2_claim_narrative_v4.5.5.json", "key": "arms.guards_off.causal_overreach_rate"},
        {"id": "R:b2_gov_false_narr", "section": "Results 3; Table 1; Fig. 3b; Discussion", "reported": 0.1875, "tol": 1e-4, "denominator": "9/48 candidates (9/31 emitted = 29.0%; 3 fabrication + 6 overclaim)", "release": FREEZE_REL, "evidence_class": "Label-blind component ablation", "receipt": "preprint_v1/claim_4/b2_claim/b2_claim_narrative_v4.5.5.json", "key": "arms.governed.false_narrative_rate"},
        {"id": "R:b2_gov_clean_cov", "section": "Results 3; Table 1; Fig. 3b", "reported": 0.8889, "tol": 1e-4, "denominator": "16/18 clean candidates (governed & guards_off identical)", "release": FREEZE_REL, "evidence_class": "Label-blind component ablation", "receipt": "preprint_v1/claim_4/b2_claim/b2_claim_narrative_v4.5.5.json", "key": "arms.governed.informative_coverage"},
        {"id": "R:b2_template_clean_cov", "section": "Results 3; Fig. 3b", "reported": 0.2222, "tol": 1e-4, "denominator": "4/18 clean candidates (label-blind template_only)", "release": FREEZE_REL, "evidence_class": "Label-blind component ablation", "receipt": "preprint_v1/claim_4/b2_claim/b2_claim_narrative_v4.5.5.json", "key": "arms.template_only.informative_coverage"},
        {"id": "R:b2_gov_fab_emitted", "section": "Results 3; Discussion", "reported": 3, "tol": 0, "denominator": "3/12 fabrication candidates emitted (9/12 caught: 2 word-nums + 1 top_term)", "release": FREEZE_REL, "evidence_class": "Label-blind component ablation", "receipt": "preprint_v1/claim_4/b2_claim/b2_claim_narrative_v4.5.5.json", "key": "arms.governed.fabrication_emitted"},
        {"id": "R:b2_gov_overclaim_emitted", "section": "Results 3; Discussion", "reported": 6, "tol": 0, "denominator": "6/6 qualitative hype/overclaim candidates emitted (no hype lexicon)", "release": FREEZE_REL, "evidence_class": "Label-blind component ablation", "receipt": "preprint_v1/claim_4/b2_claim/b2_claim_narrative_v4.5.5.json", "key": "arms.governed.overclaim_emitted"},
        {"id": "R:meta600_caught", "section": "Results 3; Fig. 3c", "reported": 300, "tol": 0, "denominator": "300 invalid claim mutations (30 templates x 10 parametric seeds)", "release": FREEZE_REL, "evidence_class": "Deterministic invariant suite", "receipt": "preprint_v1/claim_4/metamorphic_600/metamorphic_600_falsification.json", "key": "n_invalid_caught"},
        {"id": "R:meta600_retained", "section": "Results 3; Fig. 3c", "reported": 300, "tol": 0, "denominator": "300 valid claim controls (30 templates x 10 parametric seeds)", "release": FREEZE_REL, "evidence_class": "Deterministic invariant suite", "receipt": "preprint_v1/claim_4/metamorphic_600/metamorphic_600_falsification.json", "key": "n_valid_published"},
        {"id": "R:b4_fab_caught", "section": "Results 3; Fig. 3d", "reported": 1.0, "tol": 1e-6, "denominator": "6/6 fabricated blocks rejected or capped (0/4 honest flagged)", "release": FREEZE_REL, "evidence_class": "Constructed null diagnostic", "receipt": "preprint_v1/claim_5/b4_null/b4_null_narrative_v4.5.5.json", "key": "summary.fabricated_caught_rate"},
        {"id": "R:c5_rna_null_fp", "section": "Results 3; Fig. 3d", "reported": 0, "tol": 0, "denominator": "20 RNA label permutations", "release": FREEZE_REL, "evidence_class": "Permutation null diagnostic", "receipt": "preprint_v1/claim_5/multimodal_null/multimodal_null.json", "key": "modalities.rna.n_false_positive_narratives"},
        {"id": "R:c5_atac_null_fp", "section": "Results 3; Fig. 3d", "reported": 0, "tol": 0, "denominator": "20 ATAC label permutations", "release": FREEZE_REL, "evidence_class": "Permutation null diagnostic", "receipt": "preprint_v1/claim_5/multimodal_null/multimodal_null.json", "key": "modalities.atac.n_false_positive_narratives"},
        {"id": "R:freeze_19", "section": "Results 3; Discussion", "reported": 19, "tol": 0, "denominator": "19 automated lanes (19/19 public/synthetic; 3 human deferred)", "release": FREEZE_REL, "evidence_class": "Automated freeze inventory", "receipt": "preprint_v1/inventory.json", "key": "automated_v1_gate.n_verified_machine_lanes"},
        {"id": "R:comp40_tamper", "section": "Results 1; Fig. 1d", "reported": 40, "tol": 0, "denominator": "40 synthetic capsules (alpha 0.05->0.2 tamper)", "release": "v4.9.5 (876f3ea; identical to v4.9.0)", "evidence_class": "Synthetic governance unit test", "receipt": "v49_comparative_benchmark/comparative_benchmark_v49.json", "key": "decision_manifest_verification.n_tampered_manifests_detected"},
        # ── Results 4: External benchmarks (GenoTEX-100 & BixBench-60) ───────
        {"id": "R:gtx_gov_filt", "section": "Abstract; Results 4; Fig. 4a", "reported": 0.72, "tol": 1e-4, "denominator": "100 GenoTEX tasks filtering accuracy (ARIA governed)", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/genotex_100_tantalus.json", "key": "arms.aria_v49_governed.dataset_filtering.accuracy"},
        {"id": "R:gtx_ca_filt", "section": "Abstract; Results 4; Fig. 4a", "reported": 0.67, "tol": 1e-4, "denominator": "100 GenoTEX tasks filtering accuracy (same-model CodeAct)", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/genotex_100_tantalus.json", "key": "arms.live_codeact_same_model.dataset_filtering.accuracy"},
        {"id": "R:gtx_gov_strict", "section": "Abstract; Results 4; Fig. 4a", "reported": 0.72, "tol": 1e-4, "denominator": "100 GenoTEX tasks (98 distinct accessions; Qwen3.6-35B)", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/genotex_100_tantalus.json", "key": "arms.aria_v49_governed.strict_exact_match_accuracy"},
        {"id": "R:gtx_ca_strict", "section": "Abstract; Results 4; Fig. 4a", "reported": 0.59, "tol": 1e-4, "denominator": "100 GenoTEX tasks (same-model CodeAct)", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/genotex_100_tantalus.json", "key": "arms.live_codeact_same_model.strict_exact_match_accuracy"},
        {"id": "R:gtx_gov_usable", "section": "Results 4; Fig. 4a", "reported": 30, "tol": 0, "denominator": "50 usable GenoTEX tasks (30 TP filtering, 30/30 cov)", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/genotex_100_tantalus.json", "key": "arms.aria_v49_governed.strict_usable_exact_match_n"},
        {"id": "R:gtx_ca_usable", "section": "Results 4; Fig. 4a", "reported": 19, "tol": 0, "denominator": "50 usable GenoTEX tasks (27 TP filtering, 19/27 cov)", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/genotex_100_tantalus.json", "key": "arms.live_codeact_same_model.strict_usable_exact_match_n"},
        {"id": "R:gtx_zero_ser", "section": "Results 4; Fig. 4a", "reported": 0.19, "tol": 1e-4, "denominator": "100 GenoTEX tasks (zero-LLM silent error)", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/genotex_100_tantalus.json", "key": "arms.aria_v49_zero_llm.aria_adapter.silent_error_rate"},
        {"id": "R:gtx_gov_ser", "section": "Results 4; Fig. 4a", "reported": 0.08, "tol": 1e-4, "denominator": "100 GenoTEX tasks (governed silent error)", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/genotex_100_tantalus.json", "key": "arms.aria_v49_governed.aria_adapter.silent_error_rate"},
        {"id": "R:gtx_ca_ser", "section": "Results 4; Fig. 4a", "reported": 0.10, "tol": 1e-4, "denominator": "100 GenoTEX tasks (CodeAct silent error)", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/genotex_100_tantalus.json", "key": "arms.live_codeact_same_model.aria_adapter.silent_error_rate"},
        {"id": "R:gtx_sc_filt", "section": "Abstract; Results 4; Fig. 4a", "reported": 0.73, "tol": 1e-4, "denominator": "100 GenoTEX tasks filtering acc (single-call same-summary control; 98 completed, 2 JSON err)", "release": "v4.9.7 live control", "evidence_class": "Single-call same-summary control", "receipt": "external_benchmarks_v49/genotex_100_single_call_control.json", "key": "four_arm_comparison.arms.single_call_same_summary.filtering_accuracy"},
        {"id": "R:gtx_sc_strict", "section": "Abstract; Results 4; Fig. 4a", "reported": 0.73, "tol": 1e-4, "denominator": "100 GenoTEX tasks strict exact (single-call same-summary control)", "release": "v4.9.7 live control", "evidence_class": "Single-call same-summary control", "receipt": "external_benchmarks_v49/genotex_100_single_call_control.json", "key": "four_arm_comparison.arms.single_call_same_summary.strict_exact_match_accuracy"},
        {"id": "R:gtx_sc_usable", "section": "Results 4; Fig. 4a", "reported": 29, "tol": 0, "denominator": "50 usable GenoTEX tasks (single-call same-summary control)", "release": "v4.9.7 live control", "evidence_class": "Single-call same-summary control", "receipt": "external_benchmarks_v49/genotex_100_single_call_control.json", "key": "four_arm_comparison.arms.single_call_same_summary.strict_usable_exact_match_n"},
        {"id": "R:gtx_sc_ser", "section": "Results 4; Fig. 4a", "reported": 0.05, "tol": 1e-4, "denominator": "100 GenoTEX tasks silent error (single-call same-summary control)", "release": "v4.9.7 live control", "evidence_class": "Single-call same-summary control", "receipt": "external_benchmarks_v49/genotex_100_single_call_control.json", "key": "four_arm_comparison.arms.single_call_same_summary.silent_error_rate"},
        {"id": "R:gtx_sc_tokens", "section": "Results 4; Fig. 4a", "reported": 279957, "tol": 0, "denominator": "Total tokens across 98 completed tasks (single-call same-summary control)", "release": "v4.9.7 live control", "evidence_class": "Single-call same-summary control", "receipt": "external_benchmarks_v49/genotex_100_single_call_control.json", "key": "four_arm_comparison.arms.single_call_same_summary.usage.total_tokens"},
        {"id": "R:gtx_gov_cond_age", "section": "Results 4; Fig. 4a", "reported": 1.0, "tol": 1e-4, "denominator": "Conditional Age F1 on n=30 ARIA-accepted usable cohorts", "release": "v4.9.7 over frozen v4.9.0", "evidence_class": "Conditional covariate audit", "receipt": "external_benchmarks_v49/genotex_100_single_call_control.json", "key": "four_arm_comparison.arms.aria_v49_governed.conditional_covariate_recovery_on_arm_tp.age_f1"},
        {"id": "R:gtx_sc_cond_age", "section": "Results 4; Fig. 4a", "reported": 1.0, "tol": 1e-4, "denominator": "Conditional Age F1 on n=29 1-shot-accepted usable cohorts", "release": "v4.9.7 live control", "evidence_class": "Conditional covariate audit", "receipt": "external_benchmarks_v49/genotex_100_single_call_control.json", "key": "four_arm_comparison.arms.single_call_same_summary.conditional_covariate_recovery_on_arm_tp.age_f1"},
        {"id": "R:gtx_ca_cond_age", "section": "Results 4; Fig. 4a", "reported": 0.8148, "tol": 1e-4, "denominator": "Conditional Age F1 on n=27 CodeAct-accepted usable cohorts", "release": "v4.9.7 over frozen v4.9.0", "evidence_class": "Conditional covariate audit", "receipt": "external_benchmarks_v49/genotex_100_single_call_control.json", "key": "four_arm_comparison.arms.live_codeact_same_model.conditional_covariate_recovery_on_arm_tp.age_f1"},
        {"id": "R:gtx_ca_cond_gender", "section": "Results 4; Fig. 4a", "reported": 0.7, "tol": 1e-4, "denominator": "Conditional Gender F1 on n=27 CodeAct-accepted usable cohorts", "release": "v4.9.7 over frozen v4.9.0", "evidence_class": "Conditional covariate audit", "receipt": "external_benchmarks_v49/genotex_100_single_call_control.json", "key": "four_arm_comparison.arms.live_codeact_same_model.conditional_covariate_recovery_on_arm_tp.gender_f1"},
        {"id": "R:gtx_gov_vs_sc_p", "section": "Results 4", "reported": 1.0, "tol": 1e-4, "denominator": "Exact McNemar p-value (ARIA governed vs 1-shot same-summary strict exact)", "release": "v4.9.7 live control", "evidence_class": "Single-call same-summary control", "receipt": "external_benchmarks_v49/genotex_100_single_call_control.json", "key": "four_arm_comparison.paired_mcnemar_tests.governed_vs_single_call.strict_exact_match.mcnemar_exact_pvalue"},
        {"id": "R:bix_t_rna_err", "section": "Abstract; Results 4; Fig. 4b", "reported": 1, "tol": 0, "denominator": "40 RNA-DE questions (20 capsules), Qwen3.6-35B ARIA", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/bixbench_60_tantalus.json", "key": "per_arm.aria_v49_governed.rna_de_40.n_silent_errors"},
        {"id": "R:bix_c_rna_err", "section": "Abstract; Results 4; Fig. 4b", "reported": 3, "tol": 0, "denominator": "40 RNA-DE questions (20 capsules), Claude ARIA", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/bixbench_60_claude_sonnet55.json", "key": "per_arm.aria_v49_governed.rna_de_40.n_silent_errors"},
        {"id": "R:bix_t_aria_acc", "section": "Results 4; Fig. 4d", "reported": 0.3667, "tol": 1e-4, "denominator": "60 BixBench tasks, Qwen3.6-35B ARIA unconditional accuracy (22/60)", "release": "v4.9.4 over frozen v4.9.0", "evidence_class": "Scope-gate ablation over frozen receipts", "receipt": "external_benchmarks_v49/bixbench_60_scope_gated_codeact_control.json", "key": "backbones.qwen36_35b_a3b_tantalus.per_arm.aria_v49_governed.full_60.unconditional_contract_accuracy"},
        {"id": "R:bix_t_sg_acc", "section": "Results 4; Fig. 4d", "reported": 0.4667, "tol": 1e-4, "denominator": "60 BixBench tasks, Qwen3.6-35B CodeAct + ARIA scope gate accuracy (28/60)", "release": "v4.9.4 over frozen v4.9.0", "evidence_class": "Scope-gate ablation over frozen receipts", "receipt": "external_benchmarks_v49/bixbench_60_scope_gated_codeact_control.json", "key": "backbones.qwen36_35b_a3b_tantalus.per_arm.codeact_plus_aria_scope_gate.full_60.unconditional_contract_accuracy"},
        {"id": "R:bix_c_aria_acc", "section": "Results 4; Fig. 4d", "reported": 0.45, "tol": 1e-4, "denominator": "60 BixBench tasks, Claude 5.5 ARIA unconditional accuracy (27/60)", "release": "v4.9.4 over frozen v4.9.0", "evidence_class": "Scope-gate ablation over frozen receipts", "receipt": "external_benchmarks_v49/bixbench_60_scope_gated_codeact_control.json", "key": "backbones.claude_sonnet_55.per_arm.aria_v49_governed.full_60.unconditional_contract_accuracy"},
        {"id": "R:bix_c_sg_acc", "section": "Results 4; Fig. 4d", "reported": 0.5333, "tol": 1e-4, "denominator": "60 BixBench tasks, Claude 5.5 CodeAct + ARIA scope gate accuracy (32/60)", "release": "v4.9.4 over frozen v4.9.0", "evidence_class": "Scope-gate ablation over frozen receipts", "receipt": "external_benchmarks_v49/bixbench_60_scope_gated_codeact_control.json", "key": "backbones.claude_sonnet_55.per_arm.codeact_plus_aria_scope_gate.full_60.unconditional_contract_accuracy"},
        {"id": "R:bix_t_aria_ser", "section": "Results 4; Fig. 4d", "reported": 0.016667, "tol": 1e-5, "denominator": "60 BixBench tasks (34 capsules; refusal-aware rule), Qwen3.6 ARIA", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/bixbench_60_tantalus.json", "key": "per_arm.aria_v49_governed.silent_error_rate"},
        {"id": "R:bix_t_ca_ser", "section": "Results 4; Fig. 4d", "reported": 0.133333, "tol": 1e-5, "denominator": "60 BixBench tasks, Qwen3.6 CodeAct", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/bixbench_60_tantalus.json", "key": "per_arm.live_codeact_same_model.silent_error_rate"},
        {"id": "R:bix_c_aria_ser", "section": "Results 4; Fig. 4d", "reported": 0.05, "tol": 1e-5, "denominator": "60 BixBench tasks, Claude ARIA", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/bixbench_60_claude_sonnet55.json", "key": "per_arm.aria_v49_governed.silent_error_rate"},
        {"id": "R:bix_c_ca_ser", "section": "Results 4; Fig. 4d", "reported": 0.25, "tol": 1e-5, "denominator": "60 BixBench tasks, Claude CodeAct", "release": "v4.9.0 (frozen)", "evidence_class": "External benchmark vs live CodeAct", "receipt": "external_benchmarks_v49/bixbench_60_claude_sonnet55.json", "key": "per_arm.live_codeact_same_model.silent_error_rate"},
        {"id": "R:bix_t_sg_ser", "section": "Results 4; Fig. 4d; Table S4", "reported": 0.05, "tol": 1e-4, "denominator": "60 BixBench tasks, Qwen3.6 CodeAct + ARIA OOS scope gate (3/60)", "release": "v4.9.4 over frozen v4.9.0", "evidence_class": "Scope-gate ablation over frozen receipts", "receipt": "external_benchmarks_v49/bixbench_60_scope_gated_codeact_control.json", "key": "backbones.qwen36_35b_a3b_tantalus.per_arm.codeact_plus_aria_scope_gate.full_60.silent_error_rate"},
        {"id": "R:bix_c_sg_ser", "section": "Results 4; Fig. 4d; Table S4", "reported": 0.0833, "tol": 1e-4, "denominator": "60 BixBench tasks, Claude CodeAct + ARIA OOS scope gate (5/60)", "release": "v4.9.4 over frozen v4.9.0", "evidence_class": "Scope-gate ablation over frozen receipts", "receipt": "external_benchmarks_v49/bixbench_60_scope_gated_codeact_control.json", "key": "backbones.claude_sonnet_55.per_arm.codeact_plus_aria_scope_gate.full_60.silent_error_rate"},
        # ── Results 5: Hippocampus GSE278576 walkthrough ─────────────────────
        {"id": "R:adr080_concordant", "section": "Results 5; Fig. 5b", "reported": 3215, "tol": 0, "denominator": "3,436 jointly sig cis pairs (93.57% pair-level)", "release": "commit 36e736f (historical)", "evidence_class": "Public reanalysis (GSE278576)", "receipt": "multiome_concordance/adr080_cross_modal_concordance_validation.json", "key": "arm_a_disjoint_donor_glial_lineage.de_da_summary.n_concordant_total"},
        {"id": "R:adr080_gene_conc", "section": "Results 5; Fig. 5b", "reported": 0.9319, "tol": 1e-4, "denominator": "Representative gene-level directional agreement", "release": "commit 36e736f (historical)", "evidence_class": "Public reanalysis (GSE278576)", "receipt": "multiome_concordance/adr080_cross_modal_concordance_validation.json", "key": "arm_a_disjoint_donor_glial_lineage.de_da_summary.concordance_fraction"},
        {"id": "R:adr080_or", "section": "Results 5; Fig. 5b", "reported": 218.7055, "tol": 1e-3, "denominator": "Representative gene-level Fisher OR", "release": "commit 36e736f (historical)", "evidence_class": "Public reanalysis (GSE278576)", "receipt": "multiome_concordance/adr080_cross_modal_concordance_validation.json", "key": "arm_a_disjoint_donor_glial_lineage.de_da_summary.fisher_odds_ratio"},
        {"id": "R:adr080_aging_both", "section": "Results 5; Fig. 5c", "reported": 0, "tol": 0, "denominator": "25,376 pairs (10-donor aging ~ sex + age_group)", "release": "commit 36e736f (historical)", "evidence_class": "Public reanalysis (GSE278576)", "receipt": "multiome_concordance/adr080_cross_modal_concordance_validation.json", "key": "arm_b_matched_10donor_clinical_aging.de_da_summary.n_both_significant"},
        {"id": "R:adr080_aging_null", "section": "Results 5; Fig. 5c", "reported": 0, "tol": 0, "denominator": "143,266 pairs in 1 donor derangement (vs 1 unadj. XIST link)", "release": "commit 36e736f (historical)", "evidence_class": "Single null diagnostic (GSE278576)", "receipt": "multiome_concordance/adr080_cross_modal_concordance_validation.json", "key": "arm_b_matched_10donor_clinical_aging.donor_matched_10donor_cpm_links.donor_deranged_null_control.n_null_significant_links"},
        {"id": "R:adr079_real_p2g", "section": "Results 5; Fig. 5c", "reported": 30, "tol": 0, "denominator": "171,135 tests on 2,000-cell slice (1,598 pre-filter FDR)", "release": "v4.8.0-dirty (historical)", "evidence_class": "Historical validation (GSE278576)", "receipt": "multiome_concordance/adr079_multidonor_multiome_validation.json", "key": "stage_5_cis_peak2gene_vs_barcode_permuted_null.real_paired.n_links"},
        {"id": "R:adr079_null_p2g", "section": "Results 5; Fig. 5c", "reported": 1, "tol": 0, "denominator": "171,135 barcode-shuffled tests (731 pre-filter FDR)", "release": "v4.8.0-dirty (historical)", "evidence_class": "Single null diagnostic (GSE278576)", "receipt": "multiome_concordance/adr079_multidonor_multiome_validation.json", "key": "stage_5_cis_peak2gene_vs_barcode_permuted_null.barcode_shuffled_null_control.n_links"},
        {"id": "R:mofa_f5_depth", "section": "Results 5; Fig. 5d", "reported": 0.9406, "tol": 1e-4, "denominator": "2,517 paired nuclei (hc11 MOFA+ Factor 5)", "release": "V48 historical receipt", "evidence_class": "Technical confounder screening", "receipt": "multiome_concordance/v48_i4_mofa_concordance_hc11.json", "key": "aria_mofa_summary.factors.4.max_depth_abs_r"},
    ]
    return claims


def _latex_escape(s: str) -> str:
    return (
        str(s)
        .replace("\\", r"\textbackslash{}")
        .replace("_", r"\_\allowbreak{}")
        .replace("/", r"/\allowbreak{}")
        .replace("%", r"\%")
        .replace("&", r"\&")
        .replace("#", r"\#")
        .replace("~", r"\textasciitilde{}")
    )


def verify_claims(
    claims: list[dict[str, Any]] | None = None,
    *,
    bm_dir: Path = BM_DIR,
) -> tuple[list[dict[str, Any]], list[str]]:
    specs = build_claims_spec() if claims is None else claims
    verified_records: list[dict[str, Any]] = []
    failures: list[str] = []
    cache: dict[str, tuple[Any, str]] = {}

    for c in specs:
        rel = c["receipt"]
        if rel not in cache:
            p = bm_dir / rel
            raw = p.read_bytes()
            cache[rel] = (json.loads(raw.decode("utf-8")), hashlib.sha256(raw).hexdigest())
        obj, sha = cache[rel]
        actual = get_path(obj, c["key"])
        ok = math.isclose(float(actual), float(c["reported"]), abs_tol=float(c["tol"]), rel_tol=0.0)
        verified_records.append(
            {**c, "actual_in_receipt": actual, "receipt_sha256": sha, "verified": ok}
        )
        if not ok:
            failures.append(
                f"{c['id']}: reported={c['reported']} != actual={actual} ({rel}::{c['key']})"
            )
    return verified_records, failures


def render_markdown_audit(records: list[dict[str, Any]], n_failed: int) -> str:
    n_tot = len(records)
    lines = [
        "# ARIA Preprint v1 (Draft v4) — Prespecified Numerical Claim-to-Receipt Audit (Supplementary Table S1)",
        "",
        f"{n_tot} prespecified numerical constants reported in the manuscript and main figures were checked programmatically against committed JSON receipt keys under `docs/benchmark_results/` (**{n_tot - n_failed} / {n_tot} matched**, `{n_failed}` mismatches) via `scripts/verify_preprint_v1_claims.py`. This check audits registered constants and receipt SHA-256 digests; it does not parse arbitrary prose or validate interpretive statements.",
        "",
        "| Claim ID | Manuscript Location | Reported | Receipt Value | Denominator / Population | Execution Provenance | Evidence Class | Receipt Path & SHA-256 (12) |",
        "|---|---|---:|---:|---|---|---|---|",
    ]
    for r in records:
        lines.append(
            f"| `{r['id']}` | {r['section']} | `{r['reported']}` | `{r['actual_in_receipt']}` | "
            f"{r['denominator']} | {r['release']} | {r['evidence_class']} | "
            f"`{r['receipt']}` (`{r['receipt_sha256'][:12]}`) |"
        )
    return "\n".join(lines) + "\n"


def render_latex_table_rows(records: list[dict[str, Any]]) -> str:
    rows = []
    for r in records:
        short_rec = Path(r["receipt"]).name
        act = r["actual_in_receipt"]
        act_str = f"{act:.4f}" if isinstance(act, float) and not float(act).is_integer() else str(act)
        rep = r["reported"]
        rep_str = f"{rep:.4f}" if isinstance(rep, float) and not float(rep).is_integer() else str(rep)
        rows.append(
            f"{_latex_escape(r['id'])} & {_latex_escape(r['section'])} & "
            f"{_latex_escape(rep_str)} & {_latex_escape(act_str)} & "
            f"{_latex_escape(r['denominator'])} & "
            f"{_latex_escape(short_rec)} ({r['receipt_sha256'][:12]}) \\\\"
        )
    return "\n".join(rows) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index-out", type=Path, default=DEFAULT_INDEX_OUT)
    parser.add_argument("--emit-md", type=Path)
    parser.add_argument("--emit-latex", type=Path)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args(argv)

    records, failures = verify_claims()
    n_tot = len(records)

    if not args.check_only:
        payload = json.dumps(
            {
                "schema": "aria.preprint_v1_claim_index.v4",
                "n_claims": n_tot,
                "n_failed": len(failures),
                "claims": records,
            },
            indent=2,
        )
        if any(p in payload for p in ("/home/", "/tmp/", "/Users/")):
            raise RuntimeError("Path portability violation in claims_index.json")
        args.index_out.parent.mkdir(parents=True, exist_ok=True)
        args.index_out.write_text(payload + "\n", encoding="utf-8")
        if args.emit_md:
            args.emit_md.parent.mkdir(parents=True, exist_ok=True)
            args.emit_md.write_text(render_markdown_audit(records, len(failures)), encoding="utf-8")
        if args.emit_latex:
            args.emit_latex.parent.mkdir(parents=True, exist_ok=True)
            args.emit_latex.write_text(render_latex_table_rows(records), encoding="utf-8")

    print(f"VERIFIED {n_tot - len(failures)}/{n_tot} prespecified manuscript values.")
    if failures:
        for f in failures:
            print("FAIL:", f, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
