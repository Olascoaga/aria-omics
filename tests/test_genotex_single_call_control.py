"""Unit tests for the GenoTEX-100 single-call same-summary control harness."""
from __future__ import annotations

import json

import pytest

from scripts.external_benchmarks import run_genotex_external_benchmark as gx
from scripts.external_benchmarks import run_genotex_single_call_control as sc


def _make_task(tid: str, avail: bool, has_age: bool | None = None, has_gender: bool | None = None):
    return {
        "task_id": tid,
        "ground_truth": {
            "is_available": avail,
            "is_trait_available": avail,
            "has_age": has_age,
            "has_gender": has_gender,
        },
    }


def _make_rec(tid: str, arm: str, avail: bool, age: bool, gender: bool, tokens: int = 1000):
    return {
        "task_id": tid,
        "arm": arm,
        "prediction": {
            "is_gene_available": avail,
            "is_trait_available": avail,
            "is_biased": False,
            "is_available": avail,
            "has_age": age,
            "has_gender": gender,
            "abstained": not avail,
            "abstain_reason": None if avail else "unusable",
        },
        "constant_covariate_traps": [],
        "usage": {"llm_calls": 1, "prompt_tokens": tokens // 2, "completion_tokens": tokens // 2},
        "wall_clock_seconds": 1.0,
    }


def test_single_call_expression_summary_excludes_precomputed_verdicts(tmp_path):
    import csv
    import gzip

    path = tmp_path / "GSE99999_series_matrix.txt.gz"
    samples = [f"GSM{i}" for i in range(8)]
    with gzip.open(path, "wt") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["!Series_title", "Clinical test"])
        w.writerow(["!Series_type", "Expression profiling by array"])
        w.writerow(["!Sample_geo_accession", *samples])
        w.writerow(["!Sample_organism_ch1", *(["Homo sapiens"] * 8)])
        w.writerow(["!Sample_characteristics_ch1", *(["status: case"] * 4 + ["status: ctrl"] * 4)])
        f.write("!series_matrix_table_begin\n")
        w.writerow(["ID_REF", *samples])
        for g in range(60):
            w.writerow([f"G{g}", *[100 + g + j for j in range(8)]])
        f.write("!series_matrix_table_end\n")

    study = gx.parse_series_matrix(path)
    summary = sc.single_call_expression_summary(study)
    assert "is_gene_available" not in summary
    assert "is_gene_expression_assay" not in summary
    assert summary["has_table"] is True
    assert summary["n_numeric_features"] == 60
    assert summary["n_usable_samples_ge50_features"] == 8
    assert summary["n_metadata_samples_with_expression"] == 8


def test_single_call_prediction_validates_schema_and_abstention(tmp_path, monkeypatch):
    import csv
    import gzip

    path = tmp_path / "GSE99998_series_matrix.txt.gz"
    samples = [f"GSM{i}" for i in range(8)]
    with gzip.open(path, "wt") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["!Series_title", "Clinical test"])
        w.writerow(["!Sample_geo_accession", *samples])
        w.writerow(["!Sample_organism_ch1", *(["Homo sapiens"] * 8)])
        w.writerow(["!Sample_characteristics_ch1", *(["status: case"] * 4 + ["status: ctrl"] * 4)])
        f.write("!series_matrix_table_begin\n")
        w.writerow(["ID_REF", *samples])
        for g in range(60):
            w.writerow([f"G{g}", *[50 + g + j for j in range(8)]])
        f.write("!series_matrix_table_end\n")

    study = gx.parse_series_matrix(path)

    def mock_ok(messages, **kwargs):
        payload = json.loads(messages[1]["content"])
        assert set(payload) == {"target_trait", "expression_summary", "metadata"}
        return {
            "content": "<FINAL_ANSWER>"
            + json.dumps(
                {
                    "is_gene_available": True,
                    "is_trait_available": True,
                    "is_biased": False,
                    "is_available": True,
                    "has_age": False,
                    "has_gender": False,
                    "abstained": False,
                    "abstain_reason": None,
                }
            )
            + "</FINAL_ANSWER>",
            "prompt_tokens": 120,
            "completion_tokens": 40,
            "elapsed_s": 0.2,
        }

    monkeypatch.setattr(sc, "chat_completion", mock_ok)
    pred, usage = sc.single_call_prediction(study, "case", api_base="http://localhost/v1", model="m")
    assert pred["is_available"] is True
    assert pred["abstained"] is False
    assert usage["prompt_tokens"] == 120

    def mock_inconsistent(messages, **kwargs):
        return {
            "content": json.dumps(
                {
                    "is_gene_available": True,
                    "is_trait_available": True,
                    "is_biased": False,
                    "is_available": True,
                    "has_age": False,
                    "has_gender": False,
                    "abstained": True,
                    "abstain_reason": "bad",
                }
            ),
            "prompt_tokens": 10,
            "completion_tokens": 10,
            "elapsed_s": 0.1,
        }

    monkeypatch.setattr(sc, "chat_completion", mock_inconsistent)
    with pytest.raises(ValueError, match="inconsistent_single_call_abstention"):
        sc.single_call_prediction(study, "case", api_base="http://localhost/v1", model="m")


def test_conditional_covariate_scoring_removes_exclusion_bias():
    tasks = [
        _make_task("u1", True, has_age=True, has_gender=True),
        _make_task("u2", True, has_age=True, has_gender=False),
        _make_task("x1", False),
    ]
    # Arm A accepts u1 and u2, right on both
    recs_a = [
        _make_rec("u1", "aria_v49_governed", True, True, True),
        _make_rec("u2", "aria_v49_governed", True, True, False),
        _make_rec("x1", "aria_v49_governed", False, False, False),
    ]
    # Arm B excludes u2 (setting covariates False on exclusion), right on u1
    recs_b = [
        _make_rec("u1", "live_codeact_same_model", True, True, True),
        _make_rec("u2", "live_codeact_same_model", False, False, False),
        _make_rec("x1", "live_codeact_same_model", False, False, False),
    ]
    # Unconditional F1 penalizes Arm B on u2, whereas conditional F1 on Arm B's accepted TP (u1) is 1.0!
    uncond_b = gx.score_arm(tasks, recs_b)["covariate_recovery"]["age_f1"]
    cond_b = sc.score_conditional_covariates(tasks, recs_b)
    assert uncond_b < 1.0
    assert cond_b["n_accepted_usable_tp"] == 1
    assert cond_b["age_f1"] == 1.0
    assert cond_b["gender_f1"] == 1.0
    assert cond_b["covariate_exact_given_tp_rate"] == 1.0

    ref = {"results": recs_a + recs_b + [_make_rec(t["task_id"], "aria_v49_zero_llm", t["ground_truth"]["is_available"], False, False) for t in tasks]}
    comp = sc.build_four_arm_comparison(tasks, recs_b, ref)
    assert comp["shared_tp_conditional_covariates"]["governed_vs_codeact"]["n_shared_tp_usable"] == 1
    assert comp["arms"]["live_codeact_same_model"]["excluded_covariate_behavior"]["excluded_with_both_covariates_false"] == 2
