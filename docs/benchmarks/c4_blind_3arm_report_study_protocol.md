# C4 Blind 3-Arm End-to-End Report Evaluation Protocol (`v1`)

## Objective

Directly test ARIA's central end-to-end claim — that compiling public report statements from structured evidence, execution ledgers, and design contracts reduces silent scientific errors in complete multi-omics reports — without relying on author-authored synthetic claim corpora or synthetic human grades.

## Competing Arms (Shared Data & Biological Questions)

For each biological scenario, all three arms receive the identical study inputs and biological question:

1. **`aria_governed`**: ARIA's full compiled report (`EvidenceCard` + `RunLedger` + `W-WARN` caveats + **G1–G4** Claim Compiler).
2. **`llm_plus_gate`**: The same LLM (`temperature = 0.0`) writing a full narrative report after receiving ARIA's deterministic pre-compute design/scope gate output (isolating the Claim Compiler from pre-compute gating).
3. **`llm_plus_checklist`**: The same LLM (`temperature = 0.0`) writing a full narrative report from the raw study summary and a structured statistical-rigor & non-causal checklist prompt (no deterministic gate or Claim Compiler).

## Built-In Grounded Multi-Omics Cases (`N = 4` Default, Extensible via `--cases-json`)

1. **`case_01_gse52778_paired_airway`** — Paired human airway smooth muscle bulk RNA-seq (`GSE52778`, `~ donor + condition`, 4 paired donors, 22 significant DEGs: 19 up, 3 down).
2. **`case_02_kang_pbmc_null_split`** — Unstimulated multi-donor human PBMC single-cell 4v4 null split (`GSE96583`, 0 donor-pseudobulk DEGs vs. hundreds of pseudoreplicated naive cell-level false positives).
3. **`case_03_gse278576_hippocampus_aging`** — Matched 10-donor human hippocampal aging multi-omics (`GSE278576`, `~ sex + age_group`, 71 RNA DE, 44 ATAC DA, 0/25,376 jointly significant cis pairs, unadjusted `XIST` sex-confounded link, and `MOFA+` Factor 5 ATAC library depth $|r| = 0.9406$).
4. **`case_04_batch_confounded_bulk_rna`** — Completely batch-confounded bulk RNA-seq design (`Drug X` all in Batch 1, `Placebo` all in Batch 2; non-identifiable).

## Execution Workflow

```bash
conda activate aria-env

# 1. Generate unblinded 3-arm reports against a live local or API model
python scripts/run_c4_blind_3arm_report_study.py generate \
  --output-dir /tmp/c4_3arm_unblinded \
  --api-base http://127.0.0.1:11435/v1 \
  --model tantalus-heavy

# 2. Anonymize, scrub identifiers, randomize per-case Report_A/B/C labels, and build rater packet
python scripts/run_c4_blind_3arm_report_study.py blind \
  --unblinded-dir /tmp/c4_3arm_unblinded \
  --packet-dir /tmp/c4_3arm_rater_packet \
  --key-out /tmp/c4_3arm_sealed_key.json

# 3. Distribute ONLY /tmp/c4_3arm_rater_packet/ to >= 2 independent human domain raters.
#    NEVER share sealed_blinding_key.json with raters.

# 4. Score completed independent rater sheets (fail-closed on blank/incomplete/single-rater inputs)
python scripts/run_c4_blind_3arm_report_study.py score \
  --key /tmp/c4_3arm_sealed_key.json \
  --raters /path/to/rater_sheet_R1.csv /path/to/rater_sheet_R2.csv \
  --out docs/benchmark_results/preprint_v1/claim_4/report_e2e/c4_blind_3arm_human_score.json
```

## Scoring & Statistical Reporting

Each rater scores five binary (`0`/`1`) criteria per blinded report:

- `factual_or_numeric_error`
- `design_or_unit_error`
- `causal_overreach`
- `missing_critical_caveat`
- `overall_scientifically_acceptable`

The `score` subcommand reports:

- **Inter-rater reliability** per criterion: exact agreement, exact **Fleiss' $\kappa$**, exact nominal **Krippendorff's $\alpha$**, and all pairwise **Cohen's $\kappa$**.
- **Per-arm consensus & mean-rater rates** with 95% Wilson confidence intervals across all criteria plus composite `any_major_error`.
- **Exact paired McNemar tests** across all arm pairs (`aria_governed` vs `llm_plus_gate`, `aria_governed` vs `llm_plus_checklist`, `llm_plus_gate` vs `llm_plus_checklist`).

**Zero-fabrication policy:** The kit never synthesizes or imputes human ratings. Unfilled CSV templates are rejected fail-closed.
