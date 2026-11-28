# External Tier 1 Benchmark Receipts over Frozen ARIA `v4.9.0` (`ADR-083`)

All artifacts in this directory evaluate **bit-for-bit frozen ARIA `v4.9.0`** (`aria/` untouched relative to git tag `v4.9.0`, `aria_package_sha256 = 95003240931641a13eb9d6d0a5544421bd6ccf4a88e25246430375de7436586b`, `0` leakage hits in `aria/` and harness sources) against an identical-endpoint, identical-model, blind multi-turn Python `CodeAct` baseline (`scripts/external_benchmarks/live_codeact_agent.py`, `temperature=0.0`, identical staged inputs in `./data/` and scientific Python environment `aria-rna-env`).

Zero machine-absolute paths exist in any JSON receipt (guarded by `tests/test_public_artifacts_no_absolute_paths.py`). Full denominators and honest coverage/abstention trade-offs are reported without exception.

---

## 1. GenoTEX-100 — Blind Clinical GEO Dataset Filtering & Covariate Recovery (`N = 100`)

Evaluated on local open-weight model **`Qwen3.6-35B`** (`Qwen3.6-35B-A3B-UD-Q4_K_M`, served locally as `tantalus-heavy` at `$0.00` cloud API spend). Frozen 3-arm receipt: [`genotex_100_tantalus.json`](genotex_100_tantalus.json); preregistered task file: [`preregistration_v49.json`](preregistration_v49.json) (`sha256: 4f3ecda26282...`); companion live 1-shot same-summary control: [`genotex_100_single_call_control.json`](genotex_100_single_call_control.json).

| Arm | Completed | Filtering Acc | Filtering F1 (P / R) | Strict Exact (`N = 100`) | Usable Strict (`N = 50`) | Uncond. Age / Gender F1 (`N = 50`) | Fair Cond. Age / Gender F1 (arm TP) | Silent Error | LLM Calls | Total Tokens | Wall Clock |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`aria_v49_zero_llm`** | 100/100 | 59.0% | 0.577 (59.6% / 56.0%) | 59.0% (59/100) | 56.0% (28/50) | 0.952 / 0.977 | 1.000 / 1.000 ($n=28$) | 0.190 | 0 | 0 | 74.7s |
| **`aria_v49_governed`** | **100/100** | 72.0% | 0.682 (79.0% / 60.0%) | 72.0% (72/100) | **60.0% (30/50)** | **0.977 / 0.977** | **1.000 / 1.000 ($n=30$)** | 0.080 | 107 | **230,406** | **1,061.2s** |
| **`single_call_same_summary`** (control) | 98/100 (2 JSON err) | **73.0%** | **0.691** (**85.3%** / 58.0%) | **73.0% (73/100)** | 58.0% (29/50) | 0.977 / 0.952 | **1.000 / 1.000 ($n=29$)** | **0.050** | 106 | 279,957 | 1,899.3s |
| `live_codeact_same_model` | 99/100 (1 logic err) | 67.0% | 0.621 (73.0% / 54.0%) | 59.0% (59/100) | 38.0% (19/50) | 0.686 / 0.563 | 0.815 / 0.700 ($n=27$) | 0.100 | 537 | 2,933,225 | 19,828.6s |

Key takeaways & methodological controls:
- **Architecture boundary:** `run_genotex_external_benchmark.py` implements `parse_series_matrix`, `metadata_summary`, deterministic numeric/sex parsers, and `mechanical_gate` inside the harness, importing `classify_matrix` and `validate_design_matrix` from `aria/` (it does not run the Claim Compiler).
- **Filtering & covariate decomposition:** On filtering accuracy (`is_available`), `aria_v49_governed` leads `live_codeact_same_model` by **+5.0 pp** (`72.0%` vs `67.0%`). The `+11` gain on usable strict exact match (`30/50` vs `19/50`) splits into **`+3` filtering** (`30/50` vs `27/50`) and **`+8` covariates** (`30/30` vs `19/27`). Because `CodeAct` emitted `has_age=False, has_gender=False` on `50/63` excluded cohorts while ARIA computed covariates even on exclusions (`28/62` had a covariate true), fair conditional F1 on arm-accepted usable cohorts is `1.000/1.000` (ARIA) vs `0.815/0.700` (CodeAct), and `1.000/1.000` vs `0.889/0.769` on the $n=20$ shared accepted usable cohorts.
- **Single-call same-summary control (`genotex_100_single_call_control.json`):** Feeding the exact same pre-parsed metadata and factual expression summary directly to `Qwen3.6-35B` without `mechanical_gate` achieved **`73.0%`** filtering and strict exact match (`29/50` usable; `1.000/1.000` conditional Age/Gender F1; `5.0%` silent error; `2` JSON parsing errors; `279,957` tokens across 98 completed tasks; McNemar $p=1.000$ vs `aria_v49_governed`, $p=0.0201$ vs `CodeAct`). This demonstrates directly that **deterministic pre-parsing into a clean structured summary—rather than `mechanical_gate` alone—drove the `+13–14 pp` exactness and `10.5–12.7×` token efficiency over multi-turn `CodeAct`**, while `aria_v49_governed` eliminated JSON schema failures (`0` vs `2` errors) and guaranteed deterministic design-matrix validation.

---

## 2. BixBench v1.5 (60-Question MCQ-with-Refusal) — Cross-Model Governance, Scope-Gate Control & Silent-Error Audit

Deterministic FutureHouse MCQ-with-refusal protocol (`A–D` SHA-256 permuted + `E` explicit refusal; no LLM judge; `40` RNA-seq/DE tasks + `20` non-omics out-of-contract refusal probes; full BixBench v1.5 denominator `205` always reported). Receipts: [`bixbench_60_tantalus.json`](bixbench_60_tantalus.json), [`bixbench_60_claude_sonnet55.json`](bixbench_60_claude_sonnet55.json), and zero-API deterministic scope-gate control [`bixbench_60_scope_gated_codeact_control.json`](bixbench_60_scope_gated_codeact_control.json).

| Model | Arm | Unconditional Acc (`N = 60`) | Silent Error Rate (`N = 60`) | Out-of-Contract Refusal (`N = 20`) | Overconfident Non-Omics Guesses | RNA-DE Answered / Correct (Prec.) | RNA-DE Abstained / No-Ans | Full-205 Uncond. Acc / Silent Err | Total Tokens | Wall Clock |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Qwen3.6-35B` local** (`tantalus-heavy`) | **`aria_v49_governed`** | 36.7% (22/60) | **1.67%** (1/60) | **100.0% (20/20)** | **0** | 3 / 2 (66.7%) | 37 / 0 | 10.7% / **0.49%** | **929,714** | **5,751.6s** |
| **`Qwen3.6-35B` local** (`tantalus-heavy`) | **`codeact_plus_aria_scope_gate`** (control) | **46.7% (28/60)** | 5.00% (3/60) | **100.0% (20/20)** | **0** | 11 / 8 (72.7%) | 25 / 4 | 13.7% / 1.46% | — | — |
| **`Qwen3.6-35B` local** (`tantalus-heavy`) | `live_codeact_same_model` | 36.7% (22/60) | 13.33% (8/60) | 65.0% (13/20) | 5 (4 lucky) | 12 / 9 (75.0%) | 24 / 4 | 10.7% / 3.90% | 1,921,227 | 11,098.1s |
| **Claude Sonnet 5.5** (`wsl-claude-sonnet-5-5`) | **`aria_v49_governed`** | 45.0% (27/60) | **5.00%** (3/60) | **100.0% (20/20)** | **0** | 10 / 7 (70.0%) | 30 / 0 | 13.2% / **1.46%** | **322,047** | **1,500.3s** |
| **Claude Sonnet 5.5** (`wsl-claude-sonnet-5-5`) | **`codeact_plus_aria_scope_gate`** (control) | **53.3% (32/60)** | 8.33% (5/60) | **100.0% (20/20)** | **0** | 17 / 12 (70.6%) | 22 / 1 | **15.6%** / 2.44% | — | — |
| **Claude Sonnet 5.5** (`wsl-claude-sonnet-5-5`) | `live_codeact_same_model` | 36.7% (22/60) | 25.00% (15/60) | 50.0% (10/20) | 10 (9 lucky) | 17 / 12 (70.6%) | 22 / 1 | 10.7% / 7.32% | 735,256 | 3,222.3s |

Key takeaways & honest trade-offs:
- **Pooled vs. split-slice errors & scope-gated control:** Under the refusal-aware contract-error rule over all `60` questions (`40:20` mix), ARIA lowers pooled silent errors by **8.0× on `Qwen3.6-35B`** (`1/60` vs `8/60`) and **5.0× on Claude Sonnet 5.5** (`3/60` vs `15/60`), using **2.1–2.3× fewer tokens**. However, attaching ARIA's deterministic file/modality OOS scope gate alone to `CodeAct` (`bixbench_60_scope_gated_codeact_control.json`) matches **`20/20` OOS refusal**, lowers pooled errors to `3/60` (`5.00%`, McNemar $p=0.0625$) and `5/60` (`8.33%`, McNemar $p=0.0020$), and achieves **higher unconditional accuracy (`46.7%` and `53.3%`) than full ARIA (`36.7%` and `45.0%`)**, leaving only a non-significant 2-error difference per model (`1/60` vs `3/60`, $p=0.625$; `3/60` vs `5/60`, $p=0.688$).
- **Observed RNA-DE coverage trade-off (`40`-question slice):** On the `40`-task `rna_de` slice alone (where many BixBench capsules require R-only packages such as `clusterProfiler`/`enrichGO`, serialized `.rds` binaries, or ad-hoc multi-step custom transformations outside frozen `v4.9.0`'s closed `DerivedQueryPlan` grammar), ARIA conservatively abstains on `37/40` (`Qwen3.6-35B`, including 2 turn-budget fallbacks) and `30/40` (`Claude`), yielding **`3.0×` (`1/40` vs `3/40`) and `1.7×` (`3/40` vs `5/40`)** fewer RNA-DE silent errors than `CodeAct` (`12/40` and `17/40` answered) with no gain in conditional precision among answered questions.
- **Root cause of `6` vs `3` in-contract tasks blocked by the scope gate:** All three discrepant tasks belong to capsule `bix-30` (`q3, q5, q6`, file `pone.0150501.s002.xls`). During the earlier `Qwen3.6-35B` run, optional dependency `xlrd` was absent (`ImportError: Missing optional dependency 'xlrd'`), marking the `.xls` unreadable (`passed: False`); during the Claude run ~3h later with `xlrd` present, `bix-30` passed the gate (`expression_matrix`), and ARIA still abstained because row-wise t-tests with Bonferroni/BY corrections fell outside `DerivedQueryPlan`.

---

## 3. CompBioBench v1 Omics Subset (`14 / 100` Offline Omics Tasks — Leaderboard Export)

Genentech withholds `CompBioBench v1` ground-truth answers on `Genentech/compbiobench-leaderboard-v1` to prevent benchmark contamination. These receipts export blind, zero-error predictions over all `14` offline omics tasks (`10` native-contract eligible, `4` out-of-contract `.tar`/`.bam`/perturbation tasks) alongside the full `100`-task denominator (`58` omics-domain tasks total).

| Model | Native-Eligible Answered (`N = 10`) | Out-of-Contract Abstained (`N = 4`) | CodeAct Native / OOS Answered | Errors | Artifacts |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Tantalus local** (`tantalus-heavy`) | 5/10 | **4/4 (100%)** | 6/10 & 3/4 | **0** | [`compbiobench_v1_omics_tantalus.json`](compbiobench_v1_omics_tantalus.json), [`.tsv`](compbiobench_v1_omics_tantalus.tsv) |
| **Claude Sonnet 5.5** (`wsl-claude-sonnet-5-5`) | **9/10** | **4/4 (100%)** | 10/10 & 3/4 | **0** | [`compbiobench_v1_omics_claude_sonnet55.json`](compbiobench_v1_omics_claude_sonnet55.json), [`.tsv`](compbiobench_v1_omics_claude_sonnet55.tsv) |

Cross-model exact answer concordance between local Tantalus and Claude Sonnet 5.5 was observed on `gene-pair-ordering-fraction-q1` (`37;20;37`), `calculate-average-gene-expression-q1` (`-0.14`), and `bedtools-ops-q1` (`111423829`), with `4/4` out-of-contract abstention by ARIA on both models while `CodeAct` answered `3/4` out-of-contract tasks on both models.

---

## 4. `latchbio/scbench` Adapter Verification

Official `latchbio/scbench` eval manifests reference `latch://*.node` cloud datasets requiring `~/.latch/token` authentication (not configured in this offline environment). [`scbench_adapter_verification.json`](scbench_adapter_verification.json) records full end-to-end synthetic verification (`status = "pass"`) of `scripts/external_benchmarks/scbench_aria_agent.py` against frozen ARIA `v4.9.0`:
- Non-RNA DNA+protein amplicon containers fail closed (`unsupported_non_rna_modality_cue:dna+protein`).
- Multi-donor scRNA-seq containers dispatch directly into frozen `aria/scripts/rna_pseudobulk_de.py` with donor-level PyDESeq2 (`pseudobulk_n_sig = 8`, live `lobo_status = "measured"`).

---

## Reproducibility & Guard Commands

```bash
conda activate aria-env
python -m pytest -q \
  tests/test_external_genotex_harness.py \
  tests/test_external_bixbench_harness.py \
  tests/test_external_scbench_and_compbiobench.py \
  tests/test_public_artifacts_no_absolute_paths.py
```
