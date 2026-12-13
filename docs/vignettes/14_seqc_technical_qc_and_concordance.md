# Vignette `14_seqc_technical_qc_and_concordance` — SEQC/MAQC-III Technical QC, Orthogonal Concordance & CP 2.5 Anti-Pseudoreplication

- **ARIA Scope:** `bulk_RNA` technical QC, orthogonal physical-reference concordance & live `CP 2.5` anti-pseudoreplication governance
- **Public Accession:** `GEO GSE47792`
- **Publication / DOI:** SEQC/MAQC-III Consortium, Nature Biotechnology 32, 903-914 (2014) (`10.1038/nbt.2957`)
- **Organism / Reference:** *Homo sapiens* (`hg38`)
- **Governance Gate Outcome:** **`blocked_fail_closed_at_cp2.6`** (`de_dispatched=False`, `pseudoreplicated_claims_emitted=0`)

> **Why SEQC lives here (and not in `01_bulk_rna_matrix`):** In the SEQC/MAQC-III study design (*Nature Biotechnology* 32, 903–914, 2014, Online Methods p. 13), Sample A (Universal Human Reference RNA, UHRR) and Sample B (Human Brain Reference RNA, HBRR) are **two commercial pooled reference RNAs**. Libraries `A_1–A_4` and `B_1–B_4` at BGI are **four independent technical library preparations from those same two pools**, not four independent biological donors per group. Treating `A_1–A_4` vs `B_1–B_4` as independent biological replicates constitutes pseudoreplication. Independent-donor bulk RNA-seq differential inference is therefore demonstrated in [`01_bulk_rna_matrix.md`](./01_bulk_rna_matrix.md) (`GEO GSE121212`, 28 psoriasis patients vs 38 healthy human donors), while SEQC is retained here in its scientifically valid role: (1) demonstrating ARIA's live fail-closed `CP 2.5` anti-pseudoreplication gate, and (2) benchmarking technical library QC and orthogonal physical concordance (TaqMan qPCR, multi-site reproducibility, and ERCC spike-ins).

## 1. Dataset Characteristics & Public Provenance

4 technical library preparations from Universal Human Reference RNA pool (UHRR; A_1-A_4) vs 4 technical library preparations from Human Brain Reference RNA pool (HBRR; B_1-B_4) at BGI (ERCC spike-ins excluded) — 1 biological pool per condition (technical replicates, not independent donors).

| Payload File | Size (Bytes) | SHA-256 Checksum |
|---|---:|---|
| `seqc_uhrr_vs_hbrr_counts.tsv` | `900,008` | `729735ace9d40424e4dd62ce...` |

## 2. Live ARIA `CP 2.5` Anti-Pseudoreplication Gate (Fail-Closed Proof)

When `seqc_uhrr_vs_hbrr_counts.tsv` (`UHRR_rep1..4` vs `HBRR_rep1..4`) is submitted through `OrchestratorAgent` → `DataAuditAgent` → `DesignAgent`, ARIA flags `CP 2.5` before any statistical execution. Answering `CP 2.5` truthfully (`No — technical replicates; merge by biological unit`) collapses the 8 technical libraries to **`n = 1` biological pool per group (`nominal_residual_df = 0`)** and halts fail-closed at `CP 2.6` with `BLOCKING: insufficient_biological_replicates`:

| Checkpoint | Prompt Summary | Chosen Option | Outcome |
|---|---|---|---|
| `CP 1` | 📁 ARIA found the following data: | `Confirm and continue` | `design_in_progress` |
| `CP 2.1` | ARIA proposes the following biological groups: | `Yes — confirm groups` | `design_in_progress` |
| `CP 2.2` | Please confirm the organism and genome assembly: | `Homo sapiens (hg38)` | `design_in_progress` |
| `CP 2.3` | Main experimental factor: proposed 'condition' | `condition` | `design_in_progress` |
| `CP 2.5` | Detected matched biological unit identifiers (rep1, rep2, rep3, rep4) spanning multiple experimental groups (UHRR, HBRR). | `No — technical replicates; merge by biological unit` | `design_in_progress` |
| `CP 2.6` | Experimental design ready: | `Cancel — provide an explicit sample sheet / resolve confounding` | `cancelled` |

### Exact `CP 2.6` Blocking Design Summary Emitted by `DesignAgent`

```text
Experimental design ready:

Organism: Homo sapiens
Genome:   hg38
Groups:   UHRR, HBRR
Factor:   condition
Design formula: ~ condition
Replicates: {'UHRR': 1, 'HBRR': 1}
Experimental unit: biological_unit
Analysis design: sum technical libraries by biological_unit; ~ condition
Nominal residual df: 0
BLOCKING: insufficient_biological_replicates

Proceed with analysis?
```

Because `design_status == "blocking"`, the sole option offered by ARIA at `CP 2.6` is `Cancel — provide an explicit sample sheet / resolve confounding`. No `pyDESeq2` fit, no pseudoreplicated $p$-values, and no invalid statistical power claims are emitted.

## 3. Technical Library QC & Within-Pool Reproducibility (`A_1–A_4`, `B_1–B_4`)

Evaluated directly across **23,120** non-zero RefSeq genes (ERCC spike-ins excluded) in the 8 BGI technical libraries:

| Library | SEQC ID | Pool | Total Counts | Genes ≥ 1 | Genes ≥ 10 |
|---|---|---|---:|---:|---:|
| `UHRR_rep1` | `A_1` | `UHRR` | `62,353,211` | `21,466` | `18,861` |
| `UHRR_rep2` | `A_2` | `UHRR` | `52,446,586` | `21,363` | `18,627` |
| `UHRR_rep3` | `A_3` | `UHRR` | `64,456,482` | `21,461` | `18,877` |
| `UHRR_rep4` | `A_4` | `UHRR` | `75,282,081` | `21,531` | `19,092` |
| `HBRR_rep1` | `B_1` | `HBRR` | `76,727,309` | `21,285` | `18,809` |
| `HBRR_rep2` | `B_2` | `HBRR` | `74,613,488` | `21,323` | `18,826` |
| `HBRR_rep3` | `B_3` | `HBRR` | `80,614,974` | `21,246` | `18,879` |
| `HBRR_rep4` | `B_4` | `HBRR` | `59,511,051` | `21,074` | `18,541` |

| Comparison Scope | Pairs | $\log_2(\text{CPM}+1)$ Pearson $r$ (min / mean / max) | Spearman $\rho$ (min / mean / max) |
|---|---:|---|---|
| Within UHRR technical libraries (`A_1–A_4`) | `6` | `0.9986` / **`0.9990`** / `0.9994` | `0.9962` / `0.9967` / `0.9972` |
| Within HBRR technical libraries (`B_1–B_4`) | `6` | `0.9989` / **`0.9991`** / `0.9994` | `0.9965` / `0.9967` / `0.9971` |
| Cross-pool (`UHRR` vs `HBRR`) | `16` | `0.7779` / `0.7784` / `0.7788` | `0.7969` / `0.7979` / `0.7988` |

- **Within-pool technical CPM CV** (genes with mean CPM ≥ 10): **UHRR** median CV = **`0.0395`** (90th pct `0.0721`, $n = 11,395$ genes); **HBRR** median CV = **`0.0385`** (90th pct `0.0686`, $n = 11,067$ genes). This low, library-prep-only dispersion confirms that `A_1–A_4` and `B_1–B_4` measure technical repeatability of two fixed reference pools rather than inter-individual biological variation.

## 4. Frozen `v4.9.7` Orthogonal Physical-Reference Concordance (Claim 1)

In ARIA's preprint validation suite (`docs/benchmark_results/preprint_v1/`), SEQC/MAQC-III is used strictly as an orthogonal physical/technical measurement benchmark (fold-change accuracy, titration monotonicity, cross-laboratory reproducibility, and spike-in linearity), never as a biological-population inference demo:

| Frozen `v4.9.7` Lane | Reference Truth | Verified Metric | Receipt (`SHA-256 [12]`) |
|---|---|---|---|
| `c1_seqc_maqc_taqman` | MAQC TaqMan qPCR ($n = 830$ genes) | LFC Pearson **$r = 0.9442$**, Spearman $\rho = 0.9405$ ($\rho_{\text{signal}} = 0.9613$), AUC $= 0.8928$ (528 pos / 88 neg), titration $A>C>D>B$ **`515/528` (97.54%)** | [`a1_seqc_maqc_v4.5.5.json`](../benchmark_results/preprint_v1/claim_1/seqc/a1_seqc_maqc_v4.5.5.json) (`f7775f3b2c9f`) |
| `c1_seqc_multisite` | 5 Illumina sites (AGR, BGI, CNL, MAY, NVS; median 23,022 genes/pair) | Cross-lab LFC mean Pearson **$r = 0.9803$** (min `0.9783` across 10 pairs) | [`a1_seqc_multisite_v4.5.5.json`](../benchmark_results/preprint_v1/claim_1/seqc_multisite/a1_seqc_multisite_v4.5.5.json) (`4deb2f558672`) |
| `c1_ercc_dose_response` | Thermo ERCC Mix1/Mix2 (87/92 detected) | FC recovery Pearson **$r = 0.9021$** (slope `0.919`), dynamic-range linearity **$r = 0.976$** across `6.32` $\log_{10}$ orders | [`a1_ercc_dose_response_v4.5.5.json`](../benchmark_results/preprint_v1/claim_1/ercc/a1_ercc_dose_response_v4.5.5.json) (`c74945ad132f`) |

## 5. One-Command Reproduction

```bash
conda run -n aria-env python scripts/run_seqc_technical_qc_vignette.py
```
