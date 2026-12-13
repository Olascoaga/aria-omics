# Vignette `01_bulk_rna_matrix` — Human Psoriasis Lesional vs Healthy Skin Transcriptomes (Independent Donors)

- **ARIA Modality Lane:** `bulk_RNA`
- **Public Accession:** `GEO GSE121212`
- **Publication / DOI:** Tsoi LC et al., Journal of Investigative Dermatology 139(7), 1480-1489 (2019) (`10.1016/j.jid.2018.12.018`)
- **Organism / Reference:** *Homo sapiens* (`hg38`)
- **Local LLM Reagent:** `qwen3.6-35b-a3b-ud-q4_k_m` via `tantalus` (`$0.00` cloud API cost)
- **End-to-End Status:** `completed` (`verify_reproducible_capsule == "verified_portable"`)
- **Wall-Clock Runtime:** `229.7 s`

> **Design Note (SEQC Relocated):** An earlier version of this vignette ran on SEQC/MAQC-III (`GEO GSE47792`, BGI libraries `A_1–A_4` vs `B_1–B_4`), which are technical library preparations from two pooled reference RNAs rather than independent human donors (and where the legacy headless script overrode ARIA's `CP 2.5` technical-replicate alert). Differential inference is now demonstrated here on 66 strictly independent human donors (`GEO GSE121212`), while SEQC is preserved in its proper role—library QC, orthogonal technical concordance, and ARIA's live fail-closed `CP 2.5` anti-pseudoreplication gate—in [`14_seqc_technical_qc_and_concordance.md`](./14_seqc_technical_qc_and_concordance.md).

## 1. Dataset Characteristics & Public Provenance

28 independent psoriasis patients (lesional skin punch biopsy) vs 38 independent healthy control donors (1 biopsy per unique individual; zero donor overlap; paired non-lesional biopsies and atopic dermatitis arm excluded).

| Payload File | Size (Bytes) | SHA-256 Checksum |
|---|---:|---|
| `gse121212_psoriasis_vs_healthy_counts.tsv` | `6,552,097` | `acd152d9f51dcca5052370c9...` |

**Public Source URLs:**
- `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121212`
- `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE121nnn/GSE121212/suppl/GSE121212_readcount.txt.gz`

## 2. Exact Biological Prompt & Experimental Contrast

```text
Compare lesional psoriasis skin versus healthy control skin across 66 independent human donors (28 psoriasis patients versus 38 healthy controls, one skin biopsy per unique donor; GEO GSE121212) on Homo sapiens (hg38). Perform library QC, pyDESeq2 differential expression (psoriasis_lesional versus healthy), ORA and prerank GSEA pathway enrichment, and report associative transcriptional differences without causal extrapolation.
```

- **Primary Contrast(s):** `[['psoriasis_lesional', 'healthy']]` (`condition_col="condition"`, `replicate_col="donor_id"`) 
- **Execution Flags:** `reproducible_mode=True`, `enable_hypotheses=True`

## 3. Interactive Checkpoint Audit Trail

| Checkpoint | Prompt Summary | Chosen Option |
|---|---|---|
| `CP 1` | 📁 ARIA found the following data: | `Confirm and continue` |
| `CP 2.1` | ARIA proposes the following biological groups: | `Yes — confirm groups` |
| `CP 2.2` | Please confirm the organism and genome assembly: | `Homo sapiens (hg38)` |
| `CP 2.3` | Main experimental factor: proposed 'condition' | `condition` |
| `CP 2.6` | Experimental design ready: | `Yes — proceed` |
| `CP 2` | ARIA Analysis Plan: | `Run recommended + optional supported analyses` |
| `CP 5` | Analysis complete. | `Accept report` |

## 4. Deterministic Pipeline Execution (`RunLedger`)

Total recorded `RunLedger` nodes: **6**.

| Node ID | Modality | Analysis Stage | Label | Status |
|---|---|---|---|---|
| `ledger://bulk/preprocessing` | `bulk` | `preprocessing` | Raw FASTQ preprocessing & alignment | **`not_run`** |
| `ledger://bulk/qc` | `bulk` | `qc` | Sample QC | **`ran`** |
| `ledger://bulk/differential_expression` | `bulk` | `differential_expression` | Differential expression | **`ran`** |
| `ledger://bulk/pathway_enrichment` | `bulk` | `pathway_enrichment` | Pathway enrichment (ORA/GSEA) | **`ran`** |
| `ledger://report/executive_summary` | `report` | `executive_summary` | Executive summary | **`ran`** |
| `ledger://report/biological_synthesis` | `report` | `biological_synthesis` | Integrated biological synthesis | **`ran`** |

## 5. Compiled Public Claims (`C1–C4`) & Epistemic Quarantine

- **Total Audited Public Claims:** `8` (`{"descriptive": 3, "associative": 5}`)
- **Speculative Promotion Wall (`assert_no_speculative_promotion`):** `pass`
- **Quarantined `SPECULATIVE` Hypotheses (`S0–S10`):** `0`

### Representative Compiled Claims

- **`[descriptive]` (`executive_summary`):** ARIA completed the submitted analysis. 8 findings were recorded across all modalities, of which 0 reached HIGH confidence. See the governed claim ledger below for published results.
- **`[descriptive]` (`sample_qc`):** Bulk RNA sample QC evaluated 66 samples with 0 outlier(s) flagged; primary DE retained all samples and sensitivity removed 0.
- **`[associative]` (`differential_expression`):** Bulk contrast psoriasis_lesional vs healthy had 2114 DE genes.
- **`[associative]` (`pathway_enrichment`):** Pathway enrichment found 73 term(s) for psoriasis_lesional vs healthy.
- **`[associative]` (`gsea_preranked`):** Preranked GSEA identified 633 exploratory pathway(s) at FDR < 0.25 for psoriasis_lesional vs healthy.
- **`[descriptive]` (`power`):** Approximate bulk RNA power ranged from 100% to 100% across analyzable contrasts.

## 6. Local LLM Reagent Accounting & Reproducibility Capsule

- **Served Model:** `qwen3.6-35b-a3b-ud-q4_k_m` (`Qwen3.6-35B-A3B MoE (35B total / 3B active)`)
- **LLM Calls:** `3` total (`3` live, `0` cache hits, `0` fallbacks)
- **Tokens Processed:** `4,892` prompt + `2,337` completion = `7,229` total tokens
- **Cloud API Cost:** **`$0.00`** (`zero_cost_audit_passed=True`)
- **Capsule Verification:** `verified_portable` (`s14.reproducibility_capsule.v2`, RO-Crate=`True`, SQLite Snapshot=`True`, HTML=`6,773,362` bytes, Capsule ZIP=`8,042,776` bytes)

## 7. One-Command Reproduction

```bash
conda run -n aria-env python scripts/run_public_modality_atlas.py --modality 01_bulk_rna_matrix --force
```
