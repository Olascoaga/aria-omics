# v4.10.0b1: adoption UX safety, web hardening, and lean bulk Docker image

`v4.10.0b1` is a PEP 440 beta prerelease delivering beginner-friendly local onboarding,
strict fail-closed hardening for `aria web`, and a lean bulk RNA-seq Docker image.
**`v4.9.7` (`451642d`) remains the immutable preprint evidence freeze tag.**
No statistical or analytical script changed relative to `v4.9.7`:

- `aria/scripts/` — zero diff vs `v4.9.7`
- `aria/utils/stage_manifest.py` — zero diff vs `v4.9.7` (and `v4.9.0`)
- `docs/benchmark_results/preprint_v1/human/*.csv` — zero diff vs `v4.9.7` (and `v4.9.0`)
- `aria/agents/narrative/reporting/` — HTML layout and collapsible Provenance drawer
  presentation polish only (commit `27d6418`; `methodology.json` contract and
  analytical outputs unchanged)

## Summary of Changes Since `v4.9.7`

- **Guided onboarding (`aria init`, `aria demo`, `aria web`):**
  - `aria init` (`aria/init_cli.py`) configures Anthropic, OpenAI, Google Gemini, local
    Ollama endpoints, or offline deterministic mode (`chmod 600 ~/.aria/.env`).
  - `aria demo [--pseudorep]` (`aria/demo_cli.py`) runs an offline, zero-API-key guided
    bulk RNA-seq demo (plus a fail-closed `CP 2.5 -> CP 2.6` technical-replicate demo)
    inside a fresh, unique subfolder per run and refuses non-empty or symlink targets
    (no `shutil.rmtree` or destructive overwrites).
  - Added explicit `-V` / `--version` / `version` handling in `aria/tui.py`.
- **`aria web` scientific integrity & security hardening (`aria/web_server.py`, `aria/ui/web_app.py`):**
  - Removed silent design defaults (`guessCondition`, implicit `donor_id = sample_id`,
    preselected contrasts, silent dropping of incomplete rows, and hardcoded `bulk_RNA`).
  - Requires explicit biological-unit declaration, directed contrasts, allowlisted
    modality selection, non-empty exclusion reasons for excluded rows, and explicit
    design confirmation before execution; writes `sample_sheet.csv` atomically with
    `O_CREAT | O_EXCL | O_NOFOLLOW`.
  - Replaced base64-in-JSON uploads with bounded raw-binary streaming (`POST /api/uploads`),
    server-minted upload session IDs, strict filename/symlink/path-traversal checks,
    HTML escaping across dynamic UI templates, per-run session tokens (`X-ARIA-Token` /
    `HttpOnly; SameSite=Strict` cookie for non-loopback binds), `Host`/`Origin`/`Referer`
    DNS-rebinding and CSRF checks, and strict security headers (`script-src 'none'` on
    served `report.html`).
- **Lean bulk Docker image & CI (`docker/Dockerfile.bulk`, `envs/aria-bulk-env.yml`, `.github/workflows/publish-docker.yml`):**
  - Added a lean `linux/amd64` bulk RNA-seq count-matrix image (`docker/Dockerfile.bulk`)
    installing all `pyproject.toml` runtime dependencies plus `pydeseq2` and spreadsheet
    readers (`openpyxl`, `defusedxml`, `xlrd`), excluding single-cell and deep-learning
    stacks, with fail-closed `ARIA_IMAGE_KIND=bulk` dispatch in `EnvironmentManager`,
    `SetupAgent`, and `scRNAAgent`.
  - Updated `docker/Dockerfile.rna` to install missing `pyproject.toml` core dependencies
    and spreadsheet readers while pinning already-solved conda scientific packages via
    constraints.
  - Restricted `docker-compose.yml` and documentation port bindings to `127.0.0.1:8765:8765`.
  - Added an independent `publish-bulk-image` job in `.github/workflows/publish-docker.yml`
    that runs real in-container smoke tests (`aria --version`, `aria demo --pseudorep`,
    and `aria demo --auto --no-open --json`) before pushing tags to GHCR.
- **Public vignettes, report layout & benchmark verification:**
  - Replaced `docs/vignettes/01_bulk_rna_matrix.md` with 66 strictly independent human
    donors (`GSE121212`) and moved SEQC (`GSE47792`) to
    `docs/vignettes/14_seqc_technical_qc_and_concordance.md` demonstrating live
    fail-closed `CP 2.5 -> CP 2.6` blocking.
  - Polished HTML report layout and moved the Provenance section into a collapsed drawer
    at the end of `report.html` (preserving visible audit alert chips).
  - Added `scripts/verify_preprint_v1_claims.py`, GenoTEX single-call control, and the
    C4 blind 3-arm report study kit.
- **Core equivalence guard:**
  - Added `tests/test_v497_core_equivalence_p0.py` verifying pinned `v4.9.7` SHA-256
    hashes for `stage_manifest.py` and `human/*.csv`, empty `aria/scripts/` diff vs
    `v4.9.7`, deterministic `seed=42` demo staging digests, reproducible `pyDESeq2`
    bulk DE parity, and fail-closed `CP 2.5 -> CP 2.6` blocking for technical replicates.

## Notes on Preprint Freeze

Because `aria/scripts/`, `aria/utils/stage_manifest.py`, and
`docs/benchmark_results/preprint_v1/human/*.csv` are unchanged, the frozen
`docs/benchmark_results/preprint_v1/` machine receipts from `v4.9.7` are preserved
without re-running the 19-lane preprint freeze.
