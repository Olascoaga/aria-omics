# ARIA container images (P2-2)

One image per modality on a shared base layer. The base carries the OS,
micromamba, and the ARIA source; each modality image adds only its conda
science env. This keeps the heavy per-modality conda solve isolated and the
common layer cached, mirroring ARIA's conda-per-env design.

| Image | Dockerfile | Status |
|-------|-----------|--------|
| `aria-base` | `Dockerfile.base` | common layer (no science env) |
| `aria-bulk` | `Dockerfile.bulk` | lean bulk RNA-seq count-matrix image (`envs/aria-bulk-env.yml`, `linux/amd64`, excludes scRNA/spatial stacks) |
| `aria-rna` | `Dockerfile.rna` | full scRNA/bulk-RNA image (`envs/aria-rna-env.yml` + core `pyproject.toml` deps, `linux/amd64`) |
| `aria-chromatin` | `Dockerfile.chromatin` | scaffold image; not built in release CI |
| `aria-integration` | `Dockerfile.integration` | scaffold image; not built in release CI |

Image readiness is separate from runtime modality readiness. The scATAC and
bulk ATAC runtime lanes are acknowledgement-gated beta, but the chromatin image
is still stamped `ARIA_IMAGE_VALIDATION=scaffold` because its independent
release build/solve lane is not closed. Do not cite the scaffold image as a
validated chromatin container.

## Hermeticity

`.dockerignore` (repo root) keeps `.git`, the **private** `memory/`, build
caches, and reports out of the build context, so they never enter an image
layer. Do not `COPY` those back in.

## Build (Bulk RNA — lean, `linux/amd64`)

```bash
REV=$(git rev-parse HEAD)
ENV_SHA=$(sha256sum envs/aria-bulk-env.yml | cut -d' ' -f1)

docker build --platform=linux/amd64 -f docker/Dockerfile.base -t aria-base:local \
  --build-arg ARIA_IMAGE_REVISION="$REV" .
docker build --platform=linux/amd64 -f docker/Dockerfile.bulk -t aria-bulk:local \
  --build-arg ARIA_IMAGE_ENV_SHA="$ENV_SHA" .

# Run local browser UI (loopback-only; open the printed URL with ?token=...):
docker run --rm --platform=linux/amd64 -p 127.0.0.1:8765:8765 \
  -v "$PWD":/work -v "$HOME/.aria":/home/mambauser/.aria \
  aria-bulk:local aria web --host 0.0.0.0 --port 8765 --no-open
```

## Build (RNA)

```bash
REV=$(git rev-parse HEAD)
ENV_SHA=$(sha256sum envs/aria-rna-env.yml | cut -d' ' -f1)

docker build -f docker/Dockerfile.base -t aria-base:local \
  --build-arg ARIA_IMAGE_REVISION="$REV" .
docker build -f docker/Dockerfile.rna -t aria-rna:local \
  --build-arg ARIA_IMAGE_ENV_SHA="$ENV_SHA" .

# Run ARIA (the image uses the classic TUI unless Textual is added explicitly):
docker run --rm -it -v "$PWD":/work -v "$HOME/.aria":/root/.aria aria-rna:local aria
```

## Provenance / digest

Each image stamps `ARIA_IMAGE_KIND`, `ARIA_IMAGE_REVISION` (git SHA), and
`ARIA_IMAGE_ENV_SHA` (sha256 of the solved env yml) as env vars. When you run a
**published** image, pass its registry digest so reports cite it:

```bash
docker run --rm -e ARIA_IMAGE_DIGEST="$(docker inspect --format '{{index .RepoDigests 0}}' aria-rna:published)" \
  -e ARIA_IMAGE_REF=aria-rna:published aria-rna:published aria
```

`aria/version.py:collect_image_metadata()` reads these and folds them into every
report's provenance and `methodology.json`. Outside a container all fields are
honestly `null` (`containerized: false`) — ARIA never fabricates a digest.

## Supply chain (CI)

- **Secret scanning:** `gitleaks` runs on every PR/push (`secret-scan` job).
- **SBOM:** the release lane generates a CycloneDX SBOM of the built `aria-rna`
  image (syft) and uploads it as a build artifact.

## Multi-platform / non-RNA env locks

Multi-platform (osx) locks and the chromatin/integration env locks are produced
by building these images on the corresponding CI runners — they are NOT
snapshot-fabricated locally (conda-lock's solver hangs on the bioconda+pip mix;
those envs are not installed on the maintainer's machine). See P2-1.
