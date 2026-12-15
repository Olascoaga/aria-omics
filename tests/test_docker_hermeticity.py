"""P2-2: Docker hermeticity + per-modality image structure.

Pure repo-layout checks (no docker daemon needed). They guard that the build
context never leaks the private `memory/`, `.git`, or build caches into image
layers, and that each modality image builds FROM the common base layer.
"""

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DOCKER = ROOT / "docker"
DOCKERIGNORE = ROOT / ".dockerignore"


def _ignore_lines():
    return [l.strip() for l in DOCKERIGNORE.read_text().splitlines()
            if l.strip() and not l.strip().startswith("#")]


def test_dockerignore_exists():
    assert DOCKERIGNORE.exists(), ".dockerignore must exist for a hermetic build"


def test_dockerignore_excludes_private_and_vcs_and_caches():
    # Normalize trailing slashes (both `memory/` and `memory` are valid).
    lines = {l.rstrip("/") for l in _ignore_lines()}
    # The private operational memory must NEVER enter an image layer.
    assert "memory" in lines, "must ignore memory/"
    assert ".git" in lines, "must ignore .git"
    for pat in ("__pycache__", "*.egg-info"):
        assert pat in lines, f"must ignore {pat}"


_MODALITY_IMAGES = ("Dockerfile.bulk", "Dockerfile.rna", "Dockerfile.rnaseq",
                    "Dockerfile.chromatin", "Dockerfile.atacseq",
                    "Dockerfile.tobias", "Dockerfile.integration",
                    "Dockerfile.hic")


def test_per_modality_dockerfiles_exist():
    for name in ("Dockerfile.base",) + _MODALITY_IMAGES:
        assert (DOCKER / name).exists(), f"missing docker/{name}"


def test_base_image_has_no_science_env_solve():
    # The common base layer must stay thin (no micromamba env solve) so the
    # heavy conda layer is per-modality and cacheable.
    base = (DOCKER / "Dockerfile.base").read_text()
    assert "micromamba install" not in base


def test_modality_images_build_from_base():
    for name in _MODALITY_IMAGES:
        text = (DOCKER / name).read_text()
        assert "ARIA_BASE_IMAGE" in text and "FROM ${ARIA_BASE_IMAGE}" in text, \
            f"docker/{name} must build FROM the common base"
        assert "micromamba install" in text, \
            f"docker/{name} must add its own conda env layer"


def test_stack_images_install_their_own_env():
    expected = {
        "Dockerfile.chromatin": ("aria-chromatin-env.yml", "chromatin"),
        "Dockerfile.atacseq": ("aria-atacseq-env.yml", "atacseq"),
        "Dockerfile.tobias": ("aria-tobias-env.yml", "tobias"),
        "Dockerfile.integration": ("aria-integration-env.yml", "integration"),
        "Dockerfile.hic": ("aria-hic-env.yml", "hic"),
    }
    for name, (env_yml, kind) in expected.items():
        text = (DOCKER / name).read_text()
        assert f"/opt/aria/envs/{env_yml}" in text, \
            f"docker/{name} must install envs/{env_yml}"
        assert (ROOT / "envs" / env_yml).exists(), f"missing envs/{env_yml}"
        assert f"ARIA_IMAGE_KIND={kind}" in text, \
            f"docker/{name} must stamp ARIA_IMAGE_KIND={kind}"


def test_no_modality_image_is_stamped_scaffold_or_beta():
    # ADR-079 promoted the last scaffold image (integration); every modality
    # image is now a validated release image. A future scaffold image must be
    # added here deliberately, never silently.
    for name in _MODALITY_IMAGES:
        text = (DOCKER / name).read_text()
        assert "ARIA_IMAGE_VALIDATION=scaffold" not in text, name
        assert "ARIA_IMAGE_VALIDATION=beta" not in text, name


def test_validated_integration_image_is_stamped_validated():
    text = (DOCKER / "Dockerfile.integration").read_text()
    assert "ARIA_IMAGE_VALIDATION=validated" in text
    assert "ADR-079" in text
    assert "SCAFFOLD" not in text


def test_validated_chromatin_images_are_stamped_validated():
    for name in ("Dockerfile.chromatin", "Dockerfile.atacseq", "Dockerfile.tobias",
                 "Dockerfile.integration"):
        text = (DOCKER / name).read_text()
        assert "ARIA_IMAGE_VALIDATION=validated" in text, \
            f"docker/{name} must stamp ARIA_IMAGE_VALIDATION=validated"
        assert "ARIA_IMAGE_VALIDATION=scaffold" not in text
        assert "ARIA_IMAGE_VALIDATION=beta" not in text


_EXCLUDED_BULK_PACKAGES = (
    "cell2location",
    "squidpy",
    "leidenalg",
    "python-igraph",
    "numba",
    "llvmlite",
    "umap-learn",
    "scanpy",
    "scrublet",
    "python-annoy",
    "torch",
    "scvi-tools",
)


def _declared_env_package_names(env_data: dict) -> set[str]:
    names: set[str] = set()
    for entry in env_data.get("dependencies") or []:
        if isinstance(entry, str):
            names.add(re.split(r"[<>=!~\s\[]", entry.strip(), maxsplit=1)[0].lower())
        elif isinstance(entry, dict) and "pip" in entry:
            for pip_entry in entry["pip"] or []:
                names.add(
                    re.split(r"[<>=!~\s\[]", str(pip_entry).strip(), maxsplit=1)[0].lower()
                )
    return names


def test_dockerfile_bulk_is_lean_and_installs_deps():
    yaml = pytest.importorskip("yaml")
    df_path = DOCKER / "Dockerfile.bulk"
    env_path = ROOT / "envs" / "aria-bulk-env.yml"
    assert df_path.exists(), "missing docker/Dockerfile.bulk"
    assert env_path.exists(), "missing envs/aria-bulk-env.yml"

    df_text = df_path.read_text(encoding="utf-8")
    env_text = env_path.read_text(encoding="utf-8")

    assert "FROM ${ARIA_BASE_IMAGE}" in df_text
    assert "/opt/aria/envs/aria-bulk-env.yml" in df_text
    assert "python -m pip install --no-cache-dir -e /opt/aria" in df_text
    assert "--no-deps" not in df_text, "Dockerfile.bulk must install pyproject.toml deps"
    assert "ARIA_IMAGE_KIND=bulk" in df_text
    assert "ARIA_IMAGE_ENV_SHA=${ARIA_IMAGE_ENV_SHA}" in df_text
    assert "NUMBA_CACHE_DIR=/tmp/numba_cache" in df_text
    assert "MPLCONFIGDIR=/tmp/matplotlib" in df_text
    assert "EXPOSE 8765" in df_text

    scrubbed_df = df_text.replace("NUMBA_CACHE_DIR", "").replace("/tmp/numba_cache", "").lower()
    env_lower = env_text.lower()
    for pkg in _EXCLUDED_BULK_PACKAGES:
        assert pkg not in scrubbed_df, f"Dockerfile.bulk must not reference excluded package {pkg}"
        assert pkg not in env_lower, f"aria-bulk-env.yml must not reference excluded package {pkg}"

    env_data = yaml.safe_load(env_text)
    assert env_data["name"] == "aria-bulk-env"
    assert "python=3.11" in (env_data.get("dependencies") or [])
    declared = _declared_env_package_names(env_data)
    required = {
        "anthropic", "litellm", "rich", "tiktoken", "pyyaml", "requests",
        "tqdm", "click", "pydantic", "numpy", "pandas", "h5py", "anndata",
        "scipy", "scikit-learn", "statsmodels", "formulaic", "matplotlib-base",
        "seaborn", "pydeseq2", "blitzgsea", "gseapy", "openpyxl", "defusedxml",
        "xlrd", "pytest",
    }
    missing = required - declared
    assert not missing, f"aria-bulk-env.yml missing required packages: {sorted(missing)}"


def test_dockerfile_rna_installs_core_runtime_deps_before_no_deps():
    text = (DOCKER / "Dockerfile.rna").read_text(encoding="utf-8")
    idx_no_deps = text.find("python -m pip install --no-cache-dir --no-deps -e /opt/aria")
    assert idx_no_deps != -1, "Dockerfile.rna must install /opt/aria with --no-cache-dir --no-deps after core deps"

    prefix = text[:idx_no_deps]
    assert "-c /tmp/conda-constraints.txt" in prefix
    for pinned in ("numpy", "pandas", "scipy", "anndata", "h5py"):
        assert f"'{pinned}'" in prefix, f"Dockerfile.rna must constrain solved conda {pinned}"
    for dep in (
        "anthropic", "litellm", "rich", "tiktoken", "pyyaml", "requests",
        "tqdm", "click", "pydantic", "openpyxl", "defusedxml", "xlrd",
    ):
        assert dep in prefix, f"Dockerfile.rna must install missing core dep '{dep}' before --no-deps"
    assert "MPLCONFIGDIR=/tmp/matplotlib" in text


def test_docker_compose_binds_loopback_only_and_avoids_unpublished_rna_default():
    yaml = pytest.importorskip("yaml")
    compose_path = ROOT / "docker-compose.yml"
    raw = compose_path.read_text(encoding="utf-8")
    assert "ghcr.io/olascoaga/aria-omics:rna" not in raw
    assert not re.search(r'(?<!127\.0\.0\.1:)(?<!-p 127\.0\.0\.1:)["\']?8765:8765', raw)
    assert "0.0.0.0:8765" not in raw

    data = yaml.safe_load(raw)
    svc = data["services"]["aria-web"]
    assert svc["image"] == "${ARIA_IMAGE:-aria-bulk:local}"
    assert svc["platform"] == "linux/amd64"
    ports = svc["ports"]
    assert ports, "aria-web must publish loopback port 8765"
    for mapping in ports:
        assert str(mapping).startswith("127.0.0.1:"), f"non-loopback compose port: {mapping}"
    env_list = [str(e) for e in svc.get("environment") or []]
    assert any(e.startswith("ARIA_WEB_TOKEN=") for e in env_list)


def test_publish_docker_workflow_valid_yaml_and_smoke_tests_bulk():
    yaml = pytest.importorskip("yaml")
    wf_path = ROOT / ".github" / "workflows" / "publish-docker.yml"
    data = yaml.safe_load(wf_path.read_text(encoding="utf-8"))
    # PyYAML 1.1 parses the unquoted `on:` key as boolean True.
    triggers = data.get("on") if "on" in data else data.get(True)
    assert isinstance(triggers, dict)
    assert triggers["workflow_dispatch"]["inputs"]["images"]["default"] == "bulk"

    jobs = data["jobs"]
    assert "publish-bulk-image" in jobs and "publish-rna-image" in jobs
    bulk_job = jobs["publish-bulk-image"]
    needs = bulk_job.get("needs") or []
    assert "publish-rna-image" not in (needs if isinstance(needs, list) else [needs])

    bulk_steps = bulk_job["steps"]
    smoke_idx = next(
        i for i, s in enumerate(bulk_steps) if "aria demo --auto --no-open --json" in str(s.get("run", ""))
    )
    push_idx = next(
        i for i, s in enumerate(bulk_steps) if "docker push" in str(s.get("run", ""))
    )
    assert smoke_idx < push_idx, "bulk smoke tests must run before docker push"

    bulk_run_all = "\n".join(str(s.get("run", "")) for s in bulk_steps)
    for token in (
        "--platform=linux/amd64",
        "docker/Dockerfile.base",
        "docker/Dockerfile.bulk",
        "${REPO}:bulk",
        "${REPO}:bulk-${VER}",
        "aria --version",
        "aria demo --pseudorep --auto --no-open",
        "aria demo --auto --no-open --json",
        "BULK_IMPORTS_OK",
        "pydeseq2",
        "openpyxl",
        "defusedxml",
        "xlrd",
        "aria.web_server",
        "aria.ui.web_app",
    ):
        assert token in bulk_run_all, f"publish-bulk-image missing {token!r}"

    rna_job = jobs["publish-rna-image"]
    assert "github.event_name == 'push'" in str(rna_job.get("if", ""))


def test_public_docs_do_not_advertise_unpublished_ghcr_rna_pull():
    for rel in ("README.md", "docs/INSTALLATION.md"):
        text = (ROOT / rel).read_text(encoding="utf-8")
        assert "ghcr.io/olascoaga/aria-omics:rna" not in text, (
            f"{rel} must not advertise unpublished ghcr.io/olascoaga/aria-omics:rna"
        )
        assert "-p 8765:8765" not in text, f"{rel} must bind Docker port to 127.0.0.1:8765:8765"
        assert "127.0.0.1:8765:8765" in text, rel
        assert "Dockerfile.bulk" in text, rel
        assert "linux/amd64" in text, rel
