"""Single source of truth for ARIA package version and build stamp."""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
from pathlib import Path
from typing import Any

__version__ = "4.10.0b1"

VERSION_SOURCE = "aria.version.__version__"


def _repo_root(repo_root: str | Path | None = None) -> Path:
    if repo_root is not None:
        return Path(repo_root).resolve()
    return Path(__file__).resolve().parents[1]


def _git_text(args: list[str], repo_root: str | Path | None = None) -> str:
    try:
        result = subprocess.run(
            ["git", *args],
            cwd=_repo_root(repo_root),
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
        if result.returncode == 0:
            return result.stdout.strip()
    except Exception:
        pass
    return "unknown"


def _git_bytes(args: list[str], repo_root: str | Path | None = None) -> bytes:
    try:
        result = subprocess.run(
            ["git", *args],
            cwd=_repo_root(repo_root),
            capture_output=True,
            timeout=5,
            check=False,
        )
        if result.returncode == 0:
            return result.stdout
    except Exception:
        pass
    return b""


def _fallback_source_hash(repo_root: Path) -> str:
    digest = hashlib.sha256()
    roots = [
        repo_root / "aria",
        repo_root / "scripts",
        repo_root / "pyproject.toml",
        repo_root / "README.md",
    ]
    for root in roots:
        if not root.exists():
            continue
        paths = [root] if root.is_file() else sorted(root.rglob("*"))
        for path in paths:
            if not path.is_file():
                continue
            rel = path.relative_to(repo_root).as_posix()
            digest.update(rel.encode("utf-8"))
            digest.update(b"\0")
            try:
                digest.update(path.read_bytes())
            except Exception:
                digest.update(b"unreadable")
            digest.update(b"\0")
    return digest.hexdigest()


def _status_and_diff_pathspec(repo_root: Path) -> list[str]:
    """Optional pathspec excluding a dedicated freeze output root during clean freeze runs."""
    excl = os.environ.get("ARIA_PROVENANCE_EXCLUDE_PATH", "").strip()
    if not excl:
        return []
    # Validate exclusion stays relative and inside repo_root (never arbitrary git args).
    rel = Path(excl)
    if rel.is_absolute() or ".." in rel.parts:
        return []
    return ["--", ".", f":(exclude){rel.as_posix()}"]


def workflow_hash(repo_root: str | Path | None = None) -> str:
    """Return a deterministic hash for the code workflow behind this checkout."""
    root = _repo_root(repo_root)
    git_sha = _git_text(["rev-parse", "HEAD"], root)
    git_tree_sha = _git_text(["rev-parse", "HEAD^{tree}"], root)
    if git_sha == "unknown" and git_tree_sha == "unknown":
        return _fallback_source_hash(root)

    pspec = _status_and_diff_pathspec(root)
    status = _git_text(["status", "--porcelain", *pspec], root)
    diff_spec = pspec if pspec else ["--", "."]
    diff_tracked = _git_bytes(["diff", "--binary", "HEAD", *diff_spec], root)
    diff_cached = _git_bytes(["diff", "--cached", "--binary", *diff_spec], root)
    payload = {
        "version": __version__,
        "git_sha": git_sha,
        "git_tree_sha": git_tree_sha,
        "git_dirty": bool(status and status != "unknown"),
        "git_status_sha256": hashlib.sha256(status.encode("utf-8")).hexdigest(),
        "git_diff_sha256": hashlib.sha256(diff_tracked + diff_cached).hexdigest(),
    }
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


def version_badge_url(color: str = "blue") -> str:
    """Return the README badge URL derived from the package version."""
    return f"https://img.shields.io/badge/version-{__version__}-{color}"


def collect_image_metadata() -> dict[str, Any]:
    """Container image identity for report provenance (P2-2).

    Reads the build-time stamp baked by the Docker image (`ARIA_IMAGE_KIND`,
    `ARIA_IMAGE_REVISION` = git SHA, `ARIA_IMAGE_ENV_SHA` = sha256 of the solved
    env yml) plus the registry digest/reference supplied at run time
    (`ARIA_IMAGE_DIGEST`, `ARIA_IMAGE_REF`). Returns honest nulls when ARIA is
    NOT running inside a pinned image — it never fabricates a digest (ADR-002).
    """
    def _val(name: str) -> str | None:
        raw = os.environ.get(name)
        if not isinstance(raw, str):
            return None
        raw = raw.strip()
        # The Dockerfiles default unset args to the literal "unknown"; treat
        # that (and blanks) as "not provided" rather than a real value.
        return raw if raw and raw.lower() != "unknown" else None

    kind = _val("ARIA_IMAGE_KIND")
    digest = _val("ARIA_IMAGE_DIGEST")
    reference = _val("ARIA_IMAGE_REF")
    revision = _val("ARIA_IMAGE_REVISION")
    env_sha = _val("ARIA_IMAGE_ENV_SHA")
    validation = _val("ARIA_IMAGE_VALIDATION")
    containerized = any([kind, digest, reference, revision, env_sha])
    return {
        "containerized": bool(containerized),
        "kind": kind,
        "digest": digest,
        "reference": reference,
        "revision": revision,
        "env_lock_sha256": env_sha,
        "validation": validation,
    }


def _sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(chunk_size), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_environment_metadata(repo_root: str | Path | None = None) -> dict[str, Any]:
    """Lockfile identity of the ACTIVE conda env (P-S3, pre-integration audit).

    `image.env_lock_sha256` only fills inside a pinned Docker image
    (`ARIA_IMAGE_ENV_SHA`). When ARIA runs in a local conda env (the normal case,
    and how every benchmark artifact in `docs/benchmark_results/` was produced),
    this captures the sha256 of the committed lockfile of the active env so an
    artifact records the EXACT tool stack that produced it.

    Resolves `CONDA_PREFIX` -> env name -> `envs/<name>.linux-64.lock` (preferred,
    fully pinned) or `envs/<name>.pip.lock`. Returns honest nulls when no lockfile
    is committed for the active env — it never fabricates a hash (ADR-002).
    """
    root = _repo_root(repo_root)
    conda_prefix = os.environ.get("CONDA_PREFIX", "").strip()
    env_name = Path(conda_prefix).name if conda_prefix else None
    result: dict[str, Any] = {
        "conda_prefix": conda_prefix or None,
        "env_name": env_name,
        "env_lock_file": None,
        "env_lock_sha256": None,
        "source": "no_lock",
    }
    if not env_name:
        result["source"] = "no_conda_env"
        return result
    for fname, source in ((f"{env_name}.linux-64.lock", "conda_lock"),
                          (f"{env_name}.pip.lock", "pip_lock")):
        lock_path = root / "envs" / fname
        if lock_path.is_file():
            result["env_lock_file"] = lock_path.relative_to(root).as_posix()
            result["env_lock_sha256"] = _sha256_file(lock_path)
            result["source"] = source
            break
    return result


def collect_version_metadata(repo_root: str | Path | None = None) -> dict[str, Any]:
    """Collect version and source-control metadata for reports and releases."""
    root = _repo_root(repo_root)
    pspec = _status_and_diff_pathspec(root)
    status = _git_text(["status", "--porcelain", *pspec], root)
    git_sha = _git_text(["rev-parse", "HEAD"], root)
    git_dirty = bool(status and status != "unknown")
    git_describe = _git_text(["describe", "--tags", "--dirty", "--always"], root)
    if not git_dirty and git_describe.endswith("-dirty"):
        git_describe = git_describe[:-6]
    return {
        "aria_version": __version__,
        "version": __version__,
        "version_source": VERSION_SOURCE,
        "git_sha": git_sha,
        "git_commit": git_sha,
        "git_dirty": git_dirty,
        "git_tree_sha": _git_text(["rev-parse", "HEAD^{tree}"], root),
        "git_describe": git_describe,
        "workflow_hash": workflow_hash(root),
        "workflow_hash_algorithm": (
            "sha256(version+git_sha+git_tree_sha+git_dirty+git_status+git_diff)"
        ),
        "image": collect_image_metadata(),
        "environment": collect_environment_metadata(root),
    }
