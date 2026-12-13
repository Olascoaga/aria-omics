"""Interactive and programmatic AI provider setup wizard (`aria init`).

Shared by the CLI (`aria init`), `install.sh`, and the local browser UI
(`aria web`). Supports Anthropic (Claude), OpenAI (GPT), Google (Gemini),
local Ollama ($0 / private, with automatic model discovery), and offline
zero-LLM demo mode — with zero manual YAML editing required.
"""

from __future__ import annotations

import argparse
import getpass
import json
import os
from pathlib import Path
import sys
from typing import Any
import urllib.error
import urllib.request

import yaml

from aria.utils.env_loader import load_aria_env
from aria.utils.privacy import air_gapped_enabled

DEFAULT_OLLAMA_BASE = "http://localhost:11434"

PROVIDER_PRESETS: dict[str, dict[str, Any]] = {
    "anthropic": {
        "label": "Anthropic (Claude)",
        "description": "Strong scientific reasoning; requires an Anthropic API key (console.anthropic.com).",
        "env_vars": ("ANTHROPIC_API_KEY",),
        "key_url": "https://console.anthropic.com/settings/keys",
        "key_prefix_hint": "sk-ant-...",
        "heavy_model": "claude-sonnet-4-6",
        "medium_model": "claude-sonnet-4-6",
        "light_model": "claude-haiku-4-5-20251001",
        "context_window": 200_000,
        "is_local": False,
    },
    "openai": {
        "label": "OpenAI (GPT)",
        "description": "Broadly available cloud API; requires an OpenAI API key (platform.openai.com).",
        "env_vars": ("OPENAI_API_KEY",),
        "key_url": "https://platform.openai.com/api-keys",
        "key_prefix_hint": "sk-...",
        "heavy_model": "gpt-4o",
        "medium_model": "gpt-4o-mini",
        "light_model": "gpt-4o-mini",
        "context_window": 128_000,
        "is_local": False,
    },
    "gemini": {
        "label": "Google (Gemini)",
        "description": "Large context window; requires a Google AI Studio key (aistudio.google.com).",
        "env_vars": ("GEMINI_API_KEY", "GOOGLE_API_KEY"),
        "key_url": "https://aistudio.google.com/app/apikey",
        "key_prefix_hint": "AIza...",
        "heavy_model": "gemini/gemini-2.5-pro",
        "medium_model": "gemini/gemini-2.5-flash",
        "light_model": "gemini/gemini-2.5-flash",
        "context_window": 1_000_000,
        "is_local": False,
    },
    "ollama": {
        "label": "Local AI via Ollama ($0 / Private / Offline)",
        "description": "Runs 100% locally on your computer with zero cloud API cost (ollama.com).",
        "env_vars": (),
        "key_url": "https://ollama.com/download",
        "key_prefix_hint": "",
        "heavy_model": "llama3.1:8b",
        "medium_model": "llama3.1:8b",
        "light_model": "llama3.1:8b",
        "context_window": 16_384,
        "is_local": True,
        "default_api_base": DEFAULT_OLLAMA_BASE,
    },
    "offline": {
        "label": "No AI key yet (Offline / Deterministic Demo Mode)",
        "description": "Skip AI setup for now; you can run `aria demo` and deterministic analyses immediately.",
        "env_vars": (),
        "key_url": "",
        "key_prefix_hint": "",
        "heavy_model": "",
        "medium_model": "",
        "light_model": "",
        "context_window": 8_000,
        "is_local": True,
    },
}


def resolve_config_dir(config_dir: str | Path | None = None) -> Path:
    """Return the ARIA configuration directory (default: ``~/.aria``)."""
    if config_dir is not None:
        return Path(config_dir).expanduser()
    env_cfg = os.environ.get("ARIA_CONFIG_FILE")
    if env_cfg:
        return Path(env_cfg).expanduser().parent
    return Path.home() / ".aria"


def detect_ollama_models(
    api_base: str = DEFAULT_OLLAMA_BASE,
    *,
    timeout_s: float = 2.0,
) -> dict[str, Any]:
    """Probe a local Ollama / OpenAI-compatible server for installed models."""
    base = (api_base or DEFAULT_OLLAMA_BASE).rstrip("/")
    tags_url = f"{base}/api/tags"
    try:
        req = urllib.request.Request(tags_url, headers={"User-Agent": "ARIA-Init"})
        with urllib.request.urlopen(req, timeout=timeout_s) as resp:
            payload = json.loads(resp.read().decode("utf-8", "replace"))
        models = [
            str(item.get("name") or "").strip()
            for item in (payload.get("models") or [])
            if isinstance(item, dict) and str(item.get("name") or "").strip()
        ]
        return {"reachable": True, "api_base": base, "models": models, "error": None}
    except (urllib.error.URLError, TimeoutError, OSError, ValueError) as exc:
        return {"reachable": False, "api_base": base, "models": [], "error": str(exc)}


def _read_env_file(env_path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    if not env_path.is_file():
        return values
    try:
        for raw_line in env_path.read_text(encoding="utf-8").splitlines():
            line = raw_line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            key, val = line.split("=", 1)
            key = key.strip()
            val = val.strip().strip('"').strip("'")
            if key:
                values[key] = val
    except OSError:
        return values
    return values


def _write_env_file(env_path: Path, updates: dict[str, str]) -> None:
    env_path.parent.mkdir(parents=True, exist_ok=True)
    existing = _read_env_file(env_path)
    for key, val in updates.items():
        clean = str(val or "").strip()
        if clean:
            existing[key] = clean
    lines = [
        "# ARIA API Keys -- DO NOT share this file",
        "# Managed by `aria init` / `aria web`",
    ]
    for key in sorted(existing):
        lines.append(f"{key}={existing[key]}")
    env_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    try:
        env_path.chmod(0o600)
    except OSError:
        pass


def get_provider_status(
    config_dir: str | Path | None = None,
    *,
    probe_ollama: bool = True,
) -> dict[str, Any]:
    """Return secret-free provider configuration and readiness status."""
    load_aria_env()
    cdir = resolve_config_dir(config_dir)
    cfg_path = cdir / "config.yaml"
    env_path = cdir / ".env"

    cfg_data: dict[str, Any] = {}
    if cfg_path.is_file():
        try:
            loaded = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
            if isinstance(loaded, dict):
                cfg_data = loaded
        except (OSError, yaml.YAMLError):
            cfg_data = {}

    llm_cfg = cfg_data.get("llm") if isinstance(cfg_data.get("llm"), dict) else {}
    heavy = llm_cfg.get("heavy") if isinstance(llm_cfg.get("heavy"), dict) else {}
    env_vals = _read_env_file(env_path)

    def _has_key(*names: str) -> bool:
        return any(bool(os.environ.get(n) or env_vals.get(n)) for n in names)

    keys_present = {
        "anthropic": _has_key("ANTHROPIC_API_KEY"),
        "openai": _has_key("OPENAI_API_KEY"),
        "gemini": _has_key("GEMINI_API_KEY", "GOOGLE_API_KEY"),
    }

    configured_provider = str(heavy.get("provider") or "").strip().lower() or None
    configured_model = str(heavy.get("model") or "").strip() or None
    configured_base = str(heavy.get("api_base") or "").strip() or None

    ollama_base = configured_base if configured_provider == "ollama" and configured_base else DEFAULT_OLLAMA_BASE
    ollama_info = (
        detect_ollama_models(ollama_base)
        if probe_ollama
        else {"reachable": False, "api_base": ollama_base, "models": [], "error": None}
    )

    ready = False
    if configured_provider in ("anthropic", "openai", "gemini"):
        ready = bool(keys_present.get(configured_provider))
    elif configured_provider == "ollama":
        ready = bool(ollama_info.get("reachable"))
    elif any(keys_present.values()):
        ready = True

    return {
        "config_path": str(cfg_path),
        "config_exists": cfg_path.is_file(),
        "configured_provider": configured_provider,
        "configured_model": configured_model,
        "configured_api_base": configured_base,
        "keys_present": keys_present,
        "ollama": ollama_info,
        "air_gapped": air_gapped_enabled(),
        "ready": ready,
    }


def write_provider_config(
    provider: str,
    *,
    model: str | None = None,
    light_model: str | None = None,
    api_key: str | None = None,
    api_base: str | None = None,
    config_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Write canonical ``~/.aria/config.yaml`` and private ``~/.aria/.env``."""
    prov = provider.strip().lower()
    if prov not in PROVIDER_PRESETS:
        raise ValueError(
            f"Unknown provider '{provider}'. Choose one of: {', '.join(PROVIDER_PRESETS)}"
        )

    cdir = resolve_config_dir(config_dir)
    cdir.mkdir(parents=True, exist_ok=True)
    cfg_path = cdir / "config.yaml"
    env_path = cdir / ".env"

    if prov == "offline":
        return {
            "provider": "offline",
            "config_path": str(cfg_path),
            "env_path": str(env_path),
            "saved_key": False,
            "mode": "offline_deterministic",
        }

    preset = PROVIDER_PRESETS[prov]
    existing: dict[str, Any] = {}
    if cfg_path.is_file():
        try:
            loaded = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
            if isinstance(loaded, dict):
                existing = loaded
        except (OSError, yaml.YAMLError):
            existing = {}

    chosen_heavy = (model or preset["heavy_model"]).strip()
    chosen_medium = (model or preset["medium_model"]).strip()
    chosen_light = (light_model or model or preset["light_model"]).strip()

    if prov == "ollama":
        if not chosen_heavy.startswith("ollama/"):
            chosen_heavy = f"ollama/{chosen_heavy}"
        if not chosen_medium.startswith("ollama/"):
            chosen_medium = f"ollama/{chosen_medium}"
        if not chosen_light.startswith("ollama/"):
            chosen_light = f"ollama/{chosen_light}"

    base_url = (api_base or preset.get("default_api_base") or "").strip() or None
    ctx_win = int(preset["context_window"])

    def _tier_entry(model_name: str) -> dict[str, Any]:
        entry: dict[str, Any] = {
            "provider": prov,
            "model": model_name,
            "context_window": ctx_win,
        }
        if base_url:
            entry["api_base"] = base_url
        return entry

    existing["llm"] = {
        "heavy": _tier_entry(chosen_heavy),
        "medium": _tier_entry(chosen_medium),
        "light": _tier_entry(chosen_light),
    }
    existing.setdefault("data", {"default_dir": "~/aria-data"})
    existing.setdefault("memory", {"db_path": "~/.aria/memory.db"})

    header = (
        "# ARIA Configuration (managed by `aria init` / `aria web`)\n"
        "# Documentation: https://github.com/Olascoaga/aria-omics\n"
    )
    cfg_path.write_text(
        header + yaml.safe_dump(existing, sort_keys=False),
        encoding="utf-8",
    )

    saved_key = False
    clean_key = (api_key or "").strip()
    if clean_key and preset["env_vars"]:
        env_updates = {var: clean_key for var in preset["env_vars"]}
        _write_env_file(env_path, env_updates)
        for var, val in env_updates.items():
            os.environ[var] = val
        saved_key = True

    return {
        "provider": prov,
        "heavy_model": chosen_heavy,
        "light_model": chosen_light,
        "api_base": base_url,
        "config_path": str(cfg_path),
        "env_path": str(env_path),
        "saved_key": saved_key,
    }


def test_provider_connection(
    config_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Verify the configured LLM provider is reachable and responds cleanly."""
    status = get_provider_status(config_dir, probe_ollama=True)
    prov = status.get("configured_provider")
    if not prov or prov == "offline":
        return {
            "ok": True,
            "provider": "offline",
            "message": "Offline deterministic mode ready (no AI key required for `aria demo`).",
        }
    if prov == "ollama":
        ol = status["ollama"]
        if ol["reachable"]:
            return {
                "ok": True,
                "provider": "ollama",
                "message": (
                    f"Ollama reachable at {ol['api_base']} "
                    f"({len(ol['models'])} model(s) installed)."
                ),
            }
        return {
            "ok": False,
            "provider": "ollama",
            "message": (
                f"Ollama is not responding at {ol['api_base']}. "
                "Start it with `ollama serve` (or install from https://ollama.com)."
            ),
        }
    if air_gapped_enabled():
        return {
            "ok": False,
            "provider": prov,
            "message": "ARIA_AIR_GAPPED=1 blocks cloud API tests; switch to Ollama or unset ARIA_AIR_GAPPED.",
        }
    if not status["keys_present"].get(prov):
        return {
            "ok": False,
            "provider": prov,
            "message": f"No API key saved for '{prov}'. Run `aria init` to add one.",
        }
    try:
        from aria.llm.provider import LLMProvider, TaskTier

        cfg_path = resolve_config_dir(config_dir) / "config.yaml"
        llm = LLMProvider.from_config(str(cfg_path))
        reply = llm.complete(
            prompt="Reply with the single word OK.",
            system="Respond concisely.",
            tier=TaskTier.LIGHT,
            max_tokens=16,
        )
        return {
            "ok": True,
            "provider": prov,
            "message": f"Connected to {prov} ({status.get('configured_model')}); sample reply: {str(reply).strip()[:40]!r}.",
        }
    except Exception as exc:  # aria: allow-broad-except surface any provider SDK/network error cleanly to user
        return {
            "ok": False,
            "provider": prov,
            "message": f"Connection test failed for {prov}: {str(exc)[:220]}",
        }


def _run_interactive_wizard(
    *,
    config_dir: Path | None,
    run_test: bool,
) -> int:
    print("\n=== ARIA Friendly AI Setup (`aria init`) ===")
    print("Choose how ARIA should power biological framing and narrative summaries.")
    print("Note: All statistics (pyDESeq2, QC, ORA/GSEA, Claim Compiler) always run locally.\n")

    order = ["anthropic", "openai", "gemini", "ollama", "offline"]
    ollama_probe = detect_ollama_models()
    for idx, key in enumerate(order, start=1):
        preset = PROVIDER_PRESETS[key]
        extra = ""
        if key == "ollama" and ollama_probe["reachable"]:
            extra = f"  [DETECTED: {len(ollama_probe['models'])} local model(s)]"
        print(f"  [{idx}] {preset['label']}{extra}")
        print(f"      {preset['description']}")

    print("")
    try:
        raw_choice = input("Choose an option [1-5, default 5 = Try Offline Demo first]: ").strip()
    except EOFError:
        print("No interactive terminal detected; skipping interactive prompts.")
        return 0

    idx_map = {str(i): k for i, k in enumerate(order, start=1)}
    chosen = idx_map.get(raw_choice or "5")
    if chosen is None:
        if raw_choice.lower() in PROVIDER_PRESETS:
            chosen = raw_choice.lower()
        else:
            print(f"Unrecognized choice '{raw_choice}'. Exiting without changes.")
            return 2

    if chosen == "offline":
        write_provider_config("offline", config_dir=config_dir)
        print("\n[OK] Offline Demo Mode selected — no API key required.")
        print("Next step: run `aria demo` (60-second guided walkthrough) or `aria web` (browser UI).\n")
        return 0

    preset = PROVIDER_PRESETS[chosen]
    model: str | None = None
    api_key: str | None = None
    api_base: str | None = None

    if chosen == "ollama":
        base_in = input(f"Ollama URL [default {DEFAULT_OLLAMA_BASE}]: ").strip()
        api_base = base_in or DEFAULT_OLLAMA_BASE
        probe = detect_ollama_models(api_base)
        if probe["reachable"] and probe["models"]:
            print("\nDetected local Ollama models:")
            for i, m in enumerate(probe["models"][:12], start=1):
                print(f"  [{i}] {m}")
            pick = input("Pick a model number or type a model name [default 1]: ").strip()
            if not pick:
                model = probe["models"][0]
            elif pick.isdigit() and 1 <= int(pick) <= len(probe["models"][:12]):
                model = probe["models"][int(pick) - 1]
            else:
                model = pick
        else:
            print(f"\nCould not detect a running Ollama server at {api_base}.")
            print("Install Ollama from https://ollama.com and pull a model (e.g. `ollama pull llama3.1:8b`).")
            model = input(f"Model name to configure [default {preset['heavy_model']}]: ").strip() or preset["heavy_model"]
    else:
        print(f"\nHow to get your {preset['label']} API key:")
        print(f"  1. Open {preset['key_url']}")
        print(f"  2. Create a new key (format: {preset['key_prefix_hint']})")
        print("  3. Paste it below (input is hidden and stored only in ~/.aria/.env with chmod 600)\n")
        api_key = getpass.getpass(f"{preset['label']} API key (leave blank to keep existing): ").strip()
        model_in = input(f"Primary model [default {preset['heavy_model']}]: ").strip()
        if model_in:
            model = model_in

    saved = write_provider_config(
        chosen,
        model=model,
        api_key=api_key,
        api_base=api_base,
        config_dir=config_dir,
    )
    print(f"\n[OK] Saved configuration to {saved['config_path']}")
    if saved.get("saved_key"):
        print(f"[OK] Saved API key securely to {saved['env_path']} (chmod 600)")

    if run_test:
        print("Testing connection...")
        check = test_provider_connection(config_dir=config_dir)
        tag = "[OK]" if check["ok"] else "[WARN]"
        print(f"{tag} {check['message']}")

    print("\nNext steps:")
    print("  1. Run a 1-minute guided demo:   aria demo")
    print("  2. Open the friendly browser UI: aria web")
    print("  3. Or launch the terminal UI:    aria\n")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="aria init",
        description="Friendly setup wizard for ARIA AI providers (Claude, OpenAI, Gemini, local Ollama, or Offline Demo).",
    )
    ap.add_argument(
        "--provider",
        choices=list(PROVIDER_PRESETS),
        default=None,
        help="Configure non-interactively for this provider.",
    )
    ap.add_argument("--model", default=None, help="Override default model ID.")
    ap.add_argument("--api-base", default=None, help="Override local endpoint URL (e.g. http://localhost:11434).")
    ap.add_argument(
        "--api-key-env",
        default=None,
        help="Read the API key from this environment variable instead of prompting.",
    )
    ap.add_argument("--config-dir", type=Path, default=None, help="Override ~/.aria directory.")
    ap.add_argument("--no-test", action="store_true", help="Skip the live provider connection test.")
    ap.add_argument("--status", action="store_true", help="Print current provider status as JSON and exit.")
    args = ap.parse_args(argv)

    if args.status:
        print(json.dumps(get_provider_status(args.config_dir), indent=2))
        return 0

    if args.provider:
        api_key = os.environ.get(args.api_key_env, "") if args.api_key_env else None
        saved = write_provider_config(
            args.provider,
            model=args.model,
            api_key=api_key,
            api_base=args.api_base,
            config_dir=args.config_dir,
        )
        print(json.dumps(saved, indent=2))
        if not args.no_test:
            res = test_provider_connection(args.config_dir)
            print(res["message"])
            return 0 if res["ok"] else 1
        return 0

    return _run_interactive_wizard(config_dir=args.config_dir, run_test=not args.no_test)


if __name__ == "__main__":
    raise SystemExit(main())
