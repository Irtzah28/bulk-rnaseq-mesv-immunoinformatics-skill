#!/usr/bin/env python3
"""
Environment bootstrapper for mesv-bio-skill (B-15 hardened).

Uses ONLY the Python standard library. Creates .venv from a Python 3.12
interpreter, installs the exact-pinned requirements.txt, and verifies by
actually IMPORTING every required module (not find_spec presence) plus
checking CLI entry points.

Safety rules (never do these silently / unconsented):
  - Never declare the system Python READY without a venv, unless the user
    passes --allow-system-python explicitly.
  - Never delete an existing .venv unless --force-rebuild-venv is passed.
  - Never install Python (winget) unless --install-python is passed;
    otherwise print manual install instructions and exit non-zero.
  - Exit non-zero with a clear message if verification fails.

Python version: requirements.txt pins are verified on Python 3.12 only
(several pins declare Requires-Python >=3.12); 3.10/3.11 are NOT
supported by the pinned set.
"""

import argparse
import json
import platform
import shutil
import subprocess
import sys
from exit_codes import EXIT_CODE_EPILOG
from pathlib import Path

SUPPORTED_MINORS = (12,)  # pinned requirements verified on 3.12 only (B-15)
# Every module imported directly by scripts/, plus result-affecting
# transitive deps. Keep in sync with requirements.txt.
REQUIRED_IMPORTS = [
    "pandas", "numpy", "scipy", "sklearn", "anndata", "matplotlib",
    "requests", "pydeseq2", "Bio", "PIL", "pymupdf", "pymol",
]
IMPORT_TO_DIST = {
    "sklearn": "scikit-learn", "Bio": "biopython", "PIL": "pillow",
    "pymol": "pymol-open-source-whl",
}
REQUIRED_CLI = ["pymupdf"]          # entry points that must exist in the venv
OPTIONAL_CLI = ["algpred2"]         # reported only; broken/absent is not fatal


def run_cmd(cmd: list[str], capture: bool = True) -> subprocess.CompletedProcess:
    return subprocess.run(
        cmd,
        stdout=subprocess.PIPE if capture else None,
        stderr=subprocess.PIPE if capture else None,
        text=True,
    )


def get_python_version(python_cmd: list[str]) -> tuple[int, int] | None:
    res = run_cmd(python_cmd + ["-c", "import sys; print(f'{sys.version_info.major}.{sys.version_info.minor}')"])
    if res.returncode != 0:
        return None
    try:
        major, minor = res.stdout.strip().split(".")
        return int(major), int(minor)
    except Exception:
        return None


def verify_environment(python_exe: Path | str) -> dict:
    """Verify by importing each required module in the target interpreter.

    Returns {ready, ok, failed{module: error}, versions, cli{name: bool},
    optional_cli{name: bool}}. A module that is present but raises on
    import (broken binary wheel, version clash) counts as FAILED -- the
    old find_spec presence check declared such environments READY.
    """
    code = (
        "import importlib, importlib.metadata, json\n"
        f"pkgs = {REQUIRED_IMPORTS!r}\n"
        f"dists = {IMPORT_TO_DIST!r}\n"
        "ok, failed, versions = [], {}, {}\n"
        "for p in pkgs:\n"
        "    try:\n"
        "        importlib.import_module(p)\n"
        "        ok.append(p)\n"
        "        try:\n"
        "            versions[p] = importlib.metadata.version(dists.get(p, p))\n"
        "        except Exception:\n"
        "            versions[p] = 'unknown'\n"
        "    except Exception as exc:\n"
        "        failed[p] = f'{type(exc).__name__}: {exc}'\n"
        "print(json.dumps({'ok': ok, 'failed': failed, 'versions': versions}))\n"
    )
    res = run_cmd([str(python_exe), "-c", code])
    result: dict = {"ok": [], "failed": {}, "versions": {}, "cli": {}, "optional_cli": {}}
    if res.returncode != 0:
        result["failed"] = {p: f"verification subprocess failed rc={res.returncode}: "
                                f"{(res.stderr or '').strip()[-500:]}"
                            for p in REQUIRED_IMPORTS}
    else:
        try:
            parsed = json.loads(res.stdout.strip().splitlines()[-1])
            result.update({k: parsed.get(k, result[k]) for k in ("ok", "failed", "versions")})
        except Exception as exc:
            result["failed"] = {p: f"unparseable verification output: {exc}"
                                for p in REQUIRED_IMPORTS}
    bin_dir = Path(str(python_exe)).parent
    for name in REQUIRED_CLI:
        result["cli"][name] = any((bin_dir / f"{name}{suffix}").exists()
                                  for suffix in ("", ".exe")) or shutil.which(name) is not None
    for name in OPTIONAL_CLI:
        result["optional_cli"][name] = any((bin_dir / f"{name}{suffix}").exists()
                                           for suffix in ("", ".exe"))
    result["ready"] = not result["failed"] and all(result["cli"].values())
    return result


def check_imports(python_exe: Path | str) -> list[str]:
    """Back-compat helper: modules that fail to import (real import check)."""
    return sorted(verify_environment(python_exe)["failed"])


def _report_verification(result: dict) -> None:
    for mod, err in sorted(result["failed"].items()):
        print(f"[Setup] IMPORT FAILED: {mod}: {err}")
    for name, present in result["cli"].items():
        if not present:
            print(f"[Setup] CLI ENTRY POINT MISSING: {name}")
    for name, present in result.get("optional_cli", {}).items():
        print(f"[Setup] Optional CLI {name}: {'present' if present else 'absent (optional)'}")
    if result["versions"]:
        print("[Setup] Verified versions: " + ", ".join(
            f"{k}={v}" for k, v in sorted(result["versions"].items())))


def find_compatible_python() -> list[str] | None:
    """Locate an installed Python 3.12 interpreter (pinned set requires it)."""
    if sys.version_info.major == 3 and sys.version_info.minor in SUPPORTED_MINORS:
        return [sys.executable]
    is_win = platform.system() == "Windows"
    if is_win and shutil.which("py"):
        for minor in SUPPORTED_MINORS:
            cmd = ["py", f"-3.{minor}"]
            if get_python_version(cmd) == (3, minor):
                return cmd
    for minor in SUPPORTED_MINORS:
        for name in (f"python3.{minor}", f"python3{minor}"):
            exe = shutil.which(name)
            if exe and get_python_version([exe]) == (3, minor):
                return [exe]
    return None


def auto_install_python_312(consent: bool = False) -> list[str] | None:
    """Install Python 3.12 via winget ONLY with explicit user consent."""
    if not consent:
        print("[Setup] Not installing Python automatically (no --install-python flag).")
        return None
    is_win = platform.system() == "Windows"
    if is_win and shutil.which("winget"):
        print("[Setup] Installing Python 3.12 via winget (explicitly requested)...")
        res = run_cmd(
            ["winget", "install", "-e", "--id", "Python.Python.3.12",
             "--accept-package-agreements", "--accept-source-agreements"],
            capture=False,
        )
        if res.returncode == 0:
            return find_compatible_python()
    return None


def _install_and_verify(venv_python: Path, req_file: Path) -> int:
    if not req_file.exists():
        print(f"ERROR: requirements file not found: {req_file}")
        return 2
    print("[Setup] Upgrading pip and installing pinned requirements.txt...")
    run_cmd([str(venv_python), "-m", "pip", "install", "--upgrade", "pip"], capture=False)
    res = run_cmd([str(venv_python), "-m", "pip", "install", "-r", str(req_file)], capture=False)
    if res.returncode != 0:
        print("ERROR: Package installation failed inside .venv (see pip output above).")
        return 2
    result = verify_environment(venv_python)
    _report_verification(result)
    if not result["ready"]:
        print("ERROR: Verification failed after install; environment is NOT ready. "
              "See IMPORT FAILED / CLI lines above.")
        return 2
    print("[Setup] SUCCESS! Environment ready (imports + CLI entry points verified).")
    print(f"[Setup] PYTHON_EXE={venv_python}")
    return 0


def main(argv: list[str] | None = None, repo_root: Path | None = None) -> int:
    parser = argparse.ArgumentParser(description="Set up the mesv-bio-skill .venv (Python 3.12, pinned deps).", epilog=EXIT_CODE_EPILOG)
    parser.add_argument("--allow-system-python", action="store_true",
                        help="declare the current system Python READY without a venv (explicit opt-in)")
    parser.add_argument("--force-rebuild-venv", action="store_true",
                        help="delete and rebuild an existing incompatible .venv")
    parser.add_argument("--install-python", action="store_true",
                        help="consent to installing Python 3.12 via winget if none is found (Windows)")
    args = parser.parse_args(argv)

    repo_root = repo_root or Path(__file__).resolve().parent.parent
    venv_dir = repo_root / ".venv"
    req_file = repo_root / "requirements.txt"
    is_win = platform.system() == "Windows"
    venv_python = venv_dir / ("Scripts/python.exe" if is_win else "bin/python")

    if venv_python.exists():
        ver = get_python_version([str(venv_python)])
        if ver and ver[0] == 3 and ver[1] in SUPPORTED_MINORS:
            result = verify_environment(venv_python)
            _report_verification(result)
            if result["ready"]:
                print(f"[Setup] READY: Existing .venv (Python {ver[0]}.{ver[1]}) verified by import.")
                print(f"[Setup] PYTHON_EXE={venv_python}")
                return 0
            print("[Setup] Existing .venv failed verification; reinstalling pinned requirements...")
            return _install_and_verify(venv_python, req_file)
        if not args.force_rebuild_venv:
            print(f"ERROR: Existing .venv uses unsupported Python {ver} (pinned deps need 3.12). "
                  f"Refusing to delete it without --force-rebuild-venv.")
            return 2
        print(f"[Setup] Deleting incompatible .venv ({ver}) as requested by --force-rebuild-venv...")
        shutil.rmtree(venv_dir)

    if args.allow_system_python:
        if sys.version_info.major == 3 and sys.version_info.minor in SUPPORTED_MINORS:
            result = verify_environment(sys.executable)
            _report_verification(result)
            if result["ready"]:
                print(f"[Setup] READY: System Python {sys.version_info.major}.{sys.version_info.minor} "
                      f"(--allow-system-python) verified by import.")
                print(f"[Setup] PYTHON_EXE={sys.executable}")
                return 0
            print("ERROR: System Python failed verification; not declaring it READY.")
            return 2
        print(f"ERROR: --allow-system-python but current Python is "
              f"{sys.version_info.major}.{sys.version_info.minor}; pinned deps need 3.12.")
        return 2

    compat_cmd = find_compatible_python()
    if not compat_cmd:
        compat_cmd = auto_install_python_312(consent=args.install_python)
    if not compat_cmd:
        print("ERROR: No Python 3.12 interpreter found (pinned requirements need 3.12; "
              "3.10/3.11 cannot resolve them).\n"
              "Install Python 3.12 manually (https://www.python.org/downloads/release/python-3120/),\n"
              "or on Windows re-run with --install-python to consent to a winget install,\n"
              "then re-run: python scripts/setup_env.py")
        return 2

    ver = get_python_version(compat_cmd)
    print(f"[Setup] Using Python {ver[0]}.{ver[1]} ({' '.join(compat_cmd)})")
    print(f"[Setup] Creating virtual environment -> {venv_dir}")
    res = run_cmd(compat_cmd + ["-m", "venv", str(venv_dir)], capture=False)
    if res.returncode != 0 or not venv_python.exists():
        print("ERROR: Failed to create .venv virtual environment.")
        return 2
    return _install_and_verify(venv_python, req_file)


if __name__ == "__main__":
    sys.exit(main())
