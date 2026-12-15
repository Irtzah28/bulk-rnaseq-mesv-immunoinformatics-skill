#!/usr/bin/env python3
"""
Automated Environment & Dependency Bootstrapper for mesv-bio-skill.
Uses ONLY Python standard library so it runs on ANY Python version (including 3.13-3.15).
Detects or installs a wheel-compatible Python (3.12 / 3.11 / 3.10), creates .venv,
installs requirements.txt without needing C/C++ compilers, and verifies imports.
"""

import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path

SUPPORTED_MINORS = (12, 11, 10)  # Preferred order for prebuilt bioinformatics wheels
REQUIRED_IMPORTS = ["pandas", "numpy", "matplotlib", "requests", "pydeseq2", "Bio"]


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


def check_imports(python_exe: Path | str) -> list[str]:
    """Return list of missing required packages for the given Python executable."""
    code = (
        "import importlib.util, json; "
        f"pkgs = {REQUIRED_IMPORTS!r}; "
        "missing = [p for p in pkgs if importlib.util.find_spec(p) is None]; "
        "print(json.dumps(missing))"
    )
    res = run_cmd([str(python_exe), "-c", code])
    if res.returncode != 0:
        return REQUIRED_IMPORTS
    import json
    try:
        return json.loads(res.stdout.strip())
    except Exception:
        return REQUIRED_IMPORTS


def find_compatible_python() -> list[str] | None:
    """Locate an installed Python 3.12, 3.11, or 3.10 interpreter."""
    # 1. Check current interpreter first
    if sys.version_info.major == 3 and sys.version_info.minor in SUPPORTED_MINORS:
        return [sys.executable]

    is_win = platform.system() == "Windows"

    # 2. Windows py launcher (py -3.12, py -3.11, py -3.10)
    if is_win and shutil.which("py"):
        for minor in SUPPORTED_MINORS:
            cmd = ["py", f"-3.{minor}"]
            ver = get_python_version(cmd)
            if ver == (3, minor):
                return cmd

    # 3. Direct executables on PATH (Linux/macOS/Windows)
    for minor in SUPPORTED_MINORS:
        for name in (f"python3.{minor}", f"python3{minor}"):
            exe = shutil.which(name)
            if exe:
                ver = get_python_version([exe])
                if ver == (3, minor):
                    return [exe]

    return None


def auto_install_python_312() -> list[str] | None:
    """Attempt zero-friction installation of Python 3.12 if no compatible Python exists."""
    is_win = platform.system() == "Windows"
    if is_win and shutil.which("winget"):
        print("[Setup] No Python 3.10-3.12 found. Auto-installing Python 3.12 via winget...")
        res = run_cmd(
            [
                "winget", "install", "-e", "--id", "Python.Python.3.12",
                "--accept-package-agreements", "--accept-source-agreements",
            ],
            capture=False,
        )
        if res.returncode == 0:
            return find_compatible_python()
    return None


def main():
    repo_root = Path(__file__).resolve().parent.parent
    venv_dir = repo_root / ".venv"
    req_file = repo_root / "requirements.txt"
    is_win = platform.system() == "Windows"
    venv_python = venv_dir / ("Scripts/python.exe" if is_win else "bin/python")

    # 1. Fast path: .venv already exists, is compatible, and has all packages
    if venv_python.exists():
        ver = get_python_version([str(venv_python)])
        if ver and ver[0] == 3 and ver[1] in SUPPORTED_MINORS:
            missing = check_imports(venv_python)
            if not missing:
                print(f"[Setup] READY: Existing .venv (Python {ver[0]}.{ver[1]}) has all packages.")
                print(f"[Setup] PYTHON_EXE={venv_python}")
                return
            print(f"[Setup] Existing .venv missing packages: {missing}. Installing...")
        else:
            print(f"[Setup] Existing .venv uses unsupported Python {ver}. Rebuilding with Python 3.10-3.12...")
            shutil.rmtree(venv_dir, ignore_errors=True)

    # 2. Fast path: Current active Python is compatible and already has all packages
    if not venv_python.exists():
        if sys.version_info.major == 3 and sys.version_info.minor in SUPPORTED_MINORS:
            missing = check_imports(sys.executable)
            if not missing:
                print(f"[Setup] READY: Current Python {sys.version_info.major}.{sys.version_info.minor} has all packages.")
                print(f"[Setup] PYTHON_EXE={sys.executable}")
                return

    # 3. Locate or auto-install a compatible Python (3.12 / 3.11 / 3.10)
    compat_cmd = find_compatible_python()
    if not compat_cmd:
        compat_cmd = auto_install_python_312()
    if not compat_cmd:
        sys.exit(
            "ERROR: Could not find or auto-install Python 3.10-3.12.\n"
            "Please install Python 3.12 (https://www.python.org/downloads/release/python-3120/)\n"
            "and re-run: python scripts/setup_env.py"
        )

    ver = get_python_version(compat_cmd)
    print(f"[Setup] Using compatible Python {ver[0]}.{ver[1]} ({' '.join(compat_cmd)})")

    # 4. Create .venv if needed
    if not venv_python.exists():
        print(f"[Setup] Creating virtual environment -> {venv_dir}")
        res = run_cmd(compat_cmd + ["-m", "venv", str(venv_dir)], capture=False)
        if res.returncode != 0 or not venv_python.exists():
            sys.exit("ERROR: Failed to create .venv virtual environment.")

    # 5. Install dependencies using prebuilt wheels
    print("[Setup] Upgrading pip and installing requirements.txt...")
    run_cmd([str(venv_python), "-m", "pip", "install", "--upgrade", "pip"], capture=False)
    if req_file.exists():
        res = run_cmd([str(venv_python), "-m", "pip", "install", "-r", str(req_file)], capture=False)
    else:
        res = run_cmd([str(venv_python), "-m", "pip", "install"] + REQUIRED_IMPORTS, capture=False)

    if res.returncode != 0:
        sys.exit("ERROR: Package installation failed inside .venv.")

    # 6. Final verification
    missing_after = check_imports(venv_python)
    if missing_after:
        sys.exit(f"ERROR: Verification failed; still missing: {missing_after}")

    print(f"[Setup] SUCCESS! Environment ready.")
    print(f"[Setup] PYTHON_EXE={venv_python}")


if __name__ == "__main__":
    main()