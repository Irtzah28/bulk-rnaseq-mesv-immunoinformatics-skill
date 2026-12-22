"""B-15: pinned requirements, honest setup_env, AlgPred2 stderr surfacing."""
import ast
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

from conftest import REPO, SCRIPTS, load_script

# import-module -> distribution name in requirements.txt
MODULE_TO_DIST = {
    "pandas": "pandas", "numpy": "numpy", "matplotlib": "matplotlib",
    "requests": "requests", "scipy": "scipy", "Bio": "biopython",
    "pydeseq2": "pydeseq2", "pymol": "pymol-open-source-whl",
    "pymupdf": "pymupdf", "fitz": "pymupdf", "PIL": "pillow",
    "sklearn": "scikit-learn", "anndata": "anndata",
}
# Optional Colab/OpenMM-only imports (16b generated notebook code), not core deps.
# pdfplumber: optional probe import in 19 (PyMuPDF is the required dep).
OPTIONAL_MODULES = {"condacolab", "google", "openmm", "pdbfixer", "mdtraj", "pdfplumber"}
LOCAL_MODULES = {p.stem for p in SCRIPTS.glob("*.py")}


def _requirements():
    pins, comments = {}, []
    for raw in (REPO / "requirements.txt").read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            comments.append(line)
            continue
        name = line.split("==")[0].split(">")[0].split("<")[0].split("[")[0].strip().lower()
        pins[name] = line
    return pins, "\n".join(comments)


def test_requirements_exactly_pinned_and_scipy_present():
    pins, header = _requirements()
    for name, line in pins.items():
        assert "==" in line, f"{name} not exactly pinned: {line}"
    assert "scipy" in pins, "scipy imported by Step 1.2/16b but absent from requirements"
    # AlgPred2 is optional/broken with pinned sklearn: must not be a core pin.
    assert "algpred2" not in pins
    assert "algpred2" in header.lower()
    # Honest Python-range claim: pins verified on 3.12 only.
    assert "3.12" in header and "not verified" in header.lower()


def test_all_direct_script_imports_covered_by_requirements():
    pins, _ = _requirements()
    imported = set()
    for path in SCRIPTS.glob("*.py"):
        tree = ast.parse(path.read_text())
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                imported.update(a.name.split(".")[0] for a in node.names)
            elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
                imported.add(node.module.split(".")[0])
    third_party = {
        m for m in imported
        if m not in sys.stdlib_module_names and m not in LOCAL_MODULES
        and m not in OPTIONAL_MODULES and m != "__future__"
    }
    uncovered = [m for m in sorted(third_party)
                 if MODULE_TO_DIST.get(m, m).lower() not in pins]
    assert not uncovered, f"direct imports missing from requirements.txt: {uncovered}"


def _setup():
    return load_script("setup_env.py")


def test_setup_verification_actually_imports_not_find_spec(tmp_path):
    setup = _setup()
    assert "scipy" in setup.REQUIRED_IMPORTS
    payload = {"ok": ["pandas"], "failed": {"scipy": "ImportError: boom"},
               "versions": {"pandas": "3.1.2"}}
    fake_py = tmp_path / "bin" / "python"
    fake_py.parent.mkdir()
    fake_py.touch()
    (fake_py.parent / "pymupdf").touch()  # CLI entry point present
    with mock.patch.object(setup, "run_cmd",
                           return_value=SimpleNamespace(returncode=0, stdout=json.dumps(payload), stderr="")) as rc:
        result = setup.verify_environment(fake_py)
    code = rc.call_args[0][0][-1]
    assert "import_module" in code and "find_spec" not in code
    assert result["failed"]["scipy"].startswith("ImportError")
    assert result["cli"]["pymupdf"] is True
    assert result["ready"] is False


def test_setup_never_rmtrees_venv_without_flag(tmp_path):
    setup = _setup()
    (tmp_path / ".venv" / "bin").mkdir(parents=True)
    (tmp_path / ".venv" / "bin" / "python").touch()
    with mock.patch.object(setup, "get_python_version", return_value=(3, 9)), \
         mock.patch.object(setup.shutil, "rmtree") as rmtree:
        rc = setup.main([], repo_root=tmp_path)
    assert rc != 0
    rmtree.assert_not_called()
    assert (tmp_path / ".venv").exists()


def test_setup_never_winget_installs_without_consent():
    setup = _setup()
    with mock.patch.object(setup.platform, "system", return_value="Windows"), \
         mock.patch.object(setup.shutil, "which", return_value="winget"), \
         mock.patch.object(setup, "run_cmd") as rc:
        assert setup.auto_install_python_312(consent=False) is None
        rc.assert_not_called()


def test_setup_system_python_ready_only_with_explicit_flag(tmp_path):
    setup = _setup()
    ok = {"ready": True, "ok": [], "failed": {}, "versions": {}, "cli": {}}
    # With flag: READY on system python, no venv creation attempted.
    with mock.patch.object(setup, "verify_environment", return_value=ok), \
         mock.patch.object(setup, "run_cmd") as rc:
        assert setup.main(["--allow-system-python"], repo_root=tmp_path) == 0
        rc.assert_not_called()
    # Without flag: must build/use .venv instead of declaring system READY.
    (tmp_path / "requirements.txt").write_text("pandas==3.1.2\n")
    def fake_run(cmd, capture=True):
        if "venv" in cmd:
            p = tmp_path / ".venv" / "bin" / "python"
            p.parent.mkdir(parents=True, exist_ok=True)
            p.touch()
        return SimpleNamespace(returncode=0, stdout="", stderr="")
    with mock.patch.object(setup, "verify_environment", return_value=ok), \
         mock.patch.object(setup, "find_compatible_python", return_value=[sys.executable]), \
         mock.patch.object(setup, "get_python_version", return_value=(3, 12)), \
         mock.patch.object(setup, "run_cmd", side_effect=fake_run) as rc:
        assert setup.main([], repo_root=tmp_path) == 0
        assert any("venv" in c[0][0] for c in rc.call_args_list)


def test_setup_verification_failure_exits_nonzero(tmp_path):
    setup = _setup()
    (tmp_path / ".venv" / "bin").mkdir(parents=True)
    (tmp_path / ".venv" / "bin" / "python").touch()
    (tmp_path / "requirements.txt").write_text("pandas==3.1.2\n")
    bad = {"ready": False, "ok": [], "failed": {"scipy": "ImportError: x"},
           "versions": {}, "cli": {}}
    with mock.patch.object(setup, "get_python_version", return_value=(3, 12)), \
         mock.patch.object(setup, "verify_environment", return_value=bad), \
         mock.patch.object(setup, "run_cmd",
                           return_value=SimpleNamespace(returncode=0, stdout="", stderr="")):
        assert setup.main([], repo_root=tmp_path) != 0


def test_algpred2_failure_surfaces_stderr_and_stamps_fallback(capsys):
    mod = load_script("08_antigen_screening.py")
    proc = subprocess.CompletedProcess(
        args=["algpred2"], returncode=1, stdout="",
        stderr="TypeError: Tree.__cinit__() takes exactly 4 positional arguments (3 given)")
    with mock.patch.object(mod, "find_algpred2_exe", return_value="/fake/algpred2"), \
         mock.patch.object(mod.subprocess, "run", return_value=proc):
        results, status = mod.run_algpred2_batch([("SEG1", "MKTAYIAKQRQISFVK")], 0.3)
    assert results is None
    assert status["attempted"] is True and status["ok"] is False
    assert status["returncode"] == 1
    assert "Tree.__cinit__" in status["stderr_tail"]
    assert "FAO/WHO" in status["fallback"]
    assert "Tree.__cinit__" in capsys.readouterr().out


def test_algpred2_absent_is_loud_optional_not_silent(capsys):
    mod = load_script("08_antigen_screening.py")
    with mock.patch.object(mod, "find_algpred2_exe", return_value=None):
        results, status = mod.run_algpred2_batch([("SEG1", "MKTAYIAKQRQISFVK")], 0.3)
    assert results is None
    assert status["attempted"] is False and status["ok"] is False
    assert "not installed" in status["error"]
    assert "not installed" in capsys.readouterr().out
