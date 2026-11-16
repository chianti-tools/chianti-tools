import json
import os
from pathlib import Path
from types import SimpleNamespace

import pytest

from chianti_tools import native_runtime as rt
from chianti_tools import cli, pie


@pytest.fixture
def tree(tmp_path, monkeypatch):
    root = tmp_path / "chianti_tools"
    for d in (root, root / "cpp", root / "f90"):
        d.mkdir(exist_ok=True)
    cwd = tmp_path / "work"
    cwd.mkdir()
    monkeypatch.chdir(cwd)
    monkeypatch.setattr(rt, "PACKAGE_ROOT", root)
    for keys in rt._ENV.values():
        for key in keys:
            monkeypatch.delenv(key, raising=False)
    return root


@pytest.mark.parametrize("system,names", [
    ("Linux", ("libctcel.so", "libctcel_f90.so", "libctpie.so")),
    ("Darwin", ("libctcel.dylib", "libctcel_f90.dylib", "libctpie.dylib")),
    ("Windows", ("ctcel.dll", "ctcel_f90.dll", "ctpie.dll")),
])
def test_platform_discovery(tree, monkeypatch, system, names):
    monkeypatch.setattr(rt.platform, "system", lambda: system)
    for key, name, folder in zip(("cpp", "f90", "pie"), names, ("cpp", "f90", "cpp")):
        path = tree / folder / name
        foreign = tree / ("ctcel.dll" if system == "Linux" else "libctcel.so")
        foreign.touch()
        assert rt.find_library_path(key) is None
        path.touch()
        assert rt.find_library_path(key) == path
        assert name in [p.name for p in rt.candidate_library_paths(key)]


@pytest.mark.parametrize("key,legacy", [("cpp", "ctpop"), ("f90", "ctpop_f90"), ("pie", "pieicf_hheo_v1_41")])
def test_overrides_legacy(tree, tmp_path, monkeypatch, key, legacy):
    monkeypatch.setattr(rt.platform, "system", lambda: "Linux")
    path = tree / ("f90" if key == "f90" else "cpp") / f"lib{legacy}.so"
    path.touch()
    assert rt.find_library_path(key) == path
    alias = tmp_path / "alias.so"
    alias.touch()
    primary, secondary = rt._ENV[key]
    monkeypatch.setenv(secondary, str(alias))
    assert rt.find_library_path(key) == alias
    override = tmp_path / "override.so"
    override.touch()
    monkeypatch.setenv(primary, str(override))
    assert rt.find_library_path(key) == override
    override.unlink()
    assert rt.find_library_path(key) == path


def test_pie_explicit_and_cwd(tree, monkeypatch):
    monkeypatch.setattr(rt.platform, "system", lambda: "Linux")
    cwd = Path.cwd() / "libpieicf_hheo.so"
    cwd.touch()
    assert pie.find_ctpie_library() == cwd
    assert pie.find_ctpie_library("missing.so") == Path("missing.so")
    assert pie.find_ctpie_library("auto") == cwd


def test_status_distinguishes_abi_and_load_failure(tree, monkeypatch):
    monkeypatch.setattr(rt.platform, "system", lambda: "Linux")
    path = tree / "libctcel.so"
    assert not rt.backend_status("cpp", "C++", ("a", "b"))["file_found"]
    path.touch()
    monkeypatch.setattr(rt.ctypes, "CDLL", lambda p: SimpleNamespace(a=object()))
    status = rt.backend_status("cpp", "C++", ("a", "b"))
    assert status["loadable"] and not status["usable"]
    assert status["missing_symbols"] == ["b"]
    with pytest.raises(RuntimeError, match="missing required symbols: b"):
        rt.load_library(path, ("a", "b"))
    # Legacy PIE can use a feature-specific subset of exports.
    assert rt.load_library(path, ("a",)).a is not None
    def fail(p):
        raise OSError("missing dependency")
    monkeypatch.setattr(rt.ctypes, "CDLL", fail)
    status = rt.backend_status("cpp", "C++", ("a",))
    assert status["file_found"] and not status["loadable"]
    assert "missing dependency" in status["error"]


def test_windows_dependency_handles(tree, tmp_path, monkeypatch):
    monkeypatch.setattr(rt.platform, "system", lambda: "Windows")
    monkeypatch.setattr(rt, "_DLL_HANDLES", {})
    prefix = tmp_path / "prefix"
    conda = prefix / "Library" / "bin"
    conda.mkdir(parents=True)
    monkeypatch.setattr(rt.sys, "prefix", str(prefix))
    extra = tmp_path / "extra"
    extra.mkdir()
    monkeypatch.setenv("CHIANTI_TOOLS_DLL_DIRS", str(extra))
    added = []
    def add(p):
        added.append(p)
        return object()
    monkeypatch.setattr(rt.os, "add_dll_directory", add, raising=False)
    monkeypatch.setattr(rt.ctypes, "CDLL", lambda p: p)
    original_path = os.environ.get("PATH")
    path = tree / "cpp" / "ctpie.dll"
    assert rt.open_library(path) == str(path)
    rt.open_library(path)
    assert str(conda) in added and str(extra) in added and str(path.parent) in added
    assert len(added) == len(set(added)) == len(rt._DLL_HANDLES)
    assert os.environ.get("PATH") == original_path


def test_doctor_json_failure_and_success(monkeypatch, capsys):
    import chianti_tools
    for usable in (False, True):
        monkeypatch.setattr(chianti_tools, "compiled_backend_status",
                            lambda: {key: {"usable": usable} for key in ("cpp", "f90", "pie")})
        assert cli.main(["doctor", "--json"]) == (0 if usable else 1)
        result = json.loads(capsys.readouterr().out)
        assert result["usable"] is usable
        assert set(result["backends"]) == {"cpp", "pie", "f90"}
