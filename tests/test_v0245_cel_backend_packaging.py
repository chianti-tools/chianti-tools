from pathlib import Path


def test_cel_backend_files_and_build_hook_are_present():
    root = Path(__file__).resolve().parents[1]
    assert (root / "setup.py").exists()
    assert (root / "src" / "chianti_tools" / "cpp" / "ct_cel_backend.cpp").exists()
    assert (root / "src" / "chianti_tools" / "f90" / "ct_cel_backend.f90").exists()
    assert (root / "src" / "chianti_tools" / "cpp" / "Makefile").read_text().find("libctcel.so") >= 0
    assert (root / "src" / "chianti_tools" / "f90" / "Makefile").read_text().find("libctcel_f90.so") >= 0


def test_backend_wrappers_prefer_new_library_names():
    from chianti_tools import cpp_backend, f90_backend

    cpp_names = [p.name for p in cpp_backend.candidate_library_paths()]
    f90_names = [p.name for p in f90_backend.candidate_library_paths()]
    from chianti_tools.native_runtime import library_names
    for names, modern, legacy in [(cpp_names, "ctcel", "ctpop"), (f90_names, "ctcel_f90", "ctpop_f90")]:
        assert names.index(library_names(modern)[0]) < names.index(library_names(legacy)[0])
