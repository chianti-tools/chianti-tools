#!/usr/bin/env python3
"""Check distribution archive boundaries and frozen baseline bytes."""
import hashlib
import json
from pathlib import Path, PurePosixPath
import sys
import tarfile
from email.parser import BytesParser

version=sys.argv[1]
source=Path(sys.argv[2])
assert source.name==f"chianti_tools-{version}.tar.gz",source
root=f"chianti_tools-{version}/"
with tarfile.open(source,"r:gz") as archive:
    files={}
    for m in archive:
        p=PurePosixPath(m.name)
        assert not p.is_absolute() and ".." not in p.parts
        assert m.isdir() or m.isfile(), m.name
        if m.isfile():
            assert m.name.startswith(root)
            name=m.name[len(root):]
            assert name not in files
            assert not name.endswith((".so",".dll",".dylib",".o",".mod",".pyc",".whl",".pyd")) and ".so." not in name
            assert name != "datapath" and "__pycache__" not in p.parts and not name.startswith(("chianti/","rc_data/","cloudy_data/",".cloudy_download_","build/","dist/","qualification/native/evidence/","qualification/m1/evidence/","qualification/m2/evidence/"))
            assert not name.startswith(("qualification/rt/", "frozen-references/", "qualification/private/", "qualification/synth/evidence/", "qualification/synth/evidence_", "qualification/synth/local_", "qualification/real_data/evidence/", "qualification/real_data/results/")), name
            assert not (name.startswith("qualification/") and name.endswith((".tar.gz", ".zip", ".fits", ".fits.gz", ".npz", ".npy", ".h5", ".hdf5", ".rhdf", ".phdf", ".athdf"))), name
            files[name]=m
    for name in ("pyproject.toml","setup.py","build_support.py","LICENSE","README.md","PKG-INFO",
                 "src/chianti_tools/cpp/Makefile","src/chianti_tools/f90/Makefile","atomic/README.md",
                 "qualification/baseline/scientific-baseline-full.json"):
        assert name in files,name
    # Historical inventory is preserved without redistributing its payload.
    path = "atomic/RESTORED-DATA-SHA256.json"
    assert path in files
    inventory_bytes = archive.extractfile(files[path]).read()
    assert hashlib.sha256(inventory_bytes).hexdigest() == "6cdcaf762477b8ef707e82d004d4223e7ac991be12643c1d120f77ffa575dd0c"
    inventory = json.loads(inventory_bytes)
    assert inventory["restored_count"] == len(inventory["files"]) == 56
    external_bytes = archive.extractfile(files["atomic/EXTERNAL-DATA-SHA256.json"]).read()
    assert hashlib.sha256(external_bytes).hexdigest() == "da59d4439a7742eb8b6c5a17d51cfeb7bd0139fb9affbc18668d006852272c44"
    external = json.loads(external_bytes)
    assert external["withheld_count"] == len(external["files"]) == 70
    assert all(name not in files for name in external["files"]), "External payload leaked"
    assert all("atomic/"+rel in external["files"] or rel=="manifests/high_temperature_v1.json" for rel in inventory["files"])
    permitted = {'atomic/RESTORED-DATA-SHA256.json', 'atomic/col/README.md', 'atomic/sec/README.md', 'atomic/compton/README.md', 'atomic/die/README.md', 'atomic/auger/README.md', 'atomic/cooling/README.md', 'atomic/EXTERNAL-DATA-SHA256.json', 'atomic/sec/x_int_tables/README.md', 'atomic/cx/README.md', 'atomic/manifests/README.md', 'atomic/README.md', 'atomic/manifests/high_temperature_v1.json', 'atomic/photo/README.md', 'atomic/rec/README.md', 'atomic/photo/verner96/README.md', 'atomic/photo/verner95/README.md'}
    assert {name for name in files if name.startswith("atomic/")} == permitted
    assert "examples/sed/pg1211_spectrum.dat" not in files
    # M12.1 source/ABI is opt-in, but header and implementation must ship.
    if tuple(int(x) for x in version.split('.')[:2]) >= (0,6):
        for name in ("src/chianti_tools/cpp/ct_rt_backend.hpp", "src/chianti_tools/cpp/ct_rt_backend.cpp",
                     "src/chianti_tools/rt/__init__.py", "src/chianti_tools/rt/state.py",
                     "src/chianti_tools/rt/atomic.py", "src/chianti_tools/rt/native.py",
                     "examples/rt_native_example.cpp"):
            assert name in files,name
    if tuple(int(x) for x in version.split('.')[:3]) >= (0,6,2):
        for name in ("src/chianti_tools/cpp/ct_rt_spectral.cpp", "src/chianti_tools/rt/spectral.py",
                     "src/chianti_tools/rt/chianti_rates.py",
                     "examples/rt_spectral_native_example.cpp"):
            assert name in files,name
    metadata=BytesParser().parsebytes(archive.extractfile(files["PKG-INFO"]).read())
    assert metadata["Version"]==version and metadata["License-Expression"]=="GPL-3.0-only"
    # Core RT imports SciPy unconditionally; an extra-only dependency is insufficient.
    assert "scipy>=1.14.1" in metadata.get_all("Requires-Dist", []), "SciPy must be a core runtime dependency"
    assert hashlib.sha256(archive.extractfile(files["qualification/baseline/scientific-baseline-full.json"]).read()).hexdigest()=="e38887f9b0e0247d4e3621b7f4118d2caac69d9f3a8d878b2770e8d0a59394d2"
print("PASS source distribution",source.name,len(files),"files")
