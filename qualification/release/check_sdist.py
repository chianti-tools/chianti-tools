#!/usr/bin/env python3
"""Check distribution archive boundaries and frozen baseline bytes."""
import hashlib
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
            assert "__pycache__" not in p.parts and not name.startswith(("chianti/","rc_data/","build/","dist/","qualification/native/evidence/","qualification/m1/evidence/","qualification/m2/evidence/"))
            assert not name.startswith(("qualification/private/", "qualification/synth/evidence/", "qualification/synth/evidence_", "qualification/synth/local_", "qualification/real_data/evidence/", "qualification/real_data/results/")), name
            assert not (name.startswith("qualification/") and name.endswith((".tar.gz", ".zip", ".fits", ".fits.gz", ".npz", ".npy", ".h5", ".hdf5", ".rhdf", ".phdf", ".athdf"))), name
            files[name]=m
    for name in ("pyproject.toml","setup.py","build_support.py","LICENSE","README.md","PKG-INFO",
                 "src/chianti_tools/cpp/Makefile","src/chianti_tools/f90/Makefile","atomic/auger/table2",
                 "qualification/baseline/scientific-baseline-full.json"):
        assert name in files,name
    metadata=BytesParser().parsebytes(archive.extractfile(files["PKG-INFO"]).read())
    assert metadata["Version"]==version and metadata["License-Expression"]=="GPL-3.0-only"
    assert hashlib.sha256(archive.extractfile(files["qualification/baseline/scientific-baseline-full.json"]).read()).hexdigest()=="e38887f9b0e0247d4e3621b7f4118d2caac69d9f3a8d878b2770e8d0a59394d2"
print("PASS source distribution",source.name,len(files),"files")
