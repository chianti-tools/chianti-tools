#!/usr/bin/env python3
"""Public tracked-tree audit. Run before building in a clean release checkout."""
import ast
import hashlib
import json
from pathlib import Path

root=Path(__file__).resolve().parents[2]
inventory=root/"atomic/EXTERNAL-DATA-SHA256.json"
assert hashlib.sha256(inventory.read_bytes()).hexdigest()=="da59d4439a7742eb8b6c5a17d51cfeb7bd0139fb9affbc18668d006852272c44"
external=json.loads(inventory.read_text())
assert external["withheld_count"]==len(external["files"])==70
tree=ast.parse((root/"build_support.py").read_text())
metadata=next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign)
              and any(isinstance(t,ast.Name) and t.id=="ATOMIC_FILES" for t in n.targets))
assert {p.relative_to(root/"atomic").as_posix() for p in (root/"atomic").rglob("*") if p.is_file()}==set(metadata)
assert not any((root/x).exists() for x in external["files"])
paths=[]
for p in root.rglob("*"):
    rel=p.relative_to(root)
    if ".git" in rel.parts: continue
    assert not p.is_symlink(),rel
    if not p.is_file(): continue
    name=rel.as_posix()
    assert not any(x in rel.parts for x in ("__pycache__","frozen-references","build","dist","cloudy_data","rc_data","hydrogenic_data","heliumlike_data","chianti")),name
    assert not any(part.endswith(".egg-info") for part in rel.parts),name
    assert not name.endswith((".tar.gz",".zip",".npz",".npy",".h5",".hdf5",".rhdf",".athdf",".phdf",".whl",".so",".dll",".dylib",".pyd",".o",".mod",".pyc",".exe")) and ".so." not in name,name
    assert not (name.startswith("qualification/") and ("evidence/" in name.lower() or name.endswith(".log"))),name
    assert not (len(rel.parts)==1 and name.startswith(("M12.","RELEASE-M12"))),name
    paths.append(name)
print("PASS public source tree",len(paths),"files; 70 external payload identities excluded")
