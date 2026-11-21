"""Inventory actual vendored binaries; technical audit is not legal clearance."""
import hashlib
import json
from pathlib import Path
import sys
import zipfile

FAMILIES = {
    "libgfortran": "GCC runtime; GPL with GCC exception, file-specific notices",
    "libgcc": "GCC runtime; GPL with GCC exception, file-specific notices",
    "libstdc++": "GCC runtime; GPL with GCC exception, file-specific notices",
    "libquadmath": "LGPL; verify exact file-specific terms and source",
    "libwinpthread": "MinGW-w64 winpthreads; review vendor copyright and license",
}
REQUIRED = ("GPL-3.0.txt","LGPL-2.1.txt","LGPL-3.0.txt","GCC-Runtime-Library-Exception-3.1.txt","NOTICE.txt","provenance.json")

def audit(directory):
    result={}
    for wheel in sorted(directory.glob("*.whl")):
        with zipfile.ZipFile(wheel) as z:
            prefix, = {n.rsplit("/",1)[0]+"/" for n in z.namelist() if n.endswith("/runtime/provenance.json")}
            meta, = [n for n in z.namelist() if n.endswith(".dist-info/METADATA")]
            assert "License-Expression: GPL-3.0-only" in z.read(meta).decode().splitlines()
            notices={n:hashlib.sha256(z.read(prefix+n)).hexdigest() for n in REQUIRED}
            prov=json.loads(z.read(prefix+"provenance.json"))
            binaries={}
            for name,expected in prov["bundled_libraries_sha256"].items():
                assert hashlib.sha256(z.read(name)).hexdigest()==expected
                family, = [k for k in FAMILIES if Path(name).name.lower().startswith(k)]
                if family=="libwinpthread":
                    assert any("winpthread" in n.lower() and "/runtime/" in n.lower() and "copying" in n.lower() for n in z.namelist())
                binaries[name]={"sha256":expected,"family":family,"license_review":FAMILIES[family],
                                "source_status":"PENDING", "origin_candidates":prov.get("runtime_origin_candidates",{}).get(name,[])}
            assert binaries and prov["runtime_packages"]
            result[wheel.name]={"wheel_sha256":hashlib.sha256(wheel.read_bytes()).hexdigest(),
                "system":prov["system"],"architecture":prov["architecture"],"compiler":prov["gcc_version"],
                "upstream_hint":prov["gcc_upstream_source"],"package_inventory":prov["runtime_packages"],
                "notices_sha256":notices,"binaries":binaries}
    assert len(result)==5
    return {"technical_inventory":"PASS","publication_authorized":False,"corresponding_source_review":"PENDING",
            "required_before_publication":["Identify exact originating package for each binary; verify source, patches and build scripts",
                 "Retain exact source and provide compliant access; review notices and LGPL obligations",
                 "Obtain explicit maintainer approval and configure protected Trusted Publishing"],"wheels":result}

if __name__=="__main__":
    directory,out=map(Path,sys.argv[1:])
    out.write_text(json.dumps(audit(directory),indent=2)+"\n")
