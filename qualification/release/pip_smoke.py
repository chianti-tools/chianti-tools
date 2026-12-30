#!/usr/bin/env python3
"""Installed package smoke only; full frozen regression stays in M5 on 3.12."""
import argparse
from contextlib import contextmanager
import importlib.metadata
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import sysconfig
import tempfile


@contextmanager
def isolated_working_directory():
    """Leave the temporary directory before Windows tries to delete it."""
    previous = Path.cwd()
    with tempfile.TemporaryDirectory(prefix="ct-pip-smoke-") as tmp:
        try:
            os.chdir(tmp)
            yield Path(tmp)
        finally:
            os.chdir(previous)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("version")
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("wheel","source","off"), default="wheel")
    parser.add_argument("--distribution", type=Path, required=True)
    a = parser.parse_args()
    artifact=a.distribution.resolve()
    artifact_hash=hashlib.sha256(artifact.read_bytes()).hexdigest()
    a.output=a.output.resolve()
    # Never permit checkout imports, overrides or an inherited database path.
    for key in list(os.environ):
        if key.startswith(("CHIANTI_TOOLS_","DYLD_","LD_")) or key in ("PYTHONPATH","PYTHONHOME","CONDA_PREFIX","MINGW_PREFIX","MSYSTEM","XUVTOP"):
            os.environ.pop(key,None)
    os.environ.update(CHIANTI_TOOLS_NO_PROMPT="1", OPENBLAS_NUM_THREADS="1")
    with isolated_working_directory():
        import numpy as np
        import scipy
        import chianti_tools as ct
        from chianti_tools import cie, pie, cpp_backend, f90_backend
        from chianti_tools.solver import _solve_populations_numpy_from_rates
        dist=importlib.metadata.distribution("chianti-tools")
        assert dist.version==ct.__version__==a.version
        assert dist.metadata["License-Expression"]=="GPL-3.0-only"
        assert "scipy>=1.14.1" in (dist.requires or []), "SciPy must be a core runtime dependency"
        p=Path(ct.__file__).resolve().parent
        assert p.is_relative_to(Path(sysconfig.get_path("purelib")).resolve()) or p.is_relative_to(Path(sysconfig.get_path("platlib")).resolve()), p
        assert (p/"atomic/auger/table2").is_file()
        rates=pie.load_atomic_rate_data(p/"atomic")
        assert rates is not None and cie.default_atomic_path().is_dir()
        status=ct.compiled_backend_status()
        assert set(status)=={"cpp","pie","f90"}
        native=a.mode!="off"
        assert all(v["usable"]==native for v in status.values()), status
        matrix=np.array([[0.,2.,0.],[1.,0.,3.],[.5,4.,0.]])
        ref=_solve_populations_numpy_from_rates(matrix)
        assert np.isfinite(ref).all() and np.isclose(ref.sum(),1.)
        if native:
            for v in status.values():
                assert Path(v["path"]).resolve().is_relative_to(p)
            for backend in (cpp_backend,f90_backend):
                np.testing.assert_allclose(backend.solve_populations_from_rates(matrix),ref,rtol=1e-11,atol=1e-13)
        args=dict(teff=103000.,te=11300.,ne=1800.,n_h=1800.,rate_data=rates)
        py=pie.HHeOPIEBackend(**args,backend="python")
        reference=py.fractions_for(-3.5,["H","He","O"])
        if native:
            cpp=pie.HHeOPIEBackend(**args,backend="cpp")
            actual=cpp.fractions_for(-3.5,["H","He","O"])
            assert cpp.cpp_eval_count>0
            for key in reference:
                np.testing.assert_allclose(list(actual[key].values()),list(reference[key].values()),rtol=1e-11,atol=1e-13)
        exe=Path(sysconfig.get_path("scripts"))/("chianti-tools.exe" if os.name=="nt" else "chianti-tools")
        result=subprocess.run([str(exe),"doctor","--json"],capture_output=True,text=True)
        assert result.returncode==(0 if native else 1), result.stderr
        doctor=json.loads(result.stdout)
        assert doctor["usable"]==native
        report=dict(status="PASS",version=a.version,mode=a.mode,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                    platform=platform.system(),architecture=platform.machine(),native=native,backend_status=status,
                    installed_package=str(p),distribution=artifact.name,sha256=artifact_hash,
                    commit=os.getenv("GITHUB_SHA"),run_id=os.getenv("GITHUB_RUN_ID"))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
