"""Run one compatibility case in its own disposable venv, retaining the log."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

expected, version, wheelhouse, out = sys.argv[1:5]
index_approval = Path(sys.argv[5]).resolve() if len(sys.argv)==6 else None
out = Path(out).resolve() / ('py' + expected)
out.mkdir(parents=True, exist_ok=True)
wheelhouse = Path(wheelhouse).resolve()
env = dict(os.environ, PYTHONUTF8='1', PYTHONIOENCODING='utf-8')
here = Path(__file__).resolve().parent
with (out / 'compatibility.log').open('w', encoding='utf-8') as log:
    def run(*args):
        print('+', *map(str, args), file=log, flush=True)
        subprocess.run(list(map(str, args)), env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    try:
        assert '.'.join(map(str,sys.version_info[:2])) == expected
        with tempfile.TemporaryDirectory(prefix='ct-compat-') as tmp:
            run(sys.executable, '-m', 'venv', tmp)
            py = Path(tmp) / ('Scripts/python.exe' if os.name == 'nt' else 'bin/python')
            numpy = {'3.10':'2.2.6'}.get(expected,'2.3.5')
            run(py,'-m','pip','--isolated','install','--index-url','https://pypi.org/simple/','--only-binary=:all:', 'numpy=='+numpy, 'scipy>=1.14.1')
            if index_approval:
                wheelhouse = Path(tmp) / 'download'
                run(py,here/'index_download.py',version,index_approval,wheelhouse)
            wheel, = wheelhouse.glob('*.whl')
            run(py,'-m','pip','install','--no-index','--find-links',wheelhouse,'--only-binary=:all:', 'chianti-tools=='+version)
            run(py,'-m','pip','check')
            run(py,here/'test_pip_smoke_isolation.py')
            run(py,here/'test_external_atomic_path.py')
            run(py,here/'pip_smoke.py',version,out/'compatibility.json','--distribution',wheel)
    finally:
        log.flush()
        print((out/'compatibility.log').read_text(encoding='utf-8',errors='replace'))
