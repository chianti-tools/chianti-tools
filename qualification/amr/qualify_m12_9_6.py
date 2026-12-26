#!/usr/bin/env python3
"""New application-only qualification; does not replay M12.9.1–5."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[2]

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--library',type=Path,required=True);p.add_argument('--out-dir',type=Path,required=True)
    p.add_argument('--formats',nargs='+',choices=['png','pdf'],default=['png','pdf'])
    a=p.parse_args();a.out_dir=a.out_dir.resolve();a.out_dir.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,PYTHONPATH=str(ROOT/'src'),CHIANTI_M1296_LIBRARY=str(a.library.resolve()),MPLBACKEND='Agg')
    def run(cmd,log):
        r=subprocess.run(cmd,cwd=ROOT,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        log.write_text(r.stdout);print(r.stdout,end='',flush=True)
        if r.returncode:raise RuntimeError('qualification step failed: '+log.name)
        return r.stdout
    txt=run([sys.executable,'-m','unittest','discover','-s','tests','-p','test_m12_9_6.py','-v'],a.out_dir/'focused-tests.log')
    if 'skipped' in txt:raise RuntimeError('focused native tests skipped')
    count=int(re.search(r'Ran (\d+) tests?',txt)[1])
    reports={}
    for kind,args in [('bhw',['--n','2']),('superwind',['--shells','8'])]:
        target=a.out_dir/kind
        run([sys.executable,str(ROOT/'examples/m12_9_6_applications.py'),'--application',kind,'--fixture',
             *args,'--groups','16','--library',str(a.library.resolve()),'--out-dir',str(target),'--formats',*a.formats],a.out_dir/(kind+'.log'))
        r=json.loads((target/'REPORT.json').read_text())
        assert r['status']=='PASS' and r['fixture'] and r['max_residual']<1e-7
        reports[kind]=r
    files=['src/chianti_tools/rt/amr_applications.py','examples/m12_9_6_applications.py','tests/test_m12_9_6.py','qualification/amr/qualify_m12_9_6.py']
    report=dict(milestone='M12.9.6',status='PASS',scope='manufactured application integration; actual snapshots pending',
        focused_tests=count,applications=reports,actual_bhw='NOT_REQUESTED',actual_superwind='NOT_REQUESTED',prior_campaigns_repeated=False,
        source_sha256={f:sha(ROOT/f) for f in files},artifact_sha256={str(f.relative_to(a.out_dir)):sha(f) for f in sorted(a.out_dir.rglob('*')) if f.is_file()},
        python=sys.version,numpy=np.__version__)
    (a.out_dir/'REPORT.json').write_text(json.dumps(report,indent=2)+'\n')
    print(f'PASS M12.9.6: {count} focused tests, BHW and superwind application fixtures; actual snapshots pending')

if __name__=='__main__':main()
