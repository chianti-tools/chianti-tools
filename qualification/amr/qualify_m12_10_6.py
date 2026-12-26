#!/usr/bin/env python3
"""Focused qualification: restored rate-link fixture and pinned actual transition smoke."""
import argparse,json,sys,unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'tests'))
sys.path.insert(0,str(ROOT/'examples/bhw_uniform64'))
from test_m12_10_6 import RecoveryTests,manufactured_warm
from atomic_recovery import transition_review
from line_coefficients import recipe,verify_xray
from chianti_tools.rt.high_temperature_data import load
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.bhw_atomic_recovery import MixedIron

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('atomic-root','out-dir'):p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--chianti-root',type=Path)
    a=p.parse_args();a.out_dir.mkdir(parents=True,exist_ok=False)
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(RecoveryTests)
    r=unittest.TextTestRunner(verbosity=2).run(suite)
    if not r.wasSuccessful() or r.skipped:raise ValueError('focused tests incomplete')
    ab=np.full(len(WARM_LAYOUT.atomic_numbers),1e-4);ab[0]=1
    m=load(a.atomic_root,confirm_private_approximate=True).model(WARM_LAYOUT,ab)
    iron=MixedIron(m,manufactured_warm(WARM_LAYOUT))
    T=np.array([1.01e9,2e9,5e9,1e10]);f=iron.evaluate(T)
    np.savez_compressed(a.out_dir/'mixed_iron_fixture.npz',temperature_K=T,fractions=f)
    result=dict(status='PASS_LOCAL_FIXTURES',tests=r.testsRun,iron_fixture=iron.audit(),
        missing_Fe_links=[v for v in m.ledger if v['Z']==26 and not v['approximate_link_available']],
        fixture_endpoint='manufactured positive rates, not actual workstation frozen rates',
        actual_chianti='NOT_RUN',scope='focused approximate integration; no atomic total-rate qualification')
    if a.chianti_root:
        q=recipe();verify_xray(a.chianti_root,q)
        result.update(status='PASS_FOCUSED_FIXTURES_AND_IDENTITY',actual_chianti='PASS',transitions=transition_review(a.chianti_root,q))
    (a.out_dir/'REPORT.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(result['status'],r.testsRun,'focused tests; actual CHIANTI:',result['actual_chianti'],flush=True)

if __name__=='__main__':main()
