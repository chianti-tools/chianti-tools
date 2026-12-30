#!/usr/bin/env python3
"""Read-only full-33 archived ledger regression; new physical evaluation is separate."""
import argparse,io,json,hashlib,tarfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from chianti_tools.rt.local_emission import line_ledger,continuum_ledger,require
from chianti_tools.rt.amr_ownership import _atomic_json
from chianti_tools.rt.sed import HC_EV_A
ROOT=Path(__file__).resolve().parents[2]

def audit(path):
    ref=json.loads((ROOT/'frozen-references/v0.6.11-M12.11.6/feedback/REPORT.json').read_text())
    meta=json.loads((ROOT/'examples/bhw_uniform64/reference_inputs.json').read_text())['physical_input_metadata']
    with tarfile.open(path) as t:
        m=t.getmember('feedback/feedback-lines.npz')
        require(m.isfile() and m.size<16*1024**2,'bounded retained ledger')
        raw=t.extractfile(m).read()
    sha=hashlib.sha256(raw).hexdigest()
    require(sha==ref['ledger_sha256'],'archived full-33 ledger identity')
    with np.load(io.BytesIO(raw),allow_pickle=False) as old:
        ids,v=old['ids'],old['volume_cm3']
        require(ids.shape==v.shape==(64,) and len(np.unique(ids))==64 and np.all(np.isfinite(v)&(v>0)),'archived geometry')
        # Receipt-only regression: no recovered populations are invented.
        l=line_ledger(SimpleNamespace(ids=ids,volume_cm3=v),meta['line_names'],meta['wavelength_A'],old['power'],old['code'])
        for k in ('line_names','coefficient_paths','power_by_path','volume_by_path'):
            if k.endswith('by_path'):np.testing.assert_allclose(l[k],old[k],rtol=2e-12,atol=0)
            else:np.testing.assert_array_equal(l[k],old[k])
        power=l['line_power_erg_s'].sum(0)
        np.testing.assert_allclose(power,old['power_by_path'].sum(1),rtol=2e-12,atol=0)
        return dict(status='PASS_ARCHIVED_33_LEDGER_ACCOUNTING',rows=64,lines=33,ledger_sha256=sha,
            power_erg_s=power.tolist(),line_names=l['line_names'].tolist(),
            coefficient_paths=l['coefficient_paths'].tolist(),power_by_path=l['power_by_path'].tolist(),
            volume_by_path=l['volume_by_path'].tolist(),covered_cells=(l['line_code']>0).sum(0).tolist(),
            scope='read-only archived numerical accounting; not new 33-line coefficient recomputation; no continuum or state invented')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--feedback-review',type=Path,required=True);p.add_argument('--report',type=Path,required=True)
    a=p.parse_args();require(not a.report.exists(),'fresh report');r=audit(a.feedback_review);_atomic_json(a.report,r);print(r['status'],r['rows'],r['lines'])
if __name__=='__main__':main()
