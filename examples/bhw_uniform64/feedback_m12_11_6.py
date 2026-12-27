#!/usr/bin/env python3
"""Synthesize 33 intrinsic lines from the retained controlled M12.11.4b checkpoint."""
import argparse,sys,json
from pathlib import Path
import numpy as np
import run_m12_10_2 as prev
from prepare_inputs import manifest,verify_inputs,sha
from line_coefficients import recipe,verify_xray
from extended_coverage import bound_model,sxvi_nodes,sample_bound
from extended_integration import source_extension_nodes
from atomic_recovery import TargetRecovery,target_samples
from chianti_tools.rt.bhw_atomic_recovery import COEFFICIENT_PATHS
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'qualification/amr'))
from qualify_m12_11_4b import read as read_checkpoint

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('checkpoint','box','inputs','chianti-root','atomic-root','out-dir'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();out=a.out_dir.resolve()
    if any(out.is_relative_to(x.resolve()) or x.resolve().is_relative_to(out) for x in (a.checkpoint,a.box,a.inputs,a.chianti_root,a.atomic_root)):raise ValueError('independent output')
    frozen=ROOT/'frozen-references/v0.6.11-M12.11.4b';ref=json.loads((frozen/'ACCEPTANCE.json').read_text())
    if sha(a.box)!=ref['stage']['sha256'] or sha(a.checkpoint/'REPORT.json')!=sha(frozen/'native4/REPORT.json'):raise ValueError('exact accepted native4 checkpoint/box required')
    r,z=read_checkpoint(a.checkpoint)
    if r['status']!='CONVERGED' or r['history'][-1]['max_independent_stationarity']>1e-8:raise ValueError('unaccepted feedback')
    receipt=verify_inputs(a.inputs)
    if any(receipt[k]!=v for k,v in r['identity']['input_hashes'].items()):raise ValueError('physical kit identity')
    m=a.atomic_root/'RESTORED-DATA-SHA256.json'
    if sha(m)!=manifest()['restored_manifest_sha256'] or not all(sha(a.atomic_root/k)==v['sha256'] for k,v in json.loads(m.read_text())['files'].items()):raise ValueError('atomic receipt')
    verify_xray(a.chianti_root,recipe())
    with np.load(a.box,allow_pickle=False) as g:
        np.testing.assert_array_equal(g['ids'],z['ids']);np.testing.assert_array_equal(g['T'],z['temperature_K']);np.testing.assert_array_equal(g['nh'],z['hydrogen_density_cm3'])
        vol=np.prod((g['right']-g['left'])/g['root'])/8.**g['levels']
    b=prev.refdriver.rates(a.inputs,a.atomic_root);model=prev.refdriver.Lines(a.inputs,a.chianti_root,b)
    f,ne,T,nh=z['fractions'],z['electron_density_cm3'],z['temperature_K'],z['hydrogen_density_cm3']
    from chianti_tools.rt.state import PlasmaState
    state=PlasmaState(b.lay,T,nh,b.ab,f)
    charge=np.repeat(b.ab,np.diff(b.lay.offsets))*np.concatenate([np.arange(x+1) for x in b.lay.atomic_numbers])
    np.testing.assert_allclose(ne,nh*(f@charge),rtol=2e-10,atol=0)
    for lo,hi in zip(b.lay.offsets[:-1],b.lay.offsets[1:]):np.testing.assert_allclose(f[:,lo:hi].sum(1),1,rtol=2e-12,atol=0)
    sx=sxvi_nodes(a.chianti_root);sources=source_extension_nodes(a.chianti_root,bound_model,sample_bound);grids=target_samples(a.chianti_root,sx)
    new=TargetRecovery(model,sx,sources,grids)
    if len(model.names)!=33 or len(vol)!=64:raise ValueError('controlled 64-cell full-33 inventory')
    d=model.evaluate(T,nh,ne,f,vol,hot=False);y,h,code=new.evaluate(T,nh,ne,f,vol,d['known']);power=d['power']+y
    if not np.array_equal(code>0,d['known']|h) or not np.isfinite(power).all() or np.any(power<0) or np.any(power[code==0]):raise ValueError('line coefficient support')
    pwr=np.stack([(power*(code==k)).sum(0) for k in range(len(COEFFICIENT_PATHS))],axis=1)
    vv=np.stack([(vol[:,None]*(code==k)).sum(0) for k in range(len(COEFFICIENT_PATHS))],axis=1)
    np.testing.assert_allclose(vv.sum(1),vol.sum(),rtol=2e-12);np.testing.assert_allclose(pwr.sum(1),power.sum(0),rtol=2e-12)
    out.mkdir(parents=True,exist_ok=False);q=out/'feedback-lines.npz'
    np.savez_compressed(q,ids=z['ids'],volume_cm3=vol,line_names=model.names,coefficient_paths=COEFFICIENT_PATHS,power=power,code=code,power_by_path=pwr,volume_by_path=vv)
    report=dict(status='PASS_M12116_FEEDBACK_EMISSION',lines=len(model.names),rows=len(vol),box_sha256=sha(a.box),checkpoint_report_sha256=sha(a.checkpoint/'REPORT.json'),checkpoint_manifest_sha256=sha(a.checkpoint/'CHECKPOINT.json'),ledger_sha256=sha(q),input_manifest=receipt,scope='intrinsic only, all 33 coefficient-supported lines from accepted controlled 64-cell local-source feedback, no true AGN, velocities or emergent transfer; distinct from production A64')
    (out/'REPORT.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(report['status'])
if __name__=='__main__':main()
