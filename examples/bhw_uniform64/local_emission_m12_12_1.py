#!/usr/bin/env python3
"""M12.12.1 source terms from accepted local PIE checkpoints; no new solve."""
import argparse,json,tarfile,sys
from pathlib import Path
import numpy as np
from prepare_inputs import manifest,verify_inputs,sha
from line_coefficients import recipe,verify_xray
from extended_coverage import bound_model,sxvi_nodes,sample_bound
from extended_integration import source_extension_nodes
from atomic_recovery import TargetRecovery,target_samples
from chianti_tools.rt.local_emission import LocalState,evaluate_lines,continuum_ledger,require
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.bhw_pie_emission import FreeFreeBands
from chianti_tools.rt.amr_native_scale import _manifest,_load_shard,SCHEMA,STAGE
from chianti_tools.rt.amr_ownership import _atomic_json
from chianti_tools.rt.amr_batched_equilibrium import _write_npz

ROOT=Path(__file__).resolve().parents[2]
FROZEN=ROOT/'frozen-references'
F11=FROZEN/'v0.6.11-M12.11.8/closeout-evidence'
F6=FROZEN/'v0.6.11-M12.11.6/feedback'
F4=FROZEN/'v0.6.11-M12.11.4b'
KINDS={'retained4':'retained',**{f'strong{i}':'native8' for i in (1,2,4,8)},
       **{f'restart{i}':'native8' for i in (2,4)},**{f'weak{i}':f'weak-stage{i}' for i in (2,4,8)}}

def read(p):return json.loads(Path(p).read_text())
def check_report(r):
    require(r['status']=='CONVERGED' and r['iteration']==len(r['history']) and r['iteration']>0,'converged checkpoint')
    h=r['history'][-1]
    for k,lim in [('max_independent_stationarity',1e-8),('max_fixed_point_defect',1e-8),
                  ('max_normalization',2e-12),('max_photon_closure',2e-12),('max_energy_closure',2e-12)]:
        require(0<=h[k]<=lim,'checkpoint closure '+k)

def native_chunks(stage,checkpoint,kind):
    # Authenticate *exact* input manifests against the retained compact review,
    # not just a self-consistent manifest which could describe a new workload.
    audit=read(F11/'M12.11.8-INDEPENDENT-RECEIPT-AUDIT.json')
    arc=F11/'m12_11_7-workstation-review.tar.gz'
    require(audit['status']=='PASS_SCOPED_FREEZE_COMPACT_EVIDENCE' and
            sha(arc)==audit['compact_review']['sha256'],'accepted compact review')
    with tarfile.open(arc) as tf:
        for local,name in ((stage/'STAGE.json',KINDS[kind]+'/STAGE.json'),
                           (checkpoint/'CHECKPOINT.json',kind+'/CHECKPOINT.json'),
                           (checkpoint/'REPORT.json',kind+'/REPORT.json')):
            member=tf.getmember('./'+name)
            require(member.isfile() and tf.extractfile(member).read()==local.read_bytes(),'accepted exact receipt '+name)
    r=read(checkpoint/'REPORT.json');check_report(r)
    m=_manifest(stage/'STAGE.json',STAGE);c=_manifest(checkpoint/'CHECKPOINT.json',SCHEMA)
    require(m['sha256']==c['stage_sha256']==r['stage_sha256'] and c['signature']==r['signature']
            and c['history']==r['history'] and c['rows']==m['rows']==r['rows'],'stage/checkpoint binding')
    require([s['range'] for s in m['shards']]==[s['range'] for s in c['shards']],'identical chunk partition')
    rootvol=np.prod((np.asarray(m['right'])-m['left'])/m['root'])
    def iterator():
        for s,sh in zip(m['shards'],c['shards']):
            require(s['range'][1]-s['range'][0]<=4096,'bounded input shard')
            a,z=_load_shard(stage,s),_load_shard(checkpoint,sh)
            for k,j in [('ids','ids'),('T','temperature_K'),('nh','hydrogen_density_cm3')]:
                np.testing.assert_array_equal(a[k],z[j])
            require(len(a['ids'])==s['range'][1]-s['range'][0],'chunk row count')
            v=rootvol/8.**a['levels']
            mass=None
            if 'native' in a:
                np.testing.assert_allclose(v,a['native']['source_volume_cm3'],rtol=3e-6,atol=0)
                mass=a['native']['density_g_cm3']*v
            yield z,v,mass
    return r,m['rows'],m['volume_cm3'],iterator()

def legacy_chunks(box,checkpoint,ref):
    receipt=read(F6/'REPORT.json')
    require(sha(box)==receipt['box_sha256'] and sha(checkpoint/'REPORT.json')==receipt['checkpoint_report_sha256']
            and sha(checkpoint/'CHECKPOINT.json')==receipt['checkpoint_manifest_sha256'] and
            sha(ref)==receipt['ledger_sha256'],'exact retained M12.11.6 input/ledger identity')
    sys.path.insert(0,str(ROOT/'qualification/amr'))
    from qualify_m12_11_4b import read as read_checkpoint
    r,z=read_checkpoint(checkpoint);check_report(r)
    with np.load(box,allow_pickle=False) as g:
        for k,j in [('ids','ids'),('T','temperature_K'),('nh','hydrogen_density_cm3')]:
            np.testing.assert_array_equal(g[k],z[j])
        vol=np.prod((g['right']-g['left'])/g['root'])/8.**g['levels']
    require(len(vol)==64,'retained 64-cell scope')
    return r,64,float(vol.sum()),iter([(z,vol,None)])

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('checkpoint','inputs','chianti-root','atomic-root','out-dir'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--accepted-run',required=True,choices=['legacy64',*KINDS])
    p.add_argument('--stage',type=Path);p.add_argument('--box',type=Path);p.add_argument('--reference-ledger',type=Path)
    a=p.parse_args()
    if a.accepted_run=='legacy64':
        require(a.box is not None and a.reference_ledger is not None and a.stage is None,'legacy mode arguments')
        r,n,totalvol,chunks=legacy_chunks(a.box,a.checkpoint,a.reference_ledger)
    else:
        require(a.stage is not None and a.box is None and a.reference_ledger is None,'native mode arguments')
        r,n,totalvol,chunks=native_chunks(a.stage,a.checkpoint,a.accepted_run)
    out=a.out_dir.resolve()
    sources=[x.resolve() for x in (a.checkpoint,a.inputs,a.chianti_root,a.atomic_root,a.stage,a.box,a.reference_ledger) if x is not None]
    require(not out.exists() and not any(out.is_relative_to(x) or x.is_relative_to(out) for x in sources),'fresh independent output path')
    receipt=verify_inputs(a.inputs)
    require(all(receipt.get(k)==v for k,v in r['identity']['input_hashes'].items()),'checkpoint physical kit identity')
    # Preserve existing line coefficient source pins. No new atomic rates.
    ref=read(F6/'REPORT.json')
    require(receipt==ref['input_manifest'],'matched full-33 coefficient kit')
    m=a.atomic_root/'RESTORED-DATA-SHA256.json'
    require(sha(m)==manifest()['restored_manifest_sha256'] and
            all(sha(a.atomic_root/k)==v['sha256'] for k,v in read(m)['files'].items()),'atomic inventory')
    verify_xray(a.chianti_root,recipe())
    # The established example imports mpi4py; evaluation itself is serial and streamed.
    from run import rates,Lines
    b=rates(a.inputs,a.atomic_root)
    model=Lines(a.inputs,a.chianti_root,b)
    meta=manifest()['physical_input_metadata'];names=meta['line_names'];wave=meta['wavelength_A']
    require(model.z==meta['atomic_numbers'],"line element identities")
    sx=sxvi_nodes(a.chianti_root)
    rec=TargetRecovery(model,sx,source_extension_nodes(a.chianti_root,bound_model,sample_bound),target_samples(a.chianti_root,sx))
    ff=FreeFreeBands(a.chianti_root/'continuum/gffgu.dat')
    mass_h=read(a.inputs/'prepared.json')['composition']['mass_per_hydrogen_g']
    if a.stage is not None:
        stage_meta=read(a.stage/'STAGE.json')
        if 'mass_per_hydrogen_g' in stage_meta['identity']:
            require(stage_meta['identity']['mass_per_hydrogen_g']==mass_h,'stage mass convention')
    out.mkdir(parents=True,exist_ok=False)
    rows=0;vsum=msum=0.;summed={};written=[];ids_seen=set();independent_mass=0
    for i,(z,v,mass) in enumerate(chunks):
        st=LocalState(z['ids'],PlasmaState(b.lay,z['temperature_K'],z['hydrogen_density_cm3'],b.ab,z['fractions']),
                      v,z['electron_density_cm3'],mass_h,mass)
        require(not ids_seen.intersection(map(int,st.ids)),'unique source IDs across bounded accepted box')
        ids_seen.update(map(int,st.ids))
        line=evaluate_lines(st,model,rec,names,wave)
        con=continuum_ledger(st,ff,line)
        if a.accepted_run=='legacy64':
            with np.load(a.reference_ledger,allow_pickle=False) as old:
                np.testing.assert_array_equal(old['ids'],st.ids)
                np.testing.assert_array_equal(old['line_names'],line['line_names'])
                np.testing.assert_array_equal(old['code'],line['line_code'])
                np.testing.assert_allclose(old['power'],line['line_power_erg_s'],rtol=2e-7,atol=0)
                np.testing.assert_allclose(old['power_by_path'],line['power_by_path'],rtol=2e-7,atol=0)
                np.testing.assert_allclose(old['volume_by_path'],line['volume_by_path'],rtol=2e-12,atol=0)
        path=out/f'chunk-{i:08d}.npz'
        _write_npz(path,dict(ids=st.ids,volume_cm3=v,mass_g=st.mass_g,
             temperature_K=st.plasma.temperature_K,hydrogen_density_cm3=st.plasma.hydrogen_density_cm3,
             electron_density_cm3=st.electron_density_cm3,fractions=st.plasma.fractions,
             atomic_numbers=np.asarray(st.plasma.layout.atomic_numbers),abundance_per_H=st.plasma.abundance_per_H,
             ion_density_cm3=st.ion_density_cm3,**line,**con))
        written.append(dict(file=path.name,rows=len(v),sha256=sha(path)))
        rows+=len(v);vsum+=float(v.sum());msum+=float(st.mass_g.sum());independent_mass+=len(v) if mass is not None else 0
        vals=dict(power_by_path=line['power_by_path'],volume_by_path=line['volume_by_path'],
            line_power_erg_s=line['line_power_erg_s'].sum(0),free_free_power_erg_s=con['free_free_power_erg_s'].sum(0),
            free_free_volume_by_code=np.stack([(v[:,None]*(con['free_free_code']==k)).sum(0) for k in range(3)],axis=1),
            known_combined_band_power_erg_s=con['known_combined_band_power_erg_s'].sum(0),
            line_outside_bands_erg_s=con['line_outside_bands_erg_s'].sum())
        for k,val in vals.items():summed[k]=summed.get(k,0)+val
    require(rows==n and len(ids_seen)==n,'complete row coverage')
    np.testing.assert_allclose(vsum,totalvol,rtol=2e-12)
    np.testing.assert_allclose(summed['volume_by_path'].sum(1),vsum,rtol=2e-12)
    np.testing.assert_allclose(summed['free_free_volume_by_code'].sum(1),vsum,rtol=2e-12)
    np.testing.assert_allclose(summed['known_combined_band_power_erg_s'].sum()+summed['line_outside_bands_erg_s'],
        summed['line_power_erg_s'].sum()+summed['free_free_power_erg_s'].sum(),rtol=2e-12)
    _atomic_json(out/'REPORT.json',dict(status='PASS_M12121_INTRINSIC',accepted_run=a.accepted_run,
        rows=n,volume_cm3=vsum,mass_g=msum,independent_hydro_mass_rows=independent_mass,
        geometry_receipt_sha256=sha(a.stage/'STAGE.json' if a.stage is not None else a.box),
        checkpoint_manifest_sha256=sha(a.checkpoint/'CHECKPOINT.json'),checkpoint_report_sha256=sha(a.checkpoint/'REPORT.json'),
        input_manifest=receipt,gaunt_sha256=ff.sha,atomic_manifest_sha256=sha(m),line_names=names,
        coefficient_paths=line['coefficient_paths'].tolist(),free_free_paths=con['free_free_paths'].tolist(),
        band_names=con['band_names'].tolist(),band_edges_eV=con['band_edges_eV'].tolist(),
        reference_33_recomputed=a.accepted_run=='legacy64',shards=written,
        totals={k:np.asarray(v).tolist() for k,v in summed.items()},
        scope='intrinsic known selected emission only; fixed hydro T; no escape, absorption, bolometric or thermal balance'))
    print('PASS_M12121_INTRINSIC',a.accepted_run,n)

if __name__=='__main__':main()
