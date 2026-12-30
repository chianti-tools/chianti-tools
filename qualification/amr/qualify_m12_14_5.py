#!/usr/bin/env python3
"""Bounded native4096 design and archived-evidence preflight; no solver in plan mode."""
import argparse,json,tarfile,time,re
from pathlib import Path
import numpy as np
from qualify_m12_14_1 import sha,exact,read,dump,need,bounded_npz,rss,MiB,check_close
ROOT=Path(__file__).resolve().parents[2]
REF=ROOT/'frozen-references'
PRIOR='1d224f7043f2b3edacd0fdf3965786505bcaf9a72b8be44796009fdf9590d341'
STAGEARCH=REF/'v0.6.11-M12.11.8/closeout-evidence/m12_11_7-workstation-review.tar.gz'
ROWS=4096; BASE=512; WALL=480; RSS=1024*MiB
BASE_SECONDS=16.621360392000497; BASE_RSS=189915136
BRIDGE_ROWS=64
ACCEPTED_LIBRARY_SHA256="2ebf26c836c6169f3dbf4d21917408e58ece4b2c8638e21e81a909cf31fac344"
def source():
    p=ROOT/'M12.14.4-FROZEN-SHA256SUMS.json';exact(p,PRIOR)
    prev=read(p);now=ROOT/'M12.14.5-CANDIDATE-SHA256SUMS.json';m=read(now)
    need(len(prev)==1967 and all(m.get(k)==v for k,v in prev.items()),'frozen predecessor drift')
    for k,v in m.items():exact(ROOT/k,v)
    need(all(str(p.relative_to(ROOT)) in m for p in (ROOT/'src/chianti_tools').rglob('*.py')),'unmanifested package source')
    return dict(entries=len(m),candidate_manifest_sha256=sha(now),predecessor_manifest_sha256=PRIOR)
def receipt():
    with tarfile.open(STAGEARCH) as t:
        raw=t.extractfile('./weak-stage8/STAGE.json').read()
    s=json.loads(raw)
    need(s['rows']==ROWS and s['root']==[16]*3 and s['levels']==[0] and len(s['shards'])==64 and s['identity']['start']==[0]*3,'stage receipt')
    return raw,s
def digest(value):
    need(isinstance(value,str) and re.fullmatch(r'[0-9a-f]{64}',value) is not None,'expected lowercase SHA256 digest')
    return value
def binary_identity(actual,accepted,requested=None):
    digest(actual);digest(accepted)
    if requested is not None:
        need(digest(requested)==actual,'explicit rebuilt library hash mismatch')
    if actual==accepted:return 'EXACT_ACCEPTED_BINARY'
    need(requested is not None,'different native binary requires explicit rebuilt SHA256 and physical bridge')
    return 'REBUILT_BINARY_BRIDGE_REQUIRED'
def bridge_indices(base):
    idx=np.asarray(base['indices'])
    need(idx.shape==(BASE,3) and len(np.unique(idx,axis=0))==BASE and np.all((idx>=0)&(idx<8)),'bridge requires exact 8^3 reference')
    take=np.flatnonzero(np.all(idx%2==0,axis=1))
    need(len(take)==BRIDGE_ROWS,'bridge sample size')
    return take
def compare_bridge(actual,reference):
    keys=('electron_density_cm3','fractions','line_power_erg_s','line_code','photon_flux_cm2_s','energy_flux_erg_cm2_s')
    need(set(actual)==set(reference)==set(keys),'bridge fields')
    metrics={}
    for k in keys:
        a,b=np.asarray(actual[k]),np.asarray(reference[k])
        need(a.shape==b.shape and a.shape[0]==BRIDGE_ROWS and np.isfinite(a).all() and np.isfinite(b).all() and np.all(a>=0) and np.all(b>=0),'invalid bridge '+k)
        if k=='line_code':
            need(np.array_equal(a,b),'bridge line coefficient support mismatch')
            metrics[k]={'exact':True};continue
        diff=abs(a-b)
        if k=='fractions':
            limit=2e-8+1e-6*abs(b);metrics[k]={'max_absolute':float(diff.max())}
        elif k=='line_power_erg_s':
            need(a.shape==(BRIDGE_ROWS,33),'bridge line inventory')
            floor=1e-12*np.max(abs(b),axis=0)
            limit=1e-5*abs(b)+floor
            den=np.sum(abs(b),axis=0);num=np.sum(diff,axis=0)
            need(np.all(np.where(den>0,num<=1e-5*den,num==0)),'bridge line integrated L1')
            metrics[k]={'max_line_normalized_l1':float(np.max(np.divide(num,den,out=np.zeros_like(num),where=den>0))),
                        'per_line_max_normalized_l1':np.divide(num,den,out=np.zeros_like(num),where=den>0).tolist()}
        else:
            limit=(1e-6 if k=='electron_density_cm3' else 2e-10)*abs(b)
            metrics[k]={'max_relative':float(np.max(np.divide(diff,abs(b),out=np.zeros_like(diff),where=b!=0)))}
        need(np.all(diff<=limit),'bridge numerical parity '+k)
    return metrics
def forecast(rows=ROWS,requalify=False):
    need(isinstance(rows,int) and rows==ROWS,'only approved bounded 4096 target; larger requires separate approval')
    new=rows-BASE
    bridge=BRIDGE_ROWS if requalify else 0
    nominal=BASE_SECONDS*(new+bridge)/BASE
    # Deliberately double historical whole-run time per equivalent 512 new cells
    # plus 30 s setup allowance. No speedup credit, no inferred MPI scaling.
    # Retained array allowance bound 64 MiB, then double measured process RSS.
    return dict(rows=rows,reused_rows=BASE,min_new_rows=BASE,max_new_rows=new,binary_bridge_rows=bridge,max_evaluated_rows=new+bridge,baseline_seconds=BASE_SECONDS,baseline_peak_rss_bytes=BASE_RSS,
                nominal_seconds=nominal,forecast_seconds=2*nominal+30,forecast_rss_bytes=2*BASE_RSS+64*MiB,
                wall_gate_seconds=WALL,observed_rss_gate_bytes=RSS,runner_timeout_seconds=600,processes=1,threads=1,
                batch_rows=64,actual_groups=934,resource_model='heuristic, not guaranteed; 2x baseline whole-run per 512 evaluated rows + 30 s; 2x historical RSS plus 64 MiB retained arrays; no parallel speedup assumed',
                larger_runs_authorized=False,full_domain_extrapolation='not qualified; new approval and measured scaling needed')
def baseline(out):
    ref=REF/'v0.6.14-M12.14.1';a=read(ref/'ACCEPTANCE.json');r=read(ref/'agn-native512-REPORT.json')
    ar=ref/'m12_14_1-workstation-TVxTfAvi-review.tar.gz';exact(ar,a['workstation_review_sha256'])
    p=out/'accepted-agn-native512.npz'
    with tarfile.open(ar) as t:
        m=t.getmember('./agn-native512/agn-native512-33.npz');need(m.isfile() and m.size<=32*MiB,'baseline bound');p.write_bytes(t.extractfile(m).read())
    exact(p,r['product_sha256'])
    with np.load(p,allow_pickle=False) as z:
        d={k:z[k] for k in z.files}
    need(d['ids'].shape==(BASE,) and len(np.unique(d['ids']))==BASE and d['line_power_erg_s'].shape==(BASE,33),'baseline shapes')
    return d,r
def select_overlap(ids,indices,T,nh,base):
    ids=np.asarray(ids);indices=np.asarray(indices)
    need(ids.shape==(ROWS,) and len(np.unique(ids))==ROWS and indices.shape==(ROWS,3) and np.all((indices>=0)&(indices<16)) and len(np.unique(indices,axis=0))==ROWS,'complete distinct native box')
    order=np.argsort(ids); j=np.searchsorted(ids[order],base['ids'])
    need(np.all(j<ROWS),'missing former targets')
    idx=order[j];need(np.array_equal(ids[idx],base['ids']) and np.array_equal(indices[idx],base['indices']),'baseline cell identity')
    check_close(T[idx],base['temperature_K'],'baseline temperature');check_close(nh[idx],base['hydrogen_density_cm3'],'baseline density')
    need(np.all(np.all(indices[idx]<8,axis=1)) and np.count_nonzero(np.all(indices<8,axis=1))==BASE,'nested spatial overlap')
    return idx
def stage_data(stage,base):
    raw,s=receipt();need((stage/'STAGE.json').read_bytes()==raw,'exact accepted larger stage identity')
    values={k:[] for k in ('ids','indices','T','nh','native')}
    for sh in s['shards']:
        p=stage/sh['file'];exact(p,sh['sha256']);b=bounded_npz(p,tuple(values),8*MiB)
        need(len(b['ids'])==64,'stage batch shape')
        for k in values:values[k].append(b[k])
    x={k:np.concatenate(v) for k,v in values.items()};ix=select_overlap(x['ids'],x['indices'],x['T'],x['nh'],base)
    lo,hi=np.array(s['left']),np.array(s['right']);w=(hi-lo)/16;vol=float(np.prod(w))
    native=x['native'];need(native.dtype.names is not None and all(k in native.dtype.names for k in ('source_center_cm','source_volume_cm3','density_g_cm3','velocity_km_s')),'native fields')
    check_close(native['source_center_cm'],lo+(x['indices']+.5)*w,'native centres',rtol=2e-12)
    check_close(native['source_volume_cm3'],np.full(ROWS,vol),'native volumes',rtol=3e-6)
    check_close(native['density_g_cm3']/s['identity']['mass_per_hydrogen_g'],x['nh'],'native densities')
    need(np.isfinite(x['T']).all() and np.all(x['T']>0) and np.isfinite(x['nh']).all() and np.all(x['nh']>0) and np.isfinite(native['velocity_km_s']).all(),'native state')
    return s,x,ix,vol
def plan(out,stage=None,rebuilt=None):
    out.mkdir(parents=True,exist_ok=False);t=time.monotonic();src=source();raw,s=receipt();b,r=baseline(out)
    accepted=read(REF/'v0.6.14-M12.14.1/ACCEPTANCE.json')
    need(r['wall_seconds']==BASE_SECONDS and r['peak_rss_bytes']==BASE_RSS and s['identity']['source_sha256']==accepted['snapshot_sha256'],'forecast provenance')
    need(r["library_sha256"]==ACCEPTED_LIBRARY_SHA256,"accepted binary provenance")
    if rebuilt is not None:digest(rebuilt)
    f=forecast(requalify=rebuilt is not None and rebuilt!=ACCEPTED_LIBRARY_SHA256);need(f['forecast_seconds']<WALL and f['forecast_rss_bytes']<RSS,'forecast budget')
    report=dict(status='PASS_M12145_RESOURCE_PLAN_PHYSICAL_PENDING',source=src,forecast=f,stage_manifest_sha256=__import__('hashlib').sha256(raw).hexdigest(),stage_shards=64,requested_rebuilt_library_sha256=rebuilt,stage_bytes_verified=False,baseline_product_sha256=sha(out/'accepted-agn-native512.npz'),prior_campaigns_repeated=False,physical_solvers_executed=False)
    if stage is not None:
        _,x,ix,_=stage_data(stage,b);report.update(stage_bytes_verified=True,overlap_rows=len(ix),warm_rows=int(np.count_nonzero((x['T']>=1e4)&(x['T']<=1e8))))
    report.update(wall_seconds=time.monotonic()-t,peak_rss_bytes=rss());need(report['peak_rss_bytes']<RSS,'plan RSS')
    dump(out/'REPORT.json',report);print(report['status'],flush=True);return report
def main():
    p=argparse.ArgumentParser();p.add_argument('--out-dir',type=Path,required=True);p.add_argument('--stage',type=Path);p.add_argument('--rebuilt-library-sha256')
    a=p.parse_args();need(a.out_dir.resolve().is_relative_to(ROOT),'output inside working directory');plan(a.out_dir,a.stage,a.rebuilt_library_sha256)
if __name__=='__main__':main()
