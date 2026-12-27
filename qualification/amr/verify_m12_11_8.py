#!/usr/bin/env python3
"""Read-only final qualification, not a replay of accepted simulations."""
import argparse, hashlib, json, math, re, tarfile
from pathlib import Path, PurePosixPath
from verify_m12_10_9 import verify, digest

RANKS=(1,2,4,8)
FIELDS=('fractions','electron_density_cm3','ionic_columns_cm2','ray_absorbed_photon_reference_flux','ray_absorbed_energy_reference_flux')

def require(ok,msg):
    if not ok:raise ValueError(msg)

def sha(o):
    return hashlib.sha256(json.dumps(o,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()

def finite(x,limit=None):
    return isinstance(x,(int,float)) and math.isfinite(x) and x>=0 and (limit is None or x<=limit)

def transcript(path):
    t=Path(path).read_text()
    require(re.search(r'5 passed in [\d.]+s',t),'focused tests')
    require('Traceback (most recent call last)' not in t and 'MPI_ABORT was invoked' not in t,'reported run failure')
    runs=[dict(status=s,rows=int(n),ranks=int(p),iteration=int(i),seconds=float(w)) for s,n,p,i,w in re.findall(r'^M12\.11\.7 (CONVERGED|PAUSED) (\d+) (\d+) (\d+) ([\d.]+)',t,re.M)]
    expect=[('CONVERGED',64,4,6)]+[('CONVERGED',512,p,9) for p in RANKS]+[('PAUSED',512,2,1),('CONVERGED',512,2,9),('CONVERGED',512,4,9)]+[('CONVERGED',512*p,p,9) for p in (2,4,8)]
    require([(r['status'],r['rows'],r['ranks'],r['iteration']) for r in runs]==expect and all(r['seconds']>0 for r in runs),'reported workload sequence')
    comparisons=[json.loads(l) for l in t.splitlines() if l.startswith('{"status": "PASS_MATCHED"')]
    require(len(comparisons)==5,'five comparisons')
    for c,r in zip(comparisons,[runs[i] for i in (2,3,4,6,7)]):
        require(c['rows']==512 and c['ranks']==[1,r['ranks']] and c['threads']==[1,1] and c['iterations']==[9,9],'comparison provenance')
        require(set(c['max_errors'])==set(FIELDS) and all(finite(c['max_errors'][k],2e-8 if k=='fractions' else 1e-6) for k in FIELDS),'comparison tolerances')
        require(math.isclose(c['seconds'][0],runs[1]['seconds']) and math.isclose(c['seconds'][1],r['seconds']),'comparison timing')
    stage=re.search(r'\{"bytes": 140224,.*?"status": "PASS_STAG',t)
    require(stage is not None,'native stage receipt')
    # Pasted stage JSON is visibly truncated after PASS_STAG. Retain only complete fields.
    stage_data=json.loads(stage.group(0).rsplit(', "status"',1)[0]+'}')
    require(stage_data['rows']==512 and stage_data['identity']['source_rows_scanned']==20447232,'raw stage count')
    return dict(status='PASS_REPORTED_WORKSTATION_GATES',transcript_sha256=digest(Path(path)),focused_tests=5,
        retained=runs[0],strong=runs[1:5],pause=runs[5],restart=runs[6:8],weak=[runs[1],*runs[8:]],
        comparisons=comparisons,stage=stage_data,stage_report_truncated=True,
        missing='compact JSON receipts required for independent I/O, convergence, checkpoint and coverage audit')

def read_archive(path):
    data={}
    with tarfile.open(path,'r:gz') as tf:
        for m in tf:
            p=PurePosixPath(m.name)
            require(not p.is_absolute() and '..' not in p.parts,'unsafe member')
            if m.isdir():continue
            require(m.isfile() and m.size<=16*1024**2,'unexpected archive member')
            key=str(p)
            require(key not in data,'duplicate archive member')
            data[key]=tf.extractfile(m).read()
            require(sum(map(len,data.values()))<64*1024**2,'receipt archive budget')
    return data

def manifest(m,schema):
    require(m['schema']==schema and m['sha256']==sha({k:v for k,v in m.items() if k!='sha256'}),'manifest digest')
    pos=0
    for k,s in enumerate(m['shards']):
        a,b=s['range']
        require(a==pos and b>a and s['file']==f'chunk-{k:08d}.npz' and re.fullmatch('[0-9a-f]{64}',s['sha256']) and s['bytes']>0,'chunk coverage')
        pos=b
    require(pos==m['rows'],'manifest rows')

def audit_archive(path,reported):
    files=read_archive(path)
    def get(p):return json.loads(files[p])
    require(re.search(rb'5 passed in [\d.]+s',files['focused.log']),'archived focused tests')
    stage_names=['retained','native8','weak-stage2','weak-stage4','weak-stage8']
    stages={}
    for name,n in zip(stage_names,(64,512,1024,2048,4096)):
        m=get(name+'/STAGE.json');manifest(m,'m12117-stage-v1')
        r=get(name+'/REPORT.json')
        require(m['rows']==r['rows']==n and r['status']=='PASS_STAGE','stage status')
        require(m['identity']['source_sha256']==reported['stage']['identity']['source_sha256'],'snapshot identity')
        require(r['bytes']==sum(s['bytes'] for s in m['shards']),'stage byte ledger')
        if name!='retained':
            require(m['identity']['source_rows_scanned']==20447232,'scan coverage')
        stages[name]=m
    table=[('retained4','retained',reported['retained'])]+[(f'strong{p}','native8',v) for p,v in zip(RANKS,reported['strong'])]+[('pause2','native8',reported['pause'])]+[(f'restart{p}','native8',v) for p,v in zip((2,4),reported['restart'])]+[(f'weak{p}',f'weak-stage{p}',v) for p,v in zip((2,4,8),reported['weak'][1:])]
    results={}; library=files['library.sha256'].decode().split()[0]
    for name,stage,expected in table:
        r=get(name+'/REPORT.json');c=get(name+'/CHECKPOINT.json');manifest(c,'m12117-native-box-v1');m=stages[stage]
        require(all(r[k]==expected[k] for k in ('status','rows','ranks','iteration')) and math.isclose(r['seconds'],expected['seconds']),'log/run parity '+name)
        require(c['signature']==r['signature'] and c['stage_sha256']==r['stage_sha256']==m['sha256'] and c['history']==r['history'] and c['iteration']==r['iteration'] and c['rows']==r['rows'],'checkpoint binding')
        require([s['range'] for s in c['shards']]==[s['range'] for s in m['shards']],'fixed chunk coverage')
        require(r['identity']['library_sha256']==library and finite(r['path_length_relative_error'],2e-12),'native identity/path')
        require(len(r['history'])==r['iteration'],'iteration history')
        for i,h in enumerate(r['history'],1):
            require(h['iteration']==i and all(finite(h[k],2e-12) for k in ('max_normalization','max_photon_closure','max_energy_closure')),'closure history')
        if r['status']=='CONVERGED':
            require(all(finite(r['history'][-1][k],1e-8) for k in ('max_fixed_point_defect','max_independent_stationarity')),'convergence')
        pos=0
        for i,v in enumerate(r['rank_metrics']):
            require(v['rank']==i and v['range'][0]==pos and v['range'][1]-pos==v['owned_rows']>0,'rank cover')
            pos=v['range'][1]
            require(v['planning_bytes']<=512*1024**2 and v['peak_rss_kib']>0 and all(finite(x) for x in v['timers'].values()) and all(finite(x) for x in v['counters'].values()),'memory/I/O metrics')
            require(v['counters']['input_bytes']>0 and v['counters']['checkpoint_bytes']>0 and v['counters']['cache_bytes_written']>0 and v['counters']['cache_bytes_read']>0,'exercised I/O')
            if name.startswith('restart'):require(v['counters']['restart_bytes']>0,'exercised restart reads')
        require(pos==r['rows'] and len(r['rank_metrics'])==r['ranks'],'rank count')
        require(sum(v['counters']['segments'] for v in r['rank_metrics'])==r['total_segments'],'segment ledger')
        results[name]=r
    for name,c in zip(('strong-compare2','strong-compare4','strong-compare8','restart-compare2','restart-compare4'),reported['comparisons']):
        require(get(name+'.json')==c,'comparison receipt')
    require(len({results[n]['signature'] for n in ('strong1','strong2','strong4','strong8','pause2','restart2','restart4')})==1,'shared workload signature')
    require(results['restart2']['history'][0]==results['pause2']['history'][0] and results['restart4']['history'][0]==results['pause2']['history'][0],'restart prefix')
    for k in ('strong','weak'):
        r=get(k+'.json');require(r['status']=='MEASURED' and r['kind']==k and len(r['runs'])==4,'scaling summary')
    return dict(status='PASS_COMPACT_WORKSTATION_RECEIPTS',sha256=digest(Path(path)),runs=results,
        note='Manifest identities checked. Actual NPZ payloads are not in compact archive; workstation compare read and hashed them.')

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2]);p.add_argument('--archive-dir',type=Path);p.add_argument('--transcript',type=Path,required=True);p.add_argument('--workstation-review',type=Path)
    a=p.parse_args();r=transcript(a.transcript);h=verify(a.root,a.archive_dir);require(h['status']=='PASS_AVAILABLE_MANIFESTS','historical receipt mismatch')
    out=dict(status='PASS_SCOPED_FREEZE_REPORTED_EVIDENCE',historical=h,reported=r,compact_review=None)
    if a.workstation_review:
        out['compact_review']=audit_archive(a.workstation_review,r);out['status']='PASS_SCOPED_FREEZE_COMPACT_EVIDENCE'
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':main()
