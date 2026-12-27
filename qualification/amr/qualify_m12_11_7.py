#!/usr/bin/env python3
"""Native-scale pilot staging, matched MPI runs and streaming comparisons."""
import argparse,json,time,resource,platform,sys
from pathlib import Path
import numpy as np
from chianti_tools.rt.amr_native_scale import stage_box,solve_native_box,_manifest,_load_shard,SCHEMA
from chianti_tools.rt.amr_geometry import LeafMesh
from chianti_tools.rt.amr_ownership import DTYPE,_lattice,sha256_file,_atomic_json,_digest
from chianti_tools.rt.amr_batched_equilibrium import BatchedEquilibrium
from qualify_m12_11_4 import manufactured,kit
from qualify_m12_11_2 import adaptive_fixture
from chianti_tools.synth.leaf import _morton

def fixture(a):
    if not 2<=a.side<=64:raise ValueError('fixture side cap')
    rows,_=adaptive_fixture(a.side)
    lv,ix,key=_lattice(rows,np.zeros(3),np.ones(3),np.full(3,a.side),1)
    order=np.argsort(key,kind='stable')
    mesh=LeafMesh(np.zeros(3),np.full(3,1e19),np.full(3,a.side),lv[order],ix[order],order)
    stage_box(a.out,mesh,np.full(len(rows),1e4),rows['density_g_cm3'][order]/3,
        np.array([.013,.017,.021])*1e19,identity=dict(kind='manufactured mixed AMR',side=a.side),chunk_rows=a.chunk_rows)

def native(a):
    import h5py
    from chianti_tools.synth.readers.blackholeweather import _header,_validate
    start=time.perf_counter();p=Path(a.snapshot);prep=json.loads((Path(a.inputs)/'prepared.json').read_text())
    sha=sha256_file(p)
    if sha!=prep['snapshot_sha256']:raise ValueError('snapshot differs from accepted preparation')
    mass=prep['composition']['mass_per_hydrogen_g']
    if min(a.shape)<=0 or min(a.start)<0 or a.scan_rows<1 or a.max_leaves<1:raise ValueError('selection controls')
    ids=[];raw=[];indices=[];levels=[];n=0;scanned=0
    with h5py.File(p,'r') as f:
        hdr=_header(f);tab=f['members'];lo=np.array(hdr['left_edge_cm']);hi=lo+np.array(hdr['shape_xyz'])*hdr['pixel_size_cm']
        one=tab[0];rootf=(hi-lo)/(one['source_width_cm']*2.**int(one['level']));root=np.rint(rootf).astype(int)
        if np.any(root<1) or not np.allclose(root,rootf,rtol=1e-6,atol=0):raise ValueError('root lattice')
        offset=np.array(a.start);shape=np.array(a.shape)
        if np.any(offset+shape>root):raise ValueError('root-aligned box outside snapshot')
        w=(hi-lo)/root;left=lo+offset*w;right=lo+(offset+shape)*w
        for st in range(0,len(tab),a.scan_rows):
            z=np.asarray(tab.fields(DTYPE.names)[st:st+a.scan_rows],dtype=DTYPE);scanned+=len(z)
            # Center selection is exact for root-aligned boxes once each selected row's lattice is checked.
            # Verify lattice on every row in the scan, including excluded rows.
            deepest=int(z['level'].max())
            if deepest>21 or max(int(r)<<deepest for r in root)>2**21:raise ValueError('native lattice exceeds 21 bits')
            lv,ix,_=_lattice(z,lo,hi,root,deepest)
            base=ix >> lv[:,None];mask=np.all((base>=offset)&(base<offset+shape),axis=1)
            if not mask.any():continue
            v=z[mask];_validate(v,hdr);n+=len(v)
            if n>a.max_leaves:raise MemoryError('selected native leaf cap; choose smaller box')
            ids.append(st+np.flatnonzero(mask));raw.append(v);levels.append(lv[mask]);indices.append(ix[mask]-(offset << lv[mask,None]))
    if not n:raise ValueError('no selected rows')
    z=np.concatenate(raw);gid=np.concatenate(ids);lv=np.concatenate(levels);ix=np.concatenate(indices)
    key=_morton(*(ix << (int(lv.max())-lv)[:,None]).T);order=np.argsort(key,kind='stable')
    mesh=LeafMesh(left,right,shape,lv[order],ix[order],gid[order],z['grid_id'][order],z['local_cell_id'][order])
    z=z[order];np.testing.assert_allclose(mesh.centers_cm,z['source_center_cm'],rtol=2e-12,atol=1e-12*min(w))
    np.testing.assert_allclose(mesh.volume_cm3,z['source_volume_cm3'],rtol=3e-6,atol=0)
    if sha256_file(p)!=sha:raise ValueError('snapshot changed during stage')
    stage_box(a.out,mesh,z['temperature_K'],z['density_g_cm3']/mass,left+(right-left)*np.array([.013,.017,.021]),
        identity=dict(kind='actual native BHW complete root-aligned box; controlled local point source',source_sha256=sha,
            prepared_sha256=sha256_file(Path(a.inputs)/'prepared.json'),root=root.tolist(),start=a.start,shape=a.shape,
            source_rows_scanned=scanned,scan_seconds=time.perf_counter()-start,scan_rows=a.scan_rows,max_leaves=a.max_leaves,
            raw_row_bytes=int(z.nbytes),mass_per_hydrogen_g=mass),chunk_rows=a.chunk_rows,native=z)

def retained(a):
    root=Path(__file__).resolve().parents[2]/'frozen-references/v0.6.11-M12.11.4b'
    receipt=json.loads((root/'native-stage.json').read_text())
    accepted=json.loads((root/'ACCEPTANCE.json').read_text())['stage']
    if receipt['sha256']!=accepted['sha256'] or sha256_file(root/'native-box.npz')!=receipt['sha256']:raise ValueError('frozen native box identity')
    with np.load(root/'native-box.npz',allow_pickle=False) as z:
        mesh=LeafMesh(z['left'],z['right'],z['root'],z['levels'],z['indices'],z['ids'])
        stage_box(a.out,mesh,z['T'],z['nh'],z['origin'],identity=dict(kind='retained accepted actual native 64-cell complete box',
           source_sha256=receipt['source_sha256'],frozen_box_sha256=receipt['sha256']),chunk_rows=a.chunk_rows)

def run(a):
    from mpi4py import MPI
    comm=MPI.COMM_WORLD
    from chianti_tools.rt.amr_pie import _collect
    def prepare():
        if a.inputs:
            ctx=kit(a);radius=a.distance_pc*3.0856775814913673e18
            m=json.loads((Path(a.stage)/'STAGE.json').read_text())
            prepared=json.loads((Path(a.inputs)/'prepared.json').read_text())
            if m['identity'].get('source_sha256')!=prepared['snapshot_sha256']:raise ValueError('native stage/source identity')
        else:
            ctx=manufactured();radius=1e19
            if json.loads((Path(a.stage)/'STAGE.json').read_text())['identity']['kind']!='manufactured mixed AMR':raise ValueError('actual native data require accepted physical kit')
        table,ab,keys,s,g,j,q,e,ident=ctx
        solver=BatchedEquilibrium(table,ab,keys,library=a.library,threads=a.threads,batch_rows=a.batch_rows,max_work_bytes=a.max_work_mib*1024**2)
        return solver,s,g,j,q,e,radius,ident
    begin=time.perf_counter();solver,s,g,j,q,e,radius,ident=_collect(comm,prepare)
    kit_seconds=max(comm.allgather(time.perf_counter()-begin))
    ident=dict(ident,library_sha256=sha256_file(a.library),python=sys.version.split()[0],numpy=np.__version__,mpi=MPI.Get_library_version().strip())
    r=solve_native_box(comm,a.stage,solver,s,g,j,q,e,radius,a.out,identity=ident,target_batch=a.target_batch,
        group_tile=a.group_tile,max_segments=a.max_segments,max_work_bytes=a.max_work_mib*1024**2,max_cache_bytes=a.max_cache_mib*1024**2,
        max_iterations=a.max_iterations,stop_after=a.stop_after,resume=a.resume,checkpoint_every=a.checkpoint_every)
    if comm.rank==0:
        _atomic_json(Path(a.out)/'LAUNCH.json',dict(kit_seconds=kit_seconds,total_seconds=time.perf_counter()-begin,platform=platform.platform(),argv=sys.argv))
        print('M12.11.7',r['status'],r['rows'],r['ranks'],r['iteration'],r['seconds'],flush=True)
    if r['status']=='NONCONVERGED':raise RuntimeError('nonconverged; checkpoint retained')

def compare(a):
    x,y=map(Path,(a.reference,a.candidate))
    m,n=(_manifest(p/'CHECKPOINT.json',SCHEMA) for p in (x,y))
    rx,ry=(json.loads((p/'REPORT.json').read_text()) for p in (x,y))
    if (rx['status']!='CONVERGED' or ry['status']!='CONVERGED' or m['signature']!=n['signature'] or m['rows']!=n['rows']
        or rx['signature']!=m['signature'] or ry['signature']!=n['signature'] or rx['iteration']!=m['iteration'] or ry['iteration']!=n['iteration']):raise ValueError('unmatched converged workloads')
    maxima={}
    if len(m['shards'])!=len(n['shards']):raise ValueError('chunk count')
    for u,v in zip(m['shards'],n['shards']):
        if u['range']!=v['range']:raise ValueError('chunk mismatch')
        d,e=_load_shard(x,u),_load_shard(y,v)
        for k in ('ids','temperature_K','hydrogen_density_cm3'):np.testing.assert_array_equal(d[k],e[k])
        for k in ('fractions','electron_density_cm3','ionic_columns_cm2','ray_absorbed_photon_reference_flux','ray_absorbed_energy_reference_flux'):
            np.testing.assert_allclose(d[k],e[k],rtol=1e-6,atol=2e-8 if k=='fractions' else 0)
            err=abs(d[k]-e[k]) if k=='fractions' else np.divide(abs(d[k]-e[k]),np.maximum(abs(d[k]),abs(e[k])),out=np.zeros_like(d[k]),where=np.maximum(abs(d[k]),abs(e[k]))>0)
            maxima[k]=max(maxima.get(k,0.),float(err.max(initial=0)))
    if rx['total_segments']!=ry['total_segments']:raise ValueError('segment count changed')
    speedup=rx['seconds']/ry['seconds']
    report=dict(status='PASS_MATCHED',rows=m['rows'],max_errors=maxima,ranks=[rx['ranks'],ry['ranks']],threads=[rx['threads'],ry['threads']],
        seconds=[rx['seconds'],ry['seconds']],speedup=speedup,rank_thread_efficiency=speedup*rx['ranks']*rx['threads']/(ry['ranks']*ry['threads']),
        peak_rank_rss_kib=[rx['max_rank_peak_rss_kib'],ry['max_rank_peak_rss_kib']],iterations=[rx['iteration'],ry['iteration']],
        note='Restart comparisons include replay and geometry rebuild; not matched uninterrupted speedups.')
    _atomic_json(Path(a.report),report);print(json.dumps(report))

def summary(a):
    runs=[json.loads((Path(p)/'REPORT.json').read_text()) for p in a.runs]
    if any(r['status']!='CONVERGED' for r in runs):raise ValueError('nonconverged scaling run')
    if a.kind=='strong' and len({r['signature'] for r in runs})!=1:raise ValueError('unmatched strong scaling')
    if a.kind=='strong' and len({(r['target_batch'],r['group_tile'],r['threads'],r['performed_iterations']) for r in runs})!=1:raise ValueError('unmatched controls/iterations')
    if a.kind=='weak' and len({(r['groups'],r['target_batch'],r['group_tile'],r['threads'],_digest(r['identity'])) for r in runs})!=1:raise ValueError('unmatched weak-scaling physical kit/controls')
    base=runs[0];out=[]
    for r in runs:
        c=[x['counters'] for x in r['rank_metrics']]
        t=[x['timers'] for x in r['rank_metrics']]
        out.append(dict(ranks=r['ranks'],threads=r['threads'],rows=r['rows'],levels=r['levels'],groups=r['groups'],iterations=r['iteration'],
            rows_per_rank=r['rows']/r['ranks'],segments_per_rank=r['total_segments']/r['ranks'],seconds=r['seconds'],
            relative_time=r['seconds']/base['seconds'],peak_rank_rss_kib=r['max_rank_peak_rss_kib'],
            logical_io_bytes={k:sum(v[k] for v in c) for k in c[0] if 'bytes' in k},
            slowest_rank_phase_seconds={k:max(v[k] for v in t) for k in t[0]}))
    _atomic_json(Path(a.report),dict(status='MEASURED',kind=a.kind,runs=out,note='Weak scaling uses different boxes; compare workload and iteration counts, not numerical equality. Logical I/O excludes OS cache and MPI wire overhead.'))
def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='cmd',required=True)
    for name,fn in [('fixture',fixture),('native',native)]:
        s=sub.add_parser(name);s.set_defaults(func=fn);s.add_argument('--out',required=True);s.add_argument('--chunk-rows',type=int,default=128)
        if name=='fixture':s.add_argument('--side',type=int,default=4)
        else:
            s.add_argument('--snapshot',required=True);s.add_argument('--inputs',required=True);s.add_argument('--start',type=int,nargs=3,default=[0,0,0]);s.add_argument('--shape',type=int,nargs=3,required=True)
            s.add_argument('--max-leaves',type=int,default=65536);s.add_argument('--scan-rows',type=int,default=32768)
    s=sub.add_parser('retained');s.set_defaults(func=retained);s.add_argument('--out',required=True);s.add_argument('--chunk-rows',type=int,default=8)
    r=sub.add_parser('run');r.set_defaults(func=run)
    for k in ('stage','library','out'):r.add_argument('--'+k,required=True)
    for k in ('inputs','atomic-root','resume'):r.add_argument('--'+k)
    for k,v in [('groups',128),('threads',1),('batch-rows',64),('target-batch',128),('group-tile',64),('max-segments',262144),('max-work-mib',512),('max-cache-mib',4096),('max-iterations',256),('checkpoint-every',0)]:
        r.add_argument('--'+k,type=int,default=v)
    r.add_argument('--stop-after',type=int);r.add_argument('--distance-pc',type=float,default=1000)
    c=sub.add_parser('compare');c.set_defaults(func=compare)
    for k in ('reference','candidate','report'):c.add_argument('--'+k,required=True)
    s=sub.add_parser('summary');s.set_defaults(func=summary);s.add_argument('--kind',choices=['strong','weak'],required=True);s.add_argument('--runs',nargs='+',required=True);s.add_argument('--report',required=True)
    a=p.parse_args();a.func(a)
if __name__=='__main__':
    try:main()
    except Exception:
        import traceback
        traceback.print_exc()
        if 'mpi4py.MPI' in sys.modules:
            from mpi4py import MPI
            if MPI.Is_initialized() and not MPI.Is_finalized() and MPI.COMM_WORLD.size>1:MPI.COMM_WORLD.Abort(1)
        raise SystemExit(1)
