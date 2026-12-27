#!/usr/bin/env python3
"""M12.11.4b complete-box 3D pilot and independent brute-force ray audit."""
import argparse,json,math
from pathlib import Path
import numpy as np
from chianti_tools.rt.amr_geometry import LeafMesh
from chianti_tools.rt.amr_rays import _slab
from chianti_tools.rt.amr_spatial_feedback import geometry,solve_spatial,SCHEMA
from chianti_tools.rt.amr_ownership import _lattice,open_catalog,iter_owned_chunks,_atomic_json,_digest,sha256_file,DTYPE
from chianti_tools.rt.amr_batched_equilibrium import BatchedEquilibrium,_write_npz
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.equilibrium import solve_equilibrium
from chianti_tools.rt.coupled import reaction_residual
from qualify_m12_11_2 import adaptive_fixture
from qualify_m12_11_4 import kit,manufactured,ACCEPT

def save(args,mesh,T,nh,info):
    origin=mesh.domain_left_cm+(mesh.domain_right_cm-mesh.domain_left_cm)*np.array([.013,.017,.021])
    _write_npz(Path(args.path),dict(ids=mesh.ids,levels=mesh.levels,indices=mesh.indices,left=mesh.domain_left_cm,right=mesh.domain_right_cm,
                    root=mesh.root_shape,T=T,nh=nh,origin=origin))
    _atomic_json(Path(args.report),dict(info,rows=len(T),levels=np.unique(mesh.levels).tolist(),sha256=sha256_file(args.path)))

def stage(args):
    if args.side not in (2,4,6,8) or not 0<args.length_cm<np.inf or not 0<args.density<np.inf:raise ValueError('fixture controls')
    rows,_=adaptive_fixture(args.side);levels,ix,_=_lattice(rows,np.zeros(3),np.ones(3),np.full(3,args.side),1)
    mesh=LeafMesh(np.zeros(3),np.full(3,args.length_cm),np.full(3,args.side),levels,ix,np.arange(len(rows)))
    T=np.full(len(rows),args.temperature);nh=rows['density_g_cm3']*args.density/3
    save(args,mesh,T,nh,dict(kind='manufactured resolved-child complete mixed-level cube',length_cm=args.length_cm,raw_row_identity=False))

def stage_native(args):
    import h5py
    from chianti_tools.synth.readers.blackholeweather import _header,_validate
    if not 2<=args.side<=8:raise ValueError('native cube side cap 8')
    n=args.side;m=open_catalog(args.catalog);accept=json.loads(ACCEPT.read_text())
    if m['database_sha256']!=accept['catalog_sha256'] or m['rows']!=32768 or m['max_level']!=0:raise ValueError('accepted catalog identity')
    if sha256_file(args.snapshot)!=m['source_sha256']:raise ValueError('snapshot identity')
    lo,hi,root=map(np.asarray,(m['left_cm'],m['right_cm'],m['root_shape']))
    width=(hi-lo)/root;payload=[]
    for _,ids,rows in iter_owned_chunks(args.catalog,m,0,1):
        lv,ix,_=_lattice(rows,lo,hi,root,0);ix=ix.astype(int)
        for gid,r,k in zip(ids,rows,ix):
            if np.all(k<n):payload.append((int(gid),r.copy(),k.copy()))
    if len(payload)!=n**3:raise ValueError('selected corner cube incomplete')
    payload.sort(key=lambda x:x[0]);ids=np.array([x[0] for x in payload]);raw=np.array([x[1] for x in payload],dtype=DTYPE);ix=np.array([x[2] for x in payload])
    mesh=LeafMesh(lo,lo+n*width,np.full(3,n),np.zeros(len(ids),int),ix,ids)
    # Full raw identity audit on selected rows only, original snapshot hash verified.
    with h5py.File(args.snapshot,'r') as f:
        hdr=_header(f)
        for i,gid in enumerate(ids):
            rr=np.asarray(f['members'].fields(DTYPE.names)[int(gid):int(gid)+1],dtype=DTYPE)
            _validate(rr,hdr)
            if rr.tobytes()!=raw[i:i+1].tobytes():raise ValueError('raw row mismatch')
    np.testing.assert_allclose(mesh.centers_cm,raw['source_center_cm'],rtol=2e-12)
    mass=json.loads((Path(args.inputs)/'prepared.json').read_text())['composition']['mass_per_hydrogen_g']
    save(args,mesh,raw['temperature_K'],raw['density_g_cm3']/mass,dict(kind='actual native complete corner subcube; artificial local point source',
        catalog_sha256=m['database_sha256'],source_sha256=m['source_sha256'],raw_row_identity=True,path_ids=ids.tolist()))

def settings(args):
    with np.load(args.path,allow_pickle=False) as z:
        mesh=LeafMesh(z['left'],z['right'],z['root'],z['levels'],z['indices'],z['ids']);T=z['T'];nh=z['nh'];origin=z['origin']
    if args.inputs:
        ctx=kit(args);radius=args.distance_pc*3.0856775814913673e18
    else:
        ctx=manufactured();radius=float(np.max(mesh.domain_right_cm-mesh.domain_left_cm))
    table,ab,keys,s,g,j,q,e,ident=ctx
    ident=dict(ident,kind_3d='local controlled point source, inverse-square dilution',path_sha256=sha256_file(args.path))
    solver=BatchedEquilibrium(table,ab,keys,library=args.library,threads=args.threads,batch_rows=args.batch_rows)
    return mesh,origin,T,nh,solver,s,g,j,q,e,radius,ident

def run(args):
    from mpi4py import MPI
    *inputs,ident=settings(args)
    r=solve_spatial(MPI.COMM_WORLD,*inputs,args.out,identity=ident,group_tile=args.group_tile,target_batch=args.target_batch,
        stop_after=args.stop_after,resume=args.resume,max_iterations=args.max_iterations)
    if MPI.COMM_WORLD.rank==0:print(json.dumps({k:v for k,v in r.items() if k!='history'},indent=2))
    if r['status']=='NONCONVERGED':raise RuntimeError('nonconverged; checkpoint retained')

def read(root):
    p=Path(root);m=json.loads((p/'CHECKPOINT.json').read_text());r=json.loads((p/'REPORT.json').read_text())
    if m['schema']!=SCHEMA or m['signature']!=r['signature'] or m['sha256']!=_digest({k:v for k,v in m.items() if k!='sha256'}):raise ValueError('checkpoint')
    fields={};pos=0
    for sh in m['shards']:
        a,b=sh['range'];x=p/sh['file']
        if a!=pos or a>=b or sha256_file(x)!=sh['sha256']:raise ValueError('shard identity')
        pos=b
        with np.load(x,allow_pickle=False) as z:
            for k in z.files:fields.setdefault(k,[]).append(z[k])
    if pos!=m['rows']:raise ValueError('checkpoint cover')
    return r,{k:np.concatenate(v) for k,v in fields.items()}

def verify(args):
    mesh,origin,T,nh,solver,s,g,j,q,e,radius,ident=settings(args)
    report,z=read(args.run);rays,rr=geometry(mesh,origin)
    if report['status']!='CONVERGED' or report['identity']!=ident:raise ValueError('run identity')
    np.testing.assert_array_equal(z['ids'],mesh.ids);np.testing.assert_array_equal(z['temperature_K'],T);np.testing.assert_array_equal(z['hydrogen_density_cm3'],nh)
    f=z['fractions'];ab=np.repeat(solver.ab,np.diff(WARM_LAYOUT.offsets));density=nh[:,None]*ab*f
    ne=z['electron_density_cm3'];charge=ab*np.concatenate([np.arange(x+1) for x in WARM_LAYOUT.atomic_numbers])
    np.testing.assert_allclose(ne,nh*(f@charge),rtol=2e-10,atol=0)
    maxcol=maxf=maxne=maxres=maxq=maxe=0.;segments=0
    for i,ray in enumerate(rays):
        # Independent all-box slab intersections and ordered segment absorption:
        hits=[]
        for k,(lo,hi) in enumerate(zip(mesh.left_cm,mesh.right_cm)):
            h=_slab(lo,hi,ray)
            if h is not None:hits.append((*h,k))
        hits.sort();end=0.;col=np.zeros(solver.ns);qout=q.copy();eout=e.copy();aq=np.zeros_like(q);ae=np.zeros_like(e)
        for a,b,k in hits:
            if abs(a-end)>2e-12*rr[i] or b<=a:raise ValueError('independent path gap')
            end=b;dc=(b-a)*density[k];col+=dc;t=dc@s
            loss=-np.expm1(-t);aq+=qout*loss;ae+=eout*loss;qout*=np.exp(-t);eout*=np.exp(-t)
        if abs(end-rr[i])>2e-12*rr[i]:raise ValueError('independent incomplete path')
        segments+=len(hits)
        np.testing.assert_allclose(col,z['ionic_columns_cm2'][i],rtol=2e-12,atol=0)
        maxcol=max(maxcol,float(np.max(np.divide(abs(col-z['ionic_columns_cm2'][i]),col,out=np.zeros_like(col),where=col>0))))
        np.testing.assert_allclose(qout+aq,q,rtol=2e-12,atol=0);np.testing.assert_allclose(eout+ae,e,rtol=2e-12,atol=0)
        maxq=max(maxq,float(np.max(np.divide(abs(qout+aq-q),q,out=np.zeros_like(q),where=q>0))))
        maxe=max(maxe,float(np.max(np.divide(abs(eout+ae-e),e,out=np.zeros_like(e),where=e>0))))
        np.testing.assert_allclose(aq.sum(),z['ray_absorbed_photon_reference_flux'][i],rtol=2e-12,atol=2e-12*q.sum())
        np.testing.assert_allclose(ae.sum(),z['ray_absorbed_energy_reference_flux'][i],rtol=2e-12,atol=2e-12*e.sum())
        phi=qout*(radius/rr[i])**2;photo=(g@phi)[None,:];jr=(j@phi)[None,:]
        c,re=solver.table.evaluate_balance(T[i:i+1])
        eq=solve_equilibrium(WARM_LAYOUT,T[i:i+1],nh[i:i+1],solver.ab,c,re,photoionization_s=photo,
            upward_jumps=solver.jumps,jump_rates_s=jr,library=args.library,tolerance=1e-13)
        st=PlasmaState(WARM_LAYOUT,T[i:i+1],nh[i:i+1],solver.ab,f[i:i+1]);res=reaction_residual(st,ne[i:i+1],c,re,photo,solver.jumps,jr,(),np.empty((1,0)))
        maxres=max(maxres,float(res[0]));maxf=max(maxf,float(np.max(abs(eq.state.fractions-f[i]))));maxne=max(maxne,float(abs(eq.electron_density_cm3[0]-ne[i])/max(ne[i],eq.electron_density_cm3[0])))
    if maxres>1.001e-8 or maxf>1.001e-8 or maxne>1e-6 or segments!=report['total_segments']:raise ValueError('independent stationary solution/geometry')
    d=dict(status='PASS_3D_REFERENCE',rows=len(T),segments=segments,max_column_relative_error=maxcol,max_fixed_point_defect=maxf,max_independent_stationarity=maxres,max_relative_ne_difference=maxne,max_photon_closure=maxq,max_energy_closure=maxe,exact_raw_temperature_density=True)
    _atomic_json(Path(args.report),d);print(d)

def compare(args):
    a,x=read(args.reference);b,y=read(args.candidate)
    if a['status']!='CONVERGED' or b['status']!='CONVERGED' or a['signature']!=b['signature']:raise ValueError('comparison identity')
    for k in ('ids','temperature_K','hydrogen_density_cm3'):np.testing.assert_array_equal(x[k],y[k])
    np.testing.assert_allclose(x['fractions'],y['fractions'],rtol=1e-6,atol=2e-8)
    np.testing.assert_allclose(x['electron_density_cm3'],y['electron_density_cm3'],rtol=1e-6,atol=0)
    np.testing.assert_allclose(x['ionic_columns_cm2'],y['ionic_columns_cm2'],rtol=1e-6,atol=0)
    d=dict(status='PASS',rows=a['rows'],iterations=[a['iteration'],b['iteration']],max_fraction_difference=float(np.max(abs(x['fractions']-y['fractions']))),max_relative_ne_difference=float(np.max(abs(x['electron_density_cm3']-y['electron_density_cm3'])/np.maximum(x['electron_density_cm3'],y['electron_density_cm3']))))
    _atomic_json(Path(args.report),d);print(d)

def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='cmd',required=True)
    s=sub.add_parser('stage');s.set_defaults(func=stage);s.add_argument('--path',required=True);s.add_argument('--report',required=True)
    s.add_argument('--side',type=int,default=2);s.add_argument('--length-cm',type=float,default=1e19);s.add_argument('--density',type=float,default=1.);s.add_argument('--temperature',type=float,default=1e4)
    n=sub.add_parser('stage-native');n.set_defaults(func=stage_native)
    for k in ('catalog','snapshot','inputs','path','report'):n.add_argument('--'+k,required=True)
    n.add_argument('--side',type=int,default=4)
    for name,fn in [('run',run),('verify',verify)]:
        r=sub.add_parser(name);r.set_defaults(func=fn)
        for k in ('path','library'):r.add_argument('--'+k,required=True)
        r.add_argument('--inputs');r.add_argument('--atomic-root');r.add_argument('--groups',type=int,default=128);r.add_argument('--distance-pc',type=float,default=1000)
        r.add_argument('--threads',type=int,default=1);r.add_argument('--batch-rows',type=int,default=16)
        if name=='run':
            r.add_argument('--out',required=True);r.add_argument('--group-tile',type=int,default=64);r.add_argument('--target-batch',type=int,default=32);r.add_argument('--stop-after',type=int);r.add_argument('--resume');r.add_argument('--max-iterations',type=int,default=256)
        else:r.add_argument('--run',required=True);r.add_argument('--report',required=True)
    c=sub.add_parser('compare');c.set_defaults(func=compare)
    for k in ('reference','candidate','report'):c.add_argument('--'+k,required=True)
    a=p.parse_args();a.func(a)
if __name__=='__main__':main()
