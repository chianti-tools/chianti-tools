#!/usr/bin/env python3
"""Scoped M12.11.4 ray-tube feedback qualification, no prior reruns."""
import argparse,json,math
from pathlib import Path
import numpy as np
from chianti_tools.rt.amr_ownership import open_catalog,iter_owned_chunks,_atomic_json,sha256_file
from chianti_tools.rt.amr_distributed_shielding import _mesh
from chianti_tools.rt.amr_geometry import LeafIndex
from chianti_tools.rt.amr_rays import Ray,trace_ray,_slab
from chianti_tools.rt.amr_batched_equilibrium import BatchedEquilibrium,_write_npz
from chianti_tools.rt.amr_opacity_feedback import solve_tube,validate_path,spectral_contract
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from qualify_m12_11_3 import load_inputs,fixture_table,AB,JUMPS

ROOT=Path(__file__).resolve().parents[2]
ACCEPT=ROOT/'frozen-references/v0.6.11-M12.11.3/ACCEPTANCE.json'

def kit(args):
    from chianti_tools.rt.bhw_illumination import CentralAGN
    from chianti_tools.rt.bhw_bound_free import PreparedBoundFreeBranches
    from chianti_tools.rt.spectral import PhotoCrossSections,MAX_ENERGY_EV
    from chianti_tools.rt.energy import EnergyGrid
    accept=json.loads(ACCEPT.read_text())
    f=json.loads((Path(args.inputs)/'prepared.json').read_text())
    table,ab,keys,_,ident,_,_=load_inputs(args.inputs,dict(source_sha256=f['snapshot_sha256']),'pie',args.atomic_root,True)
    if ident['input_hashes']!=accept['input_hashes']:raise ValueError('accepted input hashes')
    descriptor=json.loads((Path(args.inputs)/'illumination.json').read_text())['source']
    # Exact descriptor bytes authenticated above; integrated moments can
    # differ by platform last bits. Do not change the accepted descriptor.
    from chianti_tools.rt.sed import SED
    src=CentralAGN(SED(descriptor['energy_eV'],descriptor['luminosity_erg_s_eV'],descriptor['interpolation'],descriptor['sed_provenance']),
                   tuple(descriptor['position_pc']),descriptor['inner_radius_pc'],descriptor['label'],tuple(descriptor['normalization_band_eV']))
    reconstructed=src.descriptor()
    if {k:v for k,v in reconstructed.items() if k!='moments'}!={k:v for k,v in descriptor.items() if k!='moments'}:raise ValueError('source descriptor structure')
    for k,v in descriptor['moments'].items():np.testing.assert_allclose(reconstructed['moments'][k],v,rtol=2e-12,atol=0)
    data=PhotoCrossSections(args.atomic_root)
    lo=max(float(src.sed.energy_eV[0]),float(data.thresholds(WARM_LAYOUT,model='subshell').min()))
    hi=min(float(src.sed.energy_eV[-1]),MAX_ENERGY_EV)
    grid=EnergyGrid.logarithmic(lo,hi,args.groups,thresholds_eV=src.normalization_band_eV)
    prep=PreparedBoundFreeBranches(args.atomic_root,WARM_LAYOUT,grid,library=args.library,allow_missing_auger_single=True)
    grouped=prep.grid.bin(src.sed);br=prep.branches
    if tuple(br.upward_jumps)!=keys:raise ValueError('jump inventory differs from accepted kit')
    scale=1/(4*np.pi*(args.distance_pc*3.0856775814913673e18)**2)
    q=grouped.photon_rate_s*scale;e=grouped.luminosity_erg_s*scale
    identity=dict(kind='accepted physical rate and spectral providers; prescribed plane-parallel boundary flux',
                  input_hashes=ident['input_hashes'],source_sha256=ident['source_sha256'],
                  distance_pc=args.distance_pc,nominal_groups=args.groups,
                  energy_bounds_eV=[lo,hi],missing_auger_policy='accepted single',no_FS10=True,no_CX=True)
    return table,ab,keys,br.base.sigma_cm2,br.adjacent_sigma_cm2,br.jump_sigma_cm2,q,e,identity

def manufactured():
    table=fixture_table();ns=WARM_LAYOUT.nstages
    g=np.zeros((ns,3));j=np.zeros((len(JUMPS),3))
    for z in WARM_LAYOUT.atomic_numbers:
        a=WARM_LAYOUT.stage_index(z,0)
        g[a:a+z]=1e-18*np.array([1.,.2,.02])/(1+np.arange(z)[:,None])
    for k,(z,q,u) in enumerate(JUMPS):j[k]=g[WARM_LAYOUT.stage_index(z,q)]*.12
    s=g.copy()
    for k,(z,q,u) in enumerate(JUMPS):s[WARM_LAYOUT.stage_index(z,q)]+=j[k]
    photons=np.array([1e7,2e7,1e7]);energy=photons*np.array([20,100,1000])*1.602176634e-12
    return table,AB,JUMPS,s,g,j,photons,energy,dict(kind='manufactured; no atomic claim')

def stage(args):
    n=args.rows
    if not 4<=n<=4096 or n%2:raise ValueError('even pilot rows')
    # Dyadic nonuniform segments (one coarse for every two fine).
    widths=np.resize(np.array([2.,1.,1.,2.]),n)
    b=np.cumsum(widths)*args.column/(widths.sum()*args.density)
    a=np.r_[0.,b[:-1]]
    T=np.full(n,args.temperature);nh=np.full(n,args.density)
    path=validate_path(np.arange(n,dtype=np.int64),a,b,T,nh)
    _write_npz(Path(args.path),dict(zip(('ids','enter','leave','T','nh'),path)))
    _atomic_json(Path(args.report),dict(kind='manufactured dyadic chord fixture',rows=n,column_cm2=args.column,temperature_K=args.temperature,density_cm3=args.density,sha256=sha256_file(args.path)))

def stage_native(args):
    """Trace only the accepted catalog; select a contiguous boundary tube.
    Deliberately no inference of the real AGN field through missing geometry.
    """
    import h5py
    from chianti_tools.rt.amr_ownership import DTYPE
    from chianti_tools.synth.readers.blackholeweather import _header,_validate
    m=open_catalog(args.catalog)
    acc=json.loads(ACCEPT.read_text())
    if m['database_sha256']!=acc['catalog_sha256'] or m['rows']!=32768:raise ValueError('accepted native catalog identity')
    if sha256_file(args.snapshot)!=m['source_sha256']:raise ValueError('snapshot mismatch')
    desc=json.loads(Path(args.rays).read_text())[:3]
    rays=[Ray(**r) for r in desc]; hits=[[] for _ in rays]
    mass=json.loads((Path(args.inputs)/'prepared.json').read_text())['composition']['mass_per_hydrogen_g']
    for _,ids,rows in iter_owned_chunks(args.catalog,m,0,1):
        index=LeafIndex(_mesh(ids,rows,m))
        for i,ray in enumerate(rays):
            tr=trace_ray(index,ray)
            for gid,a,b,idx in zip(tr.ids,tr.enter_cm,tr.exit_cm,tr.rows):
                row=rows[idx]
                hits[i].append((int(gid),float(a),float(b),float(row['temperature_K']),float(row['density_g_cm3']/mass)))
    runs=[]
    for ray,entries in zip(rays,hits):
        end=ray.start_cm;run=[]
        for row in sorted(entries,key=lambda x:x[1]):
            if row[1]<end:raise ValueError('overlap')
            if row[1]!=end:break
            run.append(row);end=row[2]
        runs.append(run)
    best=max(range(len(runs)),key=lambda i:len(runs[i]));selected=runs[best][:args.rows]
    if not 4<=len(selected)<=64:raise ValueError('no multi-cell contiguous native boundary tube')
    ids,a,b,T,nh=map(np.asarray,zip(*selected));ids=ids.astype(np.int64)
    path=validate_path(ids,a,b,T,nh)
    # Independent raw native geometry audit, only selected raw rows read.
    ray=rays[best]
    with h5py.File(args.snapshot,'r') as f:
        hdr=_header(f)
        for i,gid in enumerate(ids):
            raw=np.asarray(f['members'].fields(DTYPE.names)[int(gid):int(gid)+1],dtype=DTYPE)
            _validate(raw,hdr);r=raw[0]
            c=r['source_center_cm'];w=r['source_width_cm']
            u,v=_slab(c-w*.5,c+w*.5,ray)
            np.testing.assert_allclose([u,v],[a[i],b[i]],rtol=2e-12,atol=2e-12*float(b[i]-a[i]))
            if r['temperature_K']!=T[i] or r['density_g_cm3']/mass!=nh[i]:raise ValueError('raw native state mismatch')
    _write_npz(Path(args.path),dict(zip(('ids','enter','leave','T','nh'),path)))
    _atomic_json(Path(args.report),dict(kind='actual BHW selected contiguous boundary tube; controlled incident field, NOT actual AGN attenuation',
        catalog_sha256=m['database_sha256'],source_sha256=m['source_sha256'],rows=len(ids),raw_row_identity=True,
        ray=desc[best],selected_enter_cm=float(a[0]),selected_stop_cm=float(b[-1]),unmodeled_remaining_cm=float(ray.stop_cm-b[-1]),
        path_ids=ids.tolist(),sha256=sha256_file(args.path)))

def settings(args):
    if args.inputs:
        if not args.atomic_root or not 16<=args.groups<=4096 or not math.isfinite(args.distance_pc) or args.distance_pc<=0:raise ValueError('physical input controls')
        ctx=kit(args)
    else:ctx=manufactured()
    table,ab,keys,s,g,j,q,e,ident=ctx
    with np.load(args.path,allow_pickle=False) as z:path=validate_path(*(z[k] for k in ('ids','enter','leave','T','nh')))
    solver=BatchedEquilibrium(table,ab,keys,library=args.library,threads=args.threads,batch_rows=args.batch_rows)
    ident=dict(ident,path_sha256=sha256_file(args.path))
    return path,solver,s,g,j,q,e,ident

def run(args):
    from mpi4py import MPI
    path,solver,s,g,j,q,e,ident=settings(args)
    r=solve_tube(MPI.COMM_WORLD,path,solver,s,g,j,q,e,args.out,identity=ident,damping=args.damping,
                tolerance=args.tolerance,max_iterations=args.max_iterations,group_tile=args.group_tile,
                resume=args.resume,stop_after=args.stop_after)
    if MPI.COMM_WORLD.rank==0:print(json.dumps({k:v for k,v in r.items() if k!='history'},indent=2))
    if r['status']=='NONCONVERGED':raise RuntimeError('feedback did not converge; checkpoint retained')

def read_state(root):
    p=Path(root);m=json.loads((p/'CHECKPOINT.json').read_text())
    from chianti_tools.rt.amr_ownership import _digest
    if m['sha256']!=_digest({k:v for k,v in m.items() if k!='sha256'}):raise ValueError('checkpoint manifest')
    ids=[];f=[];ne=[]
    for r in m['shards']:
        x=p/r['file']
        if sha256_file(x)!=r['sha256']:raise ValueError('checkpoint shard')
        with np.load(x,allow_pickle=False) as z:ids.extend(z['ids']);f.extend(z['fractions']);ne.extend(z['electron_density_cm3'])
    return np.asarray(ids),np.asarray(f),np.asarray(ne)

def compare(args):
    a,b=(json.loads((Path(p)/'REPORT.json').read_text()) for p in (args.reference,args.candidate))
    if a['status']!='CONVERGED' or b['status']!='CONVERGED' or a['signature']!=b['signature']:raise ValueError('incomparable results')
    ia,fa,na=read_state(args.reference);ib,fb,nb=read_state(args.candidate)
    np.testing.assert_array_equal(ia,ib)
    np.testing.assert_allclose(fa,fb,rtol=1e-6,atol=2e-8)
    np.testing.assert_allclose(na,nb,rtol=1e-6,atol=0)
    for key in ('photon_out','energy_out','photon_absorbed','energy_absorbed'):
        np.testing.assert_allclose(a[key],b[key],rtol=1e-6,atol=1e-30)
    d=dict(status='PASS',rows=len(ia),max_fraction_difference=float(np.max(abs(fa-fb))),
           max_relative_ne_difference=float(np.max(abs(na-nb)/np.maximum(na,nb))),iterations=[a['iteration'],b['iteration']])
    _atomic_json(Path(args.report),d);print(d)

def verify(args):
    """Independent causal serial sweep; one cell at a time, no MPI prefix or tiles."""
    path,solver,s,g,j,q,e,ident=settings(args);ids,a,b,T,nh=path
    s,g,j,q,e=spectral_contract(solver,s,g,j,q,e)
    # Upstream converged column, local self-shielding iterated independently.
    from chianti_tools.rt.equilibrium import solve_equilibrium
    from chianti_tools.rt.coupled import reaction_residual
    from chianti_tools.rt.state import PlasmaState
    ab=np.repeat(solver.ab,np.diff(WARM_LAYOUT.offsets));charge=ab*np.concatenate([np.arange(z+1) for z in WARM_LAYOUT.atomic_numbers])
    col=np.zeros(solver.ns);ref=[];refne=[];worst=0.;aq=np.zeros_like(q);ae=np.zeros_like(e);chord_q=[];chord_e=[]
    for i in range(len(ids)):
        c,r=solver.table.evaluate_balance(T[i:i+1])
        def solve(phi):
            return solve_equilibrium(WARM_LAYOUT,T[i:i+1],nh[i:i+1],solver.ab,c,r,photoionization_s=(g@phi)[None,:],
                    upward_jumps=solver.jumps,jump_rates_s=(j@phi)[None,:],library=args.library,tolerance=1e-13)
        f=solve(q*np.exp(-(col@s))).state.fractions[0]
        for _ in range(1000):
            density=nh[i]*ab*f*(b[i]-a[i]);phi=q*np.exp(-((col+.5*density)@s))
            eq=solve(phi);new=eq.state.fractions[0]
            st=PlasmaState(WARM_LAYOUT,T[i:i+1],nh[i:i+1],solver.ab,f[None,:]);ne=nh[i]*(f@charge)
            res=reaction_residual(st,np.array([ne]),c,r,(g@phi)[None,:],solver.jumps,(j@phi)[None,:],(),np.empty((1,0)))[0]
            if np.max(abs(new-f))<1e-10 and res<1e-10:break
            f=.5*f+.5*new
        else:raise RuntimeError('independent causal sweep failed')
        worst=max(worst,float(res));loss=np.exp(-(col@s))*(-np.expm1(-(density@s)))
        aq+=q*loss;ae+=e*loss;chord_q.append(float((q*loss).sum()));chord_e.append(float((e*loss).sum()));col+=density;ref.append(f);refne.append(ne)
    rid,actual,ne=read_state(args.run);np.testing.assert_array_equal(ids,rid)
    ref=np.asarray(ref);refne=np.asarray(refne)
    np.testing.assert_allclose(actual,ref,rtol=1e-6,atol=2e-8)
    np.testing.assert_allclose(ne,refne,rtol=1e-6,atol=0)
    # Verify raw state alignment and per-chord removal, not just exit totals.
    checkpoint=json.loads((Path(args.run)/'CHECKPOINT.json').read_text())
    cq=[];ce=[]
    for shard in checkpoint['shards']:
        lo,hi=shard['range']
        with np.load(Path(args.run)/shard['file'],allow_pickle=False) as z:
            np.testing.assert_array_equal(z['temperature_K'],T[lo:hi])
            np.testing.assert_array_equal(z['hydrogen_density_cm3'],nh[lo:hi])
            if np.any(z['rate_code']!=0):raise ValueError('rate support')
            cq.extend(z['absorbed_photons_per_cm2_s']);ce.extend(z['absorbed_energy_erg_cm2_s'])
    chord_q_error=float(np.max(abs(np.asarray(cq)-chord_q))/q.sum())
    chord_e_error=float(np.max(abs(np.asarray(ce)-chord_e))/e.sum())
    if max(chord_q_error,chord_e_error)>1e-7:raise ValueError('per-chord photon/energy removal')
    report=json.loads((Path(args.run)/'REPORT.json').read_text())
    if report['status']!='CONVERGED' or report['identity']!=ident:raise ValueError('run identity')
    for key,val in [('photon_out',np.sum(q*np.exp(-(col@s)))),('energy_out',np.sum(e*np.exp(-(col@s)))),('photon_absorbed',aq.sum()),('energy_absorbed',ae.sum())]:
        np.testing.assert_allclose(report[key],val,rtol=1e-6,atol=1e-30)
    out=dict(status='PASS_CAUSAL_REFERENCE',rows=len(ids),max_fraction_difference=float(np.max(abs(actual-ref))),
        max_relative_ne_difference=float(np.max(abs(ne-refne)/np.maximum(ne,refne))),max_independent_stationarity=worst,
        max_per_chord_photon_error_relative_incident=chord_q_error,max_per_chord_energy_error_relative_incident=chord_e_error,
        exact_raw_temperature_density=True,
        max_reference_photon_closure=float(np.max(np.divide(abs(q*np.exp(-(col@s))+aq-q),q,out=np.zeros_like(q),where=q>0))),
        max_reference_energy_closure=float(np.max(np.divide(abs(e*np.exp(-(col@s))+ae-e),e,out=np.zeros_like(e),where=e>0))))
    if max(out['max_reference_photon_closure'],out['max_reference_energy_closure'])>2e-12:raise ValueError('reference budgets')
    _atomic_json(Path(args.report),out);print(out)

def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='cmd',required=True)
    s=sub.add_parser('stage');s.add_argument('--path',required=True);s.add_argument('--report',required=True)
    s.add_argument('--rows',type=int,default=32);s.add_argument('--column',type=float,default=1e19);s.add_argument('--density',type=float,default=1.);s.add_argument('--temperature',type=float,default=1e4);s.set_defaults(func=stage)
    n=sub.add_parser('stage-native')
    for k in ('catalog','snapshot','inputs','rays','path','report'):n.add_argument('--'+k,required=True)
    n.add_argument('--rows',type=int,default=16);n.set_defaults(func=stage_native)
    for name,fn in [('run',run),('verify',verify)]:
        r=sub.add_parser(name);r.set_defaults(func=fn)
        for k in ('path','library'):r.add_argument('--'+k,required=True)
        r.add_argument('--inputs');r.add_argument('--atomic-root');r.add_argument('--groups',type=int,default=128)
        r.add_argument('--distance-pc',type=float,default=1000.);r.add_argument('--threads',type=int,default=1);r.add_argument('--batch-rows',type=int,default=16)
        if name=='run':
            r.add_argument('--out',required=True);r.add_argument('--damping',type=float,default=.7);r.add_argument('--tolerance',type=float,default=1e-8);r.add_argument('--max-iterations',type=int,default=256)
            r.add_argument('--group-tile',type=int,default=64);r.add_argument('--resume');r.add_argument('--stop-after',type=int)
        else:r.add_argument('--run',required=True);r.add_argument('--report',required=True)
    c=sub.add_parser('compare');c.set_defaults(func=compare)
    for k in ('reference','candidate','report'):c.add_argument('--'+k,required=True)
    a=p.parse_args();a.func(a)
if __name__=='__main__':main()
