#!/usr/bin/env python3
"""Focused intrinsic full-33 line regression at frozen A128/U8/g512 shielding.

No snapshots, shielding iteration, PPV deposition or previous campaigns.
Rank-local phase batches; archive luminosity and disjoint geometric coverage.
"""
import argparse,csv,json,time
from pathlib import Path
import numpy as np
from mpi4py import MPI
import run_m12_10_2 as prev
from prepare_inputs import manifest,verify_inputs,sha
from line_coefficients import recipe,verify_xray
from extended_coverage import Recovery,bound_model,sxvi_nodes,sample_bound
from extended_integration import source_extension_nodes
from atomic_recovery import TargetRecovery,TargetResidual,target_samples,transition_review
from chianti_tools.rt.bhw_atomic_recovery import COEFFICIENT_PATHS,midpoint_interpolation
from chianti_tools.rt.bhw_bound_free import PreparedBoundFreeBranches
from chianti_tools.rt.bhw_adaptive_shielding import dyadic_mesh,row_locator,ray_tau
from chianti_tools.rt.bhw_emission_refinement import validate_partition,source_mask
from chianti_tools.rt.bhw_amr_workstation import check_moments
from chianti_tools.rt.state import PlasmaState,RadiationField
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED
from chianti_tools.rt.equilibrium import solve_equilibrium
from chianti_tools.rt.coupled import reaction_residual
from chianti_tools.rt.bhw_prepare import require

ROOT=Path(__file__).resolve().parents[2]
FROZEN=ROOT/'frozen-references/v0.6.10-M12.10.4'
EARLY=ROOT/'frozen-references/v0.6.9-M12.9.7'

def read(p):return json.loads(p.read_text())

def csv_rows(path,names):
    with path.open() as s:r=list(csv.DictReader(s))
    require([x['line'] for x in r]==list(names),'frozen 33-line order')
    return {x['line']:x for x in r}

def main(comm):
    start=time.monotonic();rank=comm.rank
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('inputs','emission-reference','bound-free-run','chianti-root','atomic-root','library','out-dir'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--native-rays',action='store_true',help='M12.10.7 optional aligned ray backend')
    p.add_argument('--fused-rays',action='store_true',help='M12.10.7a rates-only fused direct transport')
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--ray-cache-dir',type=Path)
    a=p.parse_args()
    if a.fused_rays:a.native_rays=True
    require(1<=a.threads<=1024 and (a.native_rays or (a.threads==1 and a.ray_cache_dir is None)),'native thread/cache controls')
    paths=(a.inputs,a.emission_reference,a.bound_free_run,a.chianti_root,a.atomic_root,a.library)
    out=a.out_dir.resolve()
    require(not any(out.is_relative_to(x.resolve()) or x.resolve().is_relative_to(out) for x in paths),'independent output')
    if a.ray_cache_dir is not None:
        require(not any(a.ray_cache_dir.resolve().is_relative_to(x.resolve()) for x in paths[:-1]),'cache must not modify accepted inputs')
    meta=manifest()['physical_input_metadata']
    dom=prev.refdriver.domain_from(read(a.inputs/'prepared.json'),read(a.inputs/'illumination.json'))
    sedpath=ROOT/'examples/sed/pg1211_spectrum.dat'
    if rank==0:
        bf=a.bound_free_run;em=a.emission_reference
        r=read(bf/'REPORT.json');ident=r['identity']
        require(sha(bf/'REPORT.json')==sha(FROZEN/'m12_10_4-ten-element/REPORT.json'),'frozen shielding report')
        require(sha(bf/'final/state.npz')==r['state_sha256'] and sha(bf/'diagnostics.npz')==r['diagnostics_sha256'],'frozen shielding payload')
        require(sha(em/'REPORT.json')==ident['emission_report_sha256'] and sha(em/'geometry.npz')==ident['emission_geometry_sha256'],'frozen emission geometry')
        require(verify_inputs(a.inputs)==ident['input_manifest'] and sha(sedpath)==ident['sed_sha256'],'input identity')
        mf=a.atomic_root/'RESTORED-DATA-SHA256.json'
        require(sha(mf)==manifest()['restored_manifest_sha256'] and all(sha(a.atomic_root/k)==v['sha256'] for k,v in read(mf)['files'].items()),'restored atomic data')
        verify_xray(a.chianti_root,recipe())
        tr=transition_review(a.chianti_root,recipe())
        with np.load(em/'geometry.npz',allow_pickle=False) as z:
            side,ids,q,nuclear,total=[z[k] for k in ('side','ids','phase_moments','nuclear_excluded','native_totals')]
        validate_partition(side,ids);check_moments(q.sum(0),total)
        require(len(ids)==131069,'accepted A128')
        np.testing.assert_array_equal(nuclear,source_mask(side,ids,dom,32))
        with np.load(bf/'final/state.npz',allow_pickle=False) as z:
            ss,si,T,nh,f=[z[k] for k in ('side','ids','temperature_K','hydrogen_density_cm3','fractions')]
        with np.load(bf/'diagnostics.npz',allow_pickle=False) as z:
            edges=z['energy_edges_eV']
            for v,k in ((T,'temperature_K'),(nh,'hydrogen_density_cm3'),(f,'fractions')):np.testing.assert_array_equal(v,z[k])
        require(len(si)==512 and np.all(ss==8) and len(edges)==935,'frozen U8/g512')
        try:
            out.mkdir(parents=True,exist_ok=False)
        except FileExistsError as exc:
            raise FileExistsError(f"Output already exists: {out}. Use a fresh --out-dir and log; existing scientific results will not be overwritten.") from exc
        sx=sxvi_nodes(a.chianti_root);sources=source_extension_nodes(a.chianti_root,bound_model,sample_bound)
        grids=target_samples(a.chianti_root,sx)
        sm={}
        for label,(grid,values) in grids.items():
            sm[label]=[]
            for v in values.T:
                _,good,err=midpoint_interpolation(grid,grid,v)
                sm[label].append(dict(intervals=len(good),accepted=int(good.sum()),max_accepted_midpoint_error=float(err[good].max(initial=0))))
        np.savez_compressed(out/'target_samples.npz',**{label+'_'+key:x for label,(g,v) in grids.items() for key,x in [('T_K',g),('coefficient',v)]})
        prev.dump(out/'atomic_review.json',dict(transitions=tr,samples=sm,relativistic_total_promoted=False,
            relativistic_reason='frozen kernels provide finite-window diagnostics; no complete qualified target-ion relativistic rates in accepted inputs'))
        payload=(side,ids,q,nuclear,ss,si,T,nh,f,edges,sx,sources,grids)
    else:payload=None
    side,ids,q,nuclear,ss,si,T,nh,f,edges,sx,sources,grids=comm.bcast(payload,root=0)
    b=prev.refdriver.rates(a.inputs,a.atomic_root)
    model=prev.refdriver.Lines(a.inputs,a.chianti_root,b)
    require(model.names==meta['line_names'],'line inventory')
    st=PlasmaState(b.lay,T,nh,b.ab,f);mesh=dyadic_mesh(dom,ss,si);loc=row_locator(ss,si,8)
    prep=PreparedBoundFreeBranches(a.atomic_root,b.lay,EnergyGrid(edges),library=a.library,allow_missing_auger_single=True)
    np.testing.assert_array_equal(prep.grid.edges_eV,edges)
    src=prep.grid.bin(SED.from_shape(sedpath,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45))
    # Match the accepted baseline's exact branch provider and arithmetic.
    from chianti_tools.rt.auger import AugerProbabilities
    from chianti_tools.rt.spectral import PhotoCrossSections
    branch=AugerProbabilities(a.atomic_root/'auger/table2').kernels(PhotoCrossSections(a.atomic_root),b.lay,prep.grid,missing="single",library=a.library)
    old=Recovery(model,sx);old.source_nodes=sources
    new=TargetRecovery(model,sx,sources,grids)
    residual=TargetResidual(a.atomic_root,model.cie,b.lay,b.ab,b.rt)
    idx=np.arange(rank,len(ids),comm.size)
    cent=np.empty((len(ids),3))
    for n in np.unique(side):
        mask=side==n;cent[mask]=dom.center(ids[mask],int(n))
    vol=q[:,:,0];mass=q[:,:,1]
    temp=np.divide(q[:,:,2],mass,out=np.ones_like(mass),where=mass>0)
    dens=np.divide(mass,vol,out=np.zeros_like(mass),where=vol>0)/dom.mass_per_H
    # phase x line x coefficient path. Separate nonexclusive population tags.
    pow0=np.zeros((3,33));cov0=pow0.copy();ap0=pow0.copy();endpoint0=pow0.copy();endpointv0=pow0.copy()
    power=np.zeros((3,33,len(COEFFICIENT_PATHS)));volume=power.copy()
    population=np.zeros((3,33,4));population_volume=population.copy()
    tag_names=('warm_PIE','residual_table','residual_approximate_population','residual_mixed_Fe')
    err=station=re=0.
    if a.native_rays:
        from chianti_tools.rt.amr_native import build_ray_cache,SparseOpacity,iter_transport
        from chianti_tools.rt.bhw_adaptive_shielding import ion_density
        warm=idx[(vol[idx,1]>0)&~nuclear[idx]]
        cache=build_ray_cache(loc,dom.left,dom.right,dom.source,cent[warm],len(si),threads=a.threads,
                              library=a.library,cache_dir=a.ray_cache_dir)
        if a.fused_rays:
            from chianti_tools.rt.amr_fused import FusedTransport,PreparedBalance,PreparedResidual
            areas=4*np.pi*np.sum((cent[warm]-dom.source)**2,axis=1)
            fused=FusedTransport(cache,prep.energy.opacity.sigma_cm2,np.concatenate((branch.adjacent_sigma_cm2,branch.jump_sigma_cm2)),src,areas,library=a.library,threads=a.threads,batch_size=128)
            require(fused.batch_size==128,'fused batch budget for BHW')
            balance=PreparedBalance(b.rt,library=a.library,threads=a.threads)
            res_kernel=PreparedResidual(b.lay,branch.upward_jumps,library=a.library,threads=a.threads)
            transport=fused.iter_batches(ion_density(st))
        else:
            sparse=SparseOpacity.from_dense(prep.energy.opacity.sigma_cm2)
            transport=iter_transport(cache,ion_density(st),sparse,threads=a.threads,library=a.library,batch_size=128)
        re=cache.max_length_error
    for phase in range(3):
        use=idx[(vol[idx,phase]>0)&~nuclear[idx]]
        for i in range(0,len(use),128):
            l=use[i:i+128];tt=temp[l,phase];nn=dens[l,phase];vv=vol[l,phase]
            mixed=np.zeros(len(l),bool)
            if phase==1:
                if a.fused_rays:
                    c,r=balance.evaluate_balance(tt)
                    sl,rate,closure,_=next(transport)
                    require(sl.start==i and sl.stop==i+len(l),'fused ray ownership')
                    adj,jump=rate[:,:b.lay.nstages],rate[:,b.lay.nstages:]
                else:
                    c,r=b.rt.evaluate_balance(tt)
                    if a.native_rays:
                        sl,_,tau=next(transport)
                        require(sl.start==i and sl.stop==i+len(l),'native ray ownership')
                    else:
                        tau,e=ray_tau(loc,mesh,dom.source,cent[l],st,prep.energy.opacity);re=max(re,e)
                    atten=np.exp(-tau)
                    area=4*np.pi*np.sum((cent[l]-dom.source)**2,axis=1)
                    rf=RadiationField(src.grid.edges_eV,atten*src.photon_rate_s/area[:,None],atten*src.luminosity_erg_s/area[:,None])
                    adj,jump=branch.rates(rf,library=a.library,threads=a.threads)
                eq=solve_equilibrium(b.lay,tt,nn,b.ab,c,r,photoionization_s=adj,upward_jumps=branch.upward_jumps,jump_rates_s=jump,library=a.library,threads=a.threads)
                ff,ne=eq.state.fractions,eq.electron_density_cm3
                err=max(err,float(np.max(eq.relative_charge_error)))
                if a.fused_rays:station=max(station,float(np.max(res_kernel.evaluate(ff,ne,c,r,adj,jump))))
                else:station=max(station,float(np.max(reaction_residual(eq.state,ne,c,r,adj,branch.upward_jumps,jump,(),np.empty((len(tt),0))))))
                gf,ge=ff,ne
                tags=np.zeros(len(l),int)
            else:
                ff,ne=residual.evaluate(tt,nn);gf,ge,mixed=residual.update(tt,nn,ff)
                tags=np.where((tt<model.cie.bounds[0])|(tt>model.cie.bounds[1]),2,1)
                tags[tt>1e9]=2;tags[mixed]=3
            d=model.evaluate(tt,nn,ne,ff,vv,hot=phase!=1)
            x,k=old.evaluate(tt,nn,ne,ff,vv,d['known'])
            pow0[phase]+=(d['power']+x).sum(0);cov0[phase]+=(vv[:,None]*(d['known']|k)).sum(0);ap0[phase]+=x.sum(0)
            endpoint=k&~old.last_source
            endpoint0[phase]+=(x*endpoint).sum(0);endpointv0[phase]+=(vv[:,None]*endpoint).sum(0)
            e=model.evaluate(tt,nn,ge,gf,vv,hot=phase!=1) if mixed.any() else d
            y,h,code=new.evaluate(tt,nn,ge,gf,vv,e['known'])
            pnew=e['power']+y
            require(np.array_equal(code>0,e['known']|h),'coefficient path closure')
            for j in range(len(COEFFICIENT_PATHS)):
                m=code==j;power[phase,:,j]+=(pnew*m).sum(0);volume[phase,:,j]+=(vv[:,None]*m).sum(0)
            for j in range(len(tag_names)):
                m=tags==j;population[phase,:,j]+=pnew[m].sum(0)
                population_volume[phase,:,j]+=(vv[m,None]*(code[m]>0)).sum(0)
        if rank==0:print('M12.10.6 phase',phase,'complete',flush=True)
    gathered=comm.gather((pow0,cov0,ap0,power,volume,population,population_volume,err,station,re,residual.iron.audit(),endpoint0,endpointv0,fused.owned_bytes+balance.owned_bytes if a.fused_rays else 0),root=0)
    if rank:return
    oldp,oldv,olda,pwr,vo,pop,popv=[np.sum([x[j] for x in gathered],axis=0) for j in range(7)]
    errors=[max(x[j] for x in gathered) for j in (7,8,9)]
    ep0,ev0=[np.sum([x[j] for x in gathered],axis=0) for j in (11,12)]
    require(errors[0]<=1e-7 and errors[1]<=1e-7 and errors[2]<=2e-12,'warm and ray closure')
    eligible=vol[~nuclear].sum(0)
    np.testing.assert_allclose(vo.sum(2),np.broadcast_to(eligible[:,None],(3,33)),rtol=2e-12,atol=0)
    np.testing.assert_allclose(pwr.sum(2),pop.sum(2),rtol=2e-12,atol=0)
    np.testing.assert_allclose(vo[:,:,1:].sum(2),popv.sum(2),rtol=2e-12,atol=0)
    current=FROZEN/'m12_10_4-render/selected_line_spectrum.csv'
    older=EARLY/'m12_9_7-bhw64-adaptive/selected_line_spectrum.csv'
    uniform=EARLY/'m12_9_7-bhw64-uniform/selected_line_spectrum.csv'
    f0=csv_rows(current,model.names);f9=csv_rows(older,model.names);fu=csv_rows(uniform,model.names)
    geom=float(np.prod(dom.right-dom.left))
    base=oldp.sum(0);known=oldv.sum(0)/geom;approx=olda.sum(0)
    # Match the frozen baseline, not an arbitrary luminosity target for new physics.
    for actual,col,tol in ((base,'intrinsic_erg_s',1e-7),(known,'known_geometric_fraction',2e-10),(approx,'approximate_recovery_erg_s',1e-7)):
        ref=np.array([float(f0[n][col]) for n in model.names])
        np.testing.assert_allclose(actual,ref,rtol=tol,atol=0,err_msg='frozen '+col)
    if a.native_rays:
        frozen=ROOT/'frozen-references/v0.6.10-M12.10.6/recovery_ledger.npz'
        require(sha(frozen)==read(frozen.parent/'SHA256SUMS.json')['recovery_ledger.npz'],'frozen M12.10.6 ledger identity')
        with np.load(frozen,allow_pickle=False) as saved:
            np.testing.assert_array_equal(saved['line_names'],model.names)
            for k,x in (('power',pwr),('population_power',pop),('baseline_power',oldp),('baseline_extra',olda)):
                np.testing.assert_allclose(x,saved[k],rtol=1e-7,atol=0,err_msg='native frozen '+k)
            for k,x in (('volume',vo),('population_known_volume',popv),('baseline_known_volume',oldv)):
                np.testing.assert_allclose(x,saved[k],rtol=2e-10,atol=0,err_msg='native frozen '+k)
    np.savez_compressed(out/'recovery_ledger.npz',line_names=model.names,phase_names=['cold','warm','hot'],
        coefficient_paths=COEFFICIENT_PATHS,population_paths=tag_names,baseline_power=oldp,baseline_known_volume=oldv,baseline_extra=olda,baseline_endpoint_power=ep0,baseline_endpoint_volume=ev0,
        power=pwr,volume=vo,population_power=pop,population_known_volume=popv,eligible_volume=eligible,geometry_volume=geom)
    rows=[]
    for j,n in enumerate(model.names):
        pw=pwr[:,j].sum(0);vv=vo[:,j].sum(0)
        row=dict(line=n,wavelength_A=meta['wavelength_A'][j],v069_adaptive_intrinsic_erg_s=float(f9[n]['intrinsic_erg_s']),v069_uniform_intrinsic_erg_s=float(fu[n]['intrinsic_erg_s']),
            baseline_intrinsic_erg_s=base[j],candidate_intrinsic_erg_s=pw.sum(),baseline_approximate_recovery_erg_s=approx[j],baseline_endpoint_power_erg_s=ep0[:,j].sum(),baseline_endpoint_volume_fraction=ev0[:,j].sum()/geom,
            candidate_approximate_recovery_erg_s=pw[2:].sum(),baseline_known_geometric_fraction=known[j],
            candidate_known_geometric_fraction=vv[1:].sum()/geom,candidate_population_approximate_erg_s=pop[:,j,2:].sum())
        for k,label in enumerate(COEFFICIENT_PATHS):
            row[label+'_erg_s']=pw[k];row[label+'_volume_fraction']=vv[k]/geom
        rows.append(row)
    with (out/'line_comparison.csv').open('w') as file:
        w=csv.DictWriter(file,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    iron=gathered[0][10].copy();iron['rows']=sum(x[10]['rows'] for x in gathered);iron['max_log_flux_error']=max(x[10]['max_log_flux_error'] for x in gathered)
    target_use={n:dict(knot_model_volume_fraction=float(vo[:,j,4].sum()/geom),
        cold_actual_T_volume_fraction=float(vo[:,j,5].sum()/geom),
        old_endpoint_fraction=float(ev0[:,j].sum()/geom),candidate_endpoint_fraction=float(vo[:,j,2].sum()/geom),
        old_luminosity=float(base[j]),candidate_luminosity=float(pwr[:,j].sum()))
        for j,n in enumerate(model.names) if n.startswith(('SiXIV','SXVI','FeXXVI','NII','SII'))}
    prev.dump(out/'REPORT.json',dict(status='PASS_FOCUSED_REGRESSION',rank_count=comm.size,lines=33,
        frozen_baseline_sha256=sha(current),historical_reference_sha256=sha(older),historical_uniform_sha256=sha(uniform),shield_state_sha256=sha(a.bound_free_run/'final/state.npz'),
        geometry_sha256=sha(a.emission_reference/'geometry.npz'),warm_charge_error=errors[0],warm_stationarity=errors[1],ray_length_error=errors[2],
        mixed_iron=iron,target_usage=target_use,scientific_acceptance='PENDING_REVIEW',wall_seconds=time.monotonic()-start,ledger_sha256=sha(out/'recovery_ledger.npz'),
        ray_backend='native_fused' if a.fused_rays else ('native_dyadic' if a.native_rays else 'reference'),threads_per_rank=a.threads,
        fused_owned_bytes_max_rank=max(x[13] for x in gathered) if a.fused_rays else None,
        native_frozen_33_ledger_parity=bool(a.native_rays),
        scope='fixed shielding; intrinsic only; approximate coefficient and population ledgers are separate; no new quantum or relativistic qualification'))
    print('PASS M12.10.6 focused full-33 regression; review candidate changes before acceptance',flush=True)

if __name__=='__main__':
    try:main(MPI.COMM_WORLD)
    except Exception:
        import traceback
        traceback.print_exc();MPI.COMM_WORLD.Abort(1)
