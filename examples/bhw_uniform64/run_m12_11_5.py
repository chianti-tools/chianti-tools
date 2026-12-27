#!/usr/bin/env python3
"""M12.11.5 targeted four-line diagnostic on retained M12.10.8 geometries and shield."""
import argparse,csv,json,time,resource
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
from chianti_tools.rt.bhw_warm_sensitivity import LINES,parent_ids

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
    p.add_argument('--geometry',choices=('u64','a64','a128'),required=True)
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--ray-cache-dir',type=Path)
    p.add_argument('--matched-parent-list',type=Path,help='optional selected parents; warm-only, one common radiation field per parent')
    a=p.parse_args()
    a.fused_rays=a.native_rays=True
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
        require(r['status']=='PASS_M12108_SHIELD' and ident['seed_report_sha256']==sha(FROZEN/'m12_10_4-ten-element/REPORT.json') and ident['library_sha256']==sha(a.library),'shared integrated shielding receipt')
        require(sha(bf/'final/state.npz')==r['state_sha256'] and sha(bf/'diagnostics.npz')==r['diagnostics_sha256'],'frozen shielding payload')
        if a.geometry=='a128':
            frozen=read(FROZEN/'m12_10_4-ten-element/REPORT.json')['identity']
            geometry=em/'geometry.npz'
            require(sha(em/'REPORT.json')==frozen['emission_report_sha256'] and sha(geometry)==frozen['emission_geometry_sha256'],'frozen A128 geometry')
        else:
            geometry=bf/f'{a.geometry}_geometry.npz'
            require(sha(geometry)==ident[a.geometry+'_geometry_sha256'],'reconstructed geometry receipt')
        geometry_sha=sha(geometry)
        require(verify_inputs(a.inputs)==ident['input_manifest'] and sha(sedpath)==ident['sed_sha256'],'input identity')
        mf=a.atomic_root/'RESTORED-DATA-SHA256.json'
        require(sha(mf)==manifest()['restored_manifest_sha256'] and all(sha(a.atomic_root/k)==v['sha256'] for k,v in read(mf)['files'].items()),'restored atomic data')
        verify_xray(a.chianti_root,recipe())
        with np.load(geometry,allow_pickle=False) as z:
            side,ids,q,nuclear,total=[z[k] for k in ('side','ids','phase_moments','nuclear_excluded','native_totals')]
        validate_partition(side,ids);check_moments(q.sum(0),total)
        require(len(ids)==(262144 if a.geometry=='u64' else 131069),'accepted geometry inventory')
        np.testing.assert_array_equal(nuclear,source_mask(side,ids,dom,32))
        with np.load(bf/'final/state.npz',allow_pickle=False) as z:
            ss,si,T,nh,f=[z[k] for k in ('side','ids','temperature_K','hydrogen_density_cm3','fractions')]
        with np.load(bf/'diagnostics.npz',allow_pickle=False) as z:
            edges=z['energy_edges_eV']
            for v,k in ((T,'temperature_K'),(nh,'hydrogen_density_cm3'),(f,'fractions')):np.testing.assert_array_equal(v,z[k])
        require(len(si)>512 and len(edges)==935,'refined ten-element/g512 shielding')
        try:
            out.mkdir(parents=True,exist_ok=False)
        except FileExistsError as exc:
            raise FileExistsError(f"Output already exists: {out}. Use a fresh --out-dir and log; existing scientific results will not be overwritten.") from exc
        sx=sxvi_nodes(a.chianti_root);sources=source_extension_nodes(a.chianti_root,bound_model,sample_bound)
        grids=target_samples(a.chianti_root,sx)
        accepted=read(ROOT/'frozen-references/v0.6.10-M12.10.8'/('m12_10_8-'+a.geometry)/'REPORT.json')
        require(geometry_sha==accepted['geometry_sha256'] and sha(bf/'REPORT.json')==accepted['shield_report_sha256'] and sha(bf/'final/state.npz')==accepted['shield_state_sha256'],'exact prior geometry and radiation')
        receipt=dict(geometry=a.geometry,geometry_sha256=geometry_sha,shield_report_sha256=accepted['shield_report_sha256'],shield_state_sha256=accepted['shield_state_sha256'],source_mask_side=32,library_sha256=sha(a.library),input_manifest=ident['input_manifest'],sed_sha256=ident['sed_sha256'])
        payload=(side,ids,q,nuclear,ss,si,T,nh,f,edges,sx,sources,grids,receipt)
    else:payload=None
    side,ids,q,nuclear,ss,si,T,nh,f,edges,sx,sources,grids,receipt=comm.bcast(payload,root=0)
    b=prev.refdriver.rates(a.inputs,a.atomic_root)
    model=prev.refdriver.Lines(a.inputs,a.chianti_root,b)
    require(model.names==meta['line_names'],'line inventory')
    st=PlasmaState(b.lay,T,nh,b.ab,f);mesh=dyadic_mesh(dom,ss,si);loc=row_locator(ss,si,int(ss.max()))
    prep=PreparedBoundFreeBranches(a.atomic_root,b.lay,EnergyGrid(edges),library=a.library,allow_missing_auger_single=True)
    np.testing.assert_array_equal(prep.grid.edges_eV,edges)
    src=prep.grid.bin(SED.from_shape(sedpath,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45))
    # Match the accepted baseline's exact branch provider and arithmetic.
    from chianti_tools.rt.auger import AugerProbabilities
    from chianti_tools.rt.spectral import PhotoCrossSections
    branch=AugerProbabilities(a.atomic_root/'auger/table2').kernels(PhotoCrossSections(a.atomic_root),b.lay,prep.grid,missing="single",library=a.library)
    new=TargetRecovery(model,sx,sources,grids)
    residual=TargetResidual(a.atomic_root,model.cie,b.lay,b.ab,b.rt)
    idx=np.arange(rank,len(ids),comm.size)
    cent=np.empty((len(ids),3))
    for n in np.unique(side):
        mask=side==n;cent[mask]=dom.center(ids[mask],int(n))
    vol=q[:,:,0];mass=q[:,:,1]
    temp=np.divide(q[:,:,2],mass,out=np.ones_like(mass),where=mass>0)
    dens=np.divide(mass,vol,out=np.zeros_like(mass),where=vol>0)/dom.mass_per_H
    selected=np.array([model.names.index(n) for n in LINES])
    pp=np.zeros((len(idx),3,len(LINES)));cc=np.zeros(pp.shape,np.uint8)
    # Warm state only: no residual-CIE proxy interpreted as PIE.
    state=np.zeros((len(idx),8))
    eligible=np.where(nuclear[idx,None],0,vol[idx])
    parents=parent_ids(side,ids)
    select=np.ones(len(ids),bool)
    control=a.matched_parent_list is not None
    if control:
        selected_parents=np.asarray(read(a.matched_parent_list),dtype=np.int64)
        require(selected_parents.ndim==1 and len(selected_parents)>0 and len(selected_parents)<=160 and len(np.unique(selected_parents))==len(selected_parents) and np.all((selected_parents>=0)&(selected_parents<32**3)),'bounded hotspot parent list')
        select=np.isin(parents,selected_parents)
        require(not np.any(select&nuclear),'control parent must be outside source mask')
        cent[select]=dom.center(parents[select],32)
        receipt['matched_parent_sha256']=sha(a.matched_parent_list)
    # Record complete photo-rate vectors only for the bounded control rows.
    control_rows=idx[select[idx]&(vol[idx,1]>0)&~nuclear[idx]] if control else np.empty(0,np.int64)
    photo=np.empty((len(control_rows),b.lay.nstages+len(branch.upward_jumps)))

    err=station=re=0.
    if a.native_rays and np.any((vol[idx,1]>0)&~nuclear[idx]&select[idx]):
        from chianti_tools.rt.amr_native import build_ray_cache,SparseOpacity,iter_transport
        from chianti_tools.rt.bhw_adaptive_shielding import ion_density
        warm=idx[(vol[idx,1]>0)&~nuclear[idx]&select[idx]]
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
    for phase in ([1] if control else range(3)):
        use=idx[(vol[idx,phase]>0)&~nuclear[idx]&select[idx]]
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
            e=model.evaluate(tt,nn,ge,gf,vv,hot=phase!=1) if mixed.any() else d
            y,h,code=new.evaluate(tt,nn,ge,gf,vv,e['known'])
            require(np.array_equal(code>0,e['known']|h),'coefficient path closure')
            local=(l-rank)//comm.size
            pp[local,phase]=(e['power']+y)[:,selected]
            cc[local,phase]=code[:,selected]
            if phase==1:
                oi=b.lay.stage_index(8,2);fi=b.lay.stage_index(26,25);bare=b.lay.stage_index(26,26)
                if control:photo[i:i+len(l)]=np.concatenate((adj,jump),axis=1)
                state[local]=np.column_stack((tt,nn,ne,ff[:,oi],ff[:,fi],ff[:,bare],adj[:,oi],adj[:,fi]))
        if rank==0:print('M12.11.5 phase',phase,'complete',flush=True)
    require(err<=1e-7 and station<=1e-7 and re<=2e-12,'warm and ray closure')
    file=out/f'rank-{rank:04d}.npz'
    if control:
        k=(control_rows-rank)//comm.size
        np.savez_compressed(file,parent=parents[control_rows],side=side[control_rows],ids=ids[control_rows],volume=vol[control_rows,1],power=pp[k,1],code=cc[k,1],warm_state=state[k],photo_rates=photo,line_names=LINES)
    else:
        np.savez_compressed(file,side=side[idx],ids=ids[idx],parent=parent_ids(side[idx],ids[idx]),
                        eligible_volume=eligible,power=pp,code=cc,warm_state=state,
                        nuclear=nuclear[idx],line_names=LINES,coefficient_paths=COEFFICIENT_PATHS,
                        warm_columns=['T_K','nH_cm3','ne_cm3','f_O2','f_Fe25','f_Fe26','O2_photo_s','Fe25_photo_s'])
    local=dict(file=file.name,sha256=sha(file),rows=len(control_rows) if control else len(idx),rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,charge=err,stationarity=station,ray_length=re)
    reports=comm.gather(local,root=0)
    if rank==0:
        prev.dump(out/'REPORT.json',dict(status='PASS_MATCHED_PARENT_CONTROL' if control else 'PASS_TARGETED_REPLAY',identity=receipt,ranks=reports,rows=len(ids),
            seconds=time.monotonic()-start,scope='four target outputs, frozen shared shield and source mask, inherited evaluator internally uses existing coefficient inventory; no new full-33 maps, shielding or atomic qualification'))
        print('PASS_MATCHED_PARENT_CONTROL' if control else 'PASS_TARGETED_REPLAY',flush=True)

if __name__=='__main__':
    try:main(MPI.COMM_WORLD)
    except Exception:
        import traceback
        traceback.print_exc();MPI.COMM_WORLD.Abort(1)
