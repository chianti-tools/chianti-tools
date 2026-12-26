#!/usr/bin/env python3
"""M12.10.8: shared independent adaptive ten-element direct shielding."""
import argparse,json,time,resource
from pathlib import Path
import numpy as np
from mpi4py import MPI
import run_m12_10_4 as bf
import run_m12_10_2 as prev
from prepare_inputs import manifest,verify_inputs,sha
from line_coefficients import verify_xray,recipe
from chianti_tools.rt.bhw_prepare import require
from chianti_tools.rt.bhw_bound_free import PreparedBoundFreeBranches,prepare_rates,fixed_population,chemistry
from chianti_tools.rt.bhw_adaptive_shielding import (dyadic_mesh,row_locator,moment_hierarchy,frontier_scores,refine_stage,child_density_factor,ray_tau)
from chianti_tools.rt.bhw_emission_refinement import stream_moments,shielding_digest,select_multilevel,source_mask,emissivity_gradients
from chianti_tools.rt.bhw_amr_workstation import restrict,check_moments
from chianti_tools.rt.amr_pie import solve_amr_pie
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.amr_spectral import FixedIonicState
from chianti_tools.rt.application_integration import native_center_tau
from chianti_tools.synth.readers.blackholeweather import iter_blackholeweather
ROOT=Path(__file__).resolve().parents[2]
FROZEN=ROOT/'frozen-references/v0.6.10-M12.10.4/m12_10_4-ten-element/REPORT.json'

def read(p):return json.loads(p.read_text())

def main(comm):
    start=time.monotonic();rank=comm.rank
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('snapshot','inputs','bound-free-run','uniform-reference','chianti-root','atomic-root','library','out-dir'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--shield-finest',type=int,choices=(16,32,64),default=32)
    p.add_argument('--shield-max-leaves',type=int,default=4096)
    p.add_argument('--tau-threshold',type=float,default=.02)
    p.add_argument('--front-threshold',type=float,default=.05)
    a=p.parse_args();out=a.out_dir.resolve()
    require(519<=a.shield_max_leaves<=min(8192,a.shield_finest**3),'bounded shield leaf budget (519..8192)')
    require(0<a.tau_threshold<=1 and 0<a.front_threshold<=1,'refinement thresholds')
    require(not any(out.is_relative_to(x.resolve()) or x.resolve().is_relative_to(out) for x in (a.snapshot,a.inputs,a.bound_free_run,a.uniform_reference,a.chianti_root,a.atomic_root,a.library)),'independent output')
    dom=prev.refdriver.domain_from(read(a.inputs/'prepared.json'),read(a.inputs/'illumination.json'))
    ref=manifest();sedpath=ROOT/'examples/sed/pg1211_spectrum.dat'
    if rank==0:
        old=read(a.bound_free_run/'REPORT.json')
        require(sha(a.bound_free_run/'REPORT.json')==sha(FROZEN),'frozen U8 report')
        require(sha(a.bound_free_run/'final/state.npz')==old['state_sha256'] and sha(a.bound_free_run/'diagnostics.npz')==old['diagnostics_sha256'],'frozen U8 payload')
        ident=old['identity'];require(verify_inputs(a.inputs)==ident['input_manifest'] and sha(a.snapshot)==ident['snapshot_sha256'] and sha(sedpath)==ident['sed_sha256'],'frozen physical identity')
        mf=a.atomic_root/'RESTORED-DATA-SHA256.json'
        require(sha(mf)==ref['restored_manifest_sha256'] and all(sha(a.atomic_root/k)==v['sha256'] for k,v in read(mf)['files'].items()),'restored atomic data')
        verify_xray(a.chianti_root,recipe())
        out.mkdir(parents=True,exist_ok=False)
        identity=dict(input_manifest=ident['input_manifest'],snapshot_sha256=ident['snapshot_sha256'],sed_sha256=ident['sed_sha256'],seed_report_sha256=sha(FROZEN),seed_state_sha256=old['state_sha256'],library_sha256=sha(a.library),source_sha256=sha(Path(__file__)))
        print('Stream conservative independent shield moments',flush=True)
        _,sm,total,count=stream_moments(iter_blackholeweather(a.snapshot,chunk_size=65536),dom,64)
        require(count==20447232,'native cell inventory')
        # Reconstruct both 64-finest emission meshes from the same native stream.
        # A64 uses the frozen actual emissivity-gradient maps, not a new proxy.
        rd=ROOT/'frozen-references/v0.6.10-M12.10.1'
        ur=read(rd/'m12_10_1-u64/REPORT.json');ar=read(rd/'m12_10_1-a64/REPORT.json')
        require(sha(a.uniform_reference/'REPORT.json')==sha(rd/'m12_10_1-u64/REPORT.json'),'frozen U64 reference')
        fields=[]
        for name in ('OIII_5007','SXV_z','FeXXVI_Lyalpha1'):
            file=a.uniform_reference/'maps'/f'{name}.npz'
            require(sha(file)==ar['emissivity_reference_maps_sha256'][name],'frozen emissivity gradient map')
            with np.load(file,allow_pickle=False) as z:fields.append(z['intrinsic_voxel_power'].ravel())
        grads=emissivity_gradients(np.asarray(fields),64,[32])
        for label,report,gradient in [('u64',ur,None),('a64',ar,grads)]:
            es,ei,eq=select_multilevel(sm,dom,report['geometry'],64,32,131072,report['refinement_weights'],gradient,32)
            require(len(ei)==report['emission_leaves'] and {str(int(n)):int((es==n).sum()) for n in np.unique(es)}==report['leaf_histogram'],'reconstructed reference mesh')
            np.savez_compressed(out/f'{label}_geometry.npz',side=es,ids=ei,phase_moments=eq,native_totals=total,nuclear_excluded=source_mask(es,ei,dom,32))
            identity[label+'_geometry_sha256']=sha(out/f'{label}_geometry.npz')
            del es,ei,eq
        n=64
        while n>a.shield_finest:sm=restrict(sm,n);n//=2
        grids=moment_hierarchy(sm,n)
        with np.load(a.bound_free_run/'final/state.npz',allow_pickle=False) as z:
            side,ids,q,T,nh,f,tau=[z[k] for k in ('side','ids','phase_moments','temperature_K','hydrogen_density_cm3','fractions','optical_depth')]
        with np.load(a.bound_free_run/'diagnostics.npz',allow_pickle=False) as z:edges=z['energy_edges_eV']
        require(len(ids)==512 and np.all(side==8) and len(edges)==935,'U8/g512 seed')
        check_moments(q.sum(0),total);t0,h0=prev.hydro(grids[8],dom);np.testing.assert_allclose(t0,T,rtol=2e-12,atol=0);np.testing.assert_allclose(h0,nh,rtol=2e-12,atol=0)
        payload=(identity,side,ids,q,T,nh,f,tau,edges)
    else:payload=None
    identity,side,ids,q,T,nh,f,tau,edges=comm.bcast(payload,root=0)
    b=prev.refdriver.rates(a.inputs,a.atomic_root)
    prep=PreparedBoundFreeBranches(a.atomic_root,b.lay,EnergyGrid(edges),library=a.library,allow_missing_auger_single=True)
    np.testing.assert_array_equal(prep.grid.edges_eV,edges)
    src=prep.grid.bin(SED.from_shape(sedpath,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45))
    st=PlasmaState(b.lay,T,nh,b.ab,f);level=8;history=[]
    while level<a.shield_finest:
        mesh=dyadic_mesh(dom,side,ids);loc=row_locator(side,ids,level)
        if rank==0:
            score,opaque,front=frontier_scores(side,ids,mesh,loc,st.fractions,prep.energy.opacity.opacity(st,backend='numpy'),src.photon_rate_s,a.tau_threshold,a.front_threshold,child_density_factor(side,ids,grids,level))
            ns,ni,nq,h=refine_stage(side,ids,grids,score,level,a.shield_max_leaves,(a.shield_finest//level).bit_length()-1)
            h.update(max_optical_indicator=float(opaque.max()),max_front_indicator=float(front.max()))
            # Parent ionic fractions provide a valid seed. No endpoint temperature
            # replacement; the new hydro T and density determine the actual solve.
            centers=dyadic_mesh(dom,ns,ni).centers_cm
            ij=np.floor((centers-dom.left)/(dom.right-dom.left)*level).astype(int)
            parent_f=st.fractions[loc[tuple(ij.T)]]
            payload=(ns,ni,nq,h,parent_f)
        else:payload=None
        ns,ni,nq,h,parent_f=comm.bcast(payload,root=0)
        if not h['split']:history.append(dict(level=level,leaves=len(ids),**h));break
        side,ids,q=ns,ni,nq;level*=2;mesh=dyadic_mesh(dom,side,ids)
        T,nh=prev.hydro(q,dom);rates,codes=prepare_rates(a.atomic_root,T,b.rt,b.ab)
        initial=FixedIonicState(mesh,PlasmaState(b.lay,T,nh,b.ab,parent_f),mesh.ids)
        if rank==0:print(f'Ten-element adaptive shielding {level}: {len(ids)} leaves',flush=True)
        sol=solve_amr_pie(mesh,initial,rates,prep,src,dom.source,library=a.library,comm=comm,max_iterations=512,ray_backend='native_fused',threads=1,return_field=False)
        st=sol.fixed_state.plasma
        chem,_=chemistry(st,sol.electron_density_cm3);res=float(sol.reaction_residual.max());require(res<=1e-7,'shield stationarity')
        h.update(level=level,leaves=len(ids),iterations=len(sol.history),max_residual=res,chemistry=chem,rate_policy_counts={str(z):np.bincount(codes[:,i],minlength=5).tolist() for i,z in enumerate(b.lay.atomic_numbers)})
        history.append(h)
    require(len(ids)>512,'no independent refinement selected; adjust threshold/budget')
    tau=native_center_tau(row_locator(side,ids,int(side.max())),dyadic_mesh(dom,side,ids),dom.source,st,prep.energy.opacity,a.library,comm)
    diag=bf.audit(dyadic_mesh(dom,side,ids),row_locator(side,ids,int(side.max())),dom,st,prep,src,comm,tau)
    peaks=comm.gather(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,root=0)
    if rank==0:
        report,arrays=diag
        from chianti_tools.rt.bhw_frequency_refinement import union_comparison
        sed=SED.from_shape(sedpath,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45)
        with np.load(a.bound_free_run/'diagnostics.npz',allow_pickle=False) as z:
            comparisons={k:union_comparison(sed,edges,edges,z['coupled_'+k+'_tau'],arrays[k+'_tau']) for k in ('probe','angular')}
        sig=shielding_digest(side,ids,q,st.fractions,edges,tau)
        prev.save_stage(out/'final',side,ids,q,st,tau,dict(solver='native fused direct ten-element PIE'),sig)
        np.savez_compressed(out/'diagnostics.npz',energy_edges_eV=edges,atomic_numbers=b.lay.atomic_numbers,abundance=b.ab,temperature_K=st.temperature_K,hydrogen_density_cm3=st.hydrogen_density_cm3,fractions=st.fractions,**{'coupled_'+k:v for k,v in arrays.items()})
        prev.dump(out/'REPORT.json',dict(status='PASS_M12108_SHIELD',identity=identity,signature=sig,shield_leaves=len(ids),shield_histogram={str(int(s)):int((side==s).sum()) for s in np.unique(side)},actual_groups=len(edges)-1,history=history,state_sha256=sha(out/'final/state.npz'),diagnostics_sha256=sha(out/'diagnostics.npz'),coupled=report,comparison_to_frozen_u8=comparisons,peak_rss_kib_by_rank=peaks,wall_seconds=time.monotonic()-start,scope='fixed T, direct BF ten-element, existing rate approximations, center-ray bounded feedback; no global volume closure or diffuse field'))
        print('PASS M12.10.8 independent shielding',flush=True)
if __name__=='__main__':
    try:main(MPI.COMM_WORLD)
    except Exception:
        import traceback
        traceback.print_exc();MPI.COMM_WORLD.Abort(1)
