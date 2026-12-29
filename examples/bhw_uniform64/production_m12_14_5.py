#!/usr/bin/env python3
"""M12.14.5 bounded 4096-cell AGN pilot; reuse 512 exact targets, no hydro or prior campaign replay."""
import argparse,sys,time,zipfile,platform
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'qualification/amr'))
import qualify_m12_14_1 as q
import qualify_m12_14_5 as w

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('stage','inputs','shield','chianti-root','atomic-root','library','out-dir'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument("--rebuilt-library-sha256");a=p.parse_args();out=a.out_dir.resolve()
    q.need(out.is_relative_to(ROOT) and out!=ROOT and not any(out.is_relative_to(x.resolve()) or x.resolve().is_relative_to(out) for x in (a.stage,a.inputs,a.shield,a.chianti_root,a.atomic_root,a.library)),'fresh independent output')
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic();report=dict(status='RUNNING',physical_solvers_executed=False)
    try:
        report['source']=w.source();report['forecast']=w.forecast()
        base,baseline_report=w.baseline(out);stage,x,overlap,v=w.stage_data(a.stage,base)
        suite=q.read(q.REF/'v0.6.14-M12.14.1/suite-REPORT.json');compact=suite['compact'];ident=compact['geometries']['a64']
        (left,right,origin),radius=q.authenticate_kit(a.inputs,ident['input_manifest'])
        q.exact(a.shield/'REPORT.json',ident['shield_report_sha256']);shield=q.read(a.shield/'REPORT.json')
        q.need(shield['identity']['input_manifest']==ident['input_manifest'] and shield['identity']['snapshot_sha256']==compact['snapshot_sha256'] and shield['identity']['sed_sha256']==compact['sed_sha256'] and shield['state_sha256']==ident['shield_state_sha256'],'shield identity')
        q.exact(a.shield/'final/state.npz',shield['state_sha256']);q.exact(a.shield/'diagnostics.npz',shield['diagnostics_sha256'])
        accepted_hash=baseline_report['library_sha256'];current_hash=q.sha(a.library)
        report.update(accepted_library_sha256=accepted_hash,library_sha256=current_hash,requested_rebuilt_library_sha256=a.rebuilt_library_sha256)
        q.need(accepted_hash==w.ACCEPTED_LIBRARY_SHA256,'accepted binary receipt')
        mode=w.binary_identity(current_hash,accepted_hash,a.rebuilt_library_sha256)
        report['library_mode']=mode;report['runtime_platform']=dict(platform=platform.platform(),python=sys.version,numpy=np.__version__);bridge_required=mode=='REBUILT_BINARY_BRIDGE_REQUIRED'
        report['forecast']=w.forecast(requalify=bridge_required)
        atomic_manifest=a.atomic_root/'RESTORED-DATA-SHA256.json'
        q.exact(atomic_manifest,q.read(q.SPEC)['restored_manifest_sha256'])
        for name,rec in q.read(atomic_manifest)['files'].items():q.exact(a.atomic_root/name,rec['sha256'])
        from line_coefficients import recipe,verify_xray
        verify_xray(a.chianti_root,recipe())
        from run import rates,Lines,domain_from
        from extended_coverage import bound_model,sxvi_nodes,sample_bound
        from extended_integration import source_extension_nodes
        from atomic_recovery import TargetRecovery,target_samples
        from chianti_tools.rt.bhw_bound_free import PreparedBoundFreeBranches
        from chianti_tools.rt.bhw_adaptive_shielding import dyadic_mesh,row_locator,ray_tau
        from chianti_tools.rt.state import PlasmaState,RadiationField
        from chianti_tools.rt.energy import EnergyGrid
        from chianti_tools.rt.sed import SED
        from chianti_tools.rt.amr_batched_equilibrium import BatchedEquilibrium
        from chianti_tools.rt.local_emission import LocalState,evaluate_lines
        b=rates(a.inputs,a.atomic_root); model=Lines(a.inputs,a.chianti_root,b)
        meta=q.read(q.SPEC)['physical_input_metadata']; names=meta['line_names']; waves=meta['wavelength_A']
        q.need(model.names==names,'33-line inventory')
        sx=sxvi_nodes(a.chianti_root)
        rec=TargetRecovery(model,sx,source_extension_nodes(a.chianti_root,bound_model,sample_bound),target_samples(a.chianti_root,sx))
        dom=domain_from(q.read(a.inputs/'prepared.json'),q.read(a.inputs/'illumination.json'))
        z=q.bounded_npz(a.shield/'final/state.npz',('side','ids','temperature_K','hydrogen_density_cm3','fractions'),128*q.MiB)
        # Diagnostics may contain additional historical arrays; open only pinned edges.
        with zipfile.ZipFile(a.shield/'diagnostics.npz') as archive:
            q.need(sum(archive.getinfo(k+'.npy').file_size for k in ('energy_edges_eV','temperature_K','hydrogen_density_cm3','fractions'))<=64*q.MiB,'shield diagnostics selected-array budget')
        with np.load(a.shield/'diagnostics.npz',allow_pickle=False) as d:
            edges=d['energy_edges_eV']; q.need(edges.shape==(935,),'934 group shield')
            for key in ('temperature_K','hydrogen_density_cm3','fractions'): np.testing.assert_array_equal(z[key],d[key])
        q.need(len(z['ids'])==4096,'global shield leaf count')
        st=PlasmaState(b.lay,z['temperature_K'],z['hydrogen_density_cm3'],b.ab,z['fractions'])
        mesh=dyadic_mesh(dom,z['side'],z['ids']); loc=row_locator(z['side'],z['ids'],int(z['side'].max()))
        prep=PreparedBoundFreeBranches(a.atomic_root,b.lay,EnergyGrid(edges),library=a.library,allow_missing_auger_single=True)
        np.testing.assert_array_equal(prep.grid.edges_eV,edges)
        br=prep.branches
        src=prep.grid.bin(SED.from_shape(q.SED,format='nu_nuFnu',ionizing_luminosity_erg_s=compact['ionizing_luminosity_erg_s']))
        solver=BatchedEquilibrium(b.rt,b.ab,br.upward_jumps,library=a.library,threads=1,batch_rows=64,max_work_bytes=128*q.MiB,check_reference=True)
        from chianti_tools.rt.scientific_observables import ratio_maps,rest_spectra
        q.need(np.array_equal(base['line_names'],names) and np.array_equal(base['wavelength_A'],waves) and np.array_equal(base['energy_edges_eV'],edges),'reference line/grid identity')
        ids=x['ids'];T=x['T'];nh=x['nh'];idx=x['indices'];pos=x['native']['source_center_cm']
        par=np.floor((pos-left)/((right-left)/32)).astype(int);pc=left+(par+.5)*(right-left)/32
        masked=np.linalg.norm(np.maximum(abs(pc-origin)-(right-left)/64,0),axis=1)<=radius*(1+8*np.finfo(float).eps)
        eligible=(T>=1e4)&(T<=1e8)&~masked
        q.need(eligible[overlap].all(),'baseline targets ineligible')
        prior=np.zeros(w.ROWS,bool);prior[overlap]=True
        pending=np.flatnonzero(eligible&~prior);q.need(len(pending)>=w.BASE,'fewer than 512 new eligible targets; larger physical gate not met')
        keys=('electron_density_cm3','fractions','line_power_erg_s','line_code','photon_flux_cm2_s','energy_flux_erg_cm2_s')
        result={k:np.zeros((w.ROWS,*base[k].shape[1:]),dtype=base[k].dtype) for k in keys}
        for k in keys:result[k][overlap]=base[k]
        # Ineligible populations and flux are undefined, not a zero-density equilibrium.
        for k in ('electron_density_cm3','fractions','photon_flux_cm2_s','energy_flux_erg_cm2_s'):result[k][~eligible]=np.nan
        err={k:0. for k in ('ray_length','charge','stationarity','normalization','rate_parity','independent_residual_difference')}
        sigma=np.concatenate((br.adjacent_sigma_cm2,br.jump_sigma_cm2));timings=[]
        mass_h=stage['identity']['mass_per_hydrogen_g'];report['physical_solvers_executed']=True
        limits=dict(ray_length=2e-12,charge=1e-7,stationarity=1e-7,normalization=2e-12,rate_parity=2e-12,independent_residual_difference=1e-7)
        def evaluate(j):
            q.need(time.monotonic()-start<w.WALL,'pilot time budget before batch')
            tau,rayerr=ray_tau(loc,mesh,origin,pos[j],st,prep.energy.opacity,batch=64)
            photons,energy=q.direct_flux(tau,pos[j],origin,src.photon_rate_s,src.luminosity_erg_s)
            adj,jump=br.rates(RadiationField(edges,photons,energy),library=a.library,threads=1)
            ref=photons@sigma.T;actual=np.concatenate((adj,jump),axis=1);q.check_close(actual,ref,'native rate parity',rtol=2e-12)
            rateerr=np.divide(abs(actual-ref),np.maximum(actual,ref),out=np.zeros_like(ref),where=np.maximum(actual,ref)>0)
            rr=solver.solve(ids[j],T[j],nh[j],adj,jump,np.ones(len(j),bool));q.need(not rr['reason'].any(),'unsupported eligible target')
            fra,ne=rr['fractions'],rr['electron_density_cm3']
            local=LocalState(ids[j],PlasmaState(b.lay,T[j],nh[j],b.ab,fra),np.full(len(j),v),ne,mass_h,x['native']['density_g_cm3'][j]*v)
            line=evaluate_lines(local,model,rec,names,waves)
            vals=dict(zip(keys,(ne,fra,line['line_power_erg_s'],line['line_code'],photons.sum(1),energy.sum(1))))
            closure={}
            for k,val in zip(err,(rayerr,np.max(rr['relative_charge_error']),np.max(rr['stationarity_residual']),np.max(rr['normalization_error']),rateerr.max(),rr['independent_residual_difference'])):
                q.need(np.isfinite(val) and val<=limits[k],'batch closure '+k);closure[k]=float(val)
            q.check_budget()
            return vals,closure
        if bridge_required:
            tic=time.monotonic();take=w.bridge_indices(base);j=overlap[take]
            reference={k:base[k][take] for k in keys};actual,closure=evaluate(j)
            bp=out/'rebuilt-binary-bridge64.npz'
            np.savez_compressed(bp,ids=ids[j],indices=idx[j],line_names=names,**{'reference_'+k:v for k,v in reference.items()},**{'rebuilt_'+k:v for k,v in actual.items()})
            report['binary_bridge']=dict(status='PENDING_COMPARISON',rows=len(j),artifact_sha256=q.sha(bp),closure=closure,accepted_library_sha256=accepted_hash,rebuilt_library_sha256=current_hash)
            metrics=w.compare_bridge(actual,reference)
            q.exact(a.library,current_hash)
            report['binary_bridge'].update(status='PASS',metrics=metrics,wall_seconds=time.monotonic()-tic,peak_rss_bytes=q.rss(),sample='even x,y,z lattice indices 0,2,4,6; all 512 frozen values retained',build_identity='operator-reported recompilation; numerical parity scope only')
            print('PASS_M12145_REBUILT_BINARY_BRIDGE64',flush=True)
        else:report['binary_bridge']=dict(status='NOT_REQUIRED_EXACT_ACCEPTED_BINARY',rows=0)
        for i in range(0,len(pending),64):
            tic=time.monotonic();j=pending[i:i+64]
            vals,closure=evaluate(j)
            for k,val in vals.items():result[k][j]=val
            for k,val in closure.items():err[k]=max(err[k],val)
            timings.append(dict(rows=len(j),seconds=time.monotonic()-tic,peak_rss_bytes=q.rss()))
            print('BATCH',i+len(j),len(pending),timings[-1],flush=True)
        q.exact(a.library,current_hash)
        for k in keys:np.testing.assert_array_equal(result[k][overlap],base[k])
        power=result['line_power_erg_s'];code=result['line_code']
        fine,coarse,known,volume=q.native_projection(idx,power,code,np.full(w.ROWS,v),16)
        ratios,valid=ratio_maps(fine,known,volume,names)
        L=power.sum(0);support=(code>0).sum(0)/w.ROWS
        specs=rest_spectra(np.asarray(waves),L,support,256);band={k:float(a[1].sum()) for k,a in specs.items()}
        product=out/'agn-native4096-33.npz'
        np.savez_compressed(product,**result,ids=ids,indices=idx,temperature_K=T,hydrogen_density_cm3=nh,velocity_km_s=x['native']['velocity_km_s'],eligible=eligible,reused=prior,masked=masked,line_names=names,wavelength_A=waves,energy_edges_eV=edges,power_16_erg_s=fine,power_8_erg_s=coarse,known_volume_16_cm3=known,total_volume_16_cm3=volume,ratio16=ratios,ratio16_complete=valid,volume_cm3=v)
        report.update(status='PASS_M12145_SCOPED_NATIVE4096_PENDING_REVIEW',rows=w.ROWS,reused_rows=int(prior.sum()),new_solved_rows=len(pending),excluded_rows=int((~eligible).sum()),masked_rows=int(masked.sum()),warm_eligible_fraction=float(eligible.mean()),line_support_fraction=support.tolist(),line_names=names,line_luminosity_erg_s=L.tolist(),line_luminosity_by_path=np.stack([(power*(code==k)).sum(0) for k in range(6)],axis=1).tolist(),band_luminosity_erg_s=band,closure=err,stage_manifest_sha256=q.sha(a.stage/'STAGE.json'),baseline_product_sha256=q.sha(out/'accepted-agn-native512.npz'),global_shield_state_sha256=shield['state_sha256'],library_sha256=current_hash,actual_groups=934,batch_timings=timings,product_sha256=q.sha(product),wall_seconds=time.monotonic()-start,peak_rss_bytes=q.rss(),scope='fixed-T direct BF frozen coarse shield; native larger box, strict excluded support; only intrinsic line products; not full domain or physical resolution convergence',prior_campaigns_repeated=False)
        q.need(report['wall_seconds']<=w.WALL and report['peak_rss_bytes']<=w.RSS,'resource gate')
        q.dump(out/'REPORT.json',report);print(report['status'],flush=True)
    except BaseException as exc:
        report.update(status='FAIL',error=repr(exc),wall_seconds=time.monotonic()-start,peak_rss_bytes=q.rss());q.dump(out/'REPORT.json',report);raise
if __name__=='__main__':main()
