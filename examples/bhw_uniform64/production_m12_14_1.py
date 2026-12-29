#!/usr/bin/env python3
"""New M12.14.1 native512 pilot, one-way physical AGN direct BF shielding.

Uses the actual native centroids and hydro state, with the previously accepted
global coarse opacity held fixed. Not local-source replay, native opacity
feedback, new scattering physics, or whole-domain native equilibrium.
"""
import argparse,sys,time,zipfile
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'qualification/amr'))
import qualify_m12_14_1 as q

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('suite','stage','inputs','shield','chianti-root','atomic-root','library','out-dir'):
        p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args()
    out=a.out_dir.resolve()
    q.need(out.is_relative_to(ROOT) and out!=ROOT and not any(out.is_relative_to(x.resolve()) or x.resolve().is_relative_to(out)
        for x in (a.suite,a.stage,a.inputs,a.shield,a.chianti_root,a.atomic_root,a.library)),'fresh independent output')
    out.mkdir(parents=True,exist_ok=False); start=time.monotonic()
    report=dict(status='RUNNING',scope='physical PG1211+143 direct BF, frozen global coarse shield, native warm targets, fixed T; no feedback/diffuse/hydro')
    try:
        report['source']=q.verify_source()
        suite=q.read(a.suite/'REPORT.json')
        q.need(suite['status']=='PASS_M12141_GEOMETRY_NATIVE_REFERENCE_PENDING_AGN_PILOT'
               and suite['native']['raw_rows_verified']==512 and suite['source']==report['source'],'physical suite gate required')
        q.exact(a.suite/'native512-projection-33.npz',suite['native']['product_sha256'])
        q.exact(a.stage/'STAGE.json',suite['native']['stage_sha256'])
        stage=q.read(a.stage/'STAGE.json')
        compact=suite['compact']; ident=compact['geometries']['a64']
        (left,right,origin),radius=q.authenticate_kit(a.inputs,ident['input_manifest'])
        q.exact(a.shield/'REPORT.json',ident['shield_report_sha256'])
        shield=q.read(a.shield/'REPORT.json')
        q.need(shield['identity']['input_manifest']==ident['input_manifest'] and
               shield['identity']['snapshot_sha256']==compact['snapshot_sha256'] and shield['identity']['sed_sha256']==compact['sed_sha256'] and
               shield['state_sha256']==ident['shield_state_sha256'],'global shielding identity')
        q.exact(a.shield/'final/state.npz',shield['state_sha256'])
        q.exact(a.shield/'diagnostics.npz',shield['diagnostics_sha256'])
        accepted=q.read(q.REF/'v0.6.13-M12.13.6/ACCEPTANCE.json')
        q.exact(a.library,accepted['native_library_sha256'])
        atomic_manifest=a.atomic_root/'RESTORED-DATA-SHA256.json'
        q.exact(atomic_manifest,q.read(q.SPEC)['restored_manifest_sha256'])
        for name,rec in q.read(atomic_manifest)['files'].items(): q.exact(a.atomic_root/name,rec['sha256'])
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
        lo=np.asarray(stage['left']); hi=np.asarray(stage['right'])
        v=float(np.prod((hi-lo)/8)); mass_h=stage['identity']['mass_per_hydrogen_g']
        q.need(stage['rows']==512 and stage['root']==[8,8,8] and stage['levels']==[0],'bounded native stage')
        results={k:[] for k in ('ids','indices','temperature_K','hydrogen_density_cm3','electron_density_cm3','fractions','line_power_erg_s','line_code','photon_flux_cm2_s','energy_flux_erg_cm2_s')}
        err={k:0. for k in ('ray_length','charge','stationarity','normalization','rate_parity','independent_residual_difference')}
        sigma=np.concatenate((br.adjacent_sigma_cm2,br.jump_sigma_cm2))
        for sh in stage['shards']:
            path=a.stage/sh['file']; q.exact(path,sh['sha256'])
            s=q.bounded_npz(path,('ids','indices','T','nh','native'),8*q.MiB)
            T=s['T']; nh=s['nh']; pos=s['native']['source_center_cm']
            q.need(len(T)==64 and np.all((T>=1e4)&(T<=1e8)),'pilot requires all native targets in warm domain; no endpoint promotion')
            par=np.floor((pos-left)/((right-left)/32)).astype(int); pc=left+(par+.5)*(right-left)/32
            q.need(not np.any(np.linalg.norm(np.maximum(abs(pc-origin)-(right-left)/64,0),axis=1)<=radius*(1+8*np.finfo(float).eps)),'global nuclear source exclusion')
            tau,rayerr=ray_tau(loc,mesh,origin,pos,st,prep.energy.opacity,batch=64)
            photons,energy=q.direct_flux(tau,pos,origin,src.photon_rate_s,src.luminosity_erg_s)
            field=RadiationField(edges,photons,energy)
            adj,jump=br.rates(field,library=a.library,threads=1)
            ref=photons@sigma.T; actual=np.concatenate((adj,jump),axis=1)
            q.check_close(actual,ref,'native rate versus NumPy',rtol=2e-12)
            rateerr=np.divide(abs(actual-ref),np.maximum(actual,ref),out=np.zeros_like(ref),where=np.maximum(actual,ref)>0)
            result=solver.solve(s['ids'],T,nh,adj,jump,np.ones(len(T),bool))
            q.need(not result['reason'].any(),'unsupported native target')
            fra,ne=result['fractions'],result['electron_density_cm3']
            local=LocalState(s['ids'],PlasmaState(b.lay,T,nh,b.ab,fra),np.full(len(T),v),ne,mass_h,s['native']['density_g_cm3']*v)
            line=evaluate_lines(local,model,rec,names,waves)
            vals=(s['ids'],s['indices'],T,nh,ne,fra,line['line_power_erg_s'],line['line_code'],photons.sum(1),energy.sum(1))
            for k,val in zip(results,vals):results[k].append(val)
            for k,val in zip(err,(rayerr,np.max(result['relative_charge_error']),np.max(result['stationarity_residual']),np.max(result['normalization_error']),rateerr.max(),result['independent_residual_difference'])):
                q.need(np.isfinite(val),'nonfinite pilot closure');err[k]=max(err[k],float(val))
            q.check_budget()
        r={k:np.concatenate(vv) for k,vv in results.items()}
        q.need(len(r['ids'])==len(np.unique(r['ids']))==512,'all 512 targets')
        for k,limit in [('ray_length',2e-12),('charge',1e-7),('stationarity',1e-7),('normalization',2e-12),('rate_parity',2e-12),('independent_residual_difference',1e-7)]:
            q.need(err[k]<=limit,'pilot closure '+k)
        p=r['line_power_erg_s']; c=r['line_code']
        fine,coarse,known,volume=q.native_projection(r['indices'],p,c,np.full(512,v),8)
        np.savez_compressed(out/'agn-native512-33.npz',**r,line_names=names,wavelength_A=waves,
            energy_edges_eV=edges,power_8_erg_s=fine,power_4_erg_s=coarse,known_volume_8_cm3=known,total_volume_8_cm3=volume)
        local=q.read(q.F1/'native512-REPORT.json')
        report.update(status='PASS_M12141_SCOPED_BHW_SUITE_PENDING_REVIEW',rows=512,actual_groups=934,
                      fixed_temperature=True,global_shield_state_sha256=shield['state_sha256'],library_sha256=q.sha(a.library),
                      physical_suite_report_sha256=q.sha(a.suite/'REPORT.json'),solver_estimated_bytes=solver.estimated_bytes,
                      closure=err,line_names=names,global_agn_intrinsic_erg_s=p.sum(0).tolist(),
                      global_agn_known_fraction=((c>0).sum(0)/512).tolist(),
                      global_agn_power_by_path=np.stack([(p*(c==k)).sum(0) for k in range(6)],axis=1).tolist(),
                      historical_local_source_intrinsic_erg_s=local['totals']['line_power_erg_s'],
                      condition_comparison='same native cells; different irradiation and fixed-opacity model, diagnostic not parity',
                      product_sha256=q.sha(out/'agn-native512-33.npz'),peak_rss_bytes=q.rss(),wall_seconds=time.monotonic()-start)
        q.check_budget(); q.dump(out/'REPORT.json',report); print(report['status'],flush=True)
    except BaseException as exc:
        report.update(status='FAIL',error=repr(exc),wall_seconds=time.monotonic()-start,peak_rss_bytes=q.rss())
        q.dump(out/'REPORT.json',report);raise

if __name__=='__main__': main()
