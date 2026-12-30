#!/usr/bin/env python3
"""M12.14.2 identity-selected fixed-hydro radial benchmark; no hydro evolution."""
import argparse, json, os, resource, sys, time
from pathlib import Path
import numpy as np
from chianti_tools.rt.application_integration import classify_superwind, WORKSTATION_PAIR, ARCHIVE_PAIR, COMMON_INPUTS, radial_parity
from chianti_tools.rt.superwind_audit import PC
from qualify_m12_14_1 import sha, exact, read, dump, need
ROOT=Path(__file__).resolve().parents[2]
PRIOR='959c94c32607b153b86ee7a83a425efc6a85952cf5354110b923f630a93c6170'
REF=ROOT/'frozen-references'
MIB=2**20
MODES=('CIE_HHeO','thin_PIE_HHeO','direct_PIE_HHeO','prescribed_NEI_HHeO')
N=128
def verify_source():
    prior=ROOT/'M12.14.1-FROZEN-SHA256SUMS.json'; exact(prior,PRIOR)
    a=read(prior); b=read(ROOT/'M12.14.2-CANDIDATE-SHA256SUMS.json')
    need(len(a)==1911 and all(b.get(k)==v for k,v in a.items()),'predecessor drift')
    for k,h in b.items(): exact(ROOT/k,h)
    need(all(str(p.relative_to(ROOT)) in b for p in (ROOT/'src/chianti_tools').rglob('*.py')),'unmanifested package Python')
    return dict(entries=len(b),candidate_manifest_sha256=sha(ROOT/'M12.14.2-CANDIDATE-SHA256SUMS.json'),predecessor_manifest_sha256=PRIOR)
def compact():
    r=read(REF/'v0.6.11-M12.11.6/prior-superwind.json')
    old=read(REF/'v0.6.10-M12.10.8/m12_10_8-superwind/REPORT.json')
    need(r['status']=='PASS_M12116_SUPERWIND' and old['status']=='PASS_M12108_SUPERWIND','prior receipts')
    need(r==read(REF/'v0.6.11-M12.11.6/superwind/REPORT.json'),'prior duplicated report')
    need(classify_superwind(r['provenance'],'workstation')==classify_superwind(old['provenance'],'workstation'),'provenance')
    need(r['known_distinct_pair_identities']=={'workstation':list(WORKSTATION_PAIR),'archive':list(ARCHIVE_PAIR)},'distinct identities')
    need(r['same_domain'] and r['radius_range_pc']==[1.,16.5625],'frozen domain')
    return dict(status='PASS_M12142_COMPACT_PROVENANCE_PHYSICAL_PENDING',workstation=list(WORKSTATION_PAIR),archive=list(ARCHIVE_PAIR),common_inputs=COMMON_INPUTS,domain_pc=r['radius_range_pc'],prior_time_Myr=old['time_Myr'],prior_cycles=old['cycles'],prior_receipt_sha256=sha(REF/'v0.6.11-M12.11.6/prior-superwind.json'),actual_pairs_read=False)
def identify_pair(provenance):
    """Select immutable identity by both hashes, never the directory name."""
    hashes=tuple(provenance.get(k) for k in ('prim','uov'))
    labels=[label for label,pair in [('workstation',WORKSTATION_PAIR),('archive',ARCHIVE_PAIR)] if hashes==pair]
    need(len(labels)==1,'unknown or mixed PRIM/UOV identity; do not mix pairs')
    return classify_superwind(provenance,labels[0])
def requested_pairs(a):
    need(all(getattr(a,k) is not None for k in ('prim','uov','input','abundance','sed','atomic_root','library')),'primary matched PRIM/UOV and common inputs required')
    need((a.second_prim is None)==(a.second_uov is None),'second PRIM/UOV must be supplied together')
    return [(a.prim,a.uov)]+([] if a.second_prim is None else [(a.second_prim,a.second_uov)])
def comparison_state(labels):
    labels=list(labels)
    need(1<=len(labels)<=2 and len(set(labels))==len(labels) and set(labels)<= {'workstation','archive'},'duplicate or unknown pair identity')
    if len(labels)==1:
        return dict(status='DEFERRED_SECOND_DISTINCT_PAIR_NOT_SUPPLIED',performed=False,qualified_identity=labels[0],missing_identity=next(k for k in ('workstation','archive') if k not in labels))
    return dict(status='DUAL_COMPARISON_REQUESTED',performed=False)
def domain_check(faces_a,faces_b):
    a,b=np.asarray(faces_a),np.asarray(faces_b)
    need(a.shape==b.shape==(N+1,) and np.isfinite(a).all() and np.isfinite(b).all() and np.all(np.diff(a)>0) and np.all(np.diff(b)>0),'128-shell partition')
    need(np.array_equal(a,b) and np.allclose(a[[0,-1]]/PC,[1.,16.5625],rtol=2e-12,atol=0),'common radial faces/domain mismatch')
def analytic_faces(width,k,inc):
    width,k,inc=map(lambda x:np.asarray(x,float),(width,k,inc))
    need(width.ndim==inc.ndim==1 and k.shape==(len(width),len(inc)) and np.all(np.isfinite(width)&(width>0)) and np.all(np.isfinite(k)&(k>=0)) and np.all(np.isfinite(inc)&(inc>=0)),'invalid analytic input')
    tau=k*width[:,None]; need(np.isfinite(tau).all(),'invalid optical depth')
    cum=np.vstack((np.zeros(len(inc)),np.cumsum(tau,axis=0)));need(np.isfinite(cum).all(),'invalid cumulative depth')
    with np.errstate(under='ignore'):
        face=np.exp(-cum)
        absorbed=face[:-1]*(-np.expm1(-tau))
    return face,absorbed  # normalized by nonzero incident group luminosity
def audit_moment(width,k,inc,face,absorbed):
    ref,dep=analytic_faces(width,k,inc); scale=np.where(inc>0,inc,1.)
    ref[:,inc==0]=0;dep[:,inc==0]=0
    x=face/scale; y=absorbed/scale
    need(x.shape==ref.shape and y.shape==dep.shape and np.isfinite(x).all() and np.isfinite(y).all() and (y>=0).all() and (x>=0).all(),'invalid moment')
    err=dict(face=float(np.max(abs(x-ref))),absorbed=float(np.max(abs(y-dep))),closure=float(np.max(abs(x[-1]+y.sum(0)-(inc>0)))))
    need(max(err.values())<=2e-12,'independent cumulative RT1D mismatch')
    return err
def populations(frac,nh,ab,zs):
    f=np.asarray(frac,float); nh=np.asarray(nh,float); ab=np.asarray(ab,float)
    need(f.shape==(len(nh),sum(z+1 for z in zs)) and ab.shape==(len(zs),) and np.all(np.isfinite(f)&(f>=0)) and np.all(np.isfinite(nh)&(nh>0)) and np.all(np.isfinite(ab)&(ab>=0)),'population dimensions/support')
    i=0; norm=0.; charge=np.zeros(len(nh))
    for z,a in zip(zs,ab):
        block=f[:,i:i+z+1];i+=z+1
        norm=max(norm,float(np.max(abs(block.sum(1)-1))));charge+=a*(block@np.arange(z+1))
    need(norm<=1e-10,'element normalization')
    return nh*charge,norm
def rss():
    r=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(r if sys.platform=='darwin' else r*1024)
def budget(): need(rss()<=1024*MIB,'1 GiB RSS exceeded')
def transport(grid,state,prep,src,lib):
    from chianti_tools.rt.radial_native import transport_moments_native
    k=prep.opacity(state,backend='numpy')
    r=transport_moments_native(grid,k,src.photon_rate_s,src.luminosity_erg_s,library=lib,threads=1,max_output_bytes=128*MIB)
    parity=radial_parity(grid,k,src,r)
    for tag,inc,m in [('Q',src.photon_rate_s,r.photon),('L',src.luminosity_erg_s,r.energy)]:
        parity[tag+'_cumulative']=audit_moment(grid.widths_cm,k,inc,m.face,m.absorbed)
    arr=dict(opacity_cm1=k,photon_face_s=r.photon.face,photon_absorbed_s=r.photon.absorbed,energy_face_erg_s=r.energy.face,energy_absorbed_erg_s=r.energy.absorbed)
    return arr,parity
def pair_run(sw,grid,sed,atomic,lib):
    from chianti_tools.rt.amr_applications import LAYOUT,prepare,rate_table,radial_solve,rate_temperature_regime
    from chianti_tools.rt.state import PlasmaState
    from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
    from chianti_tools.rt.energy import EnergyGrid
    s=sw.plasma_state; T=s.temperature_K[:N]; nh=s.hydrogen_density_cm3[:N]
    need(sw.ionization_mode=='nei' and sw.fraction_origin=='primitive_passive_scalars' and np.all(abs(sw.velocity_km_s[:N,1:])<=1e-8),'prescribed radial NEI required')
    need(np.all((T>=1e4)&(T<=1e8)),'warm-only benchmark; no endpoint promotion')
    ix=[s.layout.stage_index(z,j) for z in LAYOUT.atomic_numbers for j in range(z+1)]
    ab=np.array([s.abundance_per_H[s.layout.atomic_numbers.index(z)] for z in LAYOUT.atomic_numbers])
    full=PlasmaState(s.layout,T,nh,s.abundance_per_H,s.fractions[:N]); archive=PlasmaState(LAYOUT,T,nh,ab,full.fractions[:,ix])
    prep,src=prepare(atomic,sed,512,(13.6,13600),lib)
    need(len(src.photon_rate_s)<=1024,'HHeO group budget')
    rate=rate_table(atomic,T,extended=True)
    rad=sw.radius_pc[:N]*PC
    states,arr,rep=radial_solve(grid,rad,T,nh,ab,rate,prep,src,lib,archive)
    need(rep['max_residual']<=1e-7 and rep['energy_closure']<=1e-10,'equilibrium/energy gate')
    output=dict(faces_cm=grid.faces_cm,radius_cm=rad,volume_cm3=grid.volumes_cm3,temperature_K=T,hydrogen_density_cm3=nh,velocity_km_s=sw.velocity_km_s[:N,0],density_g_cm3=sw.density_g_cm3[:N],pressure_erg_cm3=sw.pressure_erg_cm3[:N],atomic_numbers=LAYOUT.atomic_numbers,abundance_per_H=ab,mode_names=MODES,fractions=arr['fractions'],electron_density_cm3=arr['electron_density_cm3'],direct_stationarity=arr['reaction_residual'],energy_edges_eV=src.grid.edges_eV,incident_Q=src.photon_rate_s,incident_L=src.luminosity_erg_s,rate_regime=rate_temperature_regime(T,True))
    reports={}; escape={}
    for i,(name,st) in enumerate(zip(MODES,states)):
        ne,norm=populations(st.fractions,nh,ab,LAYOUT.atomic_numbers)
        np.testing.assert_allclose(ne,arr['electron_density_cm3'][i],rtol=1e-10,atol=0)
        x,p=transport(grid,st,prep.energy.opacity,src,lib)
        np.testing.assert_allclose(x['energy_face_erg_s'],arr['energy_faces_erg_s'][i],rtol=2e-12,atol=0)
        output.update({name+'_'+k:v for k,v in x.items()})
        reports[name]=dict(normalization=norm,transport=p,population_type='prescribed_not_equilibrium' if i==3 else 'fixed_T_equilibrium')
        escape[name]=dict(Q=float(x['photon_face_s'][-1].sum()/src.photon_rate_s.sum()),L=float(x['energy_face_erg_s'][-1].sum()/src.luminosity_erg_s.sum()))
    fullop=PreparedIonicOpacity(atomic,s.layout,EnergyGrid.logarithmic(13.6,13600,512),model='subshell',align_thresholds=True,library=lib)
    fs=fullop.grid.bin(sed); need(len(fs.photon_rate_s)<=2048,'ten-element group budget')
    x,p=transport(grid,full,fullop,fs,lib); ne,norm=populations(full.fractions,nh,s.abundance_per_H,s.layout.atomic_numbers)
    np.testing.assert_allclose(ne,sw.ne_ionic_cm3[:N],rtol=3e-6,atol=0)
    output.update(full_atomic_numbers=s.layout.atomic_numbers,full_abundance_per_H=s.abundance_per_H,full_NEI_fractions=full.fractions,full_NEI_ne_cm3=ne,full_energy_edges_eV=fs.grid.edges_eV,full_incident_Q=fs.photon_rate_s,full_incident_L=fs.luminosity_erg_s,**{'full_NEI_'+k:v for k,v in x.items()})
    for k in ('tau_1ryd','rt_luminosity_scale','rt_heat_scale','rt_ionizing_flux'):
        if k in sw.diagnostics: output['historical_'+k]=sw.diagnostics[k][:N]
    reports['prescribed_NEI_full10']=dict(normalization=norm,transport=p,population_type='prescribed_not_equilibrium')
    escape['prescribed_NEI_full10']=dict(Q=float(x['photon_face_s'][-1].sum()/fs.photon_rate_s.sum()),L=float(x['energy_face_erg_s'][-1].sum()/fs.luminosity_erg_s.sum()))
    budget()
    return output,dict(**rep,states=reports,escape_fraction=escape,mode_differences_from_prescribed_HHeO={name:float(np.max(abs(arr['fractions'][i]-arr['fractions'][3]))) for i,name in enumerate(MODES[:3])},groups=len(src.photon_rate_s),full_groups=len(fs.photon_rate_s),source_band_eV=[13.6,13600.],incident_Q_s=float(src.photon_rate_s.sum()),incident_L_erg_s=float(src.luminosity_erg_s.sum()),full_incident_Q_s=float(fs.photon_rate_s.sum()),full_incident_L_erg_s=float(fs.luminosity_erg_s.sum()),T_range_K=[float(T.min()),float(T.max())],mass_g=float(np.dot(grid.volumes_cm3,sw.density_g_cm3[:N])))
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--compact-only',action='store_true');p.add_argument('--out-dir',type=Path,required=True)
    for k in ('prim','uov','second-prim','second-uov','input','abundance','sed','atomic-root','library'):p.add_argument('--'+k,type=Path)
    a=p.parse_args(); out=a.out_dir.resolve(); need(out.is_relative_to(ROOT) and out!=ROOT,'output inside working directory')
    args=[x.resolve() for x in vars(a).values() if isinstance(x,Path) and x!=a.out_dir]
    need(not any(out.is_relative_to(x) or x.is_relative_to(out) for x in args),'independent output directory')
    out.mkdir(parents=True,exist_ok=False); t=time.monotonic(); report=dict(status='RUNNING',prior_campaigns_repeated=False)
    try:
        report.update(source=verify_source(),compact=compact())
        if a.compact_only: report['status']='PASS_M12142_COMPACT_PHYSICAL_PENDING'
        else:
            requested=requested_pairs(a)
            for x in args: need(x.exists(),'missing physical input '+str(x))
            from chianti_tools.rt.superwind_state import read_superwind_state
            from chianti_tools.rt.superwind_rt import archived_sed,shell_grid
            from chianti_tools.rt.superwind_audit import read_input
            acc=read(REF/'v0.6.14-M12.14.1/ACCEPTANCE.json');exact(a.library,acc['native_library_sha256'])
            spec=read(ROOT/'examples/bhw_uniform64/reference_inputs.json'); exact(a.atomic_root/'RESTORED-DATA-SHA256.json',spec['restored_manifest_sha256'])
            for k,v in read(a.atomic_root/'RESTORED-DATA-SHA256.json')['files'].items(): exact(a.atomic_root/k,v['sha256'])
            pairs={}; grids={}; prov={}
            for prim,uov in requested:
                h={k:sha(v) for k,v in dict(prim=prim,uov=uov,input=a.input,abundance=a.abundance,sed=a.sed).items()}
                label=identify_pair(h)
                need(label not in prov,'duplicate pair identity; cannot compare a pair with itself')
                prov[label]=h
                sw=read_superwind_state(prim,uov,a.input,a.abundance);need(dict(sw.provenance)=={k:v for k,v in h.items() if k!='sed'} and len(sw.radius_pc)==2048,'reader identity or shape')
                need(np.isfinite(sw.time_Myr) and sw.time_Myr>=0,'invalid snapshot epoch')
                grids[label]=shell_grid(sw.inner_pc[:N],sw.outer_pc[:N]);pairs[label]=sw
                domain_check(grids[label].faces_cm,grids[label].faces_cm)
            report['actual_pairs_read']=len(pairs)
            report['comparison']=comparison_state(pairs)
            if len(pairs)==2:
                domain_check(grids['workstation'].faces_cm,grids['archive'].faces_cm)
                need(abs(pairs['workstation'].time_Myr-pairs['archive'].time_Myr)<=1e-7,'not matched physical snapshot epoch')
            sed=archived_sed(read_input(a.input),a.sed); ar={}; report['pairs']={}
            for label in pairs:
                sw=pairs[label]; ar[label],r=pair_run(sw,grids[label],sed,a.atomic_root,a.library)
                np.savez_compressed(out/(label+'.npz'),**ar[label])
                report['pairs'][label]=dict(**r,provenance=prov[label],time_Myr=sw.time_Myr,cycles=sw.cycles,product_sha256=sha(out/(label+'.npz')))
            if len(pairs)==2:
                x,y=ar['workstation'],ar['archive']
                for k in ('energy_edges_eV','full_energy_edges_eV','incident_Q','incident_L','full_incident_Q','full_incident_L','atomic_numbers','abundance_per_H','full_atomic_numbers','full_abundance_per_H'):np.testing.assert_array_equal(x[k],y[k])
                report['comparison']=dict(status='DUAL_COMPARISON_COMPLETE',performed=True,max_abs_NEI_fraction=float(np.max(abs(x['full_NEI_fractions']-y['full_NEI_fractions']))),max_abs_equilibrium_fraction=float(np.max(abs(x['fractions'][:3]-y['fractions'][:3]))),relative_mass_difference=float(abs(report['pairs']['workstation']['mass_g']-report['pairs']['archive']['mass_g'])/report['pairs']['workstation']['mass_g']),cycle_difference=pairs['archive'].cycles-pairs['workstation'].cycles)
            report.update(status='PASS_M12142_DUAL_PROVENANCE_PENDING_REVIEW' if len(pairs)==2 else 'PASS_M12142_SINGLE_PROVENANCE_PENDING_REVIEW',domain_pc=[1.,16.5625],shells=N,library_sha256=sha(a.library),scope='same domain and stellar SED within each pair; prescribed ten-element NEI and HHeO CIE/thin/direct equilibrium, fixed hydro T; no NEI evolution, no diffuse field, no forced pair agreement')
        budget();report.update(wall_seconds=time.monotonic()-t,peak_rss_bytes=rss());need(report['wall_seconds']<=900,'900 s gate')
        dump(out/'REPORT.json',report); print(report['status'],flush=True)
    except BaseException as e:
        report.update(status='FAIL',error=repr(e),wall_seconds=time.monotonic()-t,peak_rss_bytes=rss());dump(out/'REPORT.json',report);raise
if __name__=='__main__': main()
