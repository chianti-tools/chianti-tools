#!/usr/bin/env python3
"""Ten-element direct bound-free shielding on frozen A128/U8 and g512 grid."""
import argparse,json,time
from pathlib import Path
import numpy as np
from mpi4py import MPI
import run_m12_10_3 as freq
from prepare_inputs import manifest,verify_inputs,sha
from line_coefficients import verify_xray,recipe
from chianti_tools.rt.bhw_prepare import require
from chianti_tools.rt.bhw_adaptive_shielding import dyadic_mesh,row_locator,ray_columns,ion_density,angular_targets,probe_positions
from chianti_tools.rt.bhw_bound_free import PreparedBoundFreeBranches,prepare_rates,fixed_population,element_tau,chemistry
from chianti_tools.rt.amr_pie import solve_amr_pie
from chianti_tools.rt.amr_applications import LAYOUT
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.spectral import PhotoCrossSections
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.sed import SED
from chianti_tools.rt.bhw_frequency_refinement import source_check,union_comparison
from chianti_tools.rt.bhw_emission_refinement import shielding_digest

ROOT=Path(__file__).resolve().parents[2];FROZEN=ROOT/'frozen-references/v0.6.10-M12.10.3'
prev=freq.prev

def audit(mesh,loc,dom,st,prep,src,comm,center_tau=None):
    # Use same 4096 interior and 48 angular rays as M12.10.3, independently
    # of the long-characteristics center solver. Only angular decomposition
    # retained to bound memory; total columns evaluated on all probes.
    pts=probe_positions(dom.left,dom.right,16);ends=angular_targets(dom.left,dom.right,dom.source,48)
    targets=np.r_[pts,ends,mesh.centers_cm];owned=np.arange(comm.rank,len(targets),comm.size)
    cols,err=ray_columns(loc,dom.left,dom.right,dom.source,targets[owned],ion_density(st))
    tau=cols@prep.energy.opacity.sigma_cm2
    sel=(owned>=len(pts))&(owned<len(pts)+len(ends))
    _,parts=element_tau(cols[sel],prep)
    got=comm.gather((owned,tau,owned[sel]-len(pts),parts,err),root=0)
    if comm.rank:return None
    g=len(src.photon_rate_s);alltau=np.empty((len(targets),g));p=np.empty((48,len(st.layout.atomic_numbers),g))
    for ix,t,ai,a,e in got:alltau[ix]=t;p[ai]=a
    a=alltau[len(pts):len(pts)+48];ct=alltau[len(pts)+48:];probe=alltau[:len(pts)]
    np.testing.assert_allclose(p.sum(1),a,rtol=2e-13,atol=1e-100)
    err=max(e[-1] for e in got)
    ce=None if center_tau is None else float(np.max(np.abs(ct-center_tau)/np.maximum(1.,center_tau)))
    require(ce is None or ce<=2e-10,'independent center ray parity')
    report=dict(ray_length_error=err,center_tau_error=ce)
    for name,w in (('photon',src.photon_rate_s),('energy',src.luminosity_erg_s)):
        trans=np.exp(-a);absorbed=-np.expm1(-a);closure=float(np.max(np.abs(trans+absorbed-1)))
        require(closure<=2e-12,'photon/energy closure')
        report[name+'_closure']=closure
        report[name+'_escaped']=float(trans.mean(0)@w);report[name+'_absorbed']=float(absorbed.mean(0)@w)
        report[name+'_absorbed_fraction']=report[name+'_absorbed']/float(w.sum())
        # Incident-spectrum-weighted mean tau is additive, not an absorption partition.
        report[name+'_mean_tau_by_element']=(np.mean(p,axis=0)@w/w.sum()).tolist()
    return report,dict(probe_tau=probe,angular_tau=a,center_tau=ct,angular_element_tau=p)

def main(comm):
    start=time.monotonic();rank=comm.rank
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('snapshot','inputs','chianti-root','atomic-root','library','emission-reference','frequency-reference','out-dir'):
        p.add_argument('--'+n,type=Path,required=True)
    p.add_argument('--render-from',type=Path);p.add_argument('--formats',nargs='+',choices=('png','pdf'),default=['png'])
    p.add_argument('--save-ppv',action='store_true');a=p.parse_args()
    require(comm.size<=512,'at most 512 ranks')
    for k in ('snapshot','inputs','chianti_root','atomic_root','library','emission_reference','frequency_reference'):
        setattr(a,k,getattr(a,k).resolve(strict=True))
    out=a.out_dir.resolve()
    require(not any(out.is_relative_to(x) or x.is_relative_to(out) for x in (a.snapshot,a.inputs,a.atomic_root,a.chianti_root,a.emission_reference,a.frequency_reference)), 'independent output')
    if a.render_from:
        a.render_from=a.render_from.resolve(strict=True)
        require(not out.is_relative_to(a.render_from) and not a.render_from.is_relative_to(out),'independent render')
    ref=manifest();meta=ref['physical_input_metadata'];sedpath=ROOT/'examples/sed/pg1211_spectrum.dat'
    dom=prev.refdriver.domain_from(prev.refdriver.read_json(a.inputs/'prepared.json'),prev.refdriver.read_json(a.inputs/'illumination.json'))
    if rank==0:
        require(sha(a.snapshot)==ref['snapshot_sha256'] and sha(sedpath)==meta['sed_sha256'],'snapshot/SED identity')
        receipt=verify_inputs(a.inputs)
        require(sha(a.atomic_root/'RESTORED-DATA-SHA256.json')==ref['restored_manifest_sha256'],'atomic manifest')
        atomic=prev.refdriver.read_json(a.atomic_root/'RESTORED-DATA-SHA256.json')
        require(all(sha(a.atomic_root/k)==v['sha256'] for k,v in atomic['files'].items()),'restored data')
        verify_xray(a.chianti_root,recipe())
        old=prev.refdriver.read_json(a.frequency_reference/'REPORT.json')
        require(sha(a.frequency_reference/'REPORT.json')==sha(FROZEN/'m12_10_3-g512/REPORT.json'),'frozen g512 receipt')
        require(old['actual_groups']==934 and old['identity']['input_manifest']==receipt and old['identity']['emission_geometry_sha256']==sha(a.emission_reference/'geometry.npz') and old['identity']['emission_report_sha256']==sha(a.emission_reference/'REPORT.json'),'matched spatial inputs')
        require(sha(a.frequency_reference/'final/state.npz')==old['state_sha256'] and sha(a.frequency_reference/'diagnostics.npz')==old['diagnostics_sha256'],'frozen frequency data')
        identity=dict(input_manifest=receipt,snapshot_sha256=ref['snapshot_sha256'],sed_sha256=sha(sedpath),
            emission_report_sha256=sha(a.emission_reference/'REPORT.json'),emission_geometry_sha256=sha(a.emission_reference/'geometry.npz'),
            frequency_report_sha256=sha(a.frequency_reference/'REPORT.json'),frequency_state_sha256=old['state_sha256'],
            library_sha256=sha(a.library),source_sha256={str(x.relative_to(ROOT)):sha(x) for x in (Path(__file__).resolve(),ROOT/'src/chianti_tools/rt/bhw_bound_free.py',ROOT/'src/chianti_tools/rt/amr_pie.py',ROOT/'examples/bhw_uniform64/run_m12_10_2.py')})
        out.mkdir(parents=True,exist_ok=False);prev.dump(out/'RUN.json',identity)
    else:identity=old=None
    identity,old=comm.bcast((identity,old),root=0)
    b=prev.refdriver.rates(a.inputs,a.atomic_root);require(b.lay==WARM_LAYOUT,'ten priority elements')
    ab=np.array([b.ab[b.lay.atomic_numbers.index(z)] for z in LAYOUT.atomic_numbers])
    data=PhotoCrossSections(a.atomic_root);wave=np.asarray(meta['wavelength_A'])
    sed=SED.from_shape(sedpath,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45)
    # Verify inherited A128 moments and original U8 baseline as before.
    basegrid=EnergyGrid.logarithmic(13.6,13600,64).with_thresholds(data.thresholds(b.lay,model='subshell'))
    baseprep=freq.prepare(a,basegrid);basesrc=baseprep.grid.bin(sed)
    lg=EnergyGrid(np.unique(np.r_[prev.HC/wave*(1-1e-6),prev.HC/wave*(1+1e-6)]))
    lop0=PreparedIonicOpacity(a.atomic_root,LAYOUT,lg,model='subshell',align_thresholds=True,library=a.library)
    if rank==0:
        es,ei,eq,nuclear,total,base,base_tau,em=prev.load_baseline(a,dom,identity['input_manifest'],basesrc,baseprep,ab,lop0,wave)
        ss,si,q,control,ctau,_=prev.load_stage(a.frequency_reference/'final',old['signature'],ab,dom)
        with np.load(a.frequency_reference/'diagnostics.npz') as z:
            edges=z['energy_edges_eV'];oldprobe=z['probe_tau'];oldangular=z['angular_tau']
        require(len(si)==512 and np.all(ss==8),'fixed U8');prev.check_moments(q.sum(0),total)
    else:es=ei=eq=nuclear=ss=si=q=control=ctau=edges=None
    ss,si,q,control,ctau,edges=comm.bcast((ss,si,q,control,ctau,edges),root=0)
    mesh=dyadic_mesh(dom,ss,si);loc=row_locator(ss,si,8)
    prep=PreparedBoundFreeBranches(a.atomic_root,b.lay,EnergyGrid(edges),library=a.library,allow_missing_auger_single=True)
    np.testing.assert_array_equal(prep.grid.edges_eV,edges);src=prep.grid.bin(sed);source_check(src,sed)
    if a.render_from:
        if rank==0:
            rr=prev.refdriver.read_json(a.render_from/'REPORT.json')
            require(rr['status']=='PASS_BOUND_FREE' and rr['identity']==identity,'bound-free render receipt')
            require(sha(a.render_from/'final/state.npz')==rr['state_sha256'],'state receipt')
            with np.load(a.render_from/'final/state.npz') as z:
                for key,x in (('side',ss),('ids',si),('phase_moments',q),('temperature_K',control.temperature_K),('hydrogen_density_cm3',control.hydrogen_density_cm3)):np.testing.assert_array_equal(z[key],x)
                st=PlasmaState(b.lay,z['temperature_K'],z['hydrogen_density_cm3'],b.ab,z['fractions'])
        else:rr=st=None
        rr,st=comm.bcast((rr,st),root=0)
        lop=PreparedIonicOpacity(a.atomic_root,b.lay,lg,model='subshell',align_thresholds=True,library=a.library)
        prev.render(a,out,comm,dom,es,ei,eq,nuclear,ss,si,st,prep,src,lop,wave,b,data,meta,identity,rr,start)
        if rank==0:
            r=prev.refdriver.read_json(out/'REPORT.json');r['scope']='fixed A128 phase moments, segment-resolved ten-element bound-free shielding and axial sky-tile bound-free absorption; one-way warm emitter and residual CIE';prev.dump(out/'REPORT.json',r)
            print('PASS M12.10.4 ten-element full-33 render',flush=True)
        return
    T=control.temperature_K;nh=control.hydrogen_density_cm3
    rates,codes=prepare_rates(a.atomic_root,T,b.rt,b.ab)
    fixed,fixed_ne=fixed_population(mesh,T,nh,b.ab,rates,prep,src,ctau,dom.source,library=a.library,return_electron_density=True)
    fixedchem,_=chemistry(fixed.plasma,fixed_ne)
    fdiag=audit(mesh,loc,dom,fixed.plasma,prep,src,comm)
    if rank==0:print('PASS fixed-state ten-element opacity; solve bounded feedback',flush=True)
    sol=solve_amr_pie(mesh,fixed,rates,prep,src,dom.source,library=a.library,comm=comm,max_iterations=512)
    st=sol.fixed_state.plasma;ch,ne=chemistry(st,sol.electron_density_cm3)
    cdiag=audit(mesh,loc,dom,st,prep,src,comm,sol.optical_depth)
    if rank==0:
        fr,fd=fdiag;cr,cd=cdiag
        sig=shielding_digest(np.frombuffer(json.dumps(identity,sort_keys=True).encode(),dtype=np.uint8),edges)
        prev.save_stage(out/'final',ss,si,q,st,sol.optical_depth,dict(solver='bounded ten-element PIE'),sig)
        np.savez_compressed(out/'diagnostics.npz',energy_edges_eV=edges,atomic_numbers=b.lay.atomic_numbers,abundance=b.ab,temperature_K=T,hydrogen_density_cm3=nh,
            fractions=st.fractions,fixed_fractions=fixed.plasma.fractions,control_fractions=control.fractions,electron_density=ne,fixed_electron_density=fixed_ne,rate_policy_codes=codes,
            **{'fixed_'+k:v for k,v in fd.items()},**{'coupled_'+k:v for k,v in cd.items()},control_probe_tau=oldprobe,control_angular_tau=oldangular)
        comparisons={}
        for k,x,y in [('control_fixed',{'probe_tau':oldprobe,'angular_tau':oldangular},fd),('control_coupled',{'probe_tau':oldprobe,'angular_tau':oldangular},cd),('fixed_coupled',fd,cd)]:
            comparisons[k]={label:union_comparison(sed,edges,edges,x[label+'_tau'],y[label+'_tau']) for label in ('probe','angular')}
        report=dict(status='PASS_BOUND_FREE',identity=identity,signature=sig,atomic_numbers=list(b.lay.atomic_numbers),actual_groups=len(edges)-1,
            rank_count=comm.size,shield_leaves=len(si),emission_leaves=131069,wall_seconds=time.monotonic()-start,
            fixed=fr,coupled=cr,fixed_chemistry=fixedchem,coupled_chemistry=ch,comparisons=comparisons,
            rate_policy=json.loads(rates.provenance),rate_policy_counts={str(z):np.bincount(codes[:,i],minlength=5).tolist() for i,z in enumerate(b.lay.atomic_numbers)},
            missing_auger_single=[list(x) for x in prep.branches.missing_shells],iterations=len(sol.history),max_residual=float(sol.reaction_residual.max()),
            last_iteration=vars(sol.history[-1]),state_sha256=sha(out/'final/state.npz'),diagnostics_sha256=sha(out/'diagnostics.npz'),
            scope='ten priority elements, direct bound-free, fixed hydro T, no thermal/CX/secondary/diffuse feedback; endpoint coefficient approximations explicit')
        require(report['max_residual']<=1e-7,'stationarity');prev.dump(out/'REPORT.json',report)
        print('PASS M12.10.4 coupled ten-element bound-free shielding',flush=True)

if __name__=='__main__':
    try:main(MPI.COMM_WORLD)
    except Exception:
        import traceback
        traceback.print_exc();MPI.COMM_WORLD.Abort(1)
