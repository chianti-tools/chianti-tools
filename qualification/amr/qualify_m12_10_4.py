#!/usr/bin/env python3
"""Verify ten-element chemical/charge closure and quantify shielding effects."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from qualify_m12_10_2 import require,sha,load_render
from qualify_m12_10_1 import compare as compare_render
from chianti_tools.rt.bhw_bound_free import chemistry
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED
from chianti_tools.rt.bhw_frequency_refinement import union_comparison,source_check
ROOT=Path(__file__).resolve().parents[2]
FROZEN=ROOT/'frozen-references/v0.6.10-M12.10.3'

def load_and_audit(path,reference):
    old=json.loads((reference/'REPORT.json').read_text());r=json.loads((path/'REPORT.json').read_text())
    require(sha(reference/'REPORT.json')==sha(FROZEN/'m12_10_3-g512/REPORT.json'),'accepted g512')
    require(r['status']=='PASS_BOUND_FREE' and r['identity']['frequency_report_sha256']==sha(reference/'REPORT.json')
            and r['identity']['frequency_state_sha256']==old['state_sha256'] and r['identity']['emission_geometry_sha256']==old['identity']['emission_geometry_sha256'],'physics/geometry identity')
    require(r['actual_groups']==934 and r['shield_leaves']==512 and r['emission_leaves']==131069 and r['atomic_numbers']==list(WARM_LAYOUT.atomic_numbers),'inventory')
    require(r['max_residual']<=1e-7 and r['iterations']<=512 and r['last_iteration']['max_fraction_change']<=1e-7,'bounded solver')
    require(sha(path/'diagnostics.npz')==r['diagnostics_sha256'] and sha(path/'final/state.npz')==r['state_sha256'] and sha(reference/'diagnostics.npz')==old['diagnostics_sha256'] and sha(reference/'final/state.npz')==old['state_sha256'],'state receipts')
    with np.load(path/'diagnostics.npz',allow_pickle=False) as z:d={k:z[k] for k in z.files}
    with np.load(reference/'diagnostics.npz',allow_pickle=False) as z:
        for k in ('probe_tau','angular_tau','fractions'):np.testing.assert_array_equal(d['control_'+k],z[k])
        np.testing.assert_array_equal(d['energy_edges_eV'],z['energy_edges_eV'])
    with np.load(reference/'final/state.npz',allow_pickle=False) as z:
        for k in ('temperature_K','hydrogen_density_cm3'):np.testing.assert_array_equal(d[k],z[k])
    with np.load(path/'final/state.npz',allow_pickle=False) as z:
        for k in ('fractions','temperature_K','hydrogen_density_cm3'):np.testing.assert_array_equal(d[k],z[k])
        require(float(np.max(abs(d['coupled_center_tau']-z['optical_depth'])/np.maximum(1.,z['optical_depth'])))<=2e-10,'independent center ray parity')
    np.testing.assert_array_equal(d['atomic_numbers'],WARM_LAYOUT.atomic_numbers)
    require(d['rate_policy_codes'].shape==(512,10) and np.all((d['rate_policy_codes']>=0)&(d['rate_policy_codes']<=4)),'rate policy')
    for i,z in enumerate(WARM_LAYOUT.atomic_numbers):
        require(np.bincount(d['rate_policy_codes'][:,i],minlength=5).tolist()==r['rate_policy_counts'][str(z)],'rate census')
    sed=SED.from_shape(ROOT/'examples/sed/pg1211_spectrum.dat',format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45)
    edges=d['energy_edges_eV'];src=EnergyGrid(edges).bin(sed);source_check(src,sed)
    rr={}
    for name in ('fixed','coupled'):
        st=PlasmaState(WARM_LAYOUT,d['temperature_K'],d['hydrogen_density_cm3'],d['abundance'],d['fractions' if name=='coupled' else 'fixed_fractions'])
        ch,ne=chemistry(st,d['electron_density'] if name=='coupled' else d['fixed_electron_density'])
        parts=d[name+'_angular_element_tau'];tau=d[name+'_angular_tau']
        for a,shape in ((parts,(48,10,934)),(tau,(48,934)),(d[name+'_probe_tau'],(4096,934))):
            require(a.shape==shape and np.isfinite(a).all() and np.all(a>=0),'positive complete optical depth')
        np.testing.assert_allclose(parts.sum(1),tau,rtol=2e-13,atol=1e-100)
        require(r[name]['ray_length_error']<=2e-12,'ray closure')
        if name=='coupled':require(r[name]['center_tau_error']<=2e-10,'center ray parity')
        out=dict(**ch)
        for label,w in [('photon',src.photon_rate_s),('energy',src.luminosity_erg_s)]:
            x=np.exp(-tau);y=-np.expm1(-tau);require(float(np.max(abs(x+y-1)))<=2e-12,'per-ray closure')
            esc=float(x.mean(0)@w);ab=float(y.mean(0)@w)
            np.testing.assert_allclose(esc+ab,w.sum(),rtol=2e-12)
            np.testing.assert_allclose([esc,ab],[r[name][label+'_escaped'],r[name][label+'_absorbed']],rtol=2e-12)
            means=parts.mean(0)@w/w.sum();np.testing.assert_allclose(means,r[name][label+'_mean_tau_by_element'],rtol=2e-12,atol=1e-100)
            out[label+'_absorbed_fraction']=ab/float(w.sum());out[label+'_weighted_tau_by_element']=means.tolist()
            metal=[i for i,z in enumerate(WARM_LAYOUT.atomic_numbers) if z not in (1,2,8)]
            mt=parts[:,metal].sum(1);ht=parts[:,[i for i,z in enumerate(WARM_LAYOUT.atomic_numbers) if z in (1,2,8)]].sum(1)
            # Counterfactual metal removal at unchanged populations; exact
            # incremental absorption, not proportional species attribution.
            delta=float((np.exp(-ht)*(-np.expm1(-mt))).mean(0)@w/w.sum())
            out[label+'_metal_increment_absorbed_fraction']=delta
        rr[name]=out
    comparisons={}
    for x,y in (('control','fixed'),('control','coupled'),('fixed','coupled')):
        comparisons[x+'_'+y]={k:union_comparison(sed,edges,edges,d[x+'_'+k+'_tau'],d[y+'_'+k+'_tau']) for k in ('probe','angular')}
    report=dict(status='PASS_CONSERVATION',bound_free_gate='PASS',atomic_numbers=r['atomic_numbers'],fixed=rr['fixed'],coupled=rr['coupled'],
        rate_policy=r['rate_policy'],rate_policy_counts=r['rate_policy_counts'],comparisons=comparisons,
        max_fraction_feedback=float(np.max(abs(d['fixed_fractions']-d['fractions']))),iterations=r['iterations'],max_residual=r['max_residual'],
        scope='matched fixed A128/U8/g512; physical model sensitivity, not required to match HHeO; ten-element direct opacity, not global deposition or fully native PIE')
    return report,r,old

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('run-dir','frequency-reference','out-dir'):p.add_argument('--'+n,required=True,type=Path)
    p.add_argument('--render',type=Path);p.add_argument('--reference-render',type=Path)
    a=p.parse_args();report,r,old=load_and_audit(a.run_dir,a.frequency_reference)
    require(bool(a.render)==bool(a.reference_render),'both render paths required')
    a.out_dir.mkdir(parents=True,exist_ok=False)
    report['emergent_gate']='NOT_EVALUATED'
    if a.render:
        require(sha(a.reference_render/'REPORT.json')==sha(FROZEN/'m12_10_3-render-g512/REPORT.json'),'frozen render identity')
        h=load_render(a.reference_render,old);m=load_render(a.render,r)
        rows=compare_render(h,m,'HHeO_to_ten_element')
        require(len(rows)==33,'33 line inventory')
        with (a.out_dir/'emission_comparison.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
        report['emergent_gate']='PASS_PRODUCT_CLOSURE';report['render_comparison_rows']=len(rows)
        # Differences are new physics sensitivity, not a convergence gate.
        for k in ('intrinsic_rel','emergent_rel','profile_tv','voxel_tv','los_tv','pv_tv','coverage_abs','coverage_volume_l1','centroid_rms_km_s','dispersion_rms_km_s'):
            valid=[x for x in rows if x[k] is not None]
            report.setdefault('emission_sensitivity',{})[k]=max(valid,key=lambda x:x[k]) if valid else None
    report['integrated_gate']='PASS' if report['emergent_gate']=='PASS_PRODUCT_CLOSURE' else 'NOT_EVALUATED_NO_RENDER'
    (a.out_dir/'REPORT.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('PASS_CONSERVATION',report['bound_free_gate'],report['emergent_gate'],report['integrated_gate'])
if __name__=='__main__':main()
