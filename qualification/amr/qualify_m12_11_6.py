#!/usr/bin/env python3
"""New integration regression against accepted same-geometry products and radial domain."""
import argparse,csv,hashlib,importlib.util,json
from pathlib import Path
import numpy as np
from chianti_tools.rt.production_integration import finite_field_error,paired_moment_error,restrict_shells
from chianti_tools.rt.amr_ownership import sha256_file as sha
from chianti_tools.rt.application_integration import classify_superwind
ROOT=Path(__file__).resolve().parents[2]
OLD=ROOT/'frozen-references/v0.6.10-M12.10.8'
NEW=ROOT/'frozen-references/v0.6.11-M12.11.5'
POWER_GATE=2e-7
MOMENT_GATE=1e-3 # km/s, power weighted
def read(p):return json.loads(p.read_text())
def require(b,m):
    if not b:raise ValueError(m)
def dump(p,obj):p.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
def archive_audit(workstation,supplement):
    prior=read(OLD/'ACCEPTANCE.json')['archives']
    for f,k in [(workstation,'m12_10_8-workstation-review.tar.gz'),(supplement,'m12_10_8-final-supplement.tar.gz')]:
        require(sha(f)==prior[k],'original archived evidence receipt')
    spec=importlib.util.spec_from_file_location('m12108_verify',OLD/'verify_evidence.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    ar=mod.main(workstation,supplement)
    require(ar['status']=='PASS_SCOPED_INTEGRATION_EVIDENCE','archived spectra regression')
    # Only the accepted radiation state is used; no direct spectral calculation repeated.
    return ar
def rows(p):
    with p.open() as f:return list(csv.DictReader(f))
def render(candidate,ref):
    r=read(candidate/'REPORT.json');old=read(ref/'REPORT.json')
    require(sha(ref/'REPORT.json')==sha(OLD/'m12_10_8-a64/REPORT.json'),'accepted A64 report')
    require(sha(ref/'selected_line_spectrum.csv')==sha(OLD/'m12_10_8-a64/selected_line_spectrum.csv'),'accepted A64 line table')
    require(r['status']=='PASS_M12116_RENDER' and r['solver']=='M12.11.3 BatchedEquilibrium' and r['geometry']=='a64' and r['lines']==33 and r['emission_leaves']==131069,'candidate render identity')
    for k in ('shield_state_sha256','shield_report_sha256','geometry_sha256','actual_groups'):require(r[k]==old[k],'identical '+k)
    require(r['library_sha256']==read(NEW/'ACCEPTANCE.json')['original_library_sha256'],'library provenance')
    st=r['solve_rank_stats'];require(sum(x['rows'] for x in st)==131069 and sum(x['warm'] for x in st)>0 and len(st)==r['rank_count'],'phase ownership')
    require(max(x['normalization'] for x in st)<=2e-12 and max(x['rate_error'] for x in st)<=3e-12 and max(x['independent_residual_difference'] for x in st)<=2e-12 and r['warm_charge_error']<=2e-10 and r['warm_stationarity']<=1e-9 and r['ray_length_error']<=2e-12,'new solver gates')
    require(sha(candidate/'recovery_ledger.npz')==r['ledger_sha256'],'candidate ledger receipt')
    frozen=ROOT/'frozen-references/v0.6.11-M12.11.5-inputs/a64.npz'
    require(sha(frozen)==old['ledger_sha256'],'frozen ledger receipt')
    with np.load(frozen,allow_pickle=False) as a,np.load(candidate/'recovery_ledger.npz',allow_pickle=False) as b:
        for key in ('line_names','phase_names','coefficient_paths','population_paths'):np.testing.assert_array_equal(a[key],b[key])
        for key in ('power','population_power','baseline_power','baseline_extra','baseline_endpoint_power'):
            np.testing.assert_allclose(a[key],b[key],rtol=POWER_GATE,atol=0)
        for key in ('volume','population_known_volume','baseline_known_volume','baseline_endpoint_volume','eligible_volume','geometry_volume'):
            np.testing.assert_allclose(a[key],b[key],rtol=2e-9,atol=0)
        names=list(b['line_names']); power=b['power'].sum((0,2))
        np.testing.assert_allclose(b['volume'].sum(2),np.broadcast_to(b['eligible_volume'][:,None],(3,33)),rtol=2e-9)
    a,b=rows(ref/'selected_line_spectrum.csv'),rows(candidate/'selected_line_spectrum.csv')
    require([x['line'] for x in a]==[x['line'] for x in b]==names and len(set(names))==33,'line order')
    e=np.array([[float(x[f'emergent_{d}_isotropic_equiv_erg_s']) for d in 'xyz'] for x in b]);intr=np.array([float(x['intrinsic_erg_s']) for x in b])
    np.testing.assert_allclose(intr,power,rtol=2e-12,atol=0)
    for x,y in zip(a,b):
        for k in x:
            if k!='line':np.testing.assert_allclose(float(y[k]),float(x[k]),rtol=POWER_GATE,atol=0)
    with np.load(candidate/'velocity_profiles.npz',allow_pickle=False) as z:
        np.testing.assert_array_equal(z['line_names'],names)
        np.testing.assert_allclose(z['profiles'].sum(-1)+z['tails'].sum(-1)+z['unprofiled_power'],e,rtol=2e-10,atol=0)
    details=[]
    for j,n in enumerate(names):
        row=dict(line=n,product_sha256={k:{'candidate':sha(candidate/k/f'{n}.npz'),'reference':sha(ref/k/f'{n}.npz')} for k in ('maps','ppv')},intrinsic_ratio=float(intr[j]/float(a[j]['intrinsic_erg_s'])) if float(a[j]['intrinsic_erg_s']) else None)
        with np.load(ref/'maps'/f'{n}.npz',allow_pickle=False) as x,np.load(candidate/'maps'/f'{n}.npz',allow_pickle=False) as y:
            for k in ('slice_emissivity','emergent_intensity','known_geometric_fraction','intrinsic_voxel_power','known_voxel_volume'):
                row[k+'_l1']=finite_field_error(y[k],x[k]);require(row[k+'_l1']<=POWER_GATE,'map parity '+n+' '+k)
            np.testing.assert_allclose(y['intrinsic_voxel_power'].sum(),intr[j],rtol=2e-12,atol=0)
        with np.load(ref/'ppv'/f'{n}.npz',allow_pickle=False) as x,np.load(candidate/'ppv'/f'{n}.npz',allow_pickle=False) as y:
            np.testing.assert_array_equal(x['velocity_edges_km_s'],y['velocity_edges_km_s'])
            for k in ('profile','tails','unprofiled_power',*[d+'_pv_'+p for d in 'xyz' for p in ('horizontal','vertical')]):
                row[k+'_l1']=finite_field_error(y[k],x[k]);require(row[k+'_l1']<=POWER_GATE,'PV/profile parity '+n+' '+k)
            np.testing.assert_allclose(y['profile'].sum(-1)+y['tails'].sum(-1)+y['unprofiled_power'],e[j],rtol=2e-10,atol=0)
            for d in 'xyz':
                er=paired_moment_error(y[d+'_moments'],x[d+'_moments'])
                require(er['power_l1']<=POWER_GATE and er['centroid_weighted_abs_kms']<=MOMENT_GATE and er['dispersion_weighted_abs_kms']<=MOMENT_GATE,'moment parity '+n)
                row.update({d+'_'+k:v for k,v in er.items()})
        details.append(row)
    return dict(status='PASS_SAME_GEOMETRY_33',report_sha256=sha(candidate/'REPORT.json'),reference_report_sha256=sha(ref/'REPORT.json'),
        product_gates={'relative_L1':POWER_GATE,'weighted_moment_kms':MOMENT_GATE},line_details=details,scope='fixed accepted A64 geometry/shield same-physics regression, not spatial convergence')

def feedback(p):
    r=read(p/'REPORT.json');require(r['status']=='PASS_M12116_FEEDBACK_EMISSION' and r['lines']==33 and r['rows']==64,'feedback bridge')
    f=ROOT/'frozen-references/v0.6.11-M12.11.4b'
    require(r['box_sha256']==read(f/'ACCEPTANCE.json')['stage']['sha256'] and r['checkpoint_report_sha256']==sha(f/'native4/REPORT.json') and r['ledger_sha256']==sha(p/'feedback-lines.npz'),'feedback identity')
    with np.load(p/'feedback-lines.npz',allow_pickle=False) as z:
        power,vol,code=z['power'],z['volume_cm3'],z['code'];require(power.shape==code.shape==(64,33) and np.isfinite(power).all() and np.all(power>=0) and not np.any(power[code==0]),'feedback power')
        for k in range(len(z['coefficient_paths'])):
            np.testing.assert_allclose((power*(code==k)).sum(0),z['power_by_path'][:,k],rtol=2e-12,atol=0)
            np.testing.assert_allclose((vol[:,None]*(code==k)).sum(0),z['volume_by_path'][:,k],rtol=2e-12,atol=0)
        np.testing.assert_allclose(z['volume_by_path'].sum(1),vol.sum(),rtol=2e-12,atol=0)
    return r
def radial(p):
    r=read(p/'REPORT.json');require(r['status']=='PASS_M12116_SUPERWIND' and r['same_domain'],'radial status')
    classify_superwind(r['provenance'],r['pair'])
    require(r['library_sha256']==read(NEW/'ACCEPTANCE.json')['original_library_sha256'],'radial library provenance')
    for k,v in r['files'].items():require(sha(p/k)==v,'radial file receipt')
    with np.load(p/'native128.npz',allow_pickle=False) as a,np.load(p/'split256.npz',allow_pickle=False) as b:
        np.testing.assert_array_equal(a['faces_cm'],b['faces_cm'][::2])
        np.testing.assert_array_equal(a['energy_edges_eV'],b['energy_edges_eV'])
        np.testing.assert_allclose(restrict_shells(a['faces_cm'],b['faces_cm'],b['hydrogen_density_cm3']),a['hydrogen_density_cm3'],rtol=2e-12)
        for k0,k1 in [('energy_faces_erg_s','source_energy_erg_s'),('photon_faces_s','source_photon_s')]:
            ref=a[k0][3];got=b[k0][3,::2];scale=np.where(a[k1]>0,a[k1],1.)
            require(float(np.max(abs(got-ref)/scale))<=2e-12,'independent radial split parity')
        for key in ('archived_full_energy_faces_erg_s','archived_full_photon_faces_s'):
            ref=a[key];got=b[key][::2];scale=np.where(ref[0]>0,ref[0],1.)
            require(np.max(abs(got-ref)/scale)<=2e-12,'full-state radial parity')
        f=float(np.max(abs(restrict_shells(a['faces_cm'],b['faces_cm'],b['fractions'][2])-a['fractions'][2])))
        np.testing.assert_allclose(f,r['coupled_fraction_absolute'],rtol=2e-10,atol=1e-14)
    for data in r['runs'].values():
        require(data['max_residual']<=1e-7 and data['energy_closure']<=1e-10 and data['line']['max_shell_volume_error']<=2e-3,'radial solve gate')
        require(all(v<=2e-12 for d in data['rt1d_parity'].values() for v in d.values()),'RT1D parity')
    return r
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('workstation-archive','supplement-archive','out-dir'):p.add_argument('--'+k,type=Path,required=True)
    for k in ('candidate','reference','feedback','superwind'):p.add_argument('--'+k,type=Path)
    p.add_argument('--archive-only',action='store_true');a=p.parse_args()
    audit=archive_audit(a.workstation_archive,a.supplement_archive)
    if a.archive_only:report=dict(status='PASS_RETAINED_DIRECT_SPECTRA_AND_ARCHIVED_PRODUCTS',archive=audit)
    else:
        require(all((a.candidate,a.reference,a.feedback,a.superwind)),'all four integration inputs required')
        require(not any(a.out_dir.resolve().is_relative_to(x.resolve()) or x.resolve().is_relative_to(a.out_dir.resolve()) for x in (a.candidate,a.reference,a.feedback,a.superwind)),'separate output')
        report=dict(status='PASS_M12116_INTEGRATION_PENDING_REVIEW',archive=audit,render=render(a.candidate,a.reference),feedback=feedback(a.feedback),superwind=radial(a.superwind),scientific_acceptance='PENDING_REVIEW',scope='no full native BHW, no global coupled feedback across A64, unchanged direct spectral regression reused')
    a.out_dir.mkdir(parents=True,exist_ok=False);dump(a.out_dir/'REPORT.json',report);print(report['status'])
if __name__=='__main__':main()
