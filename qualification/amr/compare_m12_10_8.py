#!/usr/bin/env python3
"""Review all 33 integrated products against common-shield Uniform64."""
import argparse,csv,json,hashlib
from pathlib import Path
import numpy as np
from chianti_tools.rt.application_integration import relative_l1

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def read(p):return json.loads(p.read_text())

def spec(p):
    with (p/'selected_line_spectrum.csv').open() as f:return {r['line']:r for r in csv.DictReader(f)}

def ratio(a,b):return a/b if b else (1. if a==0 else None)

def compare(ref,other):
    a,b=spec(ref),spec(other)
    if list(a)!=list(b) or len(a)!=33:raise ValueError('33 ordered lines required')
    ra,rb=[read(p/'REPORT.json') for p in (ref,other)]
    if any(r['status']!='PASS_M12108_RENDER' for r in (ra,rb)) or ra['shield_state_sha256']!=rb['shield_state_sha256'] or ra['shield_report_sha256']!=rb['shield_report_sha256']:raise ValueError('common shield and successful renders required')
    rows=[]
    for name in a:
        x,y=a[name],b[name]
        row=dict(line=name,geometry=rb['geometry'],intrinsic_ratio=ratio(float(y['intrinsic_erg_s']),float(x['intrinsic_erg_s'])),known_fraction_delta=float(y['known_geometric_fraction'])-float(x['known_geometric_fraction']),approximate_power_fraction=(float(y['approximate_recovery_erg_s'])/float(y['intrinsic_erg_s']) if float(y['intrinsic_erg_s']) else None))
        with np.load(ref/'maps'/f'{name}.npz',allow_pickle=False) as m,np.load(other/'maps'/f'{name}.npz',allow_pickle=False) as n:
            row['intrinsic_map_l1']=relative_l1(n['intrinsic_voxel_power'],m['intrinsic_voxel_power'])
            row['coverage_map_l1']=relative_l1(n['known_geometric_fraction'],m['known_geometric_fraction'])
            for i,axis in enumerate('xyz'):
                av,bv=m['emergent_intensity'][i],n['emergent_intensity'][i]
                common=np.isfinite(av)&np.isfinite(bv)
                row[f'{axis}_common_valid_sky_fraction']=float(common.mean())
                row[f'{axis}_emergent_map_l1_common']=relative_l1(bv[common],av[common]) if common.any() else None
        with np.load(ref/'ppv'/f'{name}.npz',allow_pickle=False) as m,np.load(other/'ppv'/f'{name}.npz',allow_pickle=False) as n:
            np.testing.assert_array_equal(m['velocity_edges_km_s'],n['velocity_edges_km_s'])
            for i,axis in enumerate('xyz'):
                col=f'emergent_{axis}_isotropic_equiv_erg_s'
                row[f'{axis}_emergent_ratio']=ratio(float(y[col]),float(x[col]))
                for archive,r in ((m,x),(n,y)):
                    actual=archive['profile'][i].sum()+archive['tails'][i].sum()+archive['unprofiled_power'][i]
                    np.testing.assert_allclose(actual,float(r[col]),rtol=2e-10,atol=0)
                for d in ('horizontal','vertical'):
                    row[f'{axis}_pv_{d}_l1']=relative_l1(n[f'{axis}_pv_{d}'],m[f'{axis}_pv_{d}'])
                row[f'{axis}_profile_l1']=relative_l1(n['profile'][i],m['profile'][i])
                mm,nn=m[f'{axis}_moments'],n[f'{axis}_moments']
                for j,label in ((1,'centroid'),(4,'dispersion')):
                    valid=(mm[0]>0)&(nn[0]>0)&np.isfinite(mm[j])&np.isfinite(nn[j])
                    weight=mm[0][valid]
                    row[f'{axis}_{label}_weighted_abs_kms']=float(np.average(abs(nn[j][valid]-mm[j][valid]),weights=weight)) if weight.sum()>0 else None
        rows.append(row)
    return rows

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('u64','a64','a128','shield','spectra','superwind','out-dir'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();out=a.out_dir.resolve()
    if any(out.is_relative_to(x.resolve()) or x.resolve().is_relative_to(out) for x in (a.u64,a.a64,a.a128,a.shield,a.spectra,a.superwind)):raise ValueError('independent output')
    reports={k:read(getattr(a,k)/'REPORT.json') for k in ('u64','a64','a128','shield','spectra','superwind')}
    for k in ('u64','a64','a128'):
        r=reports[k]
        if r['geometry']!=k or r['shield_report_sha256']!=sha(a.shield/'REPORT.json') or r['shield_state_sha256']!=reports['shield']['state_sha256']:raise ValueError('matched integration inputs')
        if sha(getattr(a,k)/'recovery_ledger.npz')!=r['ledger_sha256']:raise ValueError('ledger receipt')
    if reports['spectra']['source_report_sha256']!=sha(a.shield/'REPORT.json') or reports['spectra']['source_state_sha256']!=reports['shield']['state_sha256']:raise ValueError('spectral receipt')
    rows=compare(a.u64,a.a64)+compare(a.u64,a.a128)
    out.mkdir(parents=True,exist_ok=False)
    with (out/'comparison.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    all_pass=reports['spectra']['status']=='PASS_M12108_SPECTRA' and reports['superwind']['status']=='PASS_M12108_SUPERWIND'
    summary=dict(status='PASS_INTEGRATED_PRODUCTS_PENDING_SCIENTIFIC_REVIEW' if all_pass else 'PARTIAL_INTEGRATION',lines=33,comparison_rows=len(rows),reference='Uniform64 common-shield',wall_seconds={k:r.get('wall_seconds') for k,r in reports.items()},report_sha256={k:sha(getattr(a,k)/'REPORT.json') for k in reports},superwind_pair=reports['superwind']['pair'],scientific_acceptance='PENDING_REVIEW',scope='descriptive spatial/velocity differences; no unearned convergence threshold')
    (out/'REPORT.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n');print(summary['status'])
    if not all_pass:raise SystemExit(1)
if __name__=='__main__':main()
