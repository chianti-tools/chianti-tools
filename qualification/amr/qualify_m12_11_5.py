#!/usr/bin/env python3
"""Review existing ledger receipts and new targeted spatial replay."""
import argparse,json,csv,hashlib
from pathlib import Path
import numpy as np
from chianti_tools.rt.bhw_warm_sensitivity import LINES,BASE,parent_ids,accumulate,signed_summary
from chianti_tools.rt.bhw_emission_refinement import validate_partition
ROOT=Path(__file__).resolve().parents[2]
FROZEN=ROOT/'frozen-references/v0.6.10-M12.10.8'
INPUTS=ROOT/'frozen-references/v0.6.11-M12.11.5-inputs'
GEOMS=('u64','a64','a128')
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def read(p):return json.loads(p.read_text())
def require(x,msg):
    if not x:raise ValueError(msg)
def dump(p,d):p.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
def frozen(g):
    r=read(FROZEN/f'm12_10_8-{g}'/'REPORT.json')
    p=INPUTS/f'{g}.npz';require(sha(p)==r['ledger_sha256'],'archived ledger receipt')
    with np.load(p,allow_pickle=False) as z:
        j=[list(z['line_names']).index(n) for n in LINES]
        p,v=z['power'][:,j,:],z['volume'][:,j,:]
        require(np.all(np.isfinite(p)&(p>=0)) and np.all(np.isfinite(v)&(v>=0)) and not p[:,:,0].any(),'archived support')
        np.testing.assert_allclose(v.sum(2),np.broadcast_to(z['eligible_volume'][:,None],(3,4)),rtol=2e-12)
        np.testing.assert_allclose(p.sum(2),z['population_power'][:,j,:].sum(2),rtol=2e-12)
        return r,p,v,list(z['coefficient_paths'])
def archived():
    data={g:frozen(g) for g in GEOMS}
    for g,(r,*_) in data.items():
        for k in ('shield_report_sha256','shield_state_sha256'):require(r[k]==data['u64'][0][k],'shared radiation')
    a=data['u64'][1];rows=[]
    for g,(_,b,v,paths) in data.items():
        for j,line in enumerate(LINES):
            d=b[:,j]-a[:,j]
            rows.append(dict(geometry=g,line=line,intrinsic_erg_s=float(b[:,j].sum()),ratio_to_u64=float(b[:,j].sum()/a[:,j].sum()),
              warm_power=float(b[1,j].sum()),warm_inherited_delta=float(d[1,1]),net_delta=float(d.sum()),
              phase_path_power=b[:,j].tolist(),phase_path_volume=v[:,j].tolist()))
    return dict(status='PASS_ARCHIVED_AGGREGATE_ONLY',lines=list(LINES),coefficient_paths=paths,rows=rows,
                scope='previously accepted integrated power and support; no new spatial localization')
def load_run(path,g):
    r=read(path/'REPORT.json');a,p,v,paths=frozen(g);ident=r['identity']
    require(r['status']=='PASS_TARGETED_REPLAY' and ident['geometry']==g and ident['source_mask_side']==32,'replay identity')
    for k in ('geometry_sha256','shield_report_sha256','shield_state_sha256'):require(ident[k]==a[k],'frozen '+k)
    P=np.zeros((BASE**3,3,4));V=np.zeros(P.shape+(len(paths),));L=np.zeros(p.shape)
    keys=[];tops=[];weighted=np.zeros((BASE**3,4,8)); mask_count=np.zeros(BASE**3,np.int64);rows=0
    for meta in r['ranks']:
        f=path/meta['file'];require(f.parent==path and sha(f)==meta['sha256'],'rank receipt')
        require(meta['charge']<=1e-7 and meta['stationarity']<=1e-7 and meta['ray_length']<=2e-12,'plasma gate')
        with np.load(f,allow_pickle=False) as z:
            side,ids=z['side'],z['ids'];parent=parent_ids(side,ids)
            np.testing.assert_array_equal(parent,z['parent'])
            require(len(ids)==meta['rows'] and list(z['line_names'])==list(LINES) and list(z['coefficient_paths'])==paths,'rank inventory')
            volume=z['eligible_volume'];power=z['power'];code=z['code'];warm=z['warm_state'];mask=z['nuclear']
            require(mask.dtype.kind=='b' and not volume[mask].any() and not power[mask].any() and not code[mask].any(),'source exclusion')
            require(warm.shape==(len(ids),8) and np.isfinite(warm).all() and not np.any(warm<0) and np.all(warm[:,3:6]<=1) and not warm[volume[:,1]==0].any() and np.all(warm[volume[:,1]>0,:3]>0),'warm state')
            pp,vv,ll=accumulate(parent,power,code,volume,len(paths));P+=pp;V+=vv;L+=ll
            keys.append(np.column_stack((side,ids)));rows+=len(ids)
            np.add.at(mask_count,parent[mask],1)
            for j in range(4):
                np.add.at(weighted[:,j,:],parent,warm*power[:,1,j,None])
                # Rank-top 20 is sufficient to obtain global top 20.
                order=np.argsort(-power[:,1,j],kind='stable')[:20]
                for i in order:
                    if power[i,1,j]>0:tops.append(dict(line=LINES[j],parent=int(parent[i]),side=int(side[i]),id=int(ids[i]),power=float(power[i,1,j]),volume=float(volume[i,1]),code=int(code[i,1,j]),warm_state=warm[i].tolist()))
    keys=np.concatenate(keys);validate_partition(keys[:,0],keys[:,1])
    require(rows==r['rows']==a['emission_leaves'],'complete disjoint cover')
    np.testing.assert_allclose(L,p,rtol=2e-9,atol=0)
    np.testing.assert_allclose(V.sum(0),v,rtol=2e-9,atol=0)
    np.testing.assert_allclose(P.sum(0),p.sum(2),rtol=2e-9,atol=0)
    tops=[t for line in LINES for t in sorted((t for t in tops if t['line']==line),key=lambda t:(-t['power'],t['side'],t['id']))[:20]]
    return r,P,V,mask_count,tops,weighted
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive-only',action='store_true')
    for g in GEOMS:p.add_argument('--'+g,type=Path)
    p.add_argument('--out-dir',type=Path,required=True);a=p.parse_args()
    ar=archived()
    if a.archive_only:
        a.out_dir.mkdir(parents=True,exist_ok=False);dump(a.out_dir/'REPORT.json',ar);print(ar['status']);return
    require(all(getattr(a,g) for g in GEOMS),'all replay geometries required')
    require(not any(a.out_dir.resolve().is_relative_to(getattr(a,g).resolve()) or getattr(a,g).resolve().is_relative_to(a.out_dir.resolve()) for g in GEOMS),'separate outputs')
    data={g:load_run(getattr(a,g),g) for g in GEOMS};ref=data['u64']
    for g,(r,P,V,mask,_,weighted) in data.items():
        for k in ('shield_report_sha256','shield_state_sha256','source_mask_side','library_sha256','input_manifest','sed_sha256'):
            require(r['identity'][k]==ref[0]['identity'][k],'identical '+k)
        np.testing.assert_array_equal(mask>0,ref[3]>0)
        np.testing.assert_allclose(V.sum(-1),ref[2].sum(-1),rtol=2e-9,atol=0)
    out=a.out_dir;out.mkdir(parents=True,exist_ok=False);summary=[];hot=[]
    for g in ('a64','a128'):
        for j,line in enumerate(LINES):
            for k,phase in enumerate(('cold','warm','hot','total')):
                A=ref[1][:,k,j] if k<3 else ref[1][:,:,j].sum(1)
                B=data[g][1][:,k,j] if k<3 else data[g][1][:,:,j].sum(1)
                s=signed_summary(A,B);summary.append(dict(geometry=g,line=line,phase=phase,**s))
                for i in s['top_parent_ids']:
                    hot.append(dict(geometry=g,line=line,phase=phase,parent=i,reference=float(A[i]),candidate=float(B[i]),delta=float(B[i]-A[i])))
    with (out/'hotspots.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=['geometry','line','phase','parent','reference','candidate','delta']);w.writeheader();w.writerows(hot)
    np.savez_compressed(out/'parent-ledger.npz',line_names=LINES,phase_names=['cold','warm','hot'],coefficient_paths=ar['coefficient_paths'],parent_side=BASE,
        **{g+'_power':data[g][1] for g in GEOMS},**{g+'_volume':data[g][2] for g in GEOMS},**{g+'_mask':data[g][3]>0 for g in GEOMS})
    dump(out/'warm-top-leaves.json',dict(columns=['T_K','nH_cm3','ne_cm3','f_O2','f_Fe25','f_Fe26','O2_photo_s','Fe25_photo_s'],geometries={g:data[g][4] for g in GEOMS}))
    selected=sorted({i for r in summary if r['geometry']=='a128' and r['phase']=='warm' for i in r['top_parent_ids']})
    require(bool(selected),'at least one warm excess parent')
    dump(out/'matched-parents.json',selected)
    state_cols=['T_K','nH_cm3','ne_cm3','f_O2','f_Fe25','f_Fe26','O2_photo_s','Fe25_photo_s']
    states=[]
    for g in GEOMS:
        for i in selected:
            for j,line in enumerate(LINES):
                power=data[g][1][i,1,j]
                vals=data[g][5][i,j]/power if power else [None]*len(state_cols)
                states.append(dict(geometry=g,parent=i,line=line,warm_power=float(power),**{k:(float(v) if v is not None else None) for k,v in zip(state_cols,vals)}))
    dump(out/'hotspot-warm-state.json',dict(scope='warm line-power-weighted averages; null means zero emitted power, not zero temperature or density',rows=states))
    dump(out/'REPORT.json',dict(status='PASS_TARGETED_LOCALIZATION_PENDING_REVIEW',archive=ar,summary=summary,report_hashes={g:sha(getattr(a,g)/'REPORT.json') for g in GEOMS},parent_ledger_sha256=sha(out/'parent-ledger.npz'),warm_top_leaves_sha256=sha(out/'warm-top-leaves.json'),hotspots_sha256=sha(out/'hotspots.csv'),hotspot_warm_state_sha256=sha(out/'hotspot-warm-state.json'),matched_parents_sha256=sha(out/'matched-parents.json'),
            scope='same source and shared frozen shield; local center dilution/columns can vary with geometry; signed parent-local power differences, not a causal decomposition or convergence claim'))
    print('PASS_TARGETED_LOCALIZATION_PENDING_REVIEW')
if __name__=='__main__':main()
