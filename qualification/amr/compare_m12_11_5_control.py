#!/usr/bin/env python3
"""Verify equal complete local branch-rate vectors and matched warm rows."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from qualify_m12_11_5 import LINES,sha,read,require,dump,parent_ids
def collect(replay,control,parents,parents_sha,common):
    a=read(replay/'REPORT.json');b=read(control/'REPORT.json')
    require(b['status']=='PASS_MATCHED_PARENT_CONTROL' and b['identity']['matched_parent_sha256']==parents_sha,'control receipt')
    require({k:v for k,v in b['identity'].items() if k!='matched_parent_sha256'}==a['identity'],'identical control providers')
    keys={};result={};max_error=0.
    for meta in a['ranks']:
        p=replay/meta['file'];require(sha(p)==meta['sha256'],'replay receipt')
        with np.load(p,allow_pickle=False) as z:
            m=np.isin(z['parent'],parents)&(z['eligible_volume'][:,1]>0)
            for i in np.flatnonzero(m):
                key=(int(z['side'][i]),int(z['ids'][i]));require(key not in keys,'duplicate replay key')
                keys[key]=(int(z['parent'][i]),z['eligible_volume'][i,1],z['power'][i,1].copy(),z['warm_state'][i,:2].copy())
    for meta in b['ranks']:
        p=control/meta['file'];require(sha(p)==meta['sha256'] and meta['charge']<=1e-7 and meta['stationarity']<=1e-7 and meta['ray_length']<=2e-12,'control gate')
        with np.load(p,allow_pickle=False) as z:
            require(len(z['ids'])==meta['rows'] and list(z['line_names'])==list(LINES),'control rows')
            np.testing.assert_array_equal(parent_ids(z['side'],z['ids']),z['parent'])
            for i in range(len(z['ids'])):
                key=(int(z['side'][i]),int(z['ids'][i]));require(key in keys,'unexpected control key')
                parent,v,old,state=keys.pop(key);require(parent==z['parent'][i] and v==z['volume'][i],'exact selected volume')
                np.testing.assert_array_equal(z['warm_state'][i,:2],state)
                rate=z['photo_rates'][i];power=z['power'][i];code=z['code'][i]
                require(rate.ndim==1 and rate.size>0 and np.all(np.isfinite(rate)&(rate>=0)) and np.all(np.isfinite(power)&(power>=0)) and not np.any(power[code==0]) and np.all((code>=0)&(code<6)),'control rate and support')
                if parent in common:
                    base=common[parent];np.testing.assert_allclose(rate,base,rtol=2e-12,atol=0)
                    max_error=max(max_error,float(np.max(np.divide(abs(rate-base),np.maximum(rate,base),out=np.zeros_like(rate),where=np.maximum(rate,base)>0))))
                else:common[parent]=rate.copy()
                row=result.setdefault(parent,np.zeros((2,4)));row[0]+=old;row[1]+=power
    require(not keys,'missing controlled warm rows')
    return result,max_error
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('u64','a128','u64-control','a128-control','parents','out-dir'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();parents=read(a.parents)
    require(len(set(parents))==len(parents) and 0<len(parents)<=160,'bounded unique parents')
    common={};x,e=collect(a.u64,a.u64_control,parents,sha(a.parents),common);y,f=collect(a.a128,a.a128_control,parents,sha(a.parents),common)
    require(set(common)==set(parents),'no warm support in selected parent')
    rows=[]
    for i in parents:
        u=x.get(i,np.zeros((2,4)));v=y.get(i,np.zeros((2,4)))
        for j,line in enumerate(LINES):
            actual=float(v[0,j]-u[0,j]);fixed=float(v[1,j]-u[1,j]);rows.append(dict(parent=i,line=line,u64_actual=float(u[0,j]),a128_actual=float(v[0,j]),u64_common_field=float(u[1,j]),a128_common_field=float(v[1,j]),actual_delta=actual,common_field_delta=fixed,field_position_effect=actual-fixed))
    a.out_dir.mkdir(parents=True,exist_ok=False)
    with (a.out_dir/'control.csv').open('w') as fhandle:
        w=csv.DictWriter(fhandle,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    dump(a.out_dir/'REPORT.json',dict(status='PASS_MATCHED_LOCAL_RADIATION_PENDING_REVIEW',parents=len(parents),max_relative_photo_rate_error=max(e,f),control_csv_sha256=sha(a.out_dir/'control.csv'),parents_sha256=sha(a.parents),scope='warm only; common parent-center attenuation and dilution, no temperature/density changes; actual-minus-common-field difference is a control, not unique causal decomposition'))
    print('PASS_MATCHED_LOCAL_RADIATION_PENDING_REVIEW')
if __name__=='__main__':main()
