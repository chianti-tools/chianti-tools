#!/usr/bin/env python3
"""Optional independent CHIANTI/ChiantiPy rate diagnostic for M12.4 preparation.

Requires an uncleaned external database and ChiantiPy. Run in a fresh process.
This is not a production rate provider. Absent/unsupported records remain
explicitly unknown; a missing file is never interpreted as a physical zero.
"""
import argparse,json,os
from pathlib import Path
import numpy as np
from audit_m12_1 import PRIORITY


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--chianti-root',type=Path,required=True)
    p.add_argument('--atomic-root',type=Path,default=Path(__file__).resolve().parents[2]/'atomic')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args(); root=a.chianti_root.resolve(strict=True)
    os.environ['XUVTOP']=str(root)
    # Import only after fixing the external database environment.
    import ChiantiPy
    import ChiantiPy.core as ch
    from chianti_tools import rt,pie
    from chianti_tools.rt.atomic import audit_atomic_coverage
    t=np.geomspace(1e4,1e7,61)
    inventory=rt.inventory_chianti_rates(root)
    legacy=audit_atomic_coverage(a.atomic_root,elements=PRIORITY,temperatures_K=t,chianti_root=root)
    symbols={z:s.lower() for s,z in pie.ATOMIC_NUMBERS.items()}
    def rate(ion,kind,required):
        # ChiantiPy can return zero arrays for missing data. Do not accept them
        # as physical values: require an explicit source file before calling.
        paths=[root/ion.split('_')[0]/ion/(ion+'.'+ext) for ext in required]
        present=[str(x.relative_to(root)) for x in paths if x.is_file()]
        if not present: return {'status':'missing_data','rate_cm3_s':None,'files':[]}
        try:
            obj=ch.ion(ion,temperature=t,eDensity=1.,setup=False)
            method,attr={'ionization':('ionizRate','IonizRate'),'RR':('rrRate','RrRate'),'DR':('drRate','DrRate')}[kind]
            getattr(obj,method)();v=np.asarray(getattr(obj,attr)['rate'],float)
            if v.shape!=t.shape or np.any(~np.isfinite(v)) or np.any(v<0) or not np.any(v>0):
                raise ValueError('invalid shape, nonfinite, negative or all-zero result')
            return {'status':'evaluated_diagnostic','files':present,'rate_cm3_s':v.tolist()}
        except Exception as exc:
            return {'status':'evaluation_failed','files':present,'rate_cm3_s':None,'error':str(exc)}
    rows=[]
    legacy_rows={(e['Z'],r['q_lower']):r for e in legacy['elements'] for r in e['transitions']}
    def compare(current,old):
        if current['rate_cm3_s'] is None or old is None:
            return {'status':'not_compared_missing_or_unsupported'}
        a=np.asarray(current['rate_cm3_s'],float);b=np.asarray(old,float)
        good=np.isfinite(a)&np.isfinite(b)&(a>0)&(b>0)
        return {'status':'diagnostic_only','positive_nodes':int(good.sum()),
                'max_abs_log10_difference':float(np.max(np.abs(np.log10(a[good])-np.log10(b[good])))) if np.any(good) else None}
    for z in PRIORITY:
        s=symbols[z]
        for q in range(z):
            lo=f'{s}_{q+1}';up=f'{s}_{q+2}'
            rows.append({'Z':z,'q_lower':q,'ionization':rate(lo,'ionization',['diparams']),
                         'RR':rate(up,'RR',['rrparams']),
                         'DR':{'status':'not_applicable_bare_ion','rate_cm3_s':None,'files':[]} if q+1==z else rate(up,'DR',['drparams'])})
    for row in rows:
        old=legacy_rows[row['Z'],row['q_lower']]
        row['legacy_comparison']={'ionization_DI_plus_EA_vs_legacy_direct':compare(row['ionization'],old['collisional_cm3_s']),
                                  'RR':compare(row['RR'],old['rr_cm3_s'])}
    result={'scope':'external diagnostic, no automatic production substitution; .trparams and advanced model rates not evaluated',
            'chiantipy_version':getattr(ChiantiPy,'__version__',None),'temperature_K':t.tolist(),
            'inventory':inventory,'legacy':legacy,'transitions':rows}
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for k in ('ionization','RR','DR'):
        counts={}
        for r in rows: counts[r[k]['status']]=counts.get(r[k]['status'],0)+1
        print(k,counts)
if __name__=='__main__': main()
