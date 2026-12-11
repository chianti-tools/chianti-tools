#!/usr/bin/env python3
"""External raw-fit parity gate: full qualified CHIANTI 11.0.2 required."""
import argparse,json,hashlib,traceback
from pathlib import Path
import numpy as np
from chianti_tools import rt,cie

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chianti-root',type=Path,required=True);p.add_argument('--rate-comparison',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--ngl',type=int,default=20);a=p.parse_args()
    result={'scope':__doc__,'gates':{},'diagnostics':{}};g=result['gates'];d=result['diagnostics']
    try:
        ref=rt.ElectronRateTable.from_comparison(a.rate_comparison);l=ref.layout;t=ref.temperature_K
        raw=rt.ChiantiElectronRates(a.chianti_root);tab=raw.prepare_table(l,t,ngl=a.ngl)
        source=json.loads(a.rate_comparison.read_text());inventory=rt.inventory_chianti_rates(a.chianti_root)
        g['same_inventory']=inventory==source['inventory']
        for name,x,y in [('ionization',tab.collisional_cm3_s,ref.collisional_cm3_s),('RR',tab.rr_cm3_s,ref.rr_cm3_s),('DR',tab.dr_cm3_s,ref.dr_cm3_s)]:
            mask=y>1e-80;err=np.divide(np.abs(x-y),y,out=np.zeros_like(x),where=mask);idx=np.unravel_index(np.argmax(err),err.shape)
            d[name]={'max_relative_error_above_1e-80':float(err[idx]),'worst_temperature_K':float(t[idx[0]]),'worst_packed_stage':int(idx[1]),'max_absolute_error_cm3_s':float(np.max(np.abs(x-y))),'reference_zero_candidate_nonzero':int(np.count_nonzero((y==0)&(x>0)))}
            g[name+'_parity']=bool(err[idx]<.01 and not np.any((y<=1e-80)&(x>1e-80)))
        eq=cie.read_ioneq(root=a.chianti_root);sel=(eq.temperature>=t[0])&(eq.temperature<=t[-1]);tt=eq.temperature[sel];c,r,dr=tab.evaluate(tt)
        ab=np.array([1,.085]+[1e-4]*8);sol=rt.solve_equilibrium(l,tt,np.ones(len(tt)),ab,c,r+dr,photoionization_s=np.zeros(l.nstages));d['chianti_ioneq_max_element_L1']={str(z):float(np.max(np.sum(np.abs(sol.state.fractions[:,lo:hi]-np.column_stack([eq.ion_fraction(z,q+1)[sel] for q in range(z+1)])),axis=1))) for z,lo,hi in zip(l.atomic_numbers,l.offsets[:-1],l.offsets[1:])}
        d['ioneq_sha256']=hashlib.sha256(eq.path.read_bytes()).hexdigest();d['ioneq_policy']='diagnostic only; advanced and total-rate prescriptions may differ';d['source_sha256']=raw.source_sha256
    except Exception as exc:
        result['error']=str(exc);result['traceback']=traceback.format_exc();g['complete_raw_evaluation']=False
    else:g['complete_raw_evaluation']=True
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));raise SystemExit(0 if g and all(g.values()) else 1)
if __name__=='__main__':main()
