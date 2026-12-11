#!/usr/bin/env python3
"""Qualify source spectra and conservative grouping (no atomic or RT solve)."""
import argparse,json
from pathlib import Path
import numpy as np
from chianti_tools import rt
from chianti_tools.rt.sed import RYD_EV
from audit_m12_1 import verify_frozen_source,digest

def main():
    p=argparse.ArgumentParser(); p.add_argument('--sed-dir',type=Path,required=True); p.add_argument('--out',type=Path,default=Path('m12_2.json')); p.add_argument('--relative-spectrum',type=Path); a=p.parse_args(); d=a.sed_dir
    h=rt.SEDHistory.from_starburst99(d/'evolving/standard.spectrum1'); fixed=rt.SED.from_starburst99(d/'standard.spectrum1'); agn=rt.SED.from_table(d/'pg1211_sed.dat',format='log_nu_log_nuLnu')
    rows=[]; gates={'fixed_samples':len(fixed.energy_eV)==1221,'agn_samples':len(agn.energy_eV)==41,'ages':np.array_equal(h.ages_myr,np.arange(1,11)),'history_samples':all(len(s.energy_eV)==1221 for s in h.spectra),'frozen':verify_frozen_source()['pass']}
    for name,s in [('fixed',fixed),('agn',agn)]+[(f'age_{t:g}',s) for t,s in zip(h.ages_myr,h.spectra)]:
        L=s.bolometric_luminosity(); Q=s.photon_rate(); errs=[]
        for n in (32,128,512):
            g=rt.EnergyGrid.logarithmic(s.energy_eV[0],s.energy_eV[-1],n,thresholds_eV=[13.6,24.6,54.4]).bin(s)
            errs.append(max(abs(g.luminosity_erg_s.sum()/L-1),abs(g.photon_rate_s.sum()/Q-1)))
        gates[name+'_conservation']=max(errs)<1e-12
        rows.append(dict(name=name,samples=len(s.energy_eV),energy_range_eV=s.energy_eV[[0,-1]].tolist(),luminosity_erg_s=L,L_bolometric_erg_s=L,L_H_ionizing_erg_s=s.ionizing_luminosity(),L_ionizing_1_1000ryd_erg_s=s.ionizing_luminosity(RYD_EV,1000*RYD_EV),Q_H=s.photon_rate(13.6),Q_HeI=s.photon_rate(24.6),Q_HeII=s.photon_rate(54.4),max_group_relative_error=max(errs)))
    q=np.loadtxt(d/'evolving/standard.quanta1',skiprows=7)
    comparison=[]
    for row,ref in zip(rows[2:],q):
        comparison.append(dict(age_myr=ref[0]/1e6,delta_logL=np.log10(row['luminosity_erg_s'])-ref[7],delta_logQH=np.log10(row['Q_H'])-ref[1],delta_logQHeI=np.log10(row['Q_HeI'])-ref[3],delta_logQHeII=np.log10(row['Q_HeII'])-ref[5]))
    gates={k:bool(v) for k,v in gates.items()}
    result=dict(gates=gates,frozen=verify_frozen_source(),spectra=rows,starburst99_comparison=comparison,source_sha256={str(f.relative_to(d)):digest(f) for f in sorted(d.rglob('*')) if f.is_file()},scope='Source integrations only; Starburst99 comparison diagnostic, no RT or PIE.')
    if a.relative_spectrum is not None:
        target=1.567e45
        s=rt.SED.from_shape(a.relative_spectrum,format='nu_nuFnu',ionizing_luminosity_erg_s=target)
        actual=s.ionizing_luminosity(RYD_EV,1000*RYD_EV)
        gates['relative_pg1211_normalization']=bool(np.isclose(actual,target,rtol=1e-12,atol=0))
        result['relative_pg1211']=dict(samples=len(s.energy_eV),sha256=digest(a.relative_spectrum),L_bolometric_erg_s=s.bolometric_luminosity(),L_ionizing_1_1000ryd_erg_s=actual,target_erg_s=target,Q_H=s.photon_rate(13.6))
    a.out.write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2)); print(f'{sum(gates.values())}/{len(gates)} gates passed'); return 0 if all(gates.values()) else 1
if __name__=='__main__': raise SystemExit(main())
