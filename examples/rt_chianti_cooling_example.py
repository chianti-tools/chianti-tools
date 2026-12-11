#!/usr/bin/env python3
"""Evaluate partial CHIANTI cooling at the accepted M12.5e archived AGN state."""
import argparse,json
from pathlib import Path
import numpy as np
from chianti_tools import rt

ROOT=Path(__file__).resolve().parents[1]
Z=(1,2,6,7,8,10,12,14,16,26)
ABUND=[1.,.085,2.7e-4,6.8e-5,4.9e-4,8.5e-5,4e-5,3.2e-5,1.3e-5,3.2e-5]

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--chianti-root',type=Path,required=True);p.add_argument('--state-json',type=Path,default=ROOT/'qualification/private/m12_5/m12_5e/workstation_final/m12_5e.json');p.add_argument('--missing',choices=['raise','partial'],default='raise');p.add_argument('--density-mode',choices=['low_density','fixed_density'],default='low_density');a=p.parse_args()
    s=json.loads(a.state_json.read_text())['cases']['agn']['roots'][0]['solution'];l=rt.IonLayout(Z);t=s['temperature_K'];state=rt.PlasmaState(l,[t],[100.],ABUND,[s['fractions']],temperature_origin='external');c=rt.ChiantiCooling(a.chianti_root);table=c.prepare_table(l,[t,t*1.001],missing=a.missing,density_mode=a.density_mode,electron_density_cm3=s['ne'] if a.density_mode=='fixed_density' else None);r=table.volume_rates(state);gf=rt.GnatFerlandCooling(ROOT/'atomic/cooling').prepare_table(l).volume_rates(state)
    print(json.dumps({'temperature_K':t,'electron_density_cm3':float(r.electron_density_cm3[0]),'density_mode':table.density_mode,'CEL_including_two_photon':float(r.line_power[0]),'DI':float(r.direct_ionization_power[0]),'EA_threshold_approximation':float(r.excitation_autoionization_power[0]),'partial_modern_total':float(r.total_power[0]),'GF2012_total_separate':float(gf.total_power[0]),'missing_CEL':{f'{z}:{q}':reason for (z,q),reason in table.issues.items()},'coverage_complete':not bool(np.any(table.missing_cel))},indent=2))
    return 0

if __name__=='__main__':raise SystemExit(main())
