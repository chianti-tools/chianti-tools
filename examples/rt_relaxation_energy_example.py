#!/usr/bin/env python3
"""Known fluorescence and ionic-potential power on a supplied plasma state."""
import argparse
from pathlib import Path
import numpy as np
from chianti_tools import rt


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--atomic-root',type=Path,default=Path('atomic'))
    p.add_argument('--chianti-root',type=Path,required=True)
    p.add_argument('--sed',type=Path,required=True,help='PG1211 relative nu,nuFnu shape')
    p.add_argument('--threads',type=int,default=8)
    a=p.parse_args();root=a.atomic_root
    data=rt.PhotoCrossSections(root);ap=rt.AugerProbabilities(root/'auger/table2');fl=rt.FluorescenceYields(root/'auger/table3');ip=rt.IonizationPotentials(a.chianti_root)
    layout=rt.IonLayout((1,2,6,7,8,10,12,14,16,26))
    grid=rt.EnergyGrid.logarithmic(1.,1e5,512,thresholds_eV=data.thresholds(layout,model='subshell'))
    kernels=rt.RelaxationEnergyKernels.prepare(data,ap,fl,ip,layout,grid,missing_auger='single',missing_fluorescence='partial')
    # Illustrative supplied neutral mixture; not a solved equilibrium.
    f=np.zeros((1,layout.nstages));f[:,layout.offsets[:-1]]=1.
    state=rt.PlasmaState(layout,[1e4],[100.],[1.,.085,2.7e-4,6.8e-5,4.9e-4,8.5e-5,4e-5,3.2e-5,1.3e-5,3.2e-5],f)
    sed=rt.SED.from_shape(a.sed,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45)
    field=rt.PointSource(sed).thin_field([[1000.,0.,0.]],grid,include_energy=True)
    r=kernels.volume_rates(state,field,threads=a.threads)
    for name in ('primary_power','binding_power','ionic_potential_power','known_fluorescence_power','remaining_power','absorbed_power'):
        print(name,'[erg cm^-3 s^-1]:',getattr(r,name))
    print('Incomplete absorption events [cm^-3 s^-1]:',r.incomplete_events)
    print('All absorption events [cm^-3 s^-1]:',r.absorption_events)
    print('Fe I K vacancy:',kernels.vacancies[26,0,1,0,1])
    print('Diagnostic only: partial atomic coverage; signed remainder is not Auger power or heat.')

if __name__=='__main__':main()
