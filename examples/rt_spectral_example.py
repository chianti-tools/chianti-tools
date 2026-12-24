#!/usr/bin/env python3
"""Prescribed plasma and optically thin spectral rates, not a PIE or RT solve.

python examples/rt_spectral_example.py --sed examples/sed/pg1211_spectrum.dat --relative-shape --ionizing-luminosity 1.567e45
"""
import argparse
from pathlib import Path
import numpy as np
from chianti_tools import rt

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--atomic-root',type=Path,default=Path(__file__).resolve().parents[1]/'atomic')
    p.add_argument('--sed',type=Path);p.add_argument('--format',default='nu_nuFnu');p.add_argument('--relative-shape',action='store_true');p.add_argument('--ionizing-luminosity',type=float);p.add_argument('--groups',type=int,default=512);p.add_argument('--threads',type=int,default=1)
    p.add_argument('--model',choices=('hybrid','subshell'),default='hybrid');p.add_argument('--photon-only',action='store_true');a=p.parse_args()
    if a.relative_shape:
        if a.sed is None or a.ionizing_luminosity is None: p.error('relative shape requires --sed and --ionizing-luminosity')
        sed=rt.SED.from_shape(a.sed,format=a.format,ionizing_luminosity_erg_s=a.ionizing_luminosity)
    else:
        sed=rt.SED.from_table(a.sed,format=a.format) if a.sed else rt.SED.blackbody(40000,luminosity_erg_s=1e40)
        if a.ionizing_luminosity is not None: sed=sed.with_ionizing_luminosity(a.ionizing_luminosity)
    layout=rt.IonLayout((1,2,8));data=rt.PhotoCrossSections(a.atomic_root)
    grid=rt.EnergyGrid.logarithmic(1.,1e5,a.groups,thresholds_eV=data.thresholds(layout,model=a.model))
    kernel=data.kernels(layout,grid,model=a.model)
    source=rt.PointSource(sed);field=source.thin_field([[1,0,0],[10,0,0]],grid,include_energy=not a.photon_only)
    f=np.zeros((2,layout.nstages));f[:,layout.stage_index(1,0)]=1;f[:,layout.stage_index(2,0)]=1;f[:,layout.stage_index(8,2)]=1
    state=rt.PlasmaState(layout,[1e4,1e4],[100,100],[1,.1,5e-4],f)
    r,h=kernel.rates(field,threads=a.threads);op=kernel.opacity(state,threads=a.threads);v,u=kernel.volume_rates(state,field,threads=a.threads)
    print('RT native:',rt.native_rt_status());print('represented energy band:',grid.edges_eV[[0,-1]],'groups:',len(grid.edges_eV)-1)
    print('L(1 eV--100 keV) [erg/s]:',sed.ionizing_luminosity(1,1e5),'L above 100 keV:',sed.ionizing_luminosity(1e5))
    print('H I absorption [s^-1]:',r[:,layout.stage_index(1,0)])
    print('H I primary excess [erg/s/ion]:',h[:,layout.stage_index(1,0)])
    print('maximum opacity [cm^-1]:',op.max(axis=1));print('total absorption [cm^-3/s]:',v);print('primary excess [erg/cm^3/s]:',u)
    print('Supplied ion fractions; no attenuation, Auger, secondary ionization, thermal balance or equilibrium.')
if __name__=='__main__': main()
