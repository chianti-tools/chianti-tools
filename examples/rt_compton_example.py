#!/usr/bin/env python3
"""Prescribed-temperature Compton exchange with explicit angular energy moments."""
import argparse
from pathlib import Path
import numpy as np
from chianti_tools import rt

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--table',type=Path,default=Path('atomic/compton/coheat.dat'))
    p.add_argument('--sed',type=Path,help='PG1211 nu,nuFnu shape (optional)')
    p.add_argument('--backend',choices=['thomson','xstar'],default='xstar')
    p.add_argument('--outside',choices=['raise','clip'],default='raise')
    p.add_argument('--band-eV',nargs=2,type=float)
    p.add_argument('--distance-pc',type=float,default=1000.)
    p.add_argument('--ne',type=float,default=100.)
    a=p.parse_args()
    s=rt.SED.from_shape(a.sed,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45) if a.sed else rt.SED.powerlaw(1.,1000.,-1.,luminosity_erg_s=1e44)
    k=rt.XstarComptonKernel(a.table) if a.backend=='xstar' else None
    t=np.array([1e4,1e5,1e6,1e7]);r=rt.ComptonRadiation.from_sed(s,np.full(len(t),a.distance_pc),band_eV=a.band_eV,split_energies_eV=k.energy_eV if k else (),order=32)
    v=rt.compton_rates(t,np.full(len(t),a.ne),r,backend=a.backend,kernel=k,outside=a.outside)
    print('Prescribed local radiation and electron density; no thermal root or transport.')
    print('Band [eV]:',v.represented_band_eV,'excluded SED energy fraction:',v.excluded_sed_fraction)
    print('T[K] heating cooling net [erg cm^-3 s^-1] Thomson T_C[K] clipped fraction')
    for row in zip(t,v.heating,v.cooling,v.net_power,v.thomson_temperature_K,v.outside_fraction):print(' '.join(f'{x:.8e}' for x in row))
if __name__=='__main__':main()
