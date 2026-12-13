#!/usr/bin/env python3
"""Fixed-T CX and FS10 energy-dependent primary-electron feedback (diagnostic only).

Use a complete CHIANTI 11.0.2 database and external historical CHXDAT.
The explicit zero policies omit unsupported CX fits, and the explicit
single-channel policy approximates missing Auger probabilities. The FS10 model assumes local thermalization below 10.2 eV;
unresolved primary and shell binding/relaxation energy are not assigned to heating.
"""
import argparse
from pathlib import Path
import numpy as np
from chianti_tools import rt


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('chianti-root','sed'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--chxdat',type=Path,default=Path(__file__).resolve().parents[1]/'atomic/cx/CHXDAT.txt')
    p.add_argument('--threads',type=int,default=8)
    p.add_argument('--sec-root',type=Path,default=Path(__file__).resolve().parents[1]/'atomic/sec')
    a=p.parse_args()
    root=Path(__file__).resolve().parents[1]
    layout=rt.IonLayout((1,2,6,7,8,10,12,14,16,26))
    table=rt.ChiantiElectronRates(a.chianti_root).prepare_table(layout,np.geomspace(100.,1e8,1201),
        fit_policy='full',di_interpolation='local_pchip',di_negative='error',recombination='prefer_total',
        quadrature='split',ngl=24,temperature_scope='nonrelativistic')
    data=rt.PhotoCrossSections(root/'atomic');dep=rt.FS10Deposition(a.sec_root)
    grid=rt.EnergyGrid.logarithmic(1.,1e5,2048,thresholds_eV=rt.primary_electron_thresholds(data,layout,dep.electron_edges_eV))
    ap=rt.AugerProbabilities(root/'atomic/auger/table2');branches=ap.kernels(data,layout,grid,missing='single')
    bands=rt.FS10PrimaryKernels.prepare(data,branches,dep)
    sed=rt.SED.from_shape(a.sed,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45)
    field=rt.PointSource(sed).thin_field([[1e3,0,0],[1e4,0,0],[1e5,0,0]],grid,include_energy=True)
    result=rt.solve_coupled_equilibrium(table,[1e4,3e4,1e5],[100.]*3,[1.,.085]+[1e-4]*8,branches,field,
        charge_exchange=rt.ChargeExchangeFits(a.chxdat),cx_outside='zero',cx_invalid='zero',
        primary_bands=bands,deposition=dep,threads=a.threads)
    print('H II:',result.equilibrium.state.fractions[:,1])
    print('ne [cm^-3]:',result.equilibrium.electron_density_cm3)
    print('stationarity residual:',result.stationarity_residual)
    print('disabled CX samples:',int((~result.cx_valid).sum()))
    print('CX events [cm^-3/s]:',result.cx_events_cm3_s.sum(axis=1))
    print('modeled FS10 heat [erg/cm^3/s]:',result.secondary.heat_power)
    print('He II ionization power:',result.secondary.helium_ii_ionization_power)
    print('excitation power:',result.secondary.excitation_power)
    print('Ly-alpha subset:',result.secondary.lya_power)
    print('unresolved primary energy [erg/cm^3/s]:',result.secondary.unresolved_power)
    print('unresolved binding/relaxation energy [erg/cm^3/s]:',result.unresolved_shell_binding_power)
    print('Diagnostic only: no complete electron cascade, net thermal balance or transport.')

if __name__=='__main__':main()
