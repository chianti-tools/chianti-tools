#!/usr/bin/env python3
"""One optically thin AGN cell: bracket a partial thermal root at fixed density.

Requires external CHIANTI 11.0.2 and private supplementary atomic data.
Use the accepted M12.5 profile; no extrapolated GF2012 cooling.
"""
import argparse
import json
from dataclasses import asdict
from pathlib import Path
import numpy as np
from chianti_tools import rt


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--chianti-root',type=Path,required=True)
    p.add_argument('--sed',type=Path,required=True,help='PG1211 nu,nuFnu spectral shape')
    p.add_argument('--atomic-root',type=Path,default=Path('atomic'))
    p.add_argument('--density',type=float,default=100.)
    p.add_argument('--distance-pc',type=float,default=1000.)
    p.add_argument('--bounds-K',type=float,nargs=2,default=(1e4,1e6))
    p.add_argument('--threads',type=int,default=8)
    p.add_argument('--outside',choices=['raise','clip'],default='raise')
    p.add_argument('--out',type=Path,default=Path('thermal_equilibrium.json'))
    a=p.parse_args();ar=a.atomic_root
    l=rt.IonLayout((1,2,6,7,8,10,12,14,16,26));abund=[1.,.085,2.7e-4,6.8e-5,4.9e-4,8.5e-5,4e-5,3.2e-5,1.3e-5,3.2e-5]
    rates=rt.ChiantiElectronRates(a.chianti_root).prepare_table(l,np.geomspace(100.,1e8,1201),fit_policy='full',di_interpolation='local_pchip',di_negative='error',recombination='prefer_total',quadrature='split',ngl=24,temperature_scope='nonrelativistic')
    d=rt.PhotoCrossSections(ar);ap=rt.AugerProbabilities(ar/'auger/table2');fl=rt.FluorescenceYields(ar/'auger/table3');ip=rt.IonizationPotentials(a.chianti_root);dep=rt.FS10Deposition(ar/'sec');cx=rt.ChargeExchangeFits(ar/'cx/CHXDAT.txt')
    grid=rt.EnergyGrid.logarithmic(1,1e5,2048,thresholds_eV=np.r_[rt.primary_electron_thresholds(d,l,dep.electron_edges_eV),1000.])
    rel=rt.RelaxationEnergyKernels.prepare(d,ap,fl,ip,l,grid,missing_auger='single',missing_fluorescence='partial');bands=rt.FS10AugerKernels.prepare(d,rt.AugerEnergyKernels.prepare(d,ap,rel,prescription='energy_balance',invalid='partial'),dep)
    sed=rt.SED.from_shape(a.sed,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45);field=rt.PointSource(sed).thin_field([[a.distance_pc,0.,0.]],grid,include_energy=True)
    k=rt.XstarComptonKernel(ar/'compton/coheat.dat');rad=rt.ComptonRadiation.from_sed(sed,[a.distance_pc],band_eV=(k.energy_eV[0],k.energy_eV[-1]) if a.outside=='raise' else None,split_energies_eV=k.energy_eV,order=32)
    cool=rt.GnatFerlandCooling(ar/'cooling').prepare_table(l)
    sol=rt.solve_thermal_equilibrium(rates,a.density,abund,rel.branches,field,cool,rad,backend='xstar',kernel=k,outside=a.outside,temperature_bounds_K=a.bounds_K,equilibrium_options=dict(charge_exchange=cx,cx_outside='zero',cx_invalid='zero',cx_method='native',primary_bands=bands,deposition=dep,threads=a.threads))
    out=dict(status=sol.status,message=sol.message,temperature_K=sol.temperature_K,bracket_K=sol.bracket_K,history=[asdict(t) for t in sol.history],failed_temperature_K=sol.failed_temperature_K,density_cm3=a.density,distance_pc=a.distance_pc,atomic_numbers=l.atomic_numbers,abundance_per_H=abund,compton_band_eV=rad.represented_band_eV,excluded_sed_fraction=rad.excluded_sed_fraction,compton_policy=a.outside)
    if sol.converged:
        out.update(fractions=sol.equilibrium.equilibrium.state.fractions[0].tolist(),electron_density_cm3=float(sol.thermal.base.cooling.electron_density_cm3[0]),stationarity=float(sol.equilibrium.stationarity_residual[0]),feedback=float(sol.equilibrium.feedback_rate_error[0]),primary_heat=float(sol.thermal.base.primary_heat[0]),auger_heat=float(sol.thermal.base.auger_heat[0]),gf_cooling=float(sol.thermal.base.cooling.total_power[0]),compton_heat=float(sol.thermal.compton.heating[0]),compton_cooling=float(sol.thermal.compton.cooling[0]),compton_outside_fraction=float(sol.thermal.compton.outside_fraction[0]))
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(sol.status,sol.temperature_K,sol.message,'trials',len(sol.history));return 0 if sol.converged else 1

if __name__=='__main__':raise SystemExit(main())
