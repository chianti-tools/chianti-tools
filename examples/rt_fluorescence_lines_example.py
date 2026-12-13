#!/usr/bin/env python3
"""Intrinsic fluorescence lines for supplied or coupled fixed-T AGN plasma.

Supplied-state mode needs no CHIANTI database. Equilibrium mode uses the
qualified M12.4i.5 modern rate/FS10/CX prescription; external private atomic
inputs are required. No transfer, escape probability, profile or net heat.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from chianti_tools import rt

ROOT=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--atomic-root',type=Path,default=ROOT/'atomic')
    p.add_argument('--sed',type=Path,required=True,help='PG1211 relative nu,nuFnu spectrum')
    p.add_argument('--state',choices=('supplied','equilibrium'),default='supplied')
    p.add_argument('--chianti-root',type=Path)
    p.add_argument('--chxdat',type=Path)
    p.add_argument('--sec-root',type=Path)
    p.add_argument('--prescription',choices=('tabulated','km93_corrected','energy_balance'),default='energy_balance')
    p.add_argument('--threads',type=int,default=8)
    p.add_argument('--groups',type=int,default=2048,help='base photon groups, before threshold insertion')
    p.add_argument('--out-prefix',type=Path,help='optional CSV line table and NPZ spectrum with provenance')
    a=p.parse_args();ar=a.atomic_root
    if not a.sed.is_file():p.error('--sed must be a file')
    if a.state=='equilibrium' and (a.chianti_root is None or not (a.chianti_root/'ip/chianti.ip').is_file()):p.error('equilibrium requires --chianti-root with ip/chianti.ip')
    layout=rt.IonLayout((1,2,6,7,8,10,12,14,16,26))
    data=rt.PhotoCrossSections(ar);fl=rt.FluorescenceYields(ar/'auger/table3')
    temperatures=[1e4,3e4,1e5];density=[100.]*3;abund=[1.,.085,2.7e-4,6.8e-5,4.9e-4,8.5e-5,4e-5,3.2e-5,1.3e-5,3.2e-5]
    thresholds=data.thresholds(layout,model='subshell')
    if a.state=='equilibrium':
        dep=rt.FS10Deposition(a.sec_root or ar/'sec')
        thresholds=rt.primary_electron_thresholds(data,layout,dep.electron_edges_eV)
    grid=rt.EnergyGrid.logarithmic(1.,1e5,a.groups,thresholds_eV=thresholds)
    sed=rt.SED.from_shape(a.sed,format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45)
    field=rt.PointSource(sed).thin_field([[1e3,0,0],[1e4,0,0],[1e5,0,0]],grid,include_energy=True)
    kernels=rt.FluorescenceLineKernels.prepare(data,fl,layout,grid,missing='partial')
    equilibrium_provenance=None
    if a.state=='equilibrium':
        provider=rt.ChiantiElectronRates(a.chianti_root)
        table=provider.prepare_table(layout,np.geomspace(100.,1e8,1201),
            fit_policy='full',di_interpolation='local_pchip',di_negative='error',recombination='prefer_total',
            quadrature='split',ngl=24,temperature_scope='nonrelativistic')
        ap=rt.AugerProbabilities(ar/'auger/table2');ip=rt.IonizationPotentials(a.chianti_root)
        relaxation=rt.RelaxationEnergyKernels.prepare(data,ap,fl,ip,layout,grid,missing_auger='single',missing_fluorescence='partial')
        kernels.check_relaxation(relaxation)
        kinetic=rt.AugerEnergyKernels.prepare(data,ap,relaxation,prescription=a.prescription,invalid='partial')
        bands=rt.FS10AugerKernels.prepare(data,kinetic,dep)
        cx=rt.ChargeExchangeFits(a.chxdat or ar/'cx/CHXDAT.txt')
        equilibrium_provenance={'relaxation_sources':dict(relaxation.source_sha256),'electron_rate_sources':dict(provider.source_sha256),'CX_sha256':cx.sha256,'FS10_table_sha256':dict(dep.source_sha256),'prescription':a.prescription,'cx_outside':'zero','cx_invalid':'zero','invalid_auger':'partial'}
        solution=rt.solve_coupled_equilibrium(table,temperatures,density,abund,relaxation.branches,field,
            charge_exchange=cx,cx_outside='zero',cx_invalid='zero',
            primary_bands=bands,deposition=dep,threads=a.threads)
        state=solution.equilibrium.state
        print('H II:',state.fractions[:,1]);print('stationarity residual:',solution.stationarity_residual)
        reference=solution.auger_deposition.energy.relaxation
    else:
        # Explicit controlled neutral, uniformly mixed, and fully stripped states.
        frac=np.zeros((3,layout.nstages));frac[0,layout.offsets[:-1]]=1
        frac[2,np.asarray(layout.offsets[1:])-1]=1
        for lo,hi in zip(layout.offsets[:-1],layout.offsets[1:]):frac[1,lo:hi]=1/(hi-lo)
        state=rt.PlasmaState(layout,temperatures,density,abund,frac)
    result=kernels.volume_rates(state,field,threads=a.threads)
    if a.state=='equilibrium':
        np.testing.assert_allclose(result.known_fluorescence_power,reference.known_fluorescence_power,rtol=5e-13,atol=0)
        np.testing.assert_allclose(result.missing_fluorescence_events,reference.missing_fluorescence_events,rtol=5e-13,atol=0)
        print('Known fluorescence agrees with coupled relaxation ledger.')
    print('State mode:',a.state,'photon groups:',len(grid.edges_eV)-1)
    print('Active catalogue records:',len(result.records),'known vacancies:',len(kernels.vacancy_keys))
    print('Known photons [cm^-3 s^-1]:',result.known_photon_rate)
    print('Known fluorescence [erg cm^-3 s^-1]:',result.known_fluorescence_power)
    print('Missing fluorescence absorption events [cm^-3 s^-1]:',result.missing_fluorescence_events)
    print('Fraction of absorption missing fluorescence:',result.missing_absorption_fraction)
    print('Strongest original records in first cell (not blended):')
    for j in np.argsort(result.energy_emissivity[0])[-8:][::-1]:
        if result.energy_emissivity[0,j]<=0:continue
        r=result.records[j]
        print(f'Z={r.Z:2d} initial q={r.q:2d} shell={r.shell} delta={r.delta} line={r.line_id:2d} emitting q={r.emitting_charge:2d} E={r.energy_eV:8.2f} eV photon={result.photon_emissivity[0,j]:.6e} energy={result.energy_emissivity[0,j]:.6e}')
    spectrum=result.bin_spectrum(np.geomspace(100.,1e4,401))
    print('0.1-10 keV known fluorescence [erg cm^-3 s^-1]:',spectrum.energy_emissivity.sum(axis=1))
    print('Below/above band energy:',spectrum.below_energy,spectrum.above_energy)
    if a.out_prefix:
        a.out_prefix.parent.mkdir(parents=True,exist_ok=True)
        with Path(str(a.out_prefix)+'_lines.csv').open('w',newline='') as f:
            writer=csv.writer(f);writer.writerow(['cell','Z','initial_q','initial_shell','delta','line_id','emitting_q','energy_eV','vacuum_wavelength_A','photon_yield','photons_cm-3_s-1','erg_cm-3_s-1'])
            wavelengths=result.wavelength_angstrom
            for i in range(len(state.temperature_K)):
                for j,r in enumerate(result.records):writer.writerow([i,r.Z,r.q,r.shell,r.delta,r.line_id,r.emitting_charge,r.energy_eV,wavelengths[j],r.photon_yield,result.photon_emissivity[i,j],result.energy_emissivity[i,j]])
        np.savez(str(a.out_prefix)+'_spectrum.npz',energy_edges_eV=spectrum.energy_edges_eV,photon_emissivity=spectrum.photon_emissivity,energy_emissivity=spectrum.energy_emissivity,below_photons=spectrum.below_photons,above_photons=spectrum.above_photons,below_energy=spectrum.below_energy,above_energy=spectrum.above_energy,absorption_events=result.absorption_events,missing_fluorescence_events=result.missing_fluorescence_events,ion_fractions=state.fractions,incident_energy_edges_eV=grid.edges_eV,incident_photon_intensity_cm2_s=field.photon_intensity_cm2_s)
        meta={'state_mode':a.state,'source_sha256':dict(result.source_sha256),'missing_shells':result.missing_shells,'atomic_numbers':layout.atomic_numbers,'abundance_per_H':state.abundance_per_H.tolist(),'temperature_K':state.temperature_K.tolist(),'hydrogen_density_cm3':state.hydrogen_density_cm3.tolist(),'photon_groups':len(grid.edges_eV)-1,'sed_sha256':hashlib.sha256(a.sed.read_bytes()).hexdigest(),'ionizing_luminosity_erg_s':1.567e45,'positions_pc':[[1e3,0,0],[1e4,0,0],[1e5,0,0]],'equilibrium_provenance':equilibrium_provenance,'scope':'Known intrinsic fluorescence only; no transport, net heat or complete cascade.'}
        Path(str(a.out_prefix)+'_metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
        print('Wrote CSV, NPZ and metadata with prefix:',a.out_prefix)
    print('Partial known intrinsic emission only. Missing channels are not physical zero.')


if __name__=='__main__':main()
