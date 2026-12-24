#!/usr/bin/env python3
"""Direct fixed-temperature 3D PIE on an explicit resident mesh/state NPZ.

Same input fields as m12_9_2_direct_spectrum.py. Supply an accepted electron
rate table NPZ with atomic_numbers, temperature_K, collisional_cm3_s,
rr_cm3_s, dr_cm3_s, provenance (scalar string); optional total_recombination_cm3_s.
No interpolation outside its T support and no silent unsupported state.
The output is new, never a replacement for frozen populations.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from chianti_tools.rt.amr_geometry import LeafMesh
from chianti_tools.rt.amr_spectral import FixedIonicState
from chianti_tools.rt.amr_pie import solve_amr_pie
from chianti_tools.rt.state import PlasmaState,IonLayout
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED
from chianti_tools.rt.electron_rates import ElectronRateTable
from chianti_tools.rt.radial_energy import PreparedRadialEnergy
from chianti_tools.rt.radial_branches import PreparedBranchRadial
from chianti_tools.rt.charge_exchange import ChargeExchangeFits
ROOT=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--electron-table',type=Path,required=True)
    p.add_argument('--source-cm',type=float,nargs=3,required=True)
    p.add_argument('--sed',type=Path,default=ROOT/'examples/sed/pg1211_spectrum.dat')
    p.add_argument('--ionizing-luminosity',type=float,required=True)
    p.add_argument('--atomic-root',type=Path,default=ROOT/'atomic')
    p.add_argument('--library',type=Path,required=True)
    p.add_argument('--energy-band-eV',type=float,nargs=2,default=(13.6,13600))
    p.add_argument('--groups',type=int,default=256)
    p.add_argument('--allow-missing-auger-single',action='store_true',required=True)
    p.add_argument('--disable-secondary',action='store_true')
    p.add_argument('--cx',action='store_true')
    p.add_argument('--cx-outside',choices=['raise','zero'],default='raise')
    p.add_argument('--cx-invalid',choices=['raise','zero'],default='raise')
    p.add_argument('--tolerance',type=float,default=1e-7)
    p.add_argument('--damping',type=float,default=.6)
    p.add_argument('--max-iterations',type=int,default=256)
    p.add_argument('--max-cells',type=int,default=100000)
    p.add_argument('--max-field-bytes',type=int,default=512*1024**2)
    p.add_argument('--max-ray-segments',type=int,default=5_000_000)
    p.add_argument('--batch-size',type=int,default=32)
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--mpi',action='store_true')
    p.add_argument('--checkpoint',type=Path)
    p.add_argument('--resume',action='store_true')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if a.mpi:
        from mpi4py import MPI
        comm=MPI.COMM_WORLD
    else:comm=None
    rank=0 if comm is None else comm.rank
    try:
        if a.out.exists() or a.out.suffix!='.npz':raise ValueError('fresh .npz output required')
        with np.load(a.input,allow_pickle=False) as d:
            if len(d['levels'])>a.max_cells:raise ValueError('cell budget exceeded')
            holes=d['allow_holes'] if 'allow_holes' in d else np.array(False)
            if holes.shape!=() or holes.dtype.kind!='b':raise ValueError('invalid hole flag')
            m=LeafMesh(d['domain_left_cm'],d['domain_right_cm'],d['root_shape'],d['levels'],d['indices'],ids=d['ids'],allow_holes=bool(holes))
            layout=IonLayout(tuple(d['atomic_numbers']))
            s=FixedIonicState(m,PlasmaState(layout,d['temperature_K'],d['hydrogen_density_cm3'],d['abundance_per_H'],d['fractions']),d['ids'],d['supported'] if 'supported' in d else None)
        with np.load(a.electron_table,allow_pickle=False) as d:
            if IonLayout(tuple(d['atomic_numbers']))!=layout:raise ValueError('rate layout mismatch')
            table=ElectronRateTable(layout,d['temperature_K'],d['collisional_cm3_s'],d['rr_cm3_s'],d['dr_cm3_s'],str(d['provenance']),d['total_recombination_cm3_s'] if 'total_recombination_cm3_s' in d else None)
        sed=SED.from_shape(a.sed,ionizing_luminosity_erg_s=a.ionizing_luminosity)
        en=PreparedRadialEnergy(a.atomic_root,layout,EnergyGrid.logarithmic(*a.energy_band_eV,a.groups),mode='fs10',library=a.library)
        prep=PreparedBranchRadial(a.atomic_root,en,allow_missing_auger_single=a.allow_missing_auger_single)
        src=prep.grid.bin(sed);cx=ChargeExchangeFits(a.atomic_root/'cx/CHXDAT.txt') if a.cx else None
        error=None
    except Exception as exc:error=f'{type(exc).__name__}: {exc}'
    errors=[error] if comm is None else comm.allgather(error)
    if any(errors):raise RuntimeError(str(errors))
    r=solve_amr_pie(m,s,table,prep,src,a.source_cm,comm=comm,tolerance=a.tolerance,damping=a.damping,
        max_iterations=a.max_iterations,batch_size=a.batch_size,threads=a.threads,library=a.library,
        enable_secondary=not a.disable_secondary,charge_exchange=cx,cx_outside=a.cx_outside,cx_invalid=a.cx_invalid,
        max_field_bytes=a.max_field_bytes,max_ray_segments=a.max_ray_segments,checkpoint=a.checkpoint,resume=a.resume)
    if rank==0:
        meta=dict(scope=r.scope,input_sha256=r.input_sha256,geometry_sha256=m.geometry_sha256,physics=r.physics,
                  history=[vars(x) for x in r.history],rank_count=r.rank_count)
        with a.out.open('xb') as f:
            np.savez_compressed(f,ids=m.ids,temperature_K=s.plasma.temperature_K,hydrogen_density_cm3=s.plasma.hydrogen_density_cm3,
                atomic_numbers=np.array(layout.atomic_numbers),abundance_per_H=s.plasma.abundance_per_H,
                fractions=r.fixed_state.plasma.fractions,electron_density_cm3=r.electron_density_cm3,
                energy_edges_eV=r.field.energy_edges_eV,photon_intensity=r.field.photon_intensity_cm2_s,
                energy_intensity=r.field.energy_intensity_erg_cm2_s,optical_depth=r.optical_depth,
                reaction_residual=r.reaction_residual,metadata_json=np.array(json.dumps(meta,sort_keys=True)))
        print('PASS converged direct fixed-temperature PIE:',len(r.history),'iterations')
if __name__=='__main__':main()
