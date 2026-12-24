#!/usr/bin/env python3
"""Direct continuum absorption along one source-to-target ray on fixed state.

Input NPZ fields: domain_left_cm, domain_right_cm, root_shape, levels,
indices, ids, atomic_numbers, temperature_K, hydrogen_density_cm3,
abundance_per_H, fractions; optional supported (boolean per leaf), and
allow_holes (boolean scalar). All per-leaf arrays use the supplied ID order.
No inferred ionic fractions, native population checkpoint conversion, or
implicit temperature cut. Explicit holes represent vacuum.
"""
import argparse
from pathlib import Path
import hashlib
import json
import numpy as np
from chianti_tools.rt.amr_geometry import LeafMesh,LeafIndex
from chianti_tools.rt.amr_spectral import FixedIonicState,source_to_target
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED
from chianti_tools.rt.state import IonLayout,PlasmaState
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity

ROOT=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--source-cm',type=float,nargs=3,required=True)
    p.add_argument('--target-cm',type=float,nargs=3,required=True)
    p.add_argument('--sed',type=Path,default=ROOT/'examples/sed/pg1211_spectrum.dat')
    p.add_argument('--ionizing-luminosity',type=float,required=True)
    p.add_argument('--atomic-root',type=Path,default=ROOT/'atomic')
    p.add_argument('--library',type=Path,required=True)
    p.add_argument('--energy-band-eV',type=float,nargs=2,default=(13.6,13600))
    p.add_argument('--groups',type=int,default=1024)
    p.add_argument('--max-cells',type=int,default=1_000_000)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if a.out.exists() or a.out.suffix!='.npz':
        p.error('use a fresh .npz output')
    with np.load(a.input,allow_pickle=False) as d:
        if len(d['levels'])>a.max_cells: p.error('cell budget exceeded')
        holes=d['allow_holes'] if 'allow_holes' in d else np.array(False)
        if holes.shape!=() or holes.dtype.kind!='b': p.error('allow_holes must be boolean scalar')
        m=LeafMesh(d['domain_left_cm'],d['domain_right_cm'],d['root_shape'],d['levels'],d['indices'],
                   ids=d['ids'],allow_holes=bool(holes))
        s=FixedIonicState(m,PlasmaState(IonLayout(tuple(d['atomic_numbers'])),d['temperature_K'],
            d['hydrogen_density_cm3'],d['abundance_per_H'],d['fractions']),d['ids'],
            d['supported'] if 'supported' in d else None)
    sed=SED.from_shape(a.sed,ionizing_luminosity_erg_s=a.ionizing_luminosity)
    prep=PreparedIonicOpacity(a.atomic_root,s.plasma.layout,
        EnergyGrid.logarithmic(*a.energy_band_eV,a.groups),align_thresholds=True,library=a.library)
    r,q,L=source_to_target(LeafIndex(m),a.source_cm,a.target_cm,s,prep,prep.grid.bin(sed))
    # Hash files in chunks, not by loading a second full snapshot into RAM.
    def sha(p):
        h=hashlib.sha256()
        with p.open('rb') as f:
            for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
        return h.hexdigest()
    meta=dict(scope='fixed-state bound-free absorption, one isotropic-equivalent ray',
        mesh_sha256=m.geometry_sha256,input_sha256=sha(a.input),sed_sha256=sha(a.sed),
        atomic_sha256=dict(r.atomic_sha256),library_sha256=sha(a.library),
        source_cm=a.source_cm,target_cm=a.target_cm,temperature_origin=s.plasma.temperature_origin,
        nleaf=m.nleaf,segments=len(r.path.rows),material_length_cm=r.path.material_length_cm,
        vacuum_length_cm=r.path.vacuum_length_cm,complete_groups=int(r.complete.sum()))
    with a.out.open('xb') as f:
        np.savez_compressed(f,energy_edges_eV=r.energy_edges_eV,incident_photon_s=r.incident_photon_s,
            incident_energy_erg_s=r.incident_energy_erg_s,escaped_photon_s=r.escaped_photon_s,
            escaped_energy_erg_s=r.escaped_energy_erg_s,photon_flux_cm2_s=q,energy_flux_erg_cm2_s=L,
            optical_depth=r.total_tau,known_bf_tau=r.known_bf_tau,complete=r.complete,
            missing_length_cm=r.missing_length_cm,absorbed_photon_s=r.absorbed_photon_s,
            absorbed_energy_erg_s=r.absorbed_energy_erg_s,segment_ids=r.path.ids,
            segment_lengths_cm=r.path.length_cm,metadata_json=np.array(json.dumps(meta,sort_keys=True)))
    print('PASS fixed-state spectrum written; complete groups:',meta['complete_groups'])


if __name__=='__main__':
    main()
