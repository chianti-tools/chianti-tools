#!/usr/bin/env python3
"""Audit phases and optionally store explicitly selected CIE contributions.

Without --store this is a hydro-only audit using the actual line's numerical
support; with --store it evaluates the line on eligible cells. No extrapolation.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('snapshot',type=Path)
    p.add_argument('--root',type=Path,required=True); p.add_argument('--ioneq',type=Path,required=True); p.add_argument('--abund-file',type=Path,required=True)
    p.add_argument('--ion',required=True); p.add_argument('--wavelength',type=float,required=True); p.add_argument('--nlevels',type=int); p.add_argument('--max-delta',type=float,default=1.)
    p.add_argument('--bounds',choices=['raise','mask','clip'],default='raise')
    p.add_argument('--temperature-support',type=float,nargs=2,help='Narrow numerical support; never extend it')
    p.add_argument('--phase-edges',type=float,nargs='*',default=[1e4,1e5,1e6,1e8]); p.add_argument('--phase-index',type=int)
    p.add_argument('--temperature-cut',type=float,nargs=2); p.add_argument('--density-cut',type=float,nargs=2); p.add_argument('--pressure-cut',type=float,nargs=2)
    p.add_argument('--max-speed-kms',type=float); p.add_argument('--sink-radius-pc',type=float)
    p.add_argument('--region-box-pc',type=float,nargs=6,metavar=('XMIN','XMAX','YMIN','YMAX','ZMIN','ZMAX'))
    p.add_argument('--composition-metallicity-solar',type=float); p.add_argument('--allow-composition-mismatch',action='store_true')
    p.add_argument('--composition-tolerance',type=float,default=.01)
    p.add_argument('--rapid-fraction-c',type=float,default=.01); p.add_argument('--hot-temperature-k',type=float,default=1e9)
    p.add_argument('--chunk-size',type=int,default=65536); p.add_argument('--allow-eager',action='store_true')
    p.add_argument('--method',choices=['grid','direct'],default='grid'); p.add_argument('--logt-step',type=float,default=.0125); p.add_argument('--logne-step',type=float,default=.125); p.add_argument('--max-grid-points',type=int,default=20000)
    p.add_argument('--store',type=Path,help='Optional selected HDF5 store; this legacy evaluator uses chunk-local grids (see synth_multiline.py for cached evaluation)')
    p.add_argument('--map-out',type=Path,help='Optional NPZ selected contribution map (requires --store)')
    p.add_argument('--axis',choices=list('xyz'),default='y'); p.add_argument('--fov-kpc',type=float,default=20); p.add_argument('--bins',type=int,default=256)
    p.add_argument('--out',type=Path,default=Path('multiphase_audit.npz'),help='Scientific audit NPZ (default) or explicit .json')
    p.add_argument('--backend',choices=['python','cpp'],default='python'); p.add_argument('--threads',type=int,default=1)
    a=p.parse_args()
    if a.out.suffix.lower() not in ('.npz','.json'): p.error('--out must be .npz or .json')
    if a.map_out is not None and a.map_out.suffix.lower()!='.npz': p.error('--map-out must be .npz')
    if a.map_out is not None and a.store is None: p.error('--map-out requires --store')
    if a.fov_kpc<=0 or a.bins<1: p.error('Positive FOV and bins required')
    if any(x is not None and x.exists() for x in (a.out,a.store,a.map_out)): p.error('Output already exists; choose a new name')
    comp=synth.Composition.from_chianti(a.abund_file)
    filters=[]
    if a.phase_index is not None: filters.append(synth.phase_filter(a.phase_index,a.phase_edges))
    for field,cut in [('temperature',a.temperature_cut),('mass_density',a.density_cut),('pressure',a.pressure_cut)]:
        if cut is not None: filters.append(synth.field_range(field,*cut))
    if a.max_speed_kms is not None: filters.append(synth.field_range('speed_kms',upper=a.max_speed_kms))
    predicate=None
    for f in filters: predicate=f if predicate is None else predicate&f
    region=None
    if a.region_box_pc: region=synth.box(xlim=a.region_box_pc[:2],ylim=a.region_box_pc[2:4],zlim=a.region_box_pc[4:])
    ev=synth.MultiphaseCIE(comp,a.ion,a.wavelength,root=a.root,ioneq_path=a.ioneq,bounds=a.bounds,
        temperature_bounds=a.temperature_support,predicate=predicate,sink_radius_pc=a.sink_radius_pc,region=region,
        composition_tolerance=a.composition_tolerance,allow_composition_mismatch=a.allow_composition_mismatch,
        composition_metallicity_solar=a.composition_metallicity_solar,rapid_fraction_c=a.rapid_fraction_c,hot_temperature_K=a.hot_temperature_k,
        pop_solver='numpy',nlevels=a.nlevels,max_delta=a.max_delta,method=a.method,logt_step=a.logt_step,logne_step=a.logne_step,max_grid_points=a.max_grid_points)
    def source(): return synth.iter_snapshot(a.snapshot,chunk_size=a.chunk_size,allow_eager=a.allow_eager)
    provenance={}
    def audit_source():
        for c in source():
            if not provenance: provenance.update(ev.provenance_for(c))
            yield c
    report=dict(source=str(a.snapshot),audit=synth.audit_phases(audit_source(),edges=a.phase_edges,temperature_bounds=ev.temperature_bounds,
                predicate=predicate,region=region,sink_radius_pc=a.sink_radius_pc,
                rapid_fraction_c=a.rapid_fraction_c,hot_temperature_K=a.hot_temperature_k),provenance=provenance,
                note='Hydro phase statistics, not a full-snapshot CIE luminosity')
    # Save audit even if later expensive CIE evaluation fails; do not claim a store was published.
    if a.out.suffix.lower()=='.npz': synth.write_phase_audit_npz(a.out,report)
    else:
        with a.out.open('x') as f: json.dump(report,f,indent=2,allow_nan=False); f.write('\n')
    print(json.dumps(report,indent=2,allow_nan=False),flush=True)
    if a.store is not None:
        label=f'{a.ion} {ev.matched_wavelength:g} A selected CIE contribution ({a.bounds})'
        meta=synth.write_emission_store(a.store,source(),ev,label=label,compression='lzf',chunk_size=a.chunk_size)
        print(json.dumps(meta,indent=2,allow_nan=False),flush=True)
        if a.map_out is not None:
            edges=np.linspace(-a.fov_kpc/2,a.fov_kpc/2,a.bins+1)*1000*PC
            m=synth.project_amr(synth.iter_emission_store(a.store,chunk_size=a.chunk_size,allow_selected=True),axis=a.axis,horizontal_edges_cm=edges,vertical_edges_cm=edges,backend=a.backend,threads=a.threads)
            with a.map_out.open('xb') as f:
                np.savez_compressed(f,label=label,ion=provenance["ion"],wavelength_A=ev.matched_wavelength,luminosity_unit="erg s^-1",
                    surface_brightness_unit="erg cm^-2 s^-1 sr^-1",surface_brightness_arcsec2_unit="erg cm^-2 s^-1 arcsec^-2",luminosity_map=m.luminosity_map,surface_brightness=m.surface_brightness,surface_brightness_arcsec2=m.surface_brightness_arcsec2,
                    total_luminosity=m.total_luminosity,input_luminosity=m.input_luminosity,lost_luminosity=m.lost_luminosity,
                    volume_map_cm3=m.volume_map_cm3,
                    horizontal_edges_cm=edges,vertical_edges_cm=edges,los_axis=a.axis,horizontal_axis=m.horizontal_axis,vertical_axis=m.vertical_axis,
                    selection_metadata=json.dumps(meta,allow_nan=False),metadata_json=json.dumps(meta,allow_nan=False))
            print('Calculated contribution input:',m.input_luminosity,'window:',m.total_luminosity)

if __name__=='__main__': main()
