#!/usr/bin/env python3
"""Stream selected CIE lines together; save NPZ maps and optional shared HDF5."""
import argparse
import json
from pathlib import Path
import time
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC

DEFAULT_LINES=['O III,5008.24,5,1','O III,4960.29,5,1','N II,6585.27,5,1','O VI,1031.93,5,0.5','O VII,21.602,10,0.05']


def parse_lines(values):
    """Parse ion,wavelength_A,nlevels,max_delta_A targets in user order."""
    out=[]
    for value in values:
        fields=value.split(',')
        if len(fields) not in (2,3,4): raise ValueError('Use ion,wavelength[,nlevels[,max_delta]]')
        out.append(synth.LineSpec(fields[0].strip(),float(fields[1]),int(fields[2]) if len(fields)>=3 else None,float(fields[3]) if len(fields)==4 else 1.))
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('snapshot',type=Path)
    p.add_argument('--root',type=Path,required=True); p.add_argument('--ioneq',type=Path,required=True); p.add_argument('--abund-file',type=Path,required=True)
    p.add_argument('--line',action='append',help='ion,wavelength_A,nlevels,max_delta_A (repeat); default five optical/UV/X-ray lines')
    p.add_argument('--bounds',choices=['raise','mask','clip'],default='raise'); p.add_argument('--temperature-support',type=float,nargs=2)
    p.add_argument('--composition-metallicity-solar',type=float); p.add_argument('--allow-composition-mismatch',action='store_true'); p.add_argument('--composition-tolerance',type=float,default=.01)
    p.add_argument('--sink-radius-pc',type=float); p.add_argument('--phase-edges',type=float,nargs='*',default=[1e4,1e5,1e6,1e8]); p.add_argument('--phase-index',type=int)
    p.add_argument('--temperature-cut',type=float,nargs=2); p.add_argument('--density-cut',type=float,nargs=2); p.add_argument('--pressure-cut',type=float,nargs=2); p.add_argument('--max-speed-kms',type=float)
    p.add_argument('--region-box-pc',type=float,nargs=6)
    p.add_argument('--rapid-fraction-c',type=float,default=.01); p.add_argument('--hot-temperature-k',type=float,default=1e9)
    p.add_argument('--axis',choices=list('xyz'),default='y'); p.add_argument('--fov-kpc',type=float,default=20); p.add_argument('--depth-kpc',type=float); p.add_argument('--bins',type=int,default=512)
    p.add_argument('--chunk-size',type=int,default=65536); p.add_argument('--allow-eager',action='store_true')
    p.add_argument('--logt-step',type=float,default=.0125); p.add_argument('--logne-step',type=float,default=.125); p.add_argument('--max-grid-points',type=int,default=100000)
    p.add_argument('--method',choices=['grid','direct'],default='grid'); p.add_argument('--pop-solver',default='numpy')
    p.add_argument('--store',type=Path,help='Optional new shared-geometry HDF5 store; without this, evaluate and project directly')
    p.add_argument('--out',type=Path,required=True,help='New .npz scientific map product')
    p.add_argument('--backend',choices=['python','cpp'],default='python'); p.add_argument('--threads',type=int,default=1)
    a=p.parse_args()
    if a.out.suffix.lower()!='.npz': p.error('--out must be .npz')
    if a.store is not None and a.store.resolve()==a.out.resolve(): p.error('Store and NPZ output must differ')
    if any(x is not None and x.exists() for x in (a.out,a.store)): p.error('Output exists')
    if not np.isfinite(a.fov_kpc) or a.fov_kpc<=0 or a.bins<1 or (a.depth_kpc is not None and (not np.isfinite(a.depth_kpc) or a.depth_kpc<=0)): p.error('Positive FOV, bins and depth required')
    comp=synth.Composition.from_chianti(a.abund_file)
    predicates=[]
    if a.phase_index is not None: predicates.append(synth.phase_filter(a.phase_index,a.phase_edges))
    for field,cut in [('temperature',a.temperature_cut),('mass_density',a.density_cut),('pressure',a.pressure_cut)]:
        if cut is not None: predicates.append(synth.field_range(field,*cut))
    if a.max_speed_kms is not None: predicates.append(synth.field_range('speed_kms',upper=a.max_speed_kms))
    pred=None
    for f in predicates: pred=f if pred is None else pred&f
    region=None if a.region_box_pc is None else synth.box(xlim=a.region_box_pc[:2],ylim=a.region_box_pc[2:4],zlim=a.region_box_pc[4:])
    ev=synth.MultiLineCIE(comp,parse_lines(a.line or DEFAULT_LINES),root=a.root,ioneq_path=a.ioneq,pop_solver=a.pop_solver,
        method=a.method,logt_step=a.logt_step,logne_step=a.logne_step,max_grid_points=a.max_grid_points,
        bounds=a.bounds,temperature_bounds=a.temperature_support,predicate=pred,region=region,sink_radius_pc=a.sink_radius_pc,
        composition_metallicity_solar=a.composition_metallicity_solar,allow_composition_mismatch=a.allow_composition_mismatch,
        composition_tolerance=a.composition_tolerance,rapid_fraction_c=a.rapid_fraction_c,hot_temperature_K=a.hot_temperature_k)
    # Geometry qualification is independent of emission. Use an already audited
    # leaf snapshot (validate_leaf_geometry / qualify_leaf_geometry.py).
    def source(): return synth.iter_snapshot(a.snapshot,chunk_size=a.chunk_size,allow_eager=a.allow_eager)
    edges=np.linspace(-a.fov_kpc/2,a.fov_kpc/2,a.bins+1)*1000*PC
    depth=None if a.depth_kpc is None else np.array([-1.,1.])*a.depth_kpc/2*1000*PC
    start=time.perf_counter()
    if a.store is not None:
        synth.write_multiline_store(a.store,source(),ev,chunk_size=a.chunk_size,compression='lzf')
        results=synth.iter_multiline_store(a.store,chunk_size=a.chunk_size)
    else: results=(ev(c) for c in source())
    product=synth.project_multiline(results,axis=a.axis,horizontal_edges_cm=edges,vertical_edges_cm=edges,
                                  depth_cm=depth,phase_edges=a.phase_edges,chunk_size=a.chunk_size,backend=a.backend,threads=a.threads)
    synth.write_multiline_maps_npz(a.out,product)
    for m,prov in zip(product.maps,product.provenance):
        print(f"{prov['ion']} {prov['matched_wavelength_A']:g} A: selected input={m.input_luminosity:.8e}, window={m.total_luminosity:.8e}, outside={m.lost_luminosity:.8e} erg/s")
    print(json.dumps(dict(seconds=time.perf_counter()-start,cache=ev.cache_info()),indent=2))


if __name__=='__main__': main()
