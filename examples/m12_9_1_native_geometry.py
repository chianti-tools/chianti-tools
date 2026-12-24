#!/usr/bin/env python3
"""Optional geometry-only read of a native Cartesian snapshot; no populations.

The index is a resident Python reference, not a native/HPC throughput claim.
BHW members are already cgs; Athena input requires explicit code units.
"""
import argparse
import json
from pathlib import Path
import time
import numpy as np
from chianti_tools.synth import iter_snapshot, CodeUnits
from chianti_tools.rt.amr_geometry import LeafMesh, LeafIndex
from chianti_tools.rt.amr_rays import Ray, trace_ray


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--snapshot",type=Path,required=True)
    p.add_argument("--format",required=True,choices=("blackholeweather","athenapp","athenapk","athenak"))
    p.add_argument("--code-units",type=float,nargs=3,metavar=("CM","S","G"))
    p.add_argument("--root-shape",type=int,nargs=3)
    p.add_argument("--chunk-size",type=int,default=65536)
    p.add_argument("--max-cells",type=int,default=1_000_000)
    p.add_argument("--allow-holes",action="store_true")
    p.add_argument("--allow-eager-vtk",action="store_true")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if (a.format=="blackholeweather") != (a.code_units is None):
        p.error("BHW is cgs (omit --code-units); other readers require --code-units CM S G")
    if a.out.exists():
        p.error("--out must not exist")
    kw={} if a.code_units is None else {"units":CodeUnits(*a.code_units)}
    t=time.perf_counter()
    chunks=iter_snapshot(a.snapshot,format=a.format,chunk_size=a.chunk_size,
                         allow_eager=a.allow_eager_vtk,**kw)
    m=LeafMesh.from_hydro_chunks(chunks,root_shape=a.root_shape,
                                allow_holes=a.allow_holes,max_cells=a.max_cells)
    idx=LeafIndex(m)
    elapsed=time.perf_counter()-t
    center=m.domain_left_cm+(m.domain_right_cm-m.domain_left_cm)/2
    rays=[]
    for axis in range(3):
        d=np.eye(3)[axis]
        o=center.copy();o[axis]=m.domain_left_cm[axis]
        stop=float(m.domain_right_cm[axis]-m.domain_left_cm[axis])
        path=trace_ray(idx,Ray(o,d,stop))
        rays.append(dict(axis=axis,segments=len(path.ids),domain_length_cm=path.domain_length_cm,
                         material_length_cm=path.material_length_cm,vacuum_length_cm=path.vacuum_length_cm,
                         tested_leaves=path.tested_leaves))
    result=dict(scope="geometry-only snapshot smoke, not physical qualification",
                snapshot=str(a.snapshot),format=a.format,code_units_cm_s_g=a.code_units,
                nleaf=m.nleaf,root_shape=m.root_shape.tolist(),geometry_sha256=m.geometry_sha256,
                finest_cells=m.finest_cells,covered_finest_cells=m.covered_finest_cells,
                domain_left_cm=m.domain_left_cm.tolist(),domain_right_cm=m.domain_right_cm.tolist(),
                coverage_fraction=m.coverage_fraction,volume_cm3=float(m.volume_cm3.sum()),
                provenance=m.provenance,build_s=elapsed,rays=rays)
    with a.out.open("x") as f:
        json.dump(result,f,indent=2);f.write("\n")
    print("PASS geometry-only native smoke",flush=True)


if __name__=="__main__":
    main()
