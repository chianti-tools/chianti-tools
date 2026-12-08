#!/usr/bin/env python3
"""M10.9 real-snapshot geometry and selected line/map/PPV smoke qualification."""
import argparse,json
from pathlib import Path
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC

def qualify_geometry(cells, subdivisions=4):
    p=np.column_stack(cells.position_cm)/PC
    w=np.column_stack(cells.width_cm)/PC
    lo=(p-w/2).min(axis=0); hi=(p+w/2).max(axis=0)
    center=(lo+hi)/2; scale=np.min(hi-lo)/2
    r=.5*scale; inner=.3*scale; height=.8*scale
    angle=40.; cost=np.cos(np.deg2rad(angle))
    box=synth.box(**{a+"lim":(center[i]-.37*scale,center[i]+.37*scale) for i,a in enumerate("xyz")})
    shell=synth.shell(center=center,inner_radius=inner,outer_radius=r)
    sphere=synth.sphere(center=center,radius=r)
    slab=synth.slab(center=center,thickness=height)
    cases=[
        ("box",box,(.74*scale)**3),
        ("sphere",sphere,4*np.pi*r**3/3),
        ("shell",shell,4*np.pi*(r**3-inner**3)/3),
        ("cylinder",synth.cylinder(center=center,axis=(1,2,3),radius=r,height=height),np.pi*r*r*height),
        ("cone",synth.cone(center=center,axis=(1,2,3),half_opening_angle=angle,outer_radius=r),2*np.pi*(1-cost)*r**3/3),
        ("bicone",synth.bicone(center=center,axis=(1,2,3),half_opening_angle=angle,outer_radius=r),4*np.pi*(1-cost)*r**3/3),
        ("slab",slab,(hi[0]-lo[0])*(hi[1]-lo[1])*height),
        ("sphere_or_shell",sphere|shell,4*np.pi*r**3/3),
        ("sphere_minus_shell",sphere-shell,4*np.pi*inner**3/3),
    ]
    results={}
    for name,region,reference in cases:
        selected=synth.select_region(cells,region,method="fractional",subdivisions=subdivisions)
        error=abs(selected.effective_volume_pc3/reference-1)
        gate=1e-10 if name=="box" else .015
        assert error<=gate, f"{name}: volume relative error {error}"
        assert selected.cells is cells
        results[name]=dict(status="PASS",selected_cells=selected.selected_cells,partial_cells=selected.partial_cells,
            volume_pc3=selected.effective_volume_pc3,reference_pc3=reference,relative_error=error,gate=gate)
    # Independently evaluate center membership (no region helper).
    r2=np.sum((p-center)**2,axis=1)
    expected=(r2>=inner**2)&(r2<=r**2)
    # A cell exactly on a mathematical boundary may differ by rounding.
    away=(np.abs(r2-inner**2)>1e-10*scale**2)&(np.abs(r2-r**2)>1e-10*scale**2)
    s=synth.select_region(cells,shell)
    np.testing.assert_array_equal(s.weights[away],expected[away])
    s=synth.select_region(cells,shell,method="fractional",subdivisions=subdivisions)
    t=synth.select_region(cells,~shell,method="fractional",subdivisions=subdivisions)
    np.testing.assert_allclose(s.weights+t.weights,1.,atol=1e-14,rtol=0)
    return results,s,t

def qualify_line(cells,selection,complement,root=None,ioneq=None):
    comp=synth.Composition({"H":1,"He":.1,"O":4.9e-4})
    plasma=synth.plasma_state(cells,comp,root=root,ioneq_path=ioneq)
    line=synth.cie_model(plasma,root=root,pop_solver="numpy").line_emissivity("O III",5008.24,nlevels=5)
    selected=selection.apply(line); other=complement.apply(line)
    expected=float(np.sum(line.emissivity*cells.cell_volume*selection.weights))
    full=synth.luminosity(line); actual=synth.luminosity(selected)
    assert full>0 and actual>0
    np.testing.assert_allclose(actual,expected,rtol=1e-12)
    np.testing.assert_allclose(actual+synth.luminosity(other),full,rtol=1e-12)
    m=synth.project(selected)
    q=synth.ppv(selected,np.linspace(-1000,1000,51))
    np.testing.assert_allclose(m.total_luminosity,actual,rtol=1e-12)
    np.testing.assert_allclose(q.luminosity_map,m.luminosity_map,rtol=1e-12,atol=0)
    np.testing.assert_allclose(q.total_luminosity,actual,rtol=1e-12)
    return dict(status="PASS",full_luminosity_erg_s=full,selected_luminosity_erg_s=actual,
                complement_luminosity_erg_s=synth.luminosity(other),selected_fraction=actual/full,
                ppv_luminosity_erg_s=q.total_luminosity,parent_map_shape=list(m.luminosity_map.shape))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for kind in ("athenapp","athenak","athenapk"): p.add_argument("--"+kind,type=Path,required=True)
    p.add_argument("--root",type=Path); p.add_argument("--ioneq",type=Path)
    p.add_argument("--subdivisions",type=int,default=4)
    p.add_argument("--geometry-only",action="store_true",help="Skip atomic-data-dependent line tests")
    p.add_argument("--out",type=Path,default=Path("region_qualification.json"))
    args=p.parse_args(); out={"subdivisions":args.subdivisions,"geometry_only":args.geometry_only}; failed=False
    for kind in ("athenapp","athenak","athenapk"):
        try:
            c=synth.read_snapshot(getattr(args,kind),format=kind)
            regions,s,t=qualify_geometry(c,args.subdivisions)
            out[kind]=dict(status="PASS",regions=regions,line=({"status":"NOT RUN"} if args.geometry_only else qualify_line(c,s,t,args.root,args.ioneq)))
            del c,s,t
        except Exception as exc:
            out[kind]=dict(status="FAIL",error=f"{type(exc).__name__}: {exc}"); failed=True
        print(kind,out[kind]["status"],flush=True)
    args.out.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))
    return int(failed)
if __name__=="__main__": raise SystemExit(main())
