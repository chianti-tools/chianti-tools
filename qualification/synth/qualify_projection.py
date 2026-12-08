#!/usr/bin/env python3
"""Real-superwind projection qualification against independently sorted cubes."""
import argparse
import json
from pathlib import Path
import numpy as np
from chianti_tools import synth
from qualify_emission import LINES

def qualify_line(line, output_dir=None, label="line"):
    c=line.plasma.cells
    x,y,z=c.position_cm
    # Independent reference: Cartesian sorting and explicit depth sums.
    axes=[np.unique(p) for p in (x,y,z)]
    nx,ny,nz=map(len,axes)
    assert nx*ny*nz==line.emissivity.size
    order=np.lexsort((x,y,z))
    eps=line.emissivity[order].reshape(nz,ny,nx)
    volume=c.cell_volume[order].reshape(nz,ny,nx)
    cube=eps*volume
    # The uniform geometry must also be independently checked.
    for p,ref in zip((x,y,z),np.meshgrid(axes[2],axes[1],axes[0],indexing="ij")[::-1]):
        np.testing.assert_array_equal(p[order],ref.ravel())
    widths=[float(w[0]) for w in c.width_cm]
    L=float(cube.sum())
    assert L>0
    np.testing.assert_allclose(synth.luminosity(line),L,rtol=1e-12,atol=0)
    result={}
    for axis,k in (("x",2),("y",1),("z",0)):
        m=synth.project(line,axis=axis)
        h,v=[a for a in range(3) if "xyz"[a]!=axis]
        ref=cube.sum(axis=k)
        ref_column=eps.sum(axis=k)*widths[2-k]
        ref_sb=ref_column/(4*np.pi)
        np.testing.assert_allclose(m.luminosity_map,ref,rtol=1e-12,atol=0)
        np.testing.assert_allclose(m.column_emissivity,ref_column,rtol=1e-12,atol=0)
        np.testing.assert_allclose(m.surface_brightness,ref_sb,rtol=1e-12,atol=0)
        np.testing.assert_allclose(m.total_luminosity,L,rtol=1e-12,atol=0)
        np.testing.assert_allclose(m.surface_brightness.sum()*m.pixel_area_cm2*4*np.pi,L,rtol=1e-12,atol=0)
        np.testing.assert_allclose(m.horizontal_edges_cm[:-1]+widths[h]/2,axes[h],rtol=1e-12,atol=widths[h]*1e-10)
        np.testing.assert_allclose(m.vertical_edges_cm[:-1]+widths[v]/2,axes[v],rtol=1e-12,atol=widths[v]*1e-10)
        result[axis]=dict(status="PASS",shape=list(ref.shape),horizontal_axis=m.horizontal_axis,
                          vertical_axis=m.vertical_axis,luminosity_erg_s=m.total_luminosity,
                          luminosity_relative_error=abs(m.total_luminosity-L)/L,
                          normalized_pixel_L1=float(np.abs(m.luminosity_map-ref).sum()/L),
                          peak_surface_brightness_erg_cm2_s_sr=float(m.surface_brightness.max()))
        if output_dir is not None:
            np.savez_compressed(output_dir/f"{label}_{axis}.npz",
                ion=m.ion,wavelength_A=m.wavelength,los_axis=axis,
                horizontal_axis=m.horizontal_axis,vertical_axis=m.vertical_axis,
                horizontal_edges_cm=m.horizontal_edges_cm,vertical_edges_cm=m.vertical_edges_cm,
                luminosity_map_erg_s=m.luminosity_map,
                column_emissivity_erg_cm2_s=m.column_emissivity,
                surface_brightness_erg_cm2_s_sr=m.surface_brightness)
    return dict(status="PASS",cells=int(cube.size),luminosity_erg_s=L,
                matched_wavelength_A=line.matched_wavelength,axes=result)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for kind in ("athenapp","athenak","athenapk"):
        p.add_argument("--"+kind,type=Path,required=True)
    p.add_argument("--root",type=Path)
    p.add_argument("--ioneq",type=Path)
    p.add_argument("--abund-file",type=Path)
    p.add_argument("--maps-dir",type=Path,help="Optional output directory for 27 NumPy maps")
    p.add_argument("--out",type=Path,default=Path("projection_qualification.json"))
    args=p.parse_args()
    if args.maps_dir is not None: args.maps_dir.mkdir(parents=True,exist_ok=True)
    comp=synth.Composition.from_chianti(args.abund_file) if args.abund_file else synth.Composition(
        {"H":1,"He":.1,"O":4.9e-4},source="Explicit H/He/O qualification mixture")
    out={"composition":dict(comp.abundances),"composition_source":comp.source,
         "relative_tolerance":1e-12}
    failed=False
    for kind in ("athenapp","athenak","athenapk"):
        try:
            c=synth.read_snapshot(getattr(args,kind),format=kind)
            plasma=synth.plasma_state(c,comp,root=args.root,ioneq_path=args.ioneq)
            model=synth.cie_model(plasma,root=args.root,pop_solver="numpy")
            out[kind]={"status":"PASS","atomic_root":str(model.root),"ioneq":plasma.ioneq_source,"lines":{}}
            for ion,wave,nlev,tol in LINES:
                try:
                    line=model.line_emissivity(ion,wave,nlevels=nlev,max_delta=tol)
                    r=qualify_line(line,args.maps_dir,f"{kind}_{line.ion}_{wave:g}")
                    del line
                except Exception as exc:
                    r={"status":"FAIL","error":f"{type(exc).__name__}: {exc}"}
                out[kind]["lines"][f"{ion} {wave}"]=r
                if r["status"]!="PASS":
                    out[kind]["status"]="FAIL"
                    failed=True
                print(kind,ion,wave,r["status"],flush=True)
            del model,plasma,c
        except Exception as exc:
            out[kind]={"status":"FAIL","error":f"{type(exc).__name__}: {exc}"}
            failed=True
    args.out.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))
    return int(failed)
if __name__=="__main__":
    raise SystemExit(main())
