#!/usr/bin/env python3
"""Real-superwind PPV/PV qualification against independent histograms and Gaussian profiles."""
import argparse
import json
from pathlib import Path
import numpy as np
from chianti_tools import synth
from qualify_emission import LINES

def qualify_line(line, output_dir=None, label="line"):
    from scipy.special import erf
    c=line.plasma.cells
    power=line.emissivity*c.cell_volume
    total=float(power.sum())
    assert total>0
    edges=np.linspace(-1000,1000,101)
    result={}
    for k,axis in enumerate("xyz"):
        h,v=[i for i in range(3) if i!=k]
        m=synth.project(line,axis=axis)
        vel=c.velocity_cm_s[k]/1e5
        q=synth.ppv(line,edges,axis=axis)
        # Independent NumPy histogram in physical coordinate space.
        pos=np.column_stack((vel,c.position_cm[v],c.position_cm[h]))
        ref=np.histogramdd(pos,bins=(edges,m.vertical_edges_cm,m.horizontal_edges_cm),weights=power)[0]
        l1=float(np.abs(q.luminosity_cube-ref).sum()/total)
        assert l1<1e-12
        np.testing.assert_allclose(q.luminosity_map,m.luminosity_map,rtol=1e-12,atol=0)
        np.testing.assert_allclose(q.total_luminosity,total,rtol=1e-12,atol=0)
        pr=q.profile()
        pv=q.pv(along=m.horizontal_axis)
        np.testing.assert_allclose(pv.luminosity,ref.sum(axis=1),rtol=1e-12,atol=0)
        slit=q.pv(slit_center_pc=0,slit_width_pc=2)
        cross=m.vertical_edges_pc
        fraction=np.maximum(0,np.minimum(cross[1:],1)-np.maximum(cross[:-1],-1))/np.diff(cross)
        slit_ref=(ref*fraction[None,:,None]).sum(axis=1)
        np.testing.assert_allclose(slit.luminosity,slit_ref,rtol=1e-12,atol=0)
        del q,ref,pos
        # Both broadenings applied; independent global profile uses erf and
        # oxygen mass (all qualification lines are oxygen).
        broad=synth.ppv(line,edges,axis=axis,thermal=True,instrumental_fwhm_kms=20.)
        active=power>0
        speed=vel[active]; p=power[active]
        sig=np.sqrt(1.380649e-16*c.temperature[active]/(15.999*1.66053906660e-24)/1e10+20**2/(8*np.log(2)))
        cdf=[float(np.sum(p*.5*(1+erf((edge-speed)/(np.sqrt(2)*sig))))) for edge in edges]
        profile_ref=np.diff(cdf)
        pb=broad.profile()
        broad_l1=float(np.abs(pb.luminosity-profile_ref).sum()/total)
        map_l1=float(np.abs(broad.luminosity_map-m.luminosity_map).sum()/total)
        assert broad_l1<1e-12 and map_l1<1e-12
        np.testing.assert_allclose(broad.total_luminosity,total,rtol=1e-12,atol=0)
        result[axis]=dict(status="PASS",shape=list(broad.luminosity_cube.shape),
            luminosity_erg_s=total,unbroadened_ppv_normalized_L1=l1,
            broadened_profile_normalized_L1=broad_l1,broadened_map_normalized_L1=map_l1,
            lost_luminosity_erg_s=broad.lost_luminosity,slit_luminosity_erg_s=slit.total_luminosity)
        if output_dir is not None:
            np.savez_compressed(output_dir/f"{label}_{axis}.npz",
                velocity_edges_kms=edges,position_edges_cm=pv.position_edges_cm,
                profile_erg_s=pr.luminosity,pv_erg_s=pv.luminosity,slit_erg_s=slit.luminosity,
                broadened_profile_erg_s=pb.luminosity,
                broadened_slit_erg_s=broad.pv(slit_center_pc=0,slit_width_pc=2).luminosity,
                horizontal_axis=m.horizontal_axis,vertical_axis=m.vertical_axis,los_axis=axis,
                ion=line.ion,wavelength_A=line.matched_wavelength)
        del broad
    return dict(status="PASS",cells=int(power.size),luminosity_erg_s=total,axes=result)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for kind in ("athenapp","athenak","athenapk"):
        p.add_argument("--"+kind,type=Path,required=True)
    p.add_argument("--root",type=Path)
    p.add_argument("--ioneq",type=Path)
    p.add_argument("--abund-file",type=Path)
    p.add_argument("--maps-dir",type=Path,help="Optional output directory for 27 compact NumPy PV/profile products")
    p.add_argument("--out",type=Path,default=Path("velocity_qualification.json"))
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
