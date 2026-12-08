#!/usr/bin/env python3
"""Qualify detector-space response against independent bin-integral matrices."""
import argparse,json
from pathlib import Path
import numpy as np
from chianti_tools import synth
from qualify_emission import LINES
from chianti_tools.synth.readers._common import PC

def reference_matrix(src,dst,sigma):
    from scipy.special import ndtr
    # Independent standard normal CDF antiderivative (less stable in tails).
    def primitive(x):
        t=x/sigma
        return x*ndtr(t)+sigma*np.exp(-t*t/2)/np.sqrt(2*np.pi)
    a,b=src[:-1][None,:],src[1:][None,:]
    c,d=dst[:-1][:,None],dst[1:][:,None]
    return np.maximum(0,primitive(d-a)-primitive(d-b)-primitive(c-a)+primitive(c-b))/(b-a)

def qualify_cube(q, output_dir=None, label="cube", additional=False):
    L=q.total_luminosity
    assert L>0
    original=q.luminosity_cube
    base=synth.observe(q)
    np.testing.assert_array_equal(base.cube.luminosity_cube,original)
    h,v,e=q.horizontal_edges_pc,q.vertical_edges_pc,q.velocity_edges_kms
    # Cover the source with explicit 2x spatial rebin plus a Gaussian margin.
    def grid(x):
        step=2*(x[1]-x[0]); n=int(np.ceil((x[-1]-x[0]+16)/step))
        return (x[0]+x[-1])/2+(np.arange(n+1)-n/2)*step
    hh,vv=grid(h),grid(v)
    ee=np.linspace(e[0]-100,e[-1]+100,56)
    o=synth.observe(q,distance_pc=1e6,psf_fwhm_pc=(2.,3.),lsf_fwhm_kms=25.,
        sky_edges_pc=(hh,vv),velocity_edges_kms=ee,allow_additional_lsf=additional)
    # Matrix product uses independent standard CDF formula and einsum.
    factor=np.sqrt(8*np.log(2))
    x=reference_matrix(h,hh,2/factor); y=reference_matrix(v,vv,3/factor); z=reference_matrix(e,ee,25/factor)
    ref=np.einsum("ki,aji->ajk",x,original,optimize=True)
    ref=np.einsum("lj,ajk->alk",y,ref,optimize=True)
    spatial=float(ref.sum())
    ref=np.einsum("ma,alk->mlk",z,ref,optimize=True)
    error=float(np.abs(ref-o.cube.luminosity_cube).sum()/L)
    budget=abs(o.cube.total_luminosity+o.spatial_lost_luminosity+o.spectral_lost_luminosity-L)/L
    assert error<1e-12 and budget<1e-12
    np.testing.assert_allclose(o.after_spatial_luminosity,spatial,rtol=1e-12)
    np.testing.assert_allclose(o.flux_cube.sum()*4*np.pi*(1e6*PC)**2,o.cube.total_luminosity,rtol=1e-12)
    # Deliberately crop both axes to verify non-renormalized losses.
    crop=synth.observe(q,sky_edges_pc=([h[0],(h[0]+h[-1])/2],[v[0],(v[0]+v[-1])/2]),
                        velocity_edges_kms=[e[0],0])
    assert crop.cube.total_luminosity<=L and crop.spatial_lost_luminosity>0
    np.testing.assert_allclose(crop.cube.total_luminosity+crop.spatial_lost_luminosity+crop.spectral_lost_luminosity,L,rtol=1e-12)
    counts=synth.detector_counts(o,exposure_s=100,collecting_area_cm2=100,throughput=.5)
    expected=o.flux_cube.sum()*5000*q.wavelength*1e-8/(6.62607015e-27*2.99792458e10)
    np.testing.assert_allclose(counts.expected_source.sum(),expected,rtol=1e-12)
    if output_dir is not None:
        np.savez_compressed(output_dir/f"{label}.npz",moment0=o.cube.luminosity_map,
            profile=o.cube.profile().luminosity,velocity_edges_kms=ee,horizontal_edges_pc=hh,
            vertical_edges_pc=vv,angular_horizontal_edges_arcsec=o.horizontal_edges_arcsec,
            angular_vertical_edges_arcsec=o.vertical_edges_arcsec,expected_source_e=counts.expected_source.sum(axis=0))
    return dict(status="PASS",shape=list(o.cube.luminosity_cube.shape),source_luminosity=L,
        output_luminosity=o.cube.total_luminosity,spatial_loss=o.spatial_lost_luminosity,
        spectral_loss=o.spectral_lost_luminosity,reference_normalized_L1=error,flux_budget_error=budget,
        expected_source_e=float(counts.expected_source.sum()),cropped_luminosity=crop.cube.total_luminosity)

def qualify_line(line,output_dir=None,label="line"):
    e=np.linspace(-1000,1000,101)
    results={}
    for key in ("axis_z","oblique"):
        q=synth.ppv(line,e,thermal=True) if key=="axis_z" else synth.view_ppv(line,e,viewing=synth.ViewingGeometry(45,30,0),thermal=True)
        results[key]=qualify_cube(q,output_dir,label+"_"+key)
    return dict(status="PASS",cases=results)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for kind in ("athenapp","athenak","athenapk"):
        p.add_argument("--"+kind,type=Path,required=True)
    p.add_argument("--root",type=Path)
    p.add_argument("--ioneq",type=Path)
    p.add_argument("--abund-file",type=Path)
    p.add_argument("--maps-dir",type=Path,help="Optional output directory for 18 compact response products")
    p.add_argument("--out",type=Path,default=Path("instrument_qualification.json"))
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
