#!/usr/bin/env python3
"""Real-data FITS round trips and coordinate/unit/conservation checks."""
import argparse,json,tempfile
from pathlib import Path
import numpy as np
from chianti_tools import synth
from qualify_emission import LINES
from chianti_tools.synth.readers._common import PC

def qualify_cube(q, output_dir=None, label="cube", observation=None, detector=None):
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy import units as u
    results={}
    with tempfile.TemporaryDirectory() as tmp:
        for kind in ("velocity","wavelength","energy"):
            p=(output_dir or Path(tmp))/f"{label}_{kind}.fits.gz"
            synth.write_fits(observation or q,p,spectral_axis=kind,quantity="flux_density",
                distance_pc=1e6,sky_center_deg=(180,30),sky_pa_deg=27,detector=detector)
            with fits.open(p,checksum=True) as f:
                f.verify("exception")
                assert all(h.verify_checksum()==1 and h.verify_datasum()==1 for h in f)
                a=f["AXES"].data; widths=a["UPPER"]-a["LOWER"]
                lum=f["LUMINOSITY"].data
                ref=q.luminosity_cube[::-1] if kind=="energy" else q.luminosity_cube
                np.testing.assert_array_equal(lum,ref)
                L=q.total_luminosity
                recovered=float((f["SCI"].data*widths[:,None,None]).sum()*4*np.pi*(1e6*PC)**2)
                err=abs(recovered-L)/L;assert err<1e-12
                np.testing.assert_allclose(f["MOMENT0"].data,q.luminosity_map,rtol=1e-12,atol=0)
                mm=synth.moment_maps(q);good=mm.moment0>0
                for name,arr in (("MOMENT1",mm.moment1),("MOMENT2",mm.moment2)):
                    np.testing.assert_allclose(f[name].data[good],arr[good],rtol=1e-12,atol=1e-10)
                w=WCS(f["SCI"].header,fobj=f)
                pix=np.column_stack((np.zeros(len(a)),np.zeros(len(a)),np.arange(len(a))))
                world=w.all_pix2world(pix,0)
                centers=(a["CENTER"]*u.Unit(f["AXES"].columns["CENTER"].unit)).to_value(u.Unit(w.wcs.cunit[2]))
                np.testing.assert_allclose(world[:,2],centers,rtol=1e-12,atol=1e-10)
                pe=float(np.max(np.abs(w.all_world2pix(world,0)-pix)));assert pe<1e-5
                np.testing.assert_allclose(w.all_pix2world([[*(w.wcs.crpix[:2]-1),0]],0)[0][:2],[180,30],atol=1e-9)
                u.Unit(f["SCI"].header["BUNIT"],format="fits")
                if detector is not None:
                    np.testing.assert_array_equal(f["COUNTS"].data,detector.electrons[::-1] if kind=="energy" else detector.electrons)
                results[kind]=dict(status="PASS",shape=list(lum.shape),luminosity=L,
                    flux_density_relative_error=err,maximum_pixel_roundtrip_error=pe,
                    ctype3=f["SCI"].header["CTYPE3"],checksums=True)
        # Standalone rotated PV, channel and profile, all using the same cube.
        s=synth.slit_pv(q,np.linspace(-20,20,81),pa_deg=37,width_pc=2)
        for product,suffix,reference,hdu in ((s,"pv",s.luminosity,"SCI"),(q.profile(),"profile",q.profile().luminosity,"SPECTRUM")):
            p=(output_dir or Path(tmp))/f"{label}_{suffix}.fits.gz"
            synth.write_fits(product,p)
            with fits.open(p,checksum=True) as f:
                b=f[hdu].data if hdu=="SCI" else f[hdu].data["LUMINOSITY"]
                np.testing.assert_array_equal(b,reference)
                assert all(h.verify_checksum()==1 for h in f)
        p=(output_dir or Path(tmp))/f"{label}_channel.fits.gz"
        synth.write_channel_fits(q,p,-100,0)
        with fits.open(p,checksum=True) as f:np.testing.assert_array_equal(f["SCI"].data,synth.channel_map(q,-100,0).luminosity_map)
    return results

def qualify_line(line,output_dir=None,label="line"):
    from astropy.io import fits
    e=np.linspace(-1000,1000,51)
    q=synth.view_ppv(line,e,viewing=synth.ViewingGeometry(45,30,0),thermal=True)
    o=synth.observe(q,distance_pc=1e6,psf_fwhm_arcsec=.6,pixel_scale_arcsec=.5,
                    resolving_power=15000)
    d=synth.detector_counts(o,exposure_s=100,collecting_area_cm2=1000,throughput=.3,sample=True,seed=42)
    result=qualify_cube(o.cube,output_dir,label,observation=o,detector=d)
    # Also validate intrinsic emissivity and integrated projection separately.
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/"emissivity.fits"
        synth.write_fits(line,p)
        with fits.open(p,checksum=True) as f:
            np.testing.assert_allclose(f["SCI"].data.sum(),line.emissivity.sum(),rtol=1e-12)
        p=Path(tmp)/"map.fits";m=synth.project(line)
        synth.write_fits(m,p)
        with fits.open(p,checksum=True) as f:np.testing.assert_array_equal(f["SCI"].data,m.luminosity_map)
    return dict(status="PASS",spectral_axes=result)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for kind in ("athenapp","athenak","athenapk"):
        p.add_argument("--"+kind,type=Path,required=True)
    p.add_argument("--root",type=Path)
    p.add_argument("--ioneq",type=Path)
    p.add_argument("--abund-file",type=Path)
    p.add_argument("--maps-dir",type=Path,help="Optional output directory for compressed FITS exports")
    p.add_argument("--out",type=Path,default=Path("fits_qualification.json"))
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
