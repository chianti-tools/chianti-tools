#!/usr/bin/env python3
"""M11.6 native-leaf mass-weighted PPV/PV/IFU conservation, not CIE."""
import argparse,json,tempfile,time
from pathlib import Path
import numpy as np
from chianti_tools import synth

def qualify(factory,reference,work_dir,chunk_size=65536,bins=128,crop=False,export_fits=True):
    lo,hi=np.asarray(reference["domain_left_cm"]),np.asarray(reference["domain_right_cm"])
    if crop:
        left=lo+(hi-lo)*np.array([.177,.213,.291]); right=lo+(hi-lo)*np.array([.623,.781,.819])
        depth=(left[1],right[1]); edges=np.linspace(-150,150,61)
    else:
        left,right=lo,hi; depth=None
        edges=np.r_[-100000.,np.linspace(-1000,1000,81),100000.]
    he=np.linspace(left[0],right[0],bins+1); ve=np.linspace(left[2],right[2],bins+1)
    if crop: ve=left[2]+(right[2]-left[2])*np.linspace(0,1,bins+2)**1.2
    kw=dict(axis="y",horizontal_edges_cm=he,vertical_edges_cm=ve,depth_cm=depth)
    start=time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="m11_6_",dir=work_dir) as tmp:
        path=Path(tmp)/"cube"
        q=synth.ppv_amr(factory(chunk_size),edges,lambda c:c.mass_density,
                        ion="mass proxy",wavelength=5008.24,output_dir=path,**kw)
        ppv_s=time.perf_counter()-start
        # Independent 1D histogram of native cell prism intersections.
        profile=np.zeros(len(edges)-1); sky=total=0.
        def retained(c):
            nonlocal sky,total
            p=np.asarray(c.position_cm); w=np.asarray(c.width_cm)
            overlap=np.maximum(0,np.minimum(p+w/2,right[:,None])-np.maximum(p-w/2,left[:,None]))
            L=overlap.prod(axis=0)*c.mass_density
            speed=c.velocity_cm_s[1]/1e5
            profile[:]+=np.histogram(speed,bins=edges,weights=L)[0]
            sky+=float(L.sum()); total+=float(np.sum(c.mass_density*c.cell_volume))
            return c.mass_density*((speed>=edges[0])&(speed<=edges[-1]))
        m=synth.project_amr(factory(chunk_size+13),retained,**kw)
        l1=lambda a,b:float(np.abs(a-b).sum()/max(total,np.finfo(float).tiny))
        p=q.profile().luminosity
        r=synth.load_amr_ppv(path)
        gates=dict(count=q.cells==reference["cells"],
            full_mass=abs(q.input_luminosity/reference["mass_g"]-1)<1e-10,
            sky_mass=abs(q.sky_luminosity-sky)/total<1e-9,
            budget=abs(q.total_luminosity+q.lost_luminosity-q.input_luminosity)/total<1e-9,
            profile=l1(p,profile)<1e-9,map=l1(q.luminosity_map,m.luminosity_map)<1e-9,
            pv=l1(q.pv().luminosity.sum(axis=1),p)<1e-12,
            moment0=l1(synth.moment_maps(q).moment0,m.luminosity_map)<1e-9,
            channel=l1(synth.channel_map(q,edges[0],edges[-1]).luminosity_map,m.luminosity_map)<1e-9,
            replay=l1(r.profile().luminosity,p)<1e-13,
            disk=isinstance(q.luminosity_cube,np.memmap))
        if export_fits and not crop:
            from astropy.io import fits
            from astropy.wcs import WCS
            fpath=Path(tmp)/"ifu.fits"
            synth.write_fits(q,fpath,spectral_axis="wavelength")
            with fits.open(fpath) as f:
                data=f["LUMINOSITY"].data
                # Compare by plane, not a giant temporary.
                gates["fits_data"]=all(np.array_equal(a,b) for a,b in zip(data,q.luminosity_cube))
                gates["fits_shape"]=data.shape==q.luminosity_cube.shape
                gates["fits_budget"]=abs(f["SCI"].header["SPATLOSS"]-q.spatial_lost_luminosity)/total<1e-12 and abs(f["SCI"].header["SPECLOSS"]-q.spectral_lost_luminosity)/total<1e-12
                wcs=WCS(f["SCI"].header,f)
                ijk=np.column_stack((np.zeros(len(p)),np.zeros(len(p)),np.arange(len(p))))
                actual=wcs.all_pix2world(ijk,0)[:,2]
                expected=5008.24*(1+q.velocity_centers_kms/299792.458)
                # WCS -TAB preserves declared native unit; linear may convert to SI.
                unit=str(wcs.wcs.cunit[2])
                if unit=="m": expected*=1e-10
                gates["fits_wcs"]=bool(np.allclose(actual,expected,rtol=1e-10,atol=0))
        result=dict(status="PASS" if all(gates.values()) else "FAIL",gates={k:bool(v) for k,v in gates.items()},
            cells=q.cells,shape=list(q.luminosity_cube.shape),disk_bytes=(path/"luminosity.npy").stat().st_size,
            map_L1_over_input=l1(q.luminosity_map,m.luminosity_map),
            profile_L1_over_input=l1(p,profile),spatial_lost_fraction=q.spatial_lost_luminosity/total,
            spectral_lost_fraction=q.spectral_lost_luminosity/total,ppv_seconds=ppv_s,
            seconds=time.perf_counter()-start)
        # Explicitly drop mmap handles before deleting the temporary directory on Windows.
        q.luminosity_cube._mmap.close(); r.luminosity_cube._mmap.close()
        return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("athenapp","athenak","athenapk","blackholeweather"): p.add_argument("--"+k,type=Path)
    p.add_argument("--reference-json",type=Path,required=True)
    p.add_argument("--chunk-size",type=int,default=65536)
    p.add_argument("--bins",type=int,default=128)
    p.add_argument("--work-dir",type=Path,default=Path("."))
    p.add_argument("--out",type=Path,default=Path("amr_ppv_qualification.json"))
    a=p.parse_args(); refs=json.loads(a.reference_json.read_text()); results={}
    for k in ("athenapp","athenak","athenapk","blackholeweather"):
        path=getattr(a,k)
        if path is None: continue
        try:
            ref=refs[k]
            if ref["status"]!="PASS": raise ValueError("M11.3 geometry must have passed")
            factory=lambda size:synth.iter_snapshot(path,format=k,chunk_size=size,allow_eager=True)
            cases={}
            for crop in (False,True):
                name="cropped" if crop else "full"
                cases[name]=qualify(factory,ref,a.work_dir,chunk_size=a.chunk_size,bins=a.bins,crop=crop)
                print(k,name,cases[name]["status"],flush=True)
            results[k]=dict(status="PASS" if all(x["status"]=="PASS" for x in cases.values()) else "FAIL",cases=cases)
        except Exception as e: results[k]=dict(status="FAIL",error=f"{type(e).__name__}: {e}")
    if not results: p.error("Supply at least one snapshot")
    a.out.write_text(json.dumps(results,indent=2)+"\n"); print(json.dumps(results,indent=2))
    return int(any(r["status"]!="PASS" for r in results.values()))
if __name__=="__main__": raise SystemExit(main())
