#!/usr/bin/env python3
"""M10.11 independent geometry and end-to-end selected CIE conservation gates."""
import argparse
import json
import tempfile
from pathlib import Path

import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
from qualify_emission import LINES
from qualify_fits import qualify_cube

GATE = 1e-10


def error(actual, expected, scale=None, gate=GATE):
    """L1 error normalized by the reference L1 (or explicit parent power)."""
    a, b = np.asarray(actual), np.asarray(expected)
    assert a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all()
    norm = float(np.abs(b).sum()) if scale is None else float(scale)
    residual = float(np.abs(a-b).sum())
    e = residual/norm if norm > 0 else (0. if residual == 0 else float("inf"))
    assert e <= gate, f"normalized error {e:.6g} exceeds {gate}"
    return e


def geometry(c):
    pos = np.array(c.position_cm)/PC
    width = np.array(c.width_cm)/PC
    low, high = pos-width/2, pos+width/2
    lo, hi = low.min(axis=1), high.max(axis=1)
    center = (lo+hi)/2
    scale = min(hi-lo)/2
    a, b = center-.37*scale, center+.37*scale
    box = synth.box(**{k+"lim": (a[i], b[i]) for i,k in enumerate("xyz")})
    s = synth.select_region(c,box,method="fractional")
    t = synth.select_region(c,~box,method="fractional")
    oracle = np.prod(np.clip(np.minimum(high,b[:,None])-np.maximum(low,a[:,None]),0,None)/width,axis=0)
    box_err = error(s.weights,oracle)
    error(s.weights+t.weights,np.ones_like(oracle))
    box_vol = float(np.prod(b-a))
    error(s.effective_volume_pc3,box_vol)
    boundary = int(((oracle>1e-12)&(oracle<1-1e-12)).sum())
    assert boundary == s.partial_cells
    r = .5*scale
    sphere = synth.sphere(center=center,radius=r)
    exact = 4*np.pi*r**3/3
    convergence = []
    for n in (1,2,4,8):
        q = synth.select_region(c,sphere,method="fractional",subdivisions=n)
        v = q.effective_volume_pc3
        convergence.append(dict(subdivisions=n,volume_pc3=v,relative_error=abs(v/exact-1),partial_cells=q.partial_cells))
    assert convergence[-1]["relative_error"] <= .01
    # Independent midpoint oracle on a deterministic sample of boundary
    # cells (plus full/empty cells). Do not call Region.contains here.
    boundary_ids = np.flatnonzero((q.weights>0)&(q.weights<1))
    ids = np.unique(np.r_[boundary_ids[::max(1,len(boundary_ids)//512)],
                          np.linspace(0,len(q.weights)-1,128,dtype=int)])
    grid = (np.arange(8)+.5)/8-.5
    offsets = np.stack(np.meshgrid(grid,grid,grid,indexing="ij")).reshape(3,-1)
    distances = pos[:,ids,None]-center[:,None,None]+width[:,ids,None]*offsets[:,None,:]
    oracle_sphere = (np.sum(distances**2,axis=0)<=r*r).mean(axis=1)
    sample_error = error(q.weights[ids],oracle_sphere)
    outer = synth.select_region(c,~sphere,method="fractional",subdivisions=8)
    partition = error(q.weights+outer.weights,np.ones_like(q.weights))
    error(q.effective_volume_cm3+outer.effective_volume_cm3,float(c.cell_volume.sum()))
    return dict(status="PASS",box_reference_pc3=box_vol,box_volume_pc3=s.effective_volume_pc3,
                box_weight_error=box_err,box_partial_cells=boundary,sphere_reference_pc3=exact,
                sphere_convergence=convergence,sphere_partition_error=partition,
                sphere_sample_cells=len(ids),sphere_sample_weight_error=sample_error),q,outer


def selected_fits(line, path):
    from astropy.io import fits
    s = line.plasma.selection
    c = line.plasma.cells
    # Independently map cell centers to FITS array order (z,y,x).
    indices = tuple(np.searchsorted(np.unique(p),p) for p in c.position_cm)
    key = indices[::-1]
    synth.write_fits(line,path)
    with fits.open(path,checksum=True) as f:
        f.verify("exception")
        assert all(h.verify_checksum()==1 and h.verify_datasum()==1 for h in f)
        np.testing.assert_array_equal(f["SCI"].data[key],line.emissivity)
        np.testing.assert_array_equal(f["REGWEIGHT"].data[key],s.weights)
        np.testing.assert_array_equal(f["GEOWEIGHT"].data[key],s.geometry.weights)
        np.testing.assert_array_equal(f["FILTMASK"].data[key],s.mask)
        ref = line.emissivity*s.weights
        np.testing.assert_array_equal(f["EFFEMIS"].data[key],ref)
        L = float(np.dot(f["EFFEMIS"].data[key],c.cell_volume))
        e = error(L,synth.luminosity(line))
        error(f[0].header["REGVOL"],s.effective_volume_cm3)
    return dict(status="PASS",luminosity_error=e,checksums=True)


def line_checks(line, g, outside, predicate, oracle_mask, directory=None, label="line"):
    p = line.plasma
    c = p.cells
    parts = [g.apply(line),outside.apply(line)]
    a = synth.filter_plasma(p,predicate,geometry=g)
    b = synth.filter_plasma(p,~predicate,geometry=g)
    np.testing.assert_array_equal(a.mask,oracle_mask)
    np.testing.assert_array_equal(a.weights,g.weights*oracle_mask)
    np.testing.assert_array_equal(a.weights+b.weights,g.weights)
    volume_error = error(a.effective_volume_cm3+b.effective_volume_cm3,g.effective_volume_cm3)
    x,y = a.apply(line),b.apply(line)
    assert x.emissivity is line.emissivity
    power = line.emissivity*c.cell_volume
    L = float(power.sum())
    assert L > 0
    base,other = map(synth.luminosity,parts)
    lx,ly = map(synth.luminosity,(x,y))
    errors = dict(volume_partition=volume_error,
                  geometric_luminosity=error(base,float(np.dot(power,g.weights)),L),
                  geometric_partition=error(base+other,L),
                  physical_luminosity=error(lx,float(np.dot(power,g.weights*oracle_mask)),L),
                  physical_partition=error(lx+ly,base,L))
    edges = np.linspace(-1000,1000,41)
    # For all products use identical lattice/edges; compare both physical
    # partition and the complete geometric complement.
    m = [synth.project(z) for z in (line,*parts,x,y)]
    errors["map_geometry"] = error(m[1].luminosity_map+m[2].luminosity_map,m[0].luminosity_map,L)
    errors["map_filter"] = error(m[3].luminosity_map+m[4].luminosity_map,m[1].luminosity_map,L)
    q = synth.ppv(x,edges)
    errors["axis_ppv_map"] = error(q.luminosity_map,m[3].luminosity_map,L)
    errors["axis_ppv_budget"] = error(q.total_luminosity+q.lost_luminosity,lx,L)
    del q,m
    view = synth.ViewingGeometry(45,30,0)
    pitch = max(float(c.width_cm[0][0]/PC),1.)
    cubes = [synth.view_ppv(z,edges,viewing=view,pixel_size_pc=pitch,thermal=True)
             for z in (line,*parts,x,y)]
    for key,q,z in zip(("full","region","outside","selected","rejected"),cubes,(line,*parts,x,y)):
        errors["oblique_budget_"+key]=error(q.total_luminosity+q.spatial_lost_luminosity+q.spectral_lost_luminosity,synth.luminosity(z),L)
    full,inside,outside_q,selected,rejected = cubes
    errors["oblique_geometry"] = error(inside.luminosity_cube+outside_q.luminosity_cube,full.luminosity_cube,L)
    errors["oblique_filter"] = error(selected.luminosity_cube+rejected.luminosity_cube,inside.luminosity_cube,L)
    errors["channels"] = error(synth.channel_map(selected,edges[0],0).luminosity_map+
        synth.channel_map(selected,0,edges[-1]).luminosity_map,selected.luminosity_map,L)
    errors["profile"] = error(selected.profile().total_luminosity,selected.total_luminosity,L)
    slit = lambda q: synth.slit_pv(q,np.linspace(-20,20,41),pa_deg=37,width_pc=2)
    errors["slit_filter"] = error(slit(selected).luminosity+slit(rejected).luminosity,slit(inside).luminosity,L)
    response = lambda q: synth.observe(q,distance_pc=1e6,psf_fwhm_pc=1.,resolving_power=15000)
    o,oa,ob = map(response,(inside,selected,rejected))
    errors["response_filter"] = error(oa.cube.luminosity_cube+ob.cube.luminosity_cube,o.cube.luminosity_cube,L)
    for key,r in zip(("region","selected","rejected"),(o,oa,ob)):
        errors["response_budget_"+key]=error(r.cube.total_luminosity+r.spatial_lost_luminosity+r.spectral_lost_luminosity,r.source_luminosity,L)
    # A physical complement can legitimately be empty; export a nonempty
    # region product in that case, but still check selected emissivity FITS.
    export = oa if oa.cube.total_luminosity>0 else ob
    assert export.cube.total_luminosity>0, "region contains no emission"
    with tempfile.TemporaryDirectory() as tmp:
        dest = directory or Path(tmp)
        f = selected_fits(x,dest/f"{label}_emissivity.fits")
        wcs = qualify_cube(export.cube,dest,label,observation=export)
    return dict(status="PASS",full_luminosity=L,region_luminosity=base,
                outside_luminosity=other,selected_luminosity=lx,rejected_luminosity=ly,
                errors=errors,emissivity_fits=f,ifu_fits=wcs,
                ifu_export="selected" if export is oa else "physical_complement")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("athenapp","athenak","athenapk"):
        ap.add_argument("--"+name,type=Path,required=True)
    ap.add_argument("--root",type=Path)
    ap.add_argument("--ioneq",type=Path)
    ap.add_argument("--geometry-only",action="store_true")
    ap.add_argument("--products-dir",type=Path)
    ap.add_argument("--out",type=Path,default=Path("region_science_qualification.json"))
    args=ap.parse_args()
    if args.products_dir: args.products_dir.mkdir(parents=True,exist_ok=True)
    result=dict(mode="geometry_only" if args.geometry_only else "full_cie",conservation_gate=GATE,
                sphere_volume_gate=.01,composition={"H":1.,"He":.1,"O":4.9e-4})
    failed=False
    for name in ("athenapp","athenak","athenapk"):
        r=result[name]=dict(status="PASS",lines={})
        try:
            c=synth.read_snapshot(getattr(args,name),format=name)
            r["geometry"],g,outside=geometry(c)
            if args.geometry_only:
                r["atomic_status"]="NOT RUN"
                continue
            p=synth.plasma_state(c,synth.Composition(result["composition"]),root=args.root,ioneq_path=args.ioneq)
            model=synth.cie_model(p,root=args.root,pop_solver="numpy")
            r.update(atomic_root=str(model.root),ioneq=p.ioneq_source)
            for ion,wave,nlev,tol in LINES:
                key=f"{ion} {wave}"
                try:
                    line=model.line_emissivity(ion,wave,nlevels=nlev,max_delta=tol)
                    predicate=synth.field_range("ion_fraction",.01,ion=ion)&synth.field_range("temperature",1e4)
                    mask=(p.ion_fraction(ion)>=.01)&(c.temperature>=1e4)
                    r["lines"][key]=line_checks(line,g,outside,predicate,mask,args.products_dir,f"{name}_{line.ion}")
                except Exception as e:
                    r["lines"][key]=dict(status="FAIL",error=f"{type(e).__name__}: {e}")
                    r["status"]="FAIL"
                print(name,key,r["lines"][key]["status"],flush=True)
            del model,p
        except Exception as e:
            r.update(status="FAIL",error=f"{type(e).__name__}: {e}")
        finally:
            failed |= r["status"]=="FAIL"
            print(name,r["status"],flush=True)
            args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    # The three simulations evolve independently: report numerical
    # differences without treating equal luminosities as a physics invariant.
    good=[name for name in ("athenapp","athenak","athenapk") if result[name]["status"]=="PASS"]
    comparisons={}
    for name in good:
        if name=="athenapp" or "athenapp" not in good: continue
        ref=result["athenapp"]
        current=result[name]
        entry={"sphere_volume_relative_difference":abs(current["geometry"]["sphere_convergence"][-1]["volume_pc3"]/
                      ref["geometry"]["sphere_convergence"][-1]["volume_pc3"]-1)}
        entry["line_luminosity_ratios"]={key:{k:current["lines"][key][k]/v if v>0 else None
             for k,v in ref["lines"][key].items() if k in ("full_luminosity","region_luminosity","selected_luminosity","rejected_luminosity")}
             for key in ref["lines"]}
        comparisons[name]=entry
    result["comparison_to_athenapp"]=comparisons
    result["status"]="FAIL" if failed else ("GEOMETRY PASS; CIE NOT RUN" if args.geometry_only else "PASS")
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    return int(failed)


if __name__=="__main__":
    raise SystemExit(main())
