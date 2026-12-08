#!/usr/bin/env python3
"""M10.3 real-snapshot CEL emissivity qualification against direct populations."""
import argparse
import json
import time
from pathlib import Path
import numpy as np
from chianti_tools import synth, io, solver

# [O III] 5007 is the air label; CHIANTI vacuum target is 5008.24 A.
LINES=(("O III",5008.24,5,1.0),("O VI",1031.93,5,.5),("O VII",21.602,10,.05))

def qualify_line(model,ion,wave,nlevels,tolerance):
    start=time.perf_counter()
    line=model.line_emissivity(ion,wave,nlevels=nlevels,max_delta=tolerance,
                               logt_step=.0125,logne_step=.125)
    if ion == "O III" and wave == 5008.24:
        assert (line.lower_level,line.upper_level)==(3,4), "Unexpected [O III] 5007 transition"
    p=model.plasma
    e=line.emissivity
    ni=p.ion_density(ion)
    assert e.shape==p.temperature.shape
    assert np.all(np.isfinite(e)) and np.all(e>=0)
    zero=(p.electron_density==0)|(ni==0)
    assert np.all(e[zero]==0)
    if not np.any(e>0):
        raise AssertionError(f"No positive emissivity for {ion} {wave}")
    # Uniform cell index coverage plus the brightest cells, temperature and
    # density extrema of emitting cells. No full-volume exact solve claimed.
    n=e.size
    k=min(64,n)
    bright=np.argpartition(e,n-k)[n-k:]
    active=np.flatnonzero(~zero)
    sample=np.unique(np.r_[np.linspace(0,n-1,min(n,256),dtype=int),bright,
        active[np.argmin(p.temperature[active])],active[np.argmax(p.temperature[active])],
        active[np.argmin(p.electron_density[active])],active[np.argmax(p.electron_density[active])]])
    # Independent photon power n_ion*N_upper*A*h*c/lambda. Explicitly do not
    # call the synthesis coefficient path here. Atomic inputs are identical.
    elj=io.read_elj(line.ion,root=model.root,level_num=line.nlevels)
    omij=io.read_omij(line.ion,root=model.root,level_num=line.nlevels)
    aij=io.read_aij(line.ion,root=model.root,level_num=line.nlevels)
    A=float(aij["aij"][line.lower_level-1,line.upper_level-1])
    assert A>0
    photon_energy=solver.HC_ERG_A/line.matched_wavelength
    reference=np.zeros(sample.size)
    for k,i in enumerate(sample):
        if not zero[i]:
            pop=solver.calc_populations(line.ion,temperature=p.temperature[i],
                density=p.electron_density[i],elj_data=elj,omij_data=omij,aij_data=aij,
                nlevels=line.nlevels,pop_solver="numpy")
            reference[k]=ni[i]*pop[line.upper_level-1]*A*photon_energy
    assert np.all(np.isfinite(reference)) and np.all(reference>=0)
    diff=np.abs(e[sample]-reference)
    weight=p.cells.cell_volume[sample]
    denom=float(np.sum(reference*weight))
    peak=float(np.max(reference))
    assert denom>0 and peak>0
    l1=float(np.sum(diff*weight)/denom)
    peakerr=float(np.max(diff)/peak)
    stats=dict(status="PASS",ion=line.ion,requested_wavelength_A=wave,
        matched_wavelength_A=line.matched_wavelength,transition=[line.lower_level,line.upper_level],
        levels=line.nlevels,grid_shape=line.grid_shape,cells=n,active_cells=line.active_cells,
        positive_cells=int(np.count_nonzero(e)),reference_samples=int(sample.size),
        sampled_volume_weighted_normalized_L1=l1,sampled_max_error_over_peak=peakerr,
        emissivity_min=float(e.min()),emissivity_max=float(e.max()),unit=line.unit,
        seconds=time.perf_counter()-start)
    if l1>0.01 or peakerr>0.01:
        stats["status"]="FAIL"
        stats["error"]="Sampled interpolation error exceeded 1% acceptance gate"
    return stats

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for kind in ("athenapp","athenak","athenapk"):
        parser.add_argument("--"+kind,type=Path,required=True)
    parser.add_argument("--root",type=Path)
    parser.add_argument("--ioneq",type=Path)
    parser.add_argument("--abund-file",type=Path)
    parser.add_argument("--out",type=Path,default=Path("emission_qualification.json"))
    args=parser.parse_args()
    comp=synth.Composition.from_chianti(args.abund_file) if args.abund_file else synth.Composition(
        {"H":1,"He":.1,"O":4.9e-4},source="Explicit H/He/O qualification mixture")
    report={"composition":dict(comp.abundances),"composition_source":comp.source,
            "grid_logt_step":.0125,"grid_logne_step":.125,"pop_solver":"numpy",
            "acceptance_gate":.01}
    failed=False
    for kind in ("athenapp","athenak","athenapk"):
        try:
            c=synth.read_snapshot(getattr(args,kind),format=kind)
            p=synth.plasma_state(c,comp,root=args.root,ioneq_path=args.ioneq)
            model=synth.cie_model(p,root=args.root,pop_solver="numpy")
            report[kind]={"status":"PASS","atomic_root":str(model.root),
                          "ioneq":p.ioneq_source,"lines":{}}
            for ion,wave,nlevels,tol in LINES:
                try:
                    stats=qualify_line(model,ion,wave,nlevels,tol)
                except Exception as exc:
                    stats={"status":"FAIL","error":f"{type(exc).__name__}: {exc}"}
                report[kind]["lines"][f"{ion} {wave}"]=stats
                if stats["status"]!="PASS":
                    report[kind]["status"]="FAIL"
                    failed=True
                print(kind,ion,wave,stats["status"],flush=True)
            del c,p,model
        except Exception as exc:
            report[kind]={"status":"FAIL","error":f"{type(exc).__name__}: {exc}"}
            failed=True
    args.out.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
    return int(failed)
if __name__=="__main__":
    raise SystemExit(main())
