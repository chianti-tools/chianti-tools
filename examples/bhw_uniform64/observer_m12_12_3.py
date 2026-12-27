#!/usr/bin/env python3
"""Scoped velocity-resolved windows from accepted emission and native geometry.

No equilibrium or line-coefficient rerun. Native512 authentic retained velocities;
legacy64 explicit static control. Only named lines included within each window.
"""
import argparse,json
from pathlib import Path
import numpy as np
from prepare_inputs import sha
from observer_m12_12_2 import accepted_inputs,require
from chianti_tools.rt import (LeafIndex,CellField,ObserverSources,ObserverExtinction,
    SpectralExtinction,spectral_sources,free_free_groups,refine_bb_grid,moving_bb_samples,
    spectral_observer_map,observer_map,finite_window_ew,bound_free_samples)
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.spectral import PhotoCrossSections
from chianti_tools.rt.moving_absorption import select_ground_transition,ground_state_line,PRIORITY_MASS
from chianti_tools.rt.amr_spectral import C_CM_S,MAX_DOPPLER_FRACTION
from chianti_tools.rt.amr_native_scale import _manifest,_load_shard,STAGE
from chianti_tools.rt.amr_batched_equilibrium import _write_npz
from chianti_tools.rt.amr_ownership import _atomic_json
from chianti_tools.rt.observer_transfer import FOURPI,RTOL

ROOT=Path(__file__).resolve().parents[2]
F=ROOT/"frozen-references/v0.6.12-M12.12.2"
WINDOWS=(
    ("SII_doublet",1.80,1.90,("SII_6716","SII_6731"),(16,16),None),
    ("OVIII",635.,675.,("OVIII_18p97",),(8,),(8,7,18.97,.03)),
    ("FeK_blend",6500.,7100.,("FeXXV_w","FeXXV_x","FeXXV_y","FeXXV_z","FeXXVI_Lyalpha1","FeXXVI_Lyalpha2"),(26,)*6,None),
)

def velocities(run,mesh,stage):
    if run=="legacy64":
        return np.zeros((mesh.nleaf,3)),"explicit static control; retained legacy box has no velocity payload"
    m=_manifest(stage/"STAGE.json",STAGE)
    rows=[_load_shard(stage,s) for s in m["shards"]]
    ids=np.concatenate([z["ids"] for z in rows]);np.testing.assert_array_equal(ids,mesh.ids)
    if any("native" not in z or "velocity_km_s" not in z["native"].dtype.names for z in rows):
        raise ValueError("original native stage lacks authentic velocity rows; no static substitution")
    native=np.concatenate([z["native"] for z in rows])
    np.testing.assert_allclose(native["source_center_cm"],mesh.centers_cm,rtol=2e-12,atol=1e-12*np.min(mesh.widths_cm))
    v=native["velocity_km_s"]*1e5
    return v,"original stage native.velocity_km_s; authenticated STAGE/shards, ID-ordered xyz"

def window_run(mesh,state,lines,grid,waves,masses,velocity,velocity_provenance,bb,a,gaunt_sha,direction):
    """Common exact footprint and identical bins for component and continuum paths."""
    idx=LeafIndex(mesh);axis=int(np.flatnonzero(direction)[0]);sign=int(direction[axis])
    grid=grid.with_thresholds(PhotoCrossSections(a.atomic_root).thresholds(state.plasma.layout,model="subshell"))
    grid=refine_bb_grid(state,grid,bb,direction,max_groups=a.max_groups)
    ng=len(grid.edges_eV)-1
    require(ng<=a.max_groups,"observer group cap")
    cont=free_free_groups(state,grid,a.chianti_root/"continuum/gffgu.dat",gaunt_sha)
    sp=spectral_sources(lines,grid,direction,velocity,mesh.ids,state.plasma.temperature_K,masses,waves,cont,
                        turbulent_b_cm_s=a.turbulent_b_km_s*1e5,velocity_provenance=velocity_provenance)
    # BF evaluated at stationary group nodes; velocity sensitivity is in lines.
    bf=bound_free_samples(state,np.sqrt(grid.edges_eV[:-1])*np.sqrt(grid.edges_eV[1:]),a.atomic_root,library=a.library)
    bbf=moving_bb_samples(state,grid,bb,direction)
    zero=ObserverExtinction.transparent(mesh,ng).scattering_out
    x=ObserverExtinction(bf,bbf,zero,("pinned V95 static-frame midpoint BF","selected explicit ground approximation Voigt BB" if bb else "BB excluded in this window","scattering out excluded"))
    sky=[i for i in range(3) if i!=axis]
    h=np.linspace(mesh.domain_left_cm[sky[0]],mesh.domain_right_cm[sky[0]],a.pixels+1)
    v=np.linspace(mesh.domain_left_cm[sky[1]],mesh.domain_right_cm[sky[1]],a.pixels+1)
    kwargs=dict(axis=axis,sign=sign,geometry_backend="native",library=a.library)
    r=spectral_observer_map(idx,sp,SpectralExtinction(grid,direction,x),h,v,**kwargs)
    # Explicit continuum-only BF control; no line source and no BB extinction.
    cc=observer_map(idx,cont,ObserverExtinction(bf,zero,zero,("stationary BF","BB excluded","scattering excluded")),h,v,**kwargs)
    vol=mesh.volume_cm3;ng=len(grid.edges_eV)-1
    original=vol@lines.known/FOURPI
    tails=np.einsum("i,ijk->jk",vol,sp.tails)/FOURPI
    unresolved=vol@sp.unresolved/FOURPI
    intrinsic=r["intrinsic_known"].sum((0,1));out=r["known_emergent"].sum((0,1))
    np.testing.assert_allclose(intrinsic[1,:-1].sum(1)+tails.sum(1)+unresolved,original,rtol=RTOL,atol=0)
    np.testing.assert_allclose(intrinsic[1,-1],vol@cont.known/FOURPI,rtol=RTOL,atol=0)
    np.testing.assert_allclose(r["material_volume_cm3"].sum(),vol.sum(),rtol=RTOL,atol=0)
    rem=r["internal_removed"].sum((0,1));fg=r["foreground_removed"].sum((0,1))
    complete=r["complete"].all((0,1));tot=r["total"].sum((0,1));control=cc["emergent"][:,:,1].sum((0,1))
    require(np.all(out<=intrinsic*(1+RTOL)),"direct attenuation")
    np.testing.assert_allclose((out+rem.sum(1)+fg.sum(1))[complete],intrinsic[complete],rtol=RTOL,atol=0)
    # No incident, scattering, or foreground inserted in this physical scope.
    require(np.all(intrinsic[0]==0),"unexpected incident")
    ew=finite_window_ew(grid,tot,control)
    for k in ("ew_eV","ew_A"):
        if not np.isfinite(ew[k]):ew[k]=None
    worst=float(np.max(np.abs((out+rem.sum(1)+fg.sum(1)-intrinsic)[complete])/np.maximum(intrinsic[complete],np.finfo(float).tiny),initial=0))
    payload=dict(energy_edges_eV=grid.edges_eV,components=np.array(sp.components),intrinsic=intrinsic,emergent=out,
        strict_emergent=r["emergent"].sum((0,1)),internal_removed=rem,foreground_removed=fg,complete=complete,
        original_line=original,tails=tails,unresolved=unresolved,total=tot,continuum_control=control,
        material_volume_cm3=r["material_volume_cm3"],velocity_cm_s=velocity,ids=mesh.ids)
    summary=dict(groups=ng,components=list(sp.components),complete=bool(complete.all()),complete_groups=int(r["total_complete"].all((0,1)).sum()),
        intrinsic_line_erg_s_sr=original.tolist(),window_line_erg_s_sr=intrinsic[1,:-1].sum(1).tolist(),
        tails_erg_s_sr=tails.tolist(),unresolved_erg_s_sr=unresolved.tolist(),
        material_volume_cm3=float(vol.sum()),max_relative_closure=worst,ew=ew,bb_transitions=[
        dict(Z=l.line.transition.Z,q=l.line.transition.q,lower=l.line.transition.lower,upper=l.line.transition.upper,
        wavelength_A=l.line.transition.wavelength_A,f_lu=l.line.transition.f_lu,damping_s=l.damping_s,
        provenance=l.line.transition.provenance,population_provenance=l.provenance) for l in bb])
    return payload,summary

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--accepted-run",required=True,choices=("legacy64","strong8"))
    for k in ("intrinsic","atomic-root","chianti-root","library","out-dir"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--box",type=Path);p.add_argument("--stage",type=Path)
    p.add_argument("--pixels",type=int,default=1);p.add_argument("--groups",type=int,default=256)
    p.add_argument("--max-groups",type=int,default=2048);p.add_argument("--turbulent-b-km-s",type=float,default=0.)
    a=p.parse_args()
    require(1<=a.pixels<=4 and 64<=a.groups<=1024 and a.groups<=a.max_groups<=4096,"bounded observer controls")
    require(np.isfinite(a.turbulent_b_km_s) and a.turbulent_b_km_s>=0,"explicit nonnegative Doppler b")
    out=a.out_dir.resolve();require(not out.exists(),"new output directory required")
    for path in (a.intrinsic,a.atomic_root,a.chianti_root,a.library,a.box,a.stage):
        if path is not None:require(not out.is_relative_to(path.resolve()) and not path.resolve().is_relative_to(out),"independent output")
    r,mesh,src,state,_,meta=accepted_inputs(a.accepted_run,a.intrinsic,a.box,a.stage)
    name="legacy64" if a.accepted_run=="legacy64" else "native512";ref=F/(name+"-REPORT.json")
    frozen=json.loads(ref.read_text())
    require(frozen["status"]=="PASS_M12122_DIRECT_OBSERVER" and frozen["intrinsic_report_sha256"]==sha(a.intrinsic/"REPORT.json")
            and frozen["geometry_receipt_sha256"]==r["geometry_receipt_sha256"],"frozen M12.12.2 input identity")
    velocity,prov=velocities(a.accepted_run,mesh,a.stage)
    require(np.any(np.isfinite(velocity).all(1)&(np.linalg.norm(velocity,axis=1)<=MAX_DOPPLER_FRACTION*C_CM_S)),"no qualified velocity rows")
    require((a.chianti_root/"VERSION").read_text().strip()=="11.0.2","accepted CHIANTI version")
    out.mkdir(parents=True);reports=[]
    for label,lo,hi,names,zs,trans in WINDOWS:
        j=[src.names.index(k) for k in names]
        lines=ObserverSources(mesh,names,src.known[:,j],src.complete[:,j],src.provenance)
        bb=[]
        if trans:
            t,g,pv=select_ground_transition(a.chianti_root,*trans)
            bb=[ground_state_line(state,t,g,pv,velocity,turbulent_b_cm_s=a.turbulent_b_km_s*1e5)]
        for sign in (-1,1):
            direction=np.array([sign,0.,0.]);grid=EnergyGrid(np.linspace(lo,hi,a.groups+1))
            payload,s=window_run(mesh,state,lines,grid,meta["wavelength_A"][j],[PRIORITY_MASS[z] for z in zs],velocity,prov,bb,a,r["gaunt_sha256"],direction)
            file=f"{label}-axis0-sign{sign:+d}.npz";_write_npz(out/file,payload)
            reports.append(dict(window=label,view=f"axis0-sign{sign:+d}",file=file,sha256=sha(out/file),**s))
            print("M12123_WINDOW",a.accepted_run,label,sign,"COMPLETE" if s["complete"] else "PARTIAL",flush=True)
    status="PASS_M12123_SCOPED" if all(x["complete"] for x in reports) else "PARTIAL_M12123_SCOPED"
    _atomic_json(out/"REPORT.json",dict(status=status,accepted_run=a.accepted_run,rows=mesh.nleaf,
        intrinsic_report_sha256=sha(a.intrinsic/"REPORT.json"),observer_report_sha256=sha(ref),
        geometry_receipt_sha256=r["geometry_receipt_sha256"],gaunt_sha256=r["gaunt_sha256"],library_sha256=sha(a.library),
        velocity_provenance=prov,velocity_sha256=__import__("hashlib").sha256(np.ascontiguousarray(velocity,dtype="<f8").tobytes()).hexdigest(),
        turbulent_b_km_s=a.turbulent_b_km_s,windows=reports,
        scope="three finite selected-line windows, two axial directions; no other lines, no continuum mechanisms except NR FF, stationary BF/FF frame, one selected O VIII ground-level Voigt BB only; no re-solve, redistribution or angular/frequency convergence"))
    print(status,a.accepted_run,flush=True)

if __name__=="__main__":main()
