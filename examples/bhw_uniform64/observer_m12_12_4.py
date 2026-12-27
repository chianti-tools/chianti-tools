#!/usr/bin/env python3
"""New observer products from frozen M12.12.1–3, no population re-solve."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from prepare_inputs import sha
from observer_m12_12_2 import accepted_inputs,require
from observer_m12_12_3 import velocities,WINDOWS
from chianti_tools.rt import (LeafIndex,ObserverSources,ObserverExtinction,SpectralExtinction,
    spectral_sources,free_free_groups,refine_bb_grid,moving_bb_samples,bound_free_samples,
    spectral_observer_map,line_ppv,grouped_moments,field_spectrum,intrinsic_moment_maps,
    conservative_rebin,aperture_spectrum,instrument_response,sampled_spectral_map,
    angular_diagnostics,axial_directions)
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.spectral import PhotoCrossSections
from chianti_tools.rt.moving_absorption import PRIORITY_MASS,select_ground_transition,ground_state_line
from chianti_tools.rt.amr_spectral import HC_EV_A,C_CM_S
from chianti_tools.rt.observer_transfer import FOURPI,RTOL
from chianti_tools.rt.amr_batched_equilibrium import _write_npz
from chianti_tools.rt.amr_ownership import _atomic_json
from chianti_tools.rt.observer_products import _ratio_error

ROOT=Path(__file__).resolve().parents[2]
F=ROOT/"frozen-references/v0.6.12-M12.12.3"
F2=ROOT/"frozen-references/v0.6.12-M12.12.2"
FREQ_TOL=.005

def source_window(mesh,state,lines,waves,masses,velocity,prov,bb,grid,direction,a,gaunt_sha):
    """Exact bin continuum and direction-specific line source/BB; accepted frame."""
    ng=len(grid.edges_eV)-1
    require(ng<=a.max_groups,"group cap")
    cont=free_free_groups(state,grid,a.chianti_root/"continuum/gffgu.dat",gaunt_sha)
    sp=spectral_sources(lines,grid,direction,velocity,mesh.ids,state.plasma.temperature_K,masses,waves,cont,
        turbulent_b_cm_s=0.,velocity_provenance=prov)
    bf=bound_free_samples(state,np.sqrt(grid.edges_eV[:-1])*np.sqrt(grid.edges_eV[1:]),a.atomic_root,library=a.library)
    bbf=moving_bb_samples(state,grid,bb,direction);zero=ObserverExtinction.transparent(mesh,ng).scattering_out
    x=SpectralExtinction(grid,direction,ObserverExtinction(bf,bbf,zero,("pinned stationary BF","selected BB only","zero scattering")))
    return sp,x

def prepared_grid(state,bb,direction,lo,hi,a):
    g=EnergyGrid(np.linspace(lo,hi,a.groups+1)).with_thresholds(PhotoCrossSections(a.atomic_root).thresholds(state.plasma.layout,model="subshell"))
    return refine_bb_grid(state,g,bb,direction,max_groups=a.max_groups)

def sky_edges(mesh,axis,pixels):
    sky=[k for k in range(3) if k!=axis]
    return tuple(np.linspace(mesh.domain_left_cm[k],mesh.domain_right_cm[k],pixels+1) for k in sky)

def axial(index,sp,x,h,v,axis,sign,a):
    return spectral_observer_map(index,sp,x,h,v,axis=axis,sign=sign,geometry_backend="native",library=a.library)

def component_cube(r):
    return r["known_emergent"].sum(2),r["complete"].all(2)

def _strict_all(r):
    require(r["complete"].all() and r["intrinsic_complete"].all(),"incomplete physical product; no imputation")

def window_products(mesh,state,lines,waves,masses,velocity,prov,bb,grid,a,gaunt_sha):
    """One exact axial view, independent spatial and spectral refinements."""
    idx=LeafIndex(mesh);d=np.array([1.,0.,0.]);h,v=sky_edges(mesh,0,4)
    sp,x=source_window(mesh,state,lines,waves,masses,velocity,prov,bb,grid,d,a,gaunt_sha)
    coarse=axial(idx,sp,x,h[::2],v[::2],0,1,a)
    spatial=axial(idx,sp,x,h,v,0,1,a)
    # Nest all coarse boundaries, including BF thresholds and BB core nodes.
    edge=grid.edges_eV;fine_grid=EnergyGrid(np.unique(np.r_[edge,edge[:-1]+np.diff(edge)/2]))
    sf,xf=source_window(mesh,state,lines,waves,masses,velocity,prov,bb,fine_grid,d,a,gaunt_sha)
    fine=axial(idx,sf,xf,h,v,0,1,a)
    for z in (coarse,spatial,fine):
        _strict_all(z)
        require(np.all(z["intrinsic_known"][:,:,0]==0),"unexpected incident")
    removed=fine["internal_removed"][:,:,1]
    fg=fine["foreground_removed"][:,:,1]
    require(np.all(removed[:,:,2]==0) and np.all(fg==0),"unexpected scattering or foreground")
    np.testing.assert_allclose(fine["known_emergent"][:,:,1]+removed.sum(2)+fg.sum(2),fine["intrinsic_known"][:,:,1],rtol=RTOL,atol=0)
    c,cc=component_cube(coarse);s,sc=component_cube(spatial);f,fc=component_cube(fine)
    nc=len(lines.names)+1;ng=len(edge)-1
    regrid=s.reshape(2,2,2,2,nc,ng).sum((1,3))
    np.testing.assert_allclose(regrid,c,rtol=RTOL,atol=0)
    space_err=_ratio_error(regrid,c)
    freq=conservative_rebin(f.sum((0,1)),fc.all((0,1)),fine_grid.edges_eV,edge)
    require(freq["complete"].all() and np.all(freq["known_tails"]==0),"nested frequency regrouping")
    spec=s.sum((0,1));errs=[_ratio_error(freq["known"][i],spec[i]) for i in range(nc)]
    fp=conservative_rebin(f,fc,fine_grid.edges_eV,edge)
    require(fp["complete"].all() and np.all(fp["known_tails"]==0),"nested pixel-frequency regrouping")
    maperrs=[_ratio_error(fp["known"][:,:,i],s[:,:,i]) for i in range(nc)]
    require(np.isfinite(errs+maperrs).all(),"nonfinite spectral difference")
    analytic=intrinsic_moment_maps(mesh,sf,lines,waves,masses,state.plasma.temperature_K,velocity,mesh.ids,h,v,axis=0,sign=1)
    require(analytic["complete"].all(),"analytic source support")
    np.testing.assert_allclose(analytic["known_window"],fine["intrinsic_known"][:,:,1,:-1].sum(-1),rtol=RTOL,atol=0)
    # Compare finite grouped intrinsic moments against full exact Gaussian
    # moments only where there are no representable tails. Arbitrary opacity
    # can change emergent moments, so no equality claimed for those.
    ppv=[];ph=[];pv=[];profiles=[];vel_edges=[];mom=[];imom=[];moment_errors=[]
    raw=analytic["analytic_raw"].sum((0,1))
    for j,(name,w) in enumerate(zip(lines.names,waves)):
        p=line_ppv(fine,name,w);ppv.append(p["known_ppv"]);ph.append(p["known_pv_horizontal"]);pv.append(p["known_pv_vertical"]);profiles.append(p["known_profile"]);vel_edges.append(p["velocity_edges_kms"])
        mm=p["moments"];mom.append(np.stack([mm["power"],mm["centroid"],mm["dispersion"]]))
        L,M,Q,S=raw[j];ip=fine["intrinsic_known"][:,:,1,j,::-1].sum((0,1))
        im=grouped_moments(ip,np.ones(ip.shape,bool),p["velocity_edges_kms"])
        if L>0 and analytic["known_tails"][:,:,j].sum()==0 and analytic["known_unresolved"][:,:,j].sum()==0:
            mu=M/L;sig=np.sqrt(max(0.,(Q+S)/L-mu*mu));bound=float(np.max(np.diff(p["velocity_edges_kms"])))
            # Coupling each exact in-bin sample with a uniform-bin sample
            # bounds centroid and standard deviation errors by max bin width.
            de=abs(float(im["centroid"])-mu);ds=abs(float(im["dispersion"])-sig)
            require(de<=bound*(1+1e-8) and ds<=bound*(1+1e-8),"analytic/grouped intrinsic moment bound")
            moment_errors.append(dict(line=name,centroid_error_kms=de,dispersion_error_kms=ds,bin_width_bound_kms=bound))
            imom.append([L,mu,sig])
        else:
            moment_errors.append(dict(line=name,centroid_error_kms=None,dispersion_error_kms=None,bin_width_bound_kms=None))
            imom.append([L,np.nan,np.nan])
        np.testing.assert_allclose(p["known_profile"],p["known_pv_horizontal"].sum(0),rtol=RTOL,atol=0)
        np.testing.assert_allclose(p["known_profile"],p["known_pv_vertical"].sum(0),rtol=RTOL,atol=0)
    box=np.array([[h[1],h[3]],[v[1],v[3]]])
    ap=aperture_spectrum(f,fc,h,v,box)
    cropped=axial(idx,sf,xf,h[1:4],v[1:4],0,1,a);_strict_all(cropped)
    np.testing.assert_allclose(ap["known"],component_cube(cropped)[0].sum((0,1)),rtol=RTOL,atol=0)
    target_e=np.linspace(edge[0],edge[-1],129)
    response=instrument_response(f,fc,h,v,fine_grid.edges_eV,h,v,target_e,
        sigma_h_cm=(h[1]-h[0])*.3,sigma_v_cm=(v[1]-v[0])*.3,sigma_eV=(edge[-1]-edge[0])/a.groups,
        aperture=box)
    require(response["complete"].all() and response["aperture"]["complete"].all(),"response support")
    losses=np.stack([response["known_losses"][k] for k in ("energy","horizontal","vertical")])
    input_power=f.sum((0,1,3));retained=response["known"].sum((0,1,3))
    resp_err=_ratio_error(retained+losses.sum((0,2)),input_power)
    fine_spectrum=field_spectrum(fine)
    arrays=dict(h_edges_cm=h,v_edges_cm=v,energy_coarse=edge,energy_fine=fine_grid.edges_eV,components=np.array(sf.components),
        coarse=c,spatial=s,fine=f,fine_complete=fc,fine_intrinsic=fine["intrinsic_known"][:,:,1],fine_removed=removed,fine_foreground=fg,
        volume=fine["material_volume_cm3"],analytic_raw=analytic["analytic_raw"],analytic_full=analytic["known_full"],
        analytic_window=analytic["known_window"],tails=analytic["known_tails"],unresolved=analytic["known_unresolved"],
        ppv=np.array(ppv),pv_horizontal=np.array(ph),pv_vertical=np.array(pv),profiles=np.array(profiles),
        velocity_edges_kms=np.array(vel_edges),moments=np.array(mom),analytic_global_moments=np.array(imom),
        aperture=ap["known"],aperture_outside=ap["known_outside"],aperture_box=box,aperture_retraced=component_cube(cropped)[0].sum((0,1)),
        response_energy_edges_eV=target_e,response=response["known"],response_complete=response["complete"],response_losses=losses,
        response_aperture=response["aperture"]["known"],response_aperture_outside=response["aperture"]["known_outside"],
        field_spectrum=fine_spectrum["known"])
    summary=dict(components=list(sf.components),coarse_groups=ng,fine_groups=len(fine_grid.edges_eV)-1,
        volume_cm3=float(fine["material_volume_cm3"].sum()),spatial_relative_l1=space_err,frequency_relative_l1=errs,frequency_map_relative_l1=maperrs,
        frequency_pass=bool(max(errs+maperrs)<=FREQ_TOL),moment_errors=moment_errors,
        intrinsic_line_erg_s_sr=analytic["known_full"].sum((0,1)).tolist(),tails_erg_s_sr=analytic["known_tails"].sum((0,1)).tolist(),
        unresolved_erg_s_sr=analytic["known_unresolved"].sum((0,1)).tolist(),input_erg_s_sr=input_power.tolist(),
        response_retained_erg_s_sr=retained.tolist(),response_losses_erg_s_sr=losses.tolist(),response_relative_closure=resp_err)
    return arrays,summary

def angular_products(mesh,state,lines,waves,masses,velocity,prov,bb,lo,hi,a,gaunt_sha):
    """Six exact axial directions + separately measured antipodal oblique samples."""
    idx=LeafIndex(mesh);directions=axial_directions();powers=[];volumes=[]
    for d in directions:
        axis=int(np.flatnonzero(d)[0]);sign=int(d[axis])
        g=prepared_grid(state,bb,d,lo,hi,a);sp,x=source_window(mesh,state,lines,waves,masses,velocity,prov,bb,g,d,a,gaunt_sha)
        h,v=sky_edges(mesh,axis,2);r=axial(idx,sp,x,h,v,axis,sign,a);_strict_all(r)
        powers.append(field_spectrum(r)["known_components"].sum(1));volumes.append(r["material_volume_cm3"].sum())
    weights=np.full(len(directions),FOURPI/len(directions));powers=np.array(powers)
    ang=angular_diagnostics(directions,weights,powers,np.ones(powers.shape,bool))
    oblique=[];diag=np.array([1.,2.,3.]);diag/=np.linalg.norm(diag)
    for d in (diag,-diag):
        g=prepared_grid(state,bb,d,lo,hi,a);sp,x=source_window(mesh,state,lines,waves,masses,velocity,prov,bb,g,d,a,gaunt_sha)
        pair=[sampled_spectral_map(idx,sp,x,pixels=4,subsamples=n,geometry_backend="native",library=a.library) for n in (2,4)]
        for r in pair:require(r["complete"].all(),"oblique support")
        vals=[field_spectrum(r)["known_components"].sum(1) for r in pair]
        oblique.append(dict(direction=d.tolist(),rays=[r["rays"] for r in pair],
            relative_volume_error=[r["relative_volume_error"] for r in pair],
            directional_powers=[z.tolist() for z in vals],spatial_sampling_relative_l1=_ratio_error(vals[0],vals[1])))
    # Oblique estimates are diagnostic, not included with ad-hoc solid angle
    # weights. No requirement of angular convergence on physical sample.
    return dict(components=list(lines.names)+["continuum"],directions=directions.tolist(),weights_sr=weights.tolist(),directional_powers=powers.tolist(),
        material_volumes_cm3=np.array(volumes).tolist(),weighted_luminosity_estimate=ang["weighted_luminosity"].tolist(),
        directional_min=ang["directional_min"].tolist(),directional_max=ang["directional_max"].tolist(),
        oblique=oblique,scope="six equal-weight axial quadrature estimate; two separate oblique footprint refinement diagnostics; not proven angular convergence")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--accepted-run",required=True,choices=("legacy64","strong8"))
    for k in ("intrinsic","atomic-root","chianti-root","library","out-dir"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--box",type=Path);p.add_argument("--stage",type=Path)
    p.add_argument("--groups",type=int,default=256);p.add_argument("--max-groups",type=int,default=2048)
    a=p.parse_args();require(64<=a.groups<=512 and 2*a.groups<=a.max_groups<=4096,"group budget")
    out=a.out_dir.resolve();require(not out.exists(),"new output directory")
    for path in (a.intrinsic,a.atomic_root,a.chianti_root,a.library,a.box,a.stage):
        if path is not None:require(not out.is_relative_to(path.resolve()) and not path.resolve().is_relative_to(out),"independent output")
    r,mesh,src,state,_,meta=accepted_inputs(a.accepted_run,a.intrinsic,a.box,a.stage)
    name="legacy64" if a.accepted_run=="legacy64" else "native512";ref=F/(name+"-REPORT.json")
    q=json.loads(ref.read_text())
    require(q["status"]=="PASS_M12123_SCOPED" and q["intrinsic_report_sha256"]==sha(a.intrinsic/"REPORT.json")
            and q["observer_report_sha256"]==sha(F2/(name+"-REPORT.json"))
            and q["geometry_receipt_sha256"]==r["geometry_receipt_sha256"] and q["gaunt_sha256"]==r["gaunt_sha256"],"frozen M12.12.3 identity")
    velocity,prov=velocities(a.accepted_run,mesh,a.stage)
    vsha=hashlib.sha256(np.ascontiguousarray(velocity,dtype="<f8").tobytes()).hexdigest()
    require(vsha==q["velocity_sha256"] and q["turbulent_b_km_s"]==0. and (a.chianti_root/"VERSION").read_text().strip()=="11.0.2","frozen velocity/atomic control")
    out.mkdir(parents=True);reports=[];angular=None
    for label,lo,hi,names,zs,trans in WINDOWS:
        j=[src.names.index(k) for k in names];lines=ObserverSources(mesh,names,src.known[:,j],src.complete[:,j],src.provenance)
        bb=[]
        if trans:
            t,g,pv=select_ground_transition(a.chianti_root,*trans);bb=[ground_state_line(state,t,g,pv,velocity,turbulent_b_cm_s=0.)]
            old=next(w for w in q["windows"] if w["window"]==label)["bb_transitions"][0]
            require(t.provenance==old["provenance"] and t.wavelength_A==old["wavelength_A"] and t.f_lu==old["f_lu"] and g==old["damping_s"],"frozen BB identity")
        wave=meta["wavelength_A"][j];mass=[PRIORITY_MASS[z] for z in zs]
        grid=prepared_grid(state,bb,np.array([1.,0.,0.]),lo,hi,a)
        arrays,s=window_products(mesh,state,lines,wave,mass,velocity,prov,bb,grid,a,r["gaunt_sha256"])
        old=next(w for w in q["windows"] if w["window"]==label and w["view"]=="axis0-sign+1")
        np.testing.assert_allclose(s["intrinsic_line_erg_s_sr"],old["intrinsic_line_erg_s_sr"],rtol=RTOL,atol=0)
        path=out/(label+".npz");_write_npz(path,arrays);reports.append(dict(window=label,file=path.name,sha256=sha(path),**s))
        print("M12124_PRODUCT",a.accepted_run,label,"FREQUENCY_PASS" if s["frequency_pass"] else "FREQUENCY_NOT_CONVERGED",flush=True)
        if label=="OVIII":
            angular=angular_products(mesh,state,lines,wave,mass,velocity,prov,bb,lo,hi,a,r["gaunt_sha256"])
            _atomic_json(out/"angular.json",angular);print("M12124_ANGULAR_DIAGNOSTIC",a.accepted_run,flush=True)
    status="PASS_M12124_SCOPED" if all(w["frequency_pass"] for w in reports) else "PARTIAL_M12124_FREQUENCY"
    _atomic_json(out/"REPORT.json",dict(status=status,accepted_run=a.accepted_run,rows=mesh.nleaf,
        previous_report_sha256=sha(ref),intrinsic_report_sha256=q["intrinsic_report_sha256"],geometry_receipt_sha256=q["geometry_receipt_sha256"],
        velocity_sha256=vsha,gaunt_sha256=q["gaunt_sha256"],library_sha256=sha(a.library),windows=reports,
        angular_sha256=sha(out/"angular.json"),frequency_tolerance=FREQ_TOL,scope="three selected finite windows; exact axial spatial refinement; nested frequency pair; idealized energy/sky response; O VIII six-axis and oblique diagnostic only"))
    print(status,a.accepted_run,flush=True)

if __name__=="__main__":main()
