#!/usr/bin/env python3
"""Qualify real rotated views, finite slits, and IFU moment/channel maps."""
import argparse,json
from pathlib import Path
import numpy as np
from chianti_tools import synth
from qualify_emission import LINES
from chianti_tools.synth.readers._common import PC

VIEWS=((0,0,0),(45,30,0),(70,135,25))

def qualify_line(line,output_dir=None,label="line"):
    c=line.plasma.cells
    power=line.emissivity*c.cell_volume
    L=float(power.sum())
    assert L>0
    e=np.linspace(-1000,1000,101)
    result={}
    for i,a,r in VIEWS:
        view=synth.ViewingGeometry(i,a,r)
        q=synth.view_ppv(line,e,viewing=view)
        # Independent rotation matrix using elementary rotations.
        I,A,R=np.deg2rad([i,a,r])
        rz=lambda t: np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1]])
        ry=lambda t: np.array([[np.cos(t),0,np.sin(t)],[0,1,0],[-np.sin(t),0,np.cos(t)]])
        matrix=rz(A)@ry(I)@rz(R)
        np.testing.assert_allclose(view.basis,matrix.T,atol=1e-14)
        # Use producer's exact published frame for edge-sensitive histogram.
        # Independently bin the documented projected coordinates.
        p=(view.basis@(np.asarray(c.position_cm)/PC)).T
        v=(view.basis[2]@np.asarray(c.velocity_cm_s))/1e5
        ref=np.histogramdd(np.column_stack((v,p[:,1],p[:,0])),
             bins=(e,q.vertical_edges_pc,q.horizontal_edges_pc),weights=power)[0]
        err=float(np.abs(q.luminosity_cube-ref).sum()/L)
        assert err<1e-12,err
        np.testing.assert_allclose(q.total_luminosity,L,rtol=1e-12)
        if (i,a,r)==(0,0,0):
            legacy=synth.ppv(line,e)
            zero=synth.view_ppv(line,e,sky_edges_pc=(legacy.horizontal_edges_pc,legacy.vertical_edges_pc))
            np.testing.assert_allclose(zero.luminosity_cube,legacy.luminosity_cube,rtol=1e-12,atol=0)
            del legacy,zero
        m=synth.moment_maps(q)
        np.testing.assert_allclose(m.moment0,ref.sum(axis=0),rtol=1e-12,atol=0)
        good=m.moment0>0
        mu=np.sum(ref*q.velocity_centers_kms[:,None,None],axis=0)[good]/m.moment0[good]
        sd=np.sqrt(np.sum(ref[:,good]*(q.velocity_centers_kms[:,None]-mu)**2,axis=0)/m.moment0[good])
        np.testing.assert_allclose(m.moment1[good],mu,rtol=1e-12,atol=1e-12)
        np.testing.assert_allclose(m.moment2[good],sd,rtol=1e-12,atol=1e-12)
        channels=[synth.channel_map(q,e[k],e[k+10]).luminosity_map for k in range(0,100,10)]
        np.testing.assert_allclose(np.sum(channels,axis=0),m.moment0,rtol=1e-12,atol=0)
        slit=synth.slit_pv(q,q.horizontal_edges_pc,pa_deg=90,width_pc=2)
        aligned=q.pv(along="u",slit_center_pc=0,slit_width_pc=2)
        slit_err=float(np.abs(slit.luminosity-aligned.luminosity).sum()/L)
        assert slit_err<1e-12
        radius=2*max(np.max(np.abs(q.horizontal_edges_pc)),np.max(np.abs(q.vertical_edges_pc)))
        full=synth.slit_pv(q,np.linspace(-radius,radius,129),pa_deg=37,width_pc=2*radius)
        full_err=float(np.abs(full.luminosity.sum(axis=1)-q.profile().luminosity).sum()/L)
        assert full_err<1e-12
        rotated=synth.slit_pv(q,np.linspace(-30,30,121),pa_deg=37,width_pc=2,center_pc=(1,-1))
        assert rotated.total_luminosity<=L*(1+1e-12)
        key=f"i{i}_a{a}_r{r}"
        result[key]=dict(status="PASS",shape=list(q.luminosity_cube.shape),
           luminosity_erg_s=q.total_luminosity,normalized_ppv_L1=err,
           luminosity_relative_error=abs(q.total_luminosity-L)/L,aligned_slit_L1=slit_err,
           rotated_full_slit_L1=full_err,finite_slit_luminosity=rotated.total_luminosity)
        if output_dir is not None:
            np.savez_compressed(output_dir/f"{label}_{key}.npz",
                horizontal_edges_pc=q.horizontal_edges_pc,vertical_edges_pc=q.vertical_edges_pc,
                velocity_edges_kms=e,view_basis=view.basis,moment0=m.moment0,moment1=m.moment1,
                moment2=m.moment2,channel_maps=np.stack(channels),channel_edges_kms=e[::10],
                slit_position_edges_pc=rotated.position_edges_pc,slit_luminosity=rotated.luminosity,
                slit_pa_deg=37,slit_center_pc=(1,-1),slit_width_pc=2,profile=q.profile().luminosity)
    return dict(status="PASS",cells=int(power.size),views=result)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for kind in ("athenapp","athenak","athenapk"):
        p.add_argument("--"+kind,type=Path,required=True)
    p.add_argument("--root",type=Path)
    p.add_argument("--ioneq",type=Path)
    p.add_argument("--abund-file",type=Path)
    p.add_argument("--maps-dir",type=Path,help="Optional output directory for 27 compact geometry products")
    p.add_argument("--out",type=Path,default=Path("geometry_qualification.json"))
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
