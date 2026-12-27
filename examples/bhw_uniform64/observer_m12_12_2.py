#!/usr/bin/env python3
"""Direct fixed-state observer replay of the exact accepted intrinsic output.

Static selected line centres, BF-only physical branch and explicitly grey FF
bands. No new local emission or ionization solve. BB and scattering absent in
this physical pilot; separately qualified explicit coefficients in fixtures.
"""
import argparse,json
from pathlib import Path
import numpy as np
from prepare_inputs import sha,manifest
from chianti_tools.rt import (LeafMesh,LeafIndex,CellField,ObserverExtinction,
    observer_map,intrinsic_observer_sources,bound_free_samples,IonLayout,PlasmaState)
from chianti_tools.rt.amr_spectral import FixedIonicState
from chianti_tools.rt.amr_native_scale import _manifest,_load_shard,STAGE
from chianti_tools.rt.amr_batched_equilibrium import _write_npz
from chianti_tools.rt.amr_ownership import _atomic_json
from chianti_tools.rt.sed import HC_EV_A
from chianti_tools.rt.observer_transfer import FOURPI,RTOL

ROOT=Path(__file__).resolve().parents[2]
F=ROOT/"frozen-references/v0.6.12-M12.12.1"


def require(test,msg):
    if not test: raise ValueError(msg)


def accepted_inputs(run,intrinsic,box=None,stage=None):
    """Authenticate raw emission and geometry against exact frozen receipts."""
    name="legacy64" if run=="legacy64" else "native512"
    ref=F/(name+"-REPORT.json")
    report=intrinsic/"REPORT.json"
    require(report.read_bytes()==ref.read_bytes(),"intrinsic report differs from frozen accepted bytes")
    r=json.loads(ref.read_text())
    require(r["accepted_run"]==run and r["status"]=="PASS_M12121_INTRINSIC" and r["rows"]==(64 if run=="legacy64" else 512),"accepted scope")
    if run=="legacy64":
        require(box is not None and stage is None and sha(box)==r["geometry_receipt_sha256"],"legacy geometry identity")
        with np.load(box,allow_pickle=False) as p:
            g={k:p[k] for k in p.files}
        mesh=LeafMesh(g["left"],g["right"],g["root"],g["levels"],g["indices"],g["ids"])
    else:
        require(stage is not None and box is None and sha(stage/"STAGE.json")==r["geometry_receipt_sha256"],"native stage identity")
        m=_manifest(stage/"STAGE.json",STAGE)
        require(m["rows"]==r["rows"],"geometry row count")
        rows=[_load_shard(stage,s) for s in m["shards"]]
        g={k:np.concatenate([z[k] for z in rows]) for k in ("ids","levels","indices","T","nh")}
        mesh=LeafMesh(m["left"],m["right"],m["root"],g["levels"],g["indices"],g["ids"])
    fields=("ids","volume_cm3","mass_g","temperature_K","hydrogen_density_cm3","electron_density_cm3",
            "fractions","ion_density_cm3","line_power_erg_s","line_code","free_free_power_erg_s","free_free_code")
    constants=("atomic_numbers","abundance_per_H","line_names","wavelength_A","band_names","band_edges_eV")
    rows=[];meta=None
    for i,s in enumerate(r["shards"]):
        require(s["file"]==f"chunk-{i:08d}.npz" and 0<s["rows"]<=64,"bounded intrinsic shard")
        p=intrinsic/s["file"]
        require(sha(p)==s["sha256"],"intrinsic shard SHA-256")
        with np.load(p,allow_pickle=False) as z:
            require(len(z["ids"])==s["rows"],"intrinsic row count")
            c={k:z[k] for k in constants}
            if meta is None:meta=c
            else:
                for k in constants:np.testing.assert_array_equal(c[k],meta[k])
            rows.append({k:z[k] for k in fields})
    d={k:np.concatenate([z[k] for z in rows]) for k in fields}
    np.testing.assert_array_equal(d["ids"],mesh.ids)
    np.testing.assert_array_equal(d["temperature_K"],g["T"])
    np.testing.assert_array_equal(d["hydrogen_density_cm3"],g["nh"])
    # Geometry uses canonical lattice faces; accepted volume differences are
    # last-bit rounding only. Use the frozen angle-integrated powers unchanged.
    np.testing.assert_allclose(mesh.volume_cm3,d["volume_cm3"],rtol=RTOL,atol=0)
    np.testing.assert_allclose(mesh.volume_cm3.sum(),r["volume_cm3"],rtol=RTOL,atol=0)
    np.testing.assert_allclose(d["mass_g"].sum(),r["mass_g"],rtol=RTOL,atol=0)
    np.testing.assert_array_equal(meta["line_names"],r["line_names"])
    np.testing.assert_array_equal(meta["wavelength_A"],manifest()["physical_input_metadata"]["wavelength_A"])
    np.testing.assert_array_equal(meta["band_names"],r["band_names"])
    np.testing.assert_array_equal(meta["band_edges_eV"],r["band_edges_eV"])
    for k in ("line_power_erg_s","free_free_power_erg_s"):
        np.testing.assert_allclose(d[k].sum(0),r["totals"][k],rtol=RTOL,atol=0)
    pl=PlasmaState(IonLayout(tuple(meta["atomic_numbers"])),d["temperature_K"],d["hydrogen_density_cm3"],
                   meta["abundance_per_H"],d["fractions"])
    density=pl.hydrogen_density_cm3[:,None]*pl.fractions*np.repeat(pl.abundance_per_H,np.diff(pl.layout.offsets))
    np.testing.assert_allclose(density,d["ion_density_cm3"],rtol=RTOL,atol=0)
    src=intrinsic_observer_sources(mesh,d["ids"],meta["line_names"].tolist(),d["line_power_erg_s"],d["line_code"],
                    meta["band_names"].tolist(),d["free_free_power_erg_s"],d["free_free_code"],provenance="accepted M12.12.1 raw shards")
    # Selected line centre samples and explicitly grey FF effective nodes.
    edges=meta["band_edges_eV"]
    e=np.r_[HC_EV_A/meta["wavelength_A"],np.sqrt(edges[:,0])*np.sqrt(edges[:,1])]
    return r,mesh,src,FixedIonicState(mesh,pl,mesh.ids),e,meta


def summarize(m):
    def reduce(a):
        x=np.asarray(a).sum(axis=(0,1))
        # Strict incomplete removal is represented as JSON null, not a zero.
        return np.where(np.isfinite(x),x,None).tolist()
    return dict(subrays=m["subrays"],material_volume_cm3=float(m["material_volume_cm3"].sum()),
                intrinsic_known_erg_s_sr=reduce(m["intrinsic_known"]),known_emergent_erg_s_sr=reduce(m["known_emergent"]),
                internal_removed_erg_s_sr=reduce(m["internal_removed"]),foreground_removed_erg_s_sr=reduce(m["foreground_removed"]),
                complete=m["complete"].all((0,1)).tolist(),missing_source_volume_cm3=reduce(m["missing_source_volume_cm3"]),
                missing_extinction_volume_cm3=reduce(m["missing_extinction_volume_cm3"]),
                max_relative_closure=float(np.max(np.abs(m["closure"][m["complete"]])/
                    np.maximum(m["intrinsic_known"][m["complete"]],np.finfo(float).tiny),initial=0)))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--accepted-run",required=True,choices=("legacy64","strong8"))
    for k in ("intrinsic","atomic-root","library","out-dir"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--box",type=Path);p.add_argument("--stage",type=Path)
    p.add_argument("--pixels",type=int,default=8)
    p.add_argument("--grey-continuum",action="store_true",required=True,help="explicitly consent to representative-energy grey FF band diagnostic")
    a=p.parse_args()
    require(1<=a.pixels<=32,"bounded observer pixel count")
    out=a.out_dir.resolve()
    inputs=[x.resolve() for x in (a.intrinsic,a.atomic_root,a.library,a.box,a.stage) if x is not None]
    require(not out.exists() and not any(out.is_relative_to(x) or x.is_relative_to(out) for x in inputs),"independent output path")
    r,mesh,src,state,e,meta=accepted_inputs(a.accepted_run,a.intrinsic,a.box,a.stage)
    bf=bound_free_samples(state,e,a.atomic_root,library=a.library)
    n=len(src.names);transparent=ObserverExtinction.transparent(mesh,n)
    x=ObserverExtinction(bf,transparent.bound_bound,transparent.scattering_out,
        ("pinned V95 at static line energies; FF grey representative nodes","BB excluded in physical pilot","scattering excluded in physical pilot"))
    idx=LeafIndex(mesh)
    out.mkdir(parents=True,exist_ok=False);reports=[]
    expect=np.r_[r["totals"]["line_power_erg_s"],r["totals"]["free_free_power_erg_s"]]/FOURPI
    for axis in range(3):
        b,c=[k for k in range(3) if k!=axis]
        h=np.linspace(mesh.domain_left_cm[b],mesh.domain_right_cm[b],a.pixels+1)
        v=np.linspace(mesh.domain_left_cm[c],mesh.domain_right_cm[c],a.pixels+1)
        for sign in (-1,1):
            kw=dict(axis=axis,sign=sign,max_subrays=100000)
            thin=observer_map(idx,src,transparent,h,v,**kw)
            np.testing.assert_allclose(thin["known_emergent"][:,:,1].sum((0,1)),expect,rtol=RTOL,atol=0)
            ref=observer_map(idx,src,x,h,v,**kw)
            native=observer_map(idx,src,x,h,v,geometry_backend="native",library=a.library,**kw)
            for k in ("intrinsic_known","known_emergent","internal_removed","foreground_removed","material_volume_cm3"):
                np.testing.assert_allclose(ref[k],native[k],rtol=RTOL,atol=0,equal_nan=True)
            np.testing.assert_array_equal(ref["complete"],native["complete"])
            require(np.all(native["known_emergent"] <= native["intrinsic_known"]*(1+RTOL)),"direct attenuation bound")
            label=f"axis{axis}-sign{sign:+d}";dest=out/(label+".npz")
            _write_npz(dest,{k:v for k,v in native.items() if isinstance(v,np.ndarray)})
            reports.append(dict(view=label,sha256=sha(dest),**summarize(native)))
            print("PASS_OBSERVER_VIEW",a.accepted_run,label,flush=True)
    _atomic_json(out/"REPORT.json",dict(status="PASS_M12122_DIRECT_OBSERVER",accepted_run=a.accepted_run,
                intrinsic_report_sha256=sha(a.intrinsic/"REPORT.json"),geometry_receipt_sha256=r["geometry_receipt_sha256"],
                library_sha256=sha(a.library),rows=mesh.nleaf,channels=list(src.names),energy_samples_eV=e.tolist(),
                band_edges_eV=meta["band_edges_eV"].tolist(),views=reports,thin_reference_erg_s_sr=expect.tolist(),
                scope="BF-only fixed-state line-centre transfer; FF bands grey representative nodes, not frequency-converged; no BB, scattering, foreground or diffuse physical claims; reference march, native BVH parity"))
    print("PASS_M12122_DIRECT_OBSERVER",a.accepted_run,mesh.nleaf,flush=True)

if __name__=="__main__":main()
