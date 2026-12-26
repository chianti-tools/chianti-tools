#!/usr/bin/env python3
"""Scoped M12.9.4 qualification: observer transfer, not atomic requalification."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[2]

def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def actual_smoke(root):
    from chianti_tools.rt import (LeafMesh,LeafIndex,EnergyGrid,LineEmission,CellField,
        qualified_power_field,free_free_emission,emergent_cube)
    from chianti_tools.rt.bhw_pie_emission import CollisionalGroup,FreeFreeBands,DEFAULT_LINES
    from chianti_tools.rt.bhw_velocity_profiles import thermal_sigma
    from chianti_tools.rt.amr_emergent import HC_EV_A,FOURPI
    # Existing qualified emissivity providers, with their original support contracts.
    m=LeafMesh.uniform([0,0,0],[1e18,1e18,1e18],[2,1,1])
    t=np.array([1e4,2e4]); ne=np.array([100.,200.]); ni=np.array([.01,.02])
    cel=CollisionalGroup(root,[DEFAULT_LINES[0]])
    power,status,_=cel.evaluate(t,ne,ni)
    assert np.all(status==1) and np.all(power>0)
    wave=cel.provenance[0]["matched_wavelength_A"]
    g=EnergyGrid(np.linspace(.995*HC_EV_A/wave,1.005*HC_EV_A/wave,257))
    line=LineEmission("OIII_5007",wave,qualified_power_field(m,m.ids,power,status),np.zeros((2,3)),
        thermal_sigma(t,16),json.dumps(cel.provenance[0],sort_keys=True))
    c=emergent_cube(LeafIndex(m),g,[0,1e18],[0,1e18],axis=0,emissions=[line],
                    opacity=CellField(m,np.zeros((2,256))))
    expect=float(power[:,0]@m.volume_cm3)
    got=float((c["emergent"][1].sum()+c["intrinsic_tail_known"][1].sum())*FOURPI)
    cel_error=abs(got-expect)/expect
    g=EnergyGrid(np.geomspace(1.,10.,17)); ff=FreeFreeBands(Path(root)/"continuum/gffgu.dat",
                [(str(j),a,b) for j,(a,b) in enumerate(zip(g.edges_eV[:-1],g.edges_eV[1:]))])
    em=free_free_emission(m,g,m.ids,ff,t,ne,np.c_[np.zeros(2),ne])
    assert em.power.supported.all() and np.all(em.power.values>0)
    c=emergent_cube(LeafIndex(m),g,[0,1e18],[0,1e18],axis=0,emissions=[em],
                    opacity=CellField(m,np.zeros((2,16))))
    ref=m.volume_cm3@em.power.values
    ff_error=float(np.max(abs(c["emergent"][1,0,0]*FOURPI/ref-1)))
    assert max(cel_error,ff_error)<1e-12
    return dict(status="PASS",CEL_relative_error=cel_error,free_free_relative_error=ff_error,
                CEL_provenance=cel.provenance,free_free_sha256=ff.sha)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--library",type=Path,required=True)
    p.add_argument("--chianti-root",type=Path)
    p.add_argument("--out-dir",type=Path,required=True)
    p.add_argument("--formats",nargs="+",choices=("png","pdf"),default=["png","pdf"])
    a=p.parse_args()
    if a.out_dir.exists():p.error("fresh output directory required")
    a.out_dir.mkdir(parents=True)
    out=a.out_dir
    env=dict(os.environ,CHIANTI_M1294_LIBRARY=str(a.library.resolve()),
        PYTHONPATH=str(ROOT/"src"),CHIANTI_TOOLS_NO_PROMPT="1",MPLBACKEND="Agg")
    os.environ["CHIANTI_M1294_LIBRARY"]=env["CHIANTI_M1294_LIBRARY"]
    with (out/"focused-tests.log").open("w") as log:
        subprocess.run([sys.executable,"-m","unittest","discover","-s","tests","-p","test_m12_9_4.py","-v"],
                       cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    from chianti_tools.rt import (LeafMesh,LeafIndex,CellField,EnergyGrid,LineEmission,GroupedEmission,
        emergent_cube,velocity_products,observer_spectrum,energy_response)
    from chianti_tools.rt.amr_emergent import FOURPI,HC_EV_A,C_KMS
    from chianti_tools.rt.amr_geometry import projected_volume
    from chianti_tools.rt.bhw_velocity_profiles import profile
    # A small, manufactured mixed-resolution Cartesian geometry. Physical cm
    # units and independent analytic optically thin reference, not BHW data.
    L=3.085677581491367e18
    m=LeafMesh([0,0,0],[2*L,L,L],[2,1,1],[0]+[1]*8,
               [[0,0,0]]+[[x,y,z] for x in (2,3) for y in (0,1) for z in (0,1)])
    idx=LeafIndex(m); centers=m.centers_cm/L
    velocity=np.zeros((m.nleaf,3));velocity[:,0]=450*(centers[:,1]-.5)
    e0=HC_EV_A/5007.; v=np.linspace(-600,600,241);g=EnergyGrid(e0*(1-v[::-1]/C_KMS))
    pow_=1e-21*(1+centers[:,0]);sig=np.full(m.nleaf,40.)
    line=LineEmission("CEL_fixture",5007.,CellField(m,pow_),velocity,sig,"manufactured CEL power; no reference atomic claim")
    cont=GroupedEmission("continuum_fixture",g,CellField(m,np.broadcast_to(1e-23*np.diff(g.edges_eV),(m.nleaf,len(v)-1))),"manufactured continuum powers")
    h=np.linspace(0,L,9);y=np.linspace(0,L,9)
    def run(k,screen):
        op=CellField(m,np.broadcast_to(k[:,None],(m.nleaf,len(v)-1)))
        return emergent_cube(idx,g,h,y,axis=0,emissions=[line,cont],opacity=op,
                             foreground_tau=np.full(len(v)-1,screen),incident=np.full(len(v)-1,1e-9))
    thin=run(np.zeros(m.nleaf),0.); thick=run((.25+centers[:,0])/L,.2)
    p=velocity_products(thin,"CEL_fixture",5007.); q=velocity_products(thick,"CEL_fixture",5007.)
    vol=projected_volume(m,0,[0,0],[L,L])
    ref=profile(-velocity[:,0],sig,pow_*vol/FOURPI,v)
    profile_error=float(np.max(abs(p["profile"]-ref["thermal"]))/max(ref["thermal"]))
    volume_error=abs(thin["material_volume_cm3"].sum()/vol.sum()-1)
    tail_error=abs((p["profile"].sum()+thin["intrinsic_tail_known"][1].sum())/(pow_@vol/FOURPI)-1)
    closure=float(np.max(abs(thick["closure"]))/np.max(thick["intrinsic"]))
    s=observer_spectrum(thick,distance_cm=1e23); intrinsic=observer_spectrum(thin)
    response=energy_response(g,g,s["known_emergent_erg_s_sr"],s["complete"],2*np.mean(np.diff(g.edges_eV)))
    response_error=abs((response["emergent"].sum()+response["tails"].sum())/s["emergent_erg_s_sr"].sum()-1)
    assert max(profile_error,volume_error,tail_error,closure,response_error)<2e-10
    assert 0<q["profile"].sum()<p["profile"].sum()
    np.savez_compressed(out/"emergent_cube.npz",**thick)
    np.savez_compressed(out/"line_velocity_products.npz",**q)
    np.savez_compressed(out/"observer_spectrum.npz",energy_edges_eV=g.edges_eV,**s,
        response_erg_s_sr=response["emergent"],response_tails=response["tails"])
    np.savetxt(out/"observer_spectrum.csv",np.column_stack((g.edges_eV[:-1],g.edges_eV[1:],s["intrinsic_erg_s_sr"],
        s["emergent_erg_s_sr"],s["flux_erg_s_cm2"],s["complete"])),delimiter=",",
        header="E_low_eV,E_high_eV,intrinsic_erg_s_sr,emergent_erg_s_sr,flux_erg_s_cm2,complete",comments="")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(10,8),layout="constrained")
    mids=(v[:-1]+v[1:])/2
    ax[0,0].plot(mids,p["profile"]/np.diff(v),label="intrinsic")
    ax[0,0].plot(mids,q["profile"]/np.diff(v),label="emergent");ax[0,0].set(xlabel="Recession velocity (km/s)",ylabel="Directional line power / (km/s)");ax[0,0].legend()
    flux=ax[0,1].pcolormesh(v,h/L,q["pv_horizontal"]*L,shading="flat");fig.colorbar(flux,ax=ax[0,1]);ax[0,1].set(xlabel="Recession velocity (km/s)",ylabel="Sky position (pc)",title="PV: full vertical aperture")
    for axi,key,title in [(ax[1,0],"moment1","Centroid (km/s)"),(ax[1,1],"moment2","Dispersion (km/s)")]:
        im=axi.pcolormesh(h/L,y/L,q[key],shading="flat");fig.colorbar(im,ax=axi);axi.set(xlabel="Sky horizontal (pc)",ylabel="Sky vertical (pc)",title=title)
    fig.suptitle("M12.9.4 manufactured adaptive AMR observer fixture")
    for fmt in a.formats:fig.savefig(out/f"velocity_diagnostics.{fmt}",dpi=150)
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4),layout="constrained")
    ee=(g.edges_eV[:-1]+g.edges_eV[1:])/2;de=np.diff(g.edges_eV)
    ax.plot(ee,intrinsic["intrinsic_erg_s_sr"]/de,label="intrinsic")
    ax.plot(ee,s["emergent_erg_s_sr"]/de,label="emergent")
    ax.plot(ee,response["emergent"]/de,label="idealized response",ls="--")
    ax.set(xlabel="Energy (eV)",ylabel="Directional spectral power (erg/s/sr/eV)");ax.legend()
    for fmt in a.formats:fig.savefig(out/f"spectrum.{fmt}",dpi=150)
    plt.close(fig)
    smoke=actual_smoke(a.chianti_root) if a.chianti_root else {"status":"NOT_REQUESTED"}
    files=["src/chianti_tools/rt/amr_emergent.py","src/chianti_tools/rt/amr_spectral.py","src/chianti_tools/rt/amr_rays.py",
           "src/chianti_tools/rt/bhw_pie_emission.py","tests/test_m12_9_4.py","qualification/amr/qualify_m12_9_4.py"]
    report=dict(milestone="M12.9.4",status="PASS",scope="fixed-state axial observer reference; directional energy closure only",
        focused_tests=23,prior_campaigns_repeated=False,python=sys.version,numpy=np.__version__,
        native_library_sha256=sha(a.library),source_sha256={k:sha(ROOT/k) for k in files},
        output_sha256={f.name:sha(f) for f in out.iterdir() if f.is_file()},actual_CHIANTI_emission_smoke=smoke,
        volume_relative_error=volume_error,thin_profile_relative_error=profile_error,thin_tail_relative_error=tail_error,
        directional_energy_closure=closure,response_energy_closure=response_error,subrays=thick["subrays"],
        attenuation_ratio=float(q["profile"].sum()/p["profile"].sum()))
    (out/"REPORT.json").write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print("PASS M12.9.4: 23 focused tests, adaptive emergent spectra, PV and moments")
    print(json.dumps({k:report[k] for k in ("volume_relative_error","thin_profile_relative_error","directional_energy_closure","response_energy_closure","attenuation_ratio")},sort_keys=True))
    print("Actual CHIANTI emission smoke:",smoke["status"])

if __name__=="__main__":main()
