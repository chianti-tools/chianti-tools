#!/usr/bin/env python3
"""New M12.9.5 transfer/force qualification; accepted science is not rerun."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[2]

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library",type=Path,required=True)
    parser.add_argument("--chianti-root",type=Path)
    parser.add_argument("--out-dir",type=Path,required=True)
    parser.add_argument("--formats",choices=("png","pdf"),nargs="+",default=["png","pdf"])
    a=parser.parse_args()
    if a.out_dir.exists():parser.error("fresh output directory required")
    a.out_dir.mkdir(parents=True)
    out=a.out_dir
    env=dict(os.environ,PYTHONPATH=str(ROOT/"src"),CHIANTI_TOOLS_NO_PROMPT="1",MPLBACKEND="Agg",
             CHIANTI_M1295_LIBRARY=str(a.library.resolve()))
    with (out/"focused-tests.log").open("w") as log:
        subprocess.run([sys.executable,"-m","unittest","discover","-s","tests","-p","test_m12_9_5.py","-v"],
                       env=env,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
    from chianti_tools.rt import (LeafMesh,LeafIndex,Ray,trace_ray,EnergyGrid,CellField,
        VoigtLine,prepare_advanced_opacity,direct_beam_force,angular_quadrature,solve_scattering_slab)
    from chianti_tools.rt.amr_spectral import FixedIonicState,DopplerLine,AbsorptionTransition,C_CM_S,HC_EV_A,H_EV_S,SIGMA_NU
    from chianti_tools.rt.state import IonLayout,PlasmaState
    from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
    from chianti_tools.rt.sed import SED
    from scipy.special import expn
    def meshpath(n,L):
        m=LeafMesh.uniform([0,0,0],[L,1,1],[n,1,1])
        return m,trace_ray(LeafIndex(m),Ray([0,.5,.5],[1,0,0],L))
    def boundaries(order,flux):
        mu,w,_=angular_quadrature(order,"isotropic")
        norm=2*np.pi*np.sum(w[mu>0]*mu[mu>0])
        left=(mu>0)[:,None]*flux[None,:]/norm
        return left,np.zeros_like(left)
    def solve(o,flux,order=8,**kw):
        l,r=boundaries(order,flux)
        return solve_scattering_slab(o,left_intensity=l,right_intensity=r,order=order,tolerance=1e-12,**kw)
    def budget(r):
        scale=max(float(np.max(r["incoming_flux_erg_s_cm2"])),1e-300)
        return dict(energy_relative=float(np.max(abs(r["energy_closure_erg_s_cm2"]))/scale),
            local_energy_relative=float(np.max(abs(r["local_energy_closure_erg_s_cm2"]))/scale),
            local_momentum_relative=float(np.max(abs(r["local_momentum_closure_dyn_cm2"]))*C_CM_S/scale))
    def outgoing(r):
        mu,w=r["mu"],r["weights"]; f=r["face_intensity"]
        return (-2*np.pi*np.sum((mu[mu<0]*w[mu<0])[:,None]*f[mu<0,0],axis=0),
                 2*np.pi*np.sum((mu[mu>0]*w[mu>0])[:,None]*f[mu>0,-1],axis=0))
    # Actual frozen PG1211 shape and accepted Verner opacity, manufactured
    # static H plasma. The band is deliberately within the Thomson scope.
    sedpath=ROOT/"examples/sed/pg1211_spectrum.dat";sed=SED.from_shape(sedpath,ionizing_luminosity_erg_s=1.567e45)
    m,p=meshpath(24,1e18);layout=IonLayout((1,))
    pl=PlasmaState(layout,[1e5]*m.nleaf,[1e6]*m.nleaf,[1.],[[1e-7,1-1e-7]]*m.nleaf)
    state=FixedIonicState(m,pl,m.ids)
    prep=PreparedIonicOpacity(ROOT/"atomic",layout,EnergyGrid.logarithmic(13.6,5000.,64),align_thresholds=True,library=a.library)
    g=prep.grid
    flux=g.bin(sed).luminosity_erg_s/(4*np.pi*1e40)
    op=prepare_advanced_opacity(p,g,state=state,prepared=prep,include_thomson=True)
    s=solve(op,flux,order=16); beam=direct_beam_force(op,flux)
    refl,trans=outgoing(s);absf=(s["absorption_power_erg_s_cm3"]*p.length_cm[:,None]).sum(axis=0)
    ledger=budget(s)
    assert max(ledger.values())<5e-10
    assert np.all(refl>=0) and np.all(trans>=0) and np.all(absf>=0)
    np.savez_compressed(out/"pg1211_advanced_transfer.npz",energy_edges_eV=g.edges_eV,incident_flux=flux,
        reflected_flux=refl,transmitted_flux=trans,absorbed_flux=absf,segment_length_cm=p.length_cm,
        leaf_ids=p.ids,coefficient_cm1=op.coefficients_cm1,beam_force=beam["force_density_dyn_cm3"],**s)
    np.savetxt(out/"continuum_spectra.csv",np.column_stack((g.edges_eV[:-1],g.edges_eV[1:],flux,refl,trans,absf,
        beam["faces_erg_s_cm2"][-1])),delimiter=",",header="E_low_eV,E_high_eV,incident,reflected,transmitted,absorbed,uncollided_beam",comments="")
    # Analytic two-stream conservative isotropic scattering limit.
    conv=[];target=1/(1+2*np.sqrt(3)/2)
    for n in (4,8,16,32,64):
        mm,pp=meshpath(n,1.)
        oo=prepare_advanced_opacity(pp,EnergyGrid([1,2]),supplied_resonance=CellField(mm,np.full(n,2.)))
        z=solve(oo,np.ones(1),order=2)
        vv=float(outgoing(z)[1][0]);conv.append(dict(cells=n,transmission=vv,abs_error=abs(vv-target),iterations=z["iterations"]))
    assert conv[-1]["abs_error"]<6e-5 and all(x["abs_error"]>y["abs_error"] for x,y in zip(conv,conv[1:]))
    # Independent angular pure-absorption integral: normal flux transmission 2 E3(tau).
    angular=[]
    for order in (4,8,16,32):
        mu,w,_=angular_quadrature(order,"isotropic");pos=mu>0
        ratio=float(np.dot(w[pos]*mu[pos],np.exp(-.8/mu[pos]))/np.dot(w[pos],mu[pos]))
        angular.append(dict(order=order,transmission=ratio,error=abs(ratio-2*expn(3,.8))))
    assert angular[-1]["error"]<2e-3
    # Static resonant line, independently separated true-destruction branch.
    def line_run(tr,gamma,provenance,nion=.01):
        mm,pp=meshpath(12,1e15)
        line=DopplerLine(mm,tr,np.full(mm.nleaf,nion),np.zeros(mm.nleaf),np.full(mm.nleaf,1e6),np.zeros((mm.nleaf,3)),mm.ids)
        e0=HC_EV_A/tr.wavelength_A;b=e0*1e6/C_CM_S
        x=np.r_[-np.geomspace(10,1000,100)[::-1],np.linspace(-10,10,321),np.geomspace(10,1000,100)[1:]]
        gg=EnergyGrid(e0+np.unique(x)*b)
        v=VoigtLine(line,gamma,.9,provenance)
        oo=prepare_advanced_opacity(pp,gg,lines=[v])
        incoming=np.diff(gg.edges_eV)
        zz=solve(oo,incoming,order=8,resonance_phase="isotropic")
        ref,tra=outgoing(zz); aabs=(zz["absorption_power_erg_s_cm3"]*pp.length_cm[:,None]).sum(0)
        bu=budget(zz);assert max(bu.values())<5e-10
        return gg,oo,zz,incoming,ref,tra,aabs,bu
    tr=AbsorptionTransition(1215.67,.416,2,6,"manufactured transition fixture")
    gg,oo,zz,ii,rr,tt,aa,lb=line_run(tr,6.25e8,"manufactured damping fixture")
    np.savez_compressed(out/"resonance_transfer.npz",energy_edges_eV=gg.edges_eV,incident_flux=ii,
        reflected_flux=rr,transmitted_flux=tt,absorbed_flux=aa,coefficients_cm1=oo.coefficients_cm1,**zz)
    actual={"status":"NOT_REQUESTED"}
    if a.chianti_root:
        from chianti_tools.io import read_aij_raw
        allrows=read_aij_raw(a.chianti_root/"h/h_1/h_1.wgfa")
        eligible=[v for v in allrows if v.lower==1 and 1214<v.wavelength<1217 and v.gf>0]
        assert eligible
        row=max(eligible,key=lambda x:x.gf)
        atr=AbsorptionTransition.from_accepted_chianti(a.chianti_root,1,0,row.lower,row.upper)
        # Sum accepted downward spontaneous rates from each level; ground
        # level has no downward decay. No new collision broadening model.
        gamma=sum(v.a_value for v in allrows if v.upper in (atr.lower,atr.upper) and v.a_value>0)
        assert gamma>0
        ag,ao,ar,ai,af,at,ab,ac=line_run(atr,gamma,"sum of pinned WGFA radiative rates")
        strength=float(ao.coefficients_cm1[:,0].sum(axis=0)@np.diff(ag.edges_eV))
        strength_error=abs(strength/(.01*atr.f_lu*SIGMA_NU*H_EV_S)-1)
        assert strength_error<5e-4
        actual=dict(status="PASS",wavelength_A=atr.wavelength_A,oscillator_strength=atr.f_lu,damping_s=gamma,
            provenance=atr.provenance,integrated_strength_relative_error=strength_error,closure=ac)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    mid=np.sqrt(g.edges_eV[:-1]*g.edges_eV[1:]);de=np.diff(g.edges_eV)
    fig,ax=plt.subplots(1,2,figsize=(11,4.5),layout="constrained")
    for label,arr in (("Incident",flux),("Transmitted",trans),("Reflected",refl),("True absorption",absf)):
        ax[0].loglog(mid,np.maximum(arr/de,1e-300),label=label)
    ax[0].set(xlabel="Energy (eV)",ylabel="Normal spectral flux (erg/s/cm²/eV)",title="PG1211, fixed-state static slab");ax[0].legend()
    z=(p.enter_cm+p.exit_cm)/2/p.ray.stop_cm
    for j,label in enumerate(("Absorption","Electron scattering","Resonance")):
        ax[1].plot(z,s["force_density_dyn_cm3"][j,:,:,0].sum(axis=-1),label=label)
    ax[1].set(xlabel="Fractional depth",ylabel="Normal force density (dyn/cm³)",title="Multiple-scattering force");ax[1].legend()
    for fmt in a.formats:fig.savefig(out/f"continuum_force.{fmt}",dpi=150)
    plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(10,4),layout="constrained")
    xx=(np.sqrt(gg.edges_eV[:-1]*gg.edges_eV[1:])/(HC_EV_A/tr.wavelength_A)-1)*C_CM_S/1e5
    for label,arr in (("Transmitted",tt),("Reflected",rr),("Destroyed",aa)):
        ax[0].plot(xx,arr/ii,label=label)
    ax[0].set(xlim=(-120,120),xlabel="Frequency offset (km/s)",ylabel="Fraction of incident grouped flux",title="Static Voigt resonance");ax[0].legend()
    ax[1].loglog([v["cells"] for v in conv],[v["abs_error"] for v in conv],"o-")
    ax[1].set(xlabel="Slab layers",ylabel="Absolute transmission error",title="Analytic two-stream refinement")
    for fmt in a.formats:fig.savefig(out/f"resonance_convergence.{fmt}",dpi=150)
    plt.close(fig)
    files=["src/chianti_tools/rt/amr_scattering.py","src/chianti_tools/rt/amr_spectral.py",
           "src/chianti_tools/rt/amr_rays.py","src/chianti_tools/rt/radial_opacity.py",
           "src/chianti_tools/rt/compton.py","tests/test_m12_9_5.py","qualification/amr/qualify_m12_9_5.py"]
    report=dict(milestone="M12.9.5",status="PASS",scope="AMR direct beam and static plane-parallel coherent elastic scattering reference",
        focused_tests=22,prior_campaigns_repeated=False,python=sys.version,numpy=np.__version__,
        native_library_sha256=sha(a.library),source_sha256={x:sha(ROOT/x) for x in files},
        output_sha256={f.name:sha(f) for f in out.iterdir() if f.is_file()},actual_CHIANTI_Voigt_smoke=actual,
        pg1211_sha256=sha(sedpath),accepted_verner_sha256=dict(prep.source_sha256),
        physics=dict(continuum_opacity="accepted Verner",electron="static unpolarized Thomson dipole, no recoil",resonance="static same-group coherent approximation, supplied albedo=0.9",manufactured_damping_s=6.25e8),continuum_closure=ledger,resonance_closure=lb,spatial_convergence=conv,angular_convergence=angular,
        continuum_iterations=s["iterations"],resonance_iterations=zz["iterations"],
        continuum_source_residual=s["source_residual"],resonance_source_residual=zz["source_residual"])
    (out/"REPORT.json").write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print("PASS M12.9.5: 22 focused tests, direct Voigt extinction, elastic multiple scattering and radiation force")
    print(json.dumps(dict(continuum_closure=ledger,resonance_closure=lb,two_stream_error=conv[-1]["abs_error"],
                          angular_error=angular[-1]["error"]),sort_keys=True))
    print("Actual CHIANTI Voigt smoke:",actual["status"])

if __name__=="__main__":main()
