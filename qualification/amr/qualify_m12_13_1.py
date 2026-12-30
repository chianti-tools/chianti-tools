#!/usr/bin/env python3
"""M12.13.1 only: independently integrated finite-window curve of growth.

Optional physical CHIANTI 11.0.2 selected ion, no hydro or previous replay.
Manufactured and physical statuses are independent; no physical pass without
the pinned atomic files. The screen represents removal, not thermal heating.
"""
import argparse
import hashlib
import json
import platform
import time
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import voigt_profile
from chianti_tools.rt import (LeafMesh, LeafIndex, Ray, trace_ray, IonLayout, PlasmaState,
    FixedIonicState, AbsorptionTransition, AbsorberLevels, AbsorberTransition,
    build_absorber_lines, absorber_profile, EnergyGrid,
    chianti_absorber_model, chianti_absorber_levels)
from chianti_tools.rt.amr_spectral import HC_EV_A, H_EV_S, C_CM_S, SIGMA_NU
from chianti_tools.rt.moving_absorption import thermal_width, refined_grid

ROOT=Path(__file__).resolve().parents[2]
TOL=2e-12

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def require(condition, label):
    if not condition:raise ValueError(label)
def rel(a,b):return abs(a-b)/abs(b)
def screen(z,q,mass, density, length=1.,n=1):
    m=LeafMesh.uniform([0,0,0],[length,1,1],[n,1,1])
    lay=IonLayout((1,z)) if z!=1 else IonLayout((1,))
    f=np.zeros((n,lay.nstages));f[:,lay.stage_index(1,1)]=1
    if z==1:f[:,0]=0;f[:,1]=0
    f[:,lay.stage_index(z,q)]=1
    abund=[1.,1.] if z!=1 else [1.]
    st=FixedIonicState(m,PlasmaState(lay,np.full(n,1e4),np.broadcast_to(density,(n,)),abund,f),m.ids)
    return st,trace_ray(LeafIndex(m),Ray([0,.5,.5],[1,0,0],length))

def cog_case(amplitude,damping,window,lib):
    # Exact amplitude multiplies H(a,x), where H(0,0)=1.
    mass=12.011;rest=HC_EV_A/1200.;b=rest*float(thermal_width(1e4,mass,3e5))/C_CM_S
    f=.12;net=.6-2/6*.1
    ni=amplitude*np.sqrt(np.pi)*b/(net*f*SIGMA_NU*H_EV_S)
    st,p=screen(6,1,mass,ni)
    level=AbsorberLevels(st,6,1,(1,2,3),[2,4,6],[[.6,.3,.1]],np.ones((1,3),bool),
                         st.mesh.ids,"manufactured normalized fractions",True)
    line=AbsorberTransition(AbsorptionTransition(1200.,f,2.,6.,"manufactured",6,1,1,3),damping,"manufactured damping")
    ll=build_absorber_lines(level,[line],[[0,0,0]],st.mesh.ids,mass_u=mass,turbulent_b_cm_s=3e5,velocity_provenance="static fixture")
    a=H_EV_S*damping/(4*np.pi*b)
    base=EnergyGrid([rest-window*b,rest+window*b]);out=[]
    # Independent continuous integral, using normalized Voigt probability density.
    def deficit(x):
        h=np.exp(-x*x) if damping==0 else np.sqrt(np.pi)*voigt_profile(x,1/np.sqrt(2),a)
        return -np.expm1(-amplitude*h)
    intervals=np.unique(np.r_[-window,-min(8,window),0,min(8,window),window])
    ref=b*sum(quad(deficit,l,r,epsabs=1e-12,epsrel=1e-10,limit=400)[0] for l,r in zip(intervals[:-1],intervals[1:]))
    ref_A=b*sum(quad(lambda x:deficit(x)*HC_EV_A/(rest+b*x)**2,l,r,epsabs=1e-12,epsrel=1e-10,limit=400)[0] for l,r in zip(intervals[:-1],intervals[1:]))
    for resolution in (8,16,32,64):
        g=refined_grid(p,base,ll,samples_per_width=resolution,max_edges=50000)
        r=absorber_profile(p,g,ll)
        require(r["complete"],"manufactured profile support")
        out.append(dict(samples_per_width=resolution,groups=len(g.edges_eV)-1,ew_eV=r["ew_eV"],ew_A=r["ew_A"],
                        relative_reference_eV=rel(r["ew_eV"],ref),relative_reference_A=rel(r["ew_A"],ref_A)))
    fine=out[-1]
    require(fine["relative_reference_eV"]<1e-3 and fine["relative_reference_A"]<1e-3,"continuous EW agreement")
    require(rel(fine["ew_eV"],out[-2]["ew_eV"])<1e-3,"frequency convergence")
    native=None
    if lib:
        nr=absorber_profile(p,g,ll,backend="native",library=lib,threads=2)
        np.testing.assert_allclose(nr["known_line_tau"],r["known_line_tau"],rtol=TOL,atol=0)
        native=rel(nr["ew_eV"],r["ew_eV"])
    thin=amplitude*np.sqrt(np.pi)*b
    return dict(amplitude=amplitude,damping_s=damping,dimensionless_damping=a,window_Doppler_b=window,
                doppler_energy_width_eV=b,continuous_ew_eV=ref,continuous_ew_A=ref_A,
                optically_thin_full_profile_ew_eV=thin,thin_ratio=ref/thin,
                fine_ew_eV=fine["ew_eV"],fine_ew_A=fine["ew_A"],
                final_grid_relative_change=rel(fine["ew_eV"],out[-2]["ew_eV"]),
                native_relative_ew=native,refinements=out)

def physical(root,z,q,mass,lib,*,catalog=None):
    cat=chianti_absorber_model(root,z,q) if catalog is None else catalog
    require((cat.Z,cat.q)==(z,q),"physical catalog ion identity")
    # Two density points, fixed prescribed ionic populations; no CIE/PIE run.
    # Solar abundance not required: explicitly unit abundance for isolated-ion screen.
    ground=[t for t in cat.transitions if t.key[2]==1]
    excited=[t for t in cat.transitions if t.key[2]>1]
    require(ground and excited,"selected pinned ion must support ground and excited UV absorbers")
    st,p=screen(z,q,mass,[1e8,1e12],length=2e6,n=2)
    levels=chianti_absorber_levels(st,cat)
    require(levels.supported.all(),"physical CR support")
    # Select strongest populated, noninverted excited line; not strongest gf alone.
    lookup={v:i for i,v in enumerate(levels.level_ids)}
    def score(v):
        t=v.transition;lo=levels.fractions[:,lookup[t.lower]];up=levels.fractions[:,lookup[t.upper]]
        net=lo-t.g_lower/t.g_upper*up
        return float(net.max()*t.f_lu) if np.all(net>=0) else -1.
    a=max(ground,key=score);b=max(excited,key=score)
    require(score(a)>0 and score(b)>0,"noninverted populated ground and excited line")
    v=np.array([[1e6,0,0],[-1e6,0,0]])
    ll=build_absorber_lines(levels,[a,b],v,st.mesh.ids,mass_u=mass,turbulent_b_cm_s=3e5,velocity_provenance="prescribed moving slab")
    res=[]
    for line in ll:
        t=line.line.transition;rest=HC_EV_A/t.wavelength_A
        w=rest*.002
        base=EnergyGrid([rest-w,rest+w]);rr=[]
        for k in (16,32,64):
            g=refined_grid(p,base,[line],samples_per_width=k)
            r=absorber_profile(p,g,[line])
            require(r["complete"] and r["ew_eV"]>0,"physical profile support")
            rr.append(dict(groups=len(g.edges_eV)-1,ew_eV=r["ew_eV"],ew_A=r["ew_A"]))
        require(rel(rr[-1]["ew_eV"],rr[-2]["ew_eV"])<.005,"physical frequency convergence")
        if lib:
            nr=absorber_profile(p,g,[line],backend="native",library=lib,threads=2)
            np.testing.assert_allclose(nr["known_tau"],r["known_tau"],rtol=TOL,atol=0)
        res.append(dict(key=[t.Z,t.q,t.lower,t.upper],wavelength_A=t.wavelength_A,
                        f_lu=t.f_lu,damping_s=line.damping_s,
                        lower_fraction=levels.fractions[:,lookup[t.lower]].tolist(),
                        upper_fraction=levels.fractions[:,lookup[t.upper]].tolist(),
                        final_relative_change=rel(rr[-1]["ew_eV"],rr[-2]["ew_eV"]),refinements=rr))
    # Independently verify local stationary flux residual per level.
    model=cat._model;u,d=model.coefficients(st.plasma.temperature_K)
    src=np.r_[model.cl,model.cu,model.ru];dst=np.r_[model.cu,model.cl,model.rl]
    nh=st.plasma.hydrogen_density_cm3;ne=nh*(1+q)
    residual=[]
    for i in range(2):
        rate=np.r_[ne[i]*u[i],ne[i]*d[i],model.a]
        flux=levels.fractions[i,src]*rate
        gain=np.bincount(dst,weights=flux,minlength=model.n);loss=np.bincount(src,weights=flux,minlength=model.n)
        err=np.divide(abs(gain-loss),gain+loss,out=np.zeros_like(gain),where=gain+loss>0)
        residual.append(float(err.max()))
    require(max(residual)<1e-8,"physical local flux closure")
    return dict(status="PASS_PINNED_CHIANTI_SELECTED_ION",ion=[z,q],temperature_K=1e4,
                network_policy=cat.network_policy,partial_network=cat.network_audit["partial_network"],
                population_normalization=levels.known_fraction.tolist(),
                density_H_cm3=nh.tolist(),electron_density_cm3=ne.tolist(),levels=len(cat.level_ids),
                eligible_lines=len(cat.transitions),provenance=cat.provenance,local_stationarity_residual=residual,
                lines=res,scope="isolated prescribed ionic charge fractions; electron-only CR, direct absorption"
                + ("; conditional bound-only population model, continuum coupling omitted" if cat.network_audit["partial_network"] else ""))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--report",required=True,type=Path);p.add_argument("--library",type=Path)
    p.add_argument("--chianti-root",type=Path);p.add_argument("--ion",type=int,nargs=2,default=[6,1],metavar=("Z","Q"))
    p.add_argument("--mass-u",type=float,default=12.011)
    a=p.parse_args();start=time.monotonic()
    old=ROOT/"M12.12.6-FROZEN-SHA256SUMS.json";f=ROOT/"frozen-references/v0.6.12-M12.12.6"
    prior=json.loads((f/"SHA256SUMS.json").read_text())
    require(all(sha(f/k)==v for k,v in prior.items()),"frozen acceptance receipt changed")
    lib=str(a.library.resolve()) if a.library else None
    out={}
    for label,amp,gamma,window in (("thin_gaussian",1e-4,0.,12),("saturated_gaussian",100.,0.,12),
        ("saturated_voigt",100.,1e10,250),("damping_wing",1e4,1e10,1000),
        ("damping_wider",1e4,1e10,4000),("damping_widest",1e4,1e10,12000)):
        out[label]=cog_case(amp,gamma,window,lib)
        print("M12131_CASE",label,"EW_eV",out[label]["fine_ew_eV"],"refinement",out[label]["final_grid_relative_change"],flush=True)
    require(abs(out["thin_gaussian"]["thin_ratio"]-1)<4e-5,"thin oscillator-strength normalization")
    require(out["saturated_gaussian"]["thin_ratio"]<.03,"saturated sublinear COG")
    require(out["saturated_voigt"]["fine_ew_eV"]>out["saturated_gaussian"]["fine_ew_eV"],"damping-wing growth")
    w=[out[k]["fine_ew_eV"] for k in ("damping_wing","damping_wider","damping_widest")]
    require(w[0]<w[1]<w[2] and rel(w[1],w[2])<.01,"finite-window wing convergence")
    phys=dict(status="PENDING_EXTERNAL_CHIANTI_11.0.2")
    report=dict(status="PASS_M12131_MANUFACTURED",scope="direct finite-window absorption, no redistribution or ionization feedback",
        prior_manifest_sha256=sha(old),prior_acceptance_sha256=sha(f/"ACCEPTANCE.json"),
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
        library_sha256=sha(lib) if lib else None, cases=out,physical=phys,
        window_relative_change=rel(w[1],w[2]),previous_science_repeated=False)
    # Preserve the manufactured receipt even if external physics fails.
    a.report.parent.mkdir(parents=True,exist_ok=True)
    def save():
        report["elapsed_seconds"]=time.monotonic()-start
        a.report.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    save()
    if a.chianti_root:
        try:report["physical"]=physical(a.chianti_root,*a.ion,a.mass_u,lib)
        except Exception as e:
            report["physical"]=dict(status="FAIL_PHYSICAL_GATE",error=f"{type(e).__name__}: {e}");save();raise
        save()
    print(report["status"],report["physical"]["status"])

if __name__=="__main__":main()
