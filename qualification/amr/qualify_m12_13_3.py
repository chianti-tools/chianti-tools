#!/usr/bin/env python3
"""Independent static line redistribution references, no predecessor replay."""
import argparse,hashlib,json,time
from pathlib import Path
import numpy as np
from scipy.special import erf,wofz
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from chianti_tools.rt import (LeafMesh,LeafIndex,Ray,trace_ray,EnergyGrid,
    AbsorptionTransition,DopplerLine,VoigtLine,resonance_profile_kernel,resonant_scattering_slab)
from chianti_tools.rt.amr_spectral import HC_EV_A,H_EV_S,SIGMA_NU,C_CM_S
ROOT=Path(__file__).resolve().parents[2]
REST=10.;WIDTH=REST*1e-4
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def need(b,msg):
    if not b:raise ValueError(msg)
def fixture(n=3,tau=1.,damping=.02,albedo=1.,span=64,step=.25,velocity=0.,upper=0.,unknown=False,width=WIDTH):
    m=LeafMesh.uniform([0,0,0],[1e12,1,1],[n,1,1])
    path=trace_ray(LeafIndex(m),Ray([0,.5,.5],[1,0,0],1e12))
    tr=AbsorptionTransition(HC_EV_A/REST,.4,2,4,"manufactured isolated line",6,1,1,2)
    t=np.broadcast_to(np.asarray(tau,float),(n,))
    den=t/(1e12*tr.f_lu*SIGMA_NU*H_EV_S*np.real(wofz(1j*damping))/(np.sqrt(np.pi)*width))
    vel=np.zeros((n,3));vel[:,0]=velocity
    ok=np.ones(n,bool);ok[-1]=not unknown
    l=DopplerLine(m,tr,den,np.full(n,upper),np.full(n,width/REST*C_CM_S),vel,m.ids,ok)
    v=VoigtLine(l,damping*4*np.pi*width/H_EV_S,albedo,"supplied manufactured damping and survival probability")
    core=np.linspace(-6,6,round(12/step)+1)
    wings=np.geomspace(6,span,max(2,int(np.ceil(np.log(span/6)/(.5*step)))+1)) if span>6 else [6]
    x=np.r_[-np.asarray(wings)[1:][::-1],core,np.asarray(wings)[1:]]
    return path,EnergyGrid(REST+width*x),v

def incident(g,which="core"):
    e=g.edges_eV;x=(e[:-1]+e[1:])/2
    l=np.zeros(len(x));l[np.argmin(abs(x-(REST if which=="core" else REST+1.5*WIDTH)))]=1.
    return l

def run(f,*,lib=None,order=8,l=None,r=None,**kw):
    p,g,v=f;l=incident(g) if l is None else l;r=np.zeros_like(l) if r is None else r
    return resonant_scattering_slab(p,g,v,left_photon_intensity=l,right_photon_intensity=r,
          static_frame=True,order=order,backend="native" if lib else "reference",library=lib,threads=2 if lib else 1,**kw)

def independent(f,l,r,order):
    """Direct layer response matrix for CRD using separately integrated profiles.

    Formal exponential propagation per ordinate, closed-form layer mean,
    then solve the n-by-n scalar total event source system, no iteration.
    """
    path,g,v=f;n=len(path.rows);de=np.diff(g.edges_eV);x=(g.edges_eV-REST)/WIDTH
    a=H_EV_S*v.damping_s/(4*np.pi*WIDTH)
    mass=np.array([quad(lambda xx:wofz(xx+1j*a).real/np.sqrt(np.pi),xx,yy,epsabs=1e-13)[0] for xx,yy in zip(x[:-1],x[1:])])
    prob=mass/mass.sum()
    k=v.line.lower_cm3[path.rows,None]*v.line.transition.f_lu*SIGMA_NU*H_EV_S*mass/de
    mu,w=leggauss(order)
    def sweep(src,bc):
        avg=np.zeros((order,n,len(de)));face=np.zeros((order,n+1,len(de)))
        for j,m in enumerate(mu):
            cur=((l if m>0 else r) if bc else np.zeros_like(l)).copy()
            face[j,0 if m>0 else n]=cur
            for i in range(n) if m>0 else range(n-1,-1,-1):
                d=path.length_cm[i]/abs(m);t=k[i]*d
                trans=np.exp(-t)
                phi=np.divide(-np.expm1(-t),t,out=np.ones_like(t),where=t>0)
                # Stable small-depth second integral by explicit Taylor series.
                beta=np.empty_like(t);s=t<1e-4
                beta[s]=.5-t[s]/6+t[s]**2/24-t[s]**3/120
                beta[~s]=(1-phi[~s])/t[~s]
                q=src[i]*prob*d
                avg[j,i]=cur*phi+q*beta
                cur=cur*trans+q*phi
                face[j,i+1 if m>0 else i]=cur
        ev=np.sum(k*np.einsum("a,aig->ig",w/2,avg),axis=1)*v.scattering_albedo
        return ev,avg,face
    b,_,_=sweep(np.zeros(n),True)
    mat=np.eye(n)
    for j in range(n):
        e=np.zeros(n);e[j]=1
        mat[:,j]-=sweep(e,False)[0]
    return sweep(np.linalg.solve(mat,b),True)[1:]

def budget(r):
    inc=float(r["incoming_photon_flux"].sum())
    left=r["left_escape_photon_flux"].sum()/inc;right=r["right_escape_photon_flux"].sum()/inc
    destroy=r["destroyed_photon_flux"].sum()/inc;events=r["scattering_event_photon_flux"].sum()/inc
    return dict(left=float(left),right=float(right),destroyed=float(destroy),events=float(events),
        max_tau=float(max(r["normal_tau"])),max_tail=float(max(r["omitted_probability"])),
        max_kernel_norm=float(np.max(abs(r["probability"][r["active"]].sum(axis=1)-1),initial=0)),
        global_closure=r["relative_global_photon_closure"],local_closure=float(max(r["relative_local_photon_closure"])),
        source_residual=r["source_residual"],iterations=r["iterations"])

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--report",type=Path,required=True);ap.add_argument("--library",type=Path,required=True);a=ap.parse_args();start=time.monotonic()
    lib=str(a.library.resolve());prior=ROOT/"frozen-references/v0.6.13-M12.13.2"
    for k,v in json.loads((prior/"SHA256SUMS.json").read_text()).items():need(sha(prior/k)==v,"predecessor identity")
    cases={}
    # Gaussian analytic CDF and independent adaptive quadrature for Voigt.
    for damping in (0.,.02):
        p,g,v=fixture(damping=damping);q=resonance_profile_kernel(p,g,v,static_frame=True)
        x=(g.edges_eV-REST)/WIDTH
        if damping==0:exact=np.diff(erf(x))/2
        else:exact=np.array([quad(lambda y:wofz(y+1j*damping).real/np.sqrt(np.pi),lo,hi,epsabs=1e-13)[0] for lo,hi in zip(x[:-1],x[1:])])
        err=float(np.sum(abs(q["profile_mass"][0]-exact)))
        norm=float(max(abs(q["probability"].sum(1)-1)))
        need(err<1e-10 and norm<1e-13,"integrated profile and kernel normalization")
        cases["profile_"+str(damping)]=dict(l1_error=err,normalization_error=norm,tail=float(max(q["omitted_probability"])))
    print("PASS_PROFILE_KERNEL",cases,flush=True)
    # Nonuniform, two sided, nonconservative case, full intensity reference.
    f=fixture(3,[.4,1.4,.7],albedo=.83);l=incident(f[1]);r=.2*incident(f[1],"wing")
    z=run(f,lib=lib,l=l,r=r);x,y=independent(f,l,r,8)
    err=float(max(np.max(abs(x-z["layer_average_photon_intensity"])),np.max(abs(y-z["face_photon_intensity"]))))
    need(err<2e-10,"independent dense slab")
    cases["dense_crd"]=dict(**budget(z),max_absolute_intensity_error=err)
    print("PASS_DENSE_CRD",err,flush=True)
    # Pure destruction has exact formal transmittance; CRD and coherent
    # modes agree when destruction is total.
    f=fixture(albedo=0);z=run(f,lib=lib);mu,w=leggauss(8);pos=mu>0;weights=w[pos]*mu[pos]
    exact=np.sum(weights[:,None]*np.exp(-z["normal_tau"][None]/mu[pos,None]),axis=0)/weights.sum()
    err=float(np.max(abs(z["right_escape_photon_flux"]-z["incoming_photon_flux"]*exact)))
    need(err<1e-12 and not z["scattering_event_photon_flux"].any(),"pure destruction limit")
    cases["destruction"]=dict(**budget(z),max_absolute_flux_error=err)
    print("PASS_DESTRUCTION",err,flush=True)
    # Single-scatter CRD spectrum at small optical depth. Compare normalized
    # reflected spectrum with independent integrated Voigt mass.
    f=fixture(tau=1e-5);z=run(f,lib=lib);shape=z["left_escape_photon_flux"]/z["left_escape_photon_flux"].sum()
    err=float(np.sum(abs(shape-z["probability"][0])))
    need(err<1e-4,"thin reflected profile")
    coh=run(f,lib=lib,redistribution="coherent_group")
    need(np.count_nonzero(coh["left_escape_photon_flux"])==1,"coherent group limit")
    cases["thin_crd"]=dict(**budget(z),reflected_l1_error=err,coherent_occupied_bins=int(np.count_nonzero(coh["left_escape_photon_flux"])))
    print("PASS_THIN_CRD",err,flush=True)
    # Optically thicker conservative static slab: direct reference and
    # explicit photon preservation with one-sided illumination.
    f=fixture(8,5.,albedo=1.);z=run(f,lib=lib,order=16)
    x,y=independent(f,incident(f[1]),np.zeros_like(incident(f[1])),16)
    err=float(max(np.max(abs(x-z["layer_average_photon_intensity"])),np.max(abs(y-z["face_photon_intensity"]))))
    need(err<2e-10 and not z["destroyed_photon_flux"].any(),"thick conservative reference")
    cases["thick_conservative"]=dict(**budget(z),max_absolute_intensity_error=err)
    print("PASS_THICK_CONSERVATIVE",err,flush=True)
    # Coupled slab spatial/angular/frequency/window convergence separately.
    # Constant spectral number density over identical central core region.
    def broad(f):
        g=f[1];x=(g.edges_eV-REST)/WIDTH
        return np.maximum(0,np.minimum(x[1:],1)-np.maximum(x[:-1],-1))/2
    def bcase(n,order,step,span):
        f=fixture(n,2.,step=step,span=span,albedo=.95);return budget(run(f,lib=lib,order=order,l=broad(f)))
    for name,settings,gate in [
        ("spatial",[(8,16,.125,64),(16,16,.125,64),(32,16,.125,64)],.001),
        ("angular",[(16,16,.125,64),(16,32,.125,64),(16,64,.125,64)],.005),
        ("frequency",[(16,16,.25,64),(16,16,.125,64),(16,16,.0625,64)],.001),
        ("window",[(16,16,.125,24),(16,16,.125,48),(16,16,.125,96)],.001)]:
        rows=[bcase(*s) for s in settings]
        keys=("left","right","destroyed","events")
        changes=[max(abs(u[k]-v[k]) for k in keys) for u,v in zip(rows,rows[1:])]
        need(changes[-1]<=gate and changes[-1]<changes[0],"convergence "+name)
        cases[name]=dict(settings=settings,rows=rows,changes=changes,gate=gate)
        print("PASS_CONVERGENCE",name,changes,flush=True)
    out=dict(status="PASS_M12133_STATIC_ISOLATED_RESONANCE",scope="static isolated prescribed zero-upper line, isotropic conditional CRD, same-group coherent limit; photon conservation only",prior_acceptance_sha256=sha(prior/"ACCEPTANCE.json"),library_sha256=sha(lib),prior_science_repeated=False,cases=cases,elapsed_seconds=time.monotonic()-start)
    a.report.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n");print(out["status"])
if __name__=="__main__":main()
