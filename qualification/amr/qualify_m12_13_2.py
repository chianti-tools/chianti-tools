#!/usr/bin/env python3
"""New independent Thomson slab references; no prior campaign computations."""
import argparse,json,hashlib,time
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from numpy.polynomial.legendre import leggauss
from chianti_tools.rt import (LeafMesh,LeafIndex,Ray,trace_ray,IonLayout,PlasmaState,
    FixedIonicState,CellField,EnergyGrid,electron_scattering_slab,electron_angular_convergence)
from chianti_tools.rt.amr_scattering import SIGMA_T, C_CM_S, angular_quadrature
ROOT=Path(__file__).resolve().parents[2]

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def need(b,s):
    if not b:raise ValueError(s)

def slab(n,tau,*,temp=1e4,unknown=None,absorption=0.,emission=0.,groups=1):
    length=1e15
    m=LeafMesh.uniform([0,0,0],[length,1,1],[n,1,1])
    tt=np.broadcast_to(np.asarray(tau,float),(n,))
    nh=tt/(SIGMA_T*length)
    # H ion fractions fully ionized. No external atomic data or PIE solve.
    s=FixedIonicState(m,PlasmaState(IonLayout((1,)),np.full(n,temp),nh,[1.],
                   np.tile([0.,1.],(n,1))),m.ids,unknown)
    p=trace_ray(LeafIndex(m),Ray([0,.5,.5],[1,0,0],length))
    g=EnergyGrid(np.linspace(10.,30.,groups+1))
    a=CellField(m,np.broadcast_to(np.asarray(absorption,float),(n,groups))/length)
    e=CellField(m,np.broadcast_to(np.asarray(emission,float),(n,groups))/length)
    return p,g,s,a,e

def run(p,g,s,a,e,*,order=16,left=None,right=None,lib=None,**kw):
    n=len(g.edges_eV)-1
    return electron_scattering_slab(p,g,s,left_intensity=np.ones(n) if left is None else left,
        right_intensity=np.zeros(n) if right is None else right,static_frame=True,
        true_absorption=a,emission_power=e,order=order,
        backend="native" if lib else "reference",library=lib,threads=2 if lib else 1,**kw)

def budget(r):
    return dict(order=r["angular_order"],iterations=int(r["iterations"]),tau=r["thomson_tau_complete"],
        left_escape=(r["left_escape_flux"]/r["supplied_flux"]).tolist(),
        right_escape=(r["right_escape_flux"]/r["supplied_flux"]).tolist(),
        true_absorption=(r["integrated_true_absorption"]/r["supplied_flux"]).tolist(),
        scattering_events=(r["integrated_scattering_events"]/r["supplied_flux"]).tolist(),
        max_energy=float(np.max(r["relative_energy_closure"])),
        max_local_energy=float(np.max(r["relative_local_energy_closure"])),
        max_local_momentum=float(np.max(r["relative_local_momentum_closure"])),
        max_global_momentum=float(np.max(r["relative_global_momentum_closure"])),
        source_residual=r["source_residual"],max_elastic_proxy=float(r["elastic_proxy"].max()))

def two_stream_exact(a,s):
    # Two-stream continuous differential equation, normalized slab length 1;
    # Gauss +/-1/sqrt(3), dipole phase equals 1 at these nodes.
    mu=1/np.sqrt(3)
    M=np.array([[-a-s/2,s/2],[-s/2,a+s/2]])/mu
    D=expm(M);reflection=-D[1,0]/D[1,1];transmission=D[0,0]+D[0,1]*reflection
    return np.array([reflection,transmission])

def dense_discrete(p,g,s,a,e,order,left,right):
    """Independent small dense response matrix for piecewise constant sources.

    Direct analytic exponential integrals over each layer; no production sweep
    or iteration. Solve total source = emission + Thomson phase acting on mean
    intensities via a dense linear system. One group only.
    """
    mu,w=leggauss(order);nr=len(p.rows);shape=(order,nr);size=order*nr
    sigma=s.plasma.hydrogen_density_cm3[p.rows]*SIGMA_T
    alpha=a.values[p.rows,0];em=e.values[p.rows,0];ds=p.length_cm
    # Azimuth average of (3/4)(1+cos^2 theta), independently via explicit azimuth sum.
    phi=np.arange(16)*2*np.pi/16
    cos=mu[:,None,None]*mu[None,:,None]+np.sqrt(1-mu**2)[:,None,None]*np.sqrt(1-mu**2)[None,:,None]*np.cos(phi)[None,None,:]
    P=.75*np.mean(1+cos*cos,axis=2)
    W=P*w[None,:]/2
    def sweep(source,boundary):
        avg=np.zeros(shape);faces=np.zeros((order,nr+1))
        for i,m in enumerate(mu):
            curr=(left if m>0 else right) if boundary else 0.
            faces[i,0 if m>0 else nr]=curr
            for j in range(nr) if m>0 else range(nr-1,-1,-1):
                k=alpha[j]+sigma[j];d=ds[j]/abs(m);t=k*d
                if k>0:
                    ee=np.exp(-t);integral=-np.expm1(-t)/t;S=source[i,j]/k
                    avg[i,j]=S+(curr-S)*integral;curr=curr*ee+S*(-np.expm1(-t))
                else:avg[i,j]=curr+source[i,j]*d/2;curr+=source[i,j]*d
                faces[i,j+1 if m>0 else j]=curr
        return avg,faces
    def scatter(I):return (W@I)*sigma[None]
    direct,_=sweep(np.zeros(shape),True);b=np.broadcast_to(em[None]/(4*np.pi),shape)+scatter(direct)
    mat=np.eye(size)
    for j in range(size):
        v=np.zeros(size);v[j]=1.;I,_=sweep(v.reshape(shape),False);mat[:,j]-=scatter(I).ravel()
    src=np.linalg.solve(mat,b.ravel()).reshape(shape)
    return sweep(src,True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--report",type=Path,required=True);p.add_argument("--library",type=Path,required=True);a=p.parse_args()
    start=time.monotonic();lib=str(a.library.resolve())
    f=ROOT/"frozen-references/v0.6.13-M12.13.1"
    for k,v in json.loads((f/"SHA256SUMS.json").read_text()).items():need(sha(f/k)==v,"accepted receipt identity")
    cases={}
    for name,absorb,tau in (("conservative",0.,1.),("mixed",.4,.8)):
        vals=[];exact=two_stream_exact(absorb,tau)
        for n in (16,32,64,128):
            r=run(*slab(n,tau,absorption=absorb),order=2,lib=lib)
            rr=budget(r);x=np.r_[rr["left_escape"],rr["right_escape"]]
            rr.update(layers=n,max_absolute_reference_error=float(np.max(abs(x-exact))));vals.append(rr)
        need(vals[-1]["max_absolute_reference_error"]<2e-5 and vals[-1]["max_absolute_reference_error"]<vals[0]["max_absolute_reference_error"],"two stream spatial convergence")
        if absorb==0:np.testing.assert_allclose(exact,[tau/(2/np.sqrt(3)+tau),2/np.sqrt(3)/(2/np.sqrt(3)+tau)],rtol=2e-12)
        cases["two_stream_"+name]=dict(exact=exact.tolist(),refinements=vals)
        print("PASS_TWO_STREAM",name,vals[-1]["max_absolute_reference_error"],flush=True)
    p,g,s,aa,em=slab(3,[.2,1.4,.7],absorption=np.array([[.1],[.3],[.05]]),emission=np.array([[.2],[.1],[.3]]))
    r=run(p,g,s,aa,em,order=8,left=[1.],right=[.2],lib=lib)
    x,y=dense_discrete(p,g,s,aa,em,8,1.,.2)
    err=max(float(np.max(abs(x-r["layer_average_intensity"][:,:,0]))),float(np.max(abs(y-r["face_intensity"][:,:,0]))))
    need(err<2e-10,"independent dense angular solution")
    cases["dense_mixed"]=dict(**budget(r),max_absolute_intensity_error=err)
    print("PASS_DENSE_ANGULAR",err,flush=True)
    for name,tau,absorb in (("thin",.1,.05),("thick",2.5,.2)):
        pp,gg,ss,aa,em=slab(32,tau,absorption=absorb,groups=2)
        v=electron_angular_convergence(pp,gg,ss,orders=(8,16,32,64),angular_tolerance=.005,
            left_intensity=[1.,.5],right_intensity=[0.,.1],static_frame=True,true_absorption=aa,emission_power=em,
            backend="native",library=lib,threads=2)
        need(v["status"]=="PASS_ANGULAR_CONVERGENCE","angular convergence "+name)
        cases["angular_"+name]=dict(finest=budget(v["finest"]),history=v["history"])
        print("PASS_ANGULAR",name,v["history"][-1]["max_change"],flush=True)
    # Mixed ions independent free-electron count and neutral no-scattering case.
    m=LeafMesh.uniform([0,0,0],[1e15,1,1],[2,1,1])
    lay=IonLayout((1,2));f=np.array([[.25,.75,.1,.2,.7],[1.,0.,1.,0.,0.]])
    st=FixedIonicState(m,PlasmaState(lay,[1e4,1e4],[1e9,2e9],[1.,.1],f),m.ids)
    path=trace_ray(LeafIndex(m),Ray([0,.5,.5],[1,0,0],1e15))
    r=electron_scattering_slab(path,EnergyGrid([10,20]),st,left_intensity=[1],right_intensity=[0],static_frame=True,order=16,backend="native",library=lib,threads=2)
    ne=np.array([1e9*(.75+.1*(.2+2*.7)),0.])
    np.testing.assert_allclose(r["electron_density_cm3"],ne,rtol=2e-15,atol=0)
    np.testing.assert_allclose(r["thomson_tau_complete"],ne@path.length_cm*SIGMA_T,rtol=2e-15)
    need(r["integrated_true_absorption"][0]==0,"elastic not absorption")
    cases["charge_neutral_mixed_ion"]=dict(**budget(r),electron_density_cm3=ne.tolist())
    print("PASS_CHARGE_NEUTRAL_THOMSON",ne.tolist(),flush=True)
    report=dict(status="PASS_M12132_SCOPED_ELECTRON_SLAB",scope="prescribed static charge-neutral states; elastic unpolarized plane-parallel Thomson; no physical Compton redistribution",
        prior_acceptance_sha256=sha(ROOT/"frozen-references/v0.6.13-M12.13.1/ACCEPTANCE.json"),library_sha256=sha(lib),
        prior_science_repeated=False,cases=cases,elapsed_seconds=time.monotonic()-start)
    a.report.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n");print(report["status"])
if __name__=="__main__":main()
