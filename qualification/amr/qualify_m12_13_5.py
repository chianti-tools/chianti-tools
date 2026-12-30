#!/usr/bin/env python3
"""New force gates. Independent angular moments and continuous two-stream BVP."""
import argparse, hashlib, json, time
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from chianti_tools.rt import (LeafMesh,LeafIndex,Ray,trace_ray,CellField,EnergyGrid,
    IonLayout,PlasmaState,FixedIonicState,RedistributionKernel,
    electron_slab_force,resonance_slab_force,redistribution_slab_force)
from chianti_tools.rt.amr_scattering import SIGMA_T,C_CM_S
from chianti_tools.rt.sed import EV_ERG
from qualify_m12_13_3 import fixture as line_fixture,incident
ROOT=Path(__file__).resolve().parents[2]
LENGTH=1e12

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def need(b,msg):
    if not b:raise ValueError(msg)
def path_fixture(n,reverse=False,diagonal=False):
    if diagonal:
        m=LeafMesh.uniform([0,0,0],[LENGTH,LENGTH,LENGTH],[n,n,n])
        return trace_ray(LeafIndex(m),Ray([0,0,0],[1,1,1],np.sqrt(3)*LENGTH))
    m=LeafMesh.uniform([0,0,0],[LENGTH,1,1],[n,1,1])
    return trace_ray(LeafIndex(m),Ray([LENGTH if reverse else 0,.5,.5],[-1 if reverse else 1,0,0],LENGTH))
def field(p,x,g):
    return CellField(p.mesh,np.broadcast_to(np.asarray(x,float),(p.mesh.nleaf,g))/p.material_length_cm)
def kernels(up=False):
    grid=EnergyGrid([5,15,25,35]);e=np.array([10.,20.,30.])
    K=np.array([[1.,.3,.25],[0.,.7,.25],[0.,0.,.5]])
    if up:K[:,0]=[.2,0,.8]
    Y=np.array([[0.,.5,1.4],[0.,0.,.3],[0.,0.,0.]])
    return RedistributionKernel(grid,e,K,Y,"prescribed_reservoir" if up else "passive","new force fixture")
def opts(lib,order=16,threads=2):
    return dict(static_frame=True,order=order,backend="native" if lib else "reference",library=lib,threads=threads)
def electron(p,grid,a,s,em,left,right,lib=None,order=16,threads=2,**kw):
    g=len(grid.edges_eV)-1;m=p.mesh
    ne=np.broadcast_to(np.asarray(s,float),(m.nleaf,))/(SIGMA_T*p.material_length_cm)
    st=FixedIonicState(m,PlasmaState(IonLayout((1,)),np.full(m.nleaf,1e4),ne,[1.],
                   np.tile([0.,1.],(m.nleaf,1))),m.ids)
    return electron_slab_force(p,grid,st,true_absorption=field(p,a,g),
        emission_power=field(p,em,g),left_intensity=left,right_intensity=right,**(opts(lib,order,threads)|kw))
def redistribute(p,k,a,s,em,left,right,lib=None,order=16,threads=2,**kw):
    g=len(k.representative_eV)
    return redistribution_slab_force(p,k,true_absorption=field(p,a,g),scattering=field(p,s,g),
      intrinsic_emission=field(p,em,g),left_photon_intensity=left,right_photon_intensity=right,**(opts(lib,order,threads)|kw))
def resonance(lib=None,albedo=.63,order=12,threads=2,**kw):
    p,g,v=line_fixture(4,[.4,.9,1.3,.7],damping=.007,albedo=albedo)
    e=(g.edges_eV[1:]+g.edges_eV[:-1])/2
    l=incident(g);r=.17*incident(g,"wing")
    return resonance_slab_force(p,g,v,representative_eV=e,left_photon_intensity=l,
      right_photon_intensity=r,**(opts(lib,order,threads)|kw))
def err(a,b,scale=None):
    a,b=np.asarray(a),np.asarray(b)
    if scale is None:scale=max(np.max(abs(a)),np.max(abs(b)),np.finfo(float).tiny)
    return float(np.max(abs(a-b))/scale)
def diagnostics(z):
    # Reference angular integration with explicit azimuth directions, rather
    # than using the production projected tensor formula.
    t=z["transport"];mu,w=t["mu"],t["weights"];normal=z["slab_normal"]
    basis=np.eye(3)[np.argmin(abs(normal))]
    u=np.cross(normal,basis);u/=np.linalg.norm(u);v=np.cross(normal,u)
    angles=np.arange(12)*2*np.pi/12
    vectors=mu[:,None,None]*normal+np.sqrt(1-mu**2)[:,None,None]*(np.cos(angles)[None,:,None]*u+np.sin(angles)[None,:,None]*v)
    errors=[]
    for pref,ik in [("face","face"),("layer","layer_average")]:
        I=t.get(ik+"_intensity")
        if I is None:I=t[ik+"_photon_intensity"]*(z["representative_eV"]*EV_ERG)
        f=np.einsum("a,aig,apd->igd",w,I,vectors)*(2*np.pi/12)
        P=np.einsum("a,aig,apd,ape->igde",w,I,vectors,vectors)*(2*np.pi/(12*C_CM_S))
        urad=np.einsum("a,aig->ig",w,I)*2*np.pi/C_CM_S
        errors.extend([err(f,z[pref+"_flux_erg_s_cm2"],max(C_CM_S*np.max(urad),1e-300)),
          err(P,z[pref+"_pressure_tensor_dyn_cm2"],max(np.max(urad),1e-300)),
          err(np.trace(z[pref+"_pressure_tensor_dyn_cm2"],axis1=-2,axis2=-1),urad)])
    d=dict(moment_reference_error=max(errors),local=float(np.max(z["relative_local_momentum_closure"])),
      global_group=float(np.max(z["relative_global_momentum_closure"])),
      local_vector=float(np.max(z["relative_local_vector_closure"])),
      global_vector=float(np.max(z["relative_global_vector_closure"])),
      external_bolometric=z["relative_external_bolometric_momentum_closure"],
      total_normal_force=z["total_normal_force_dyn_cm2"],
      process_normal_force=(z["integrated_process_force_dyn_cm2"]@normal).sum(axis=1).tolist())
    need(d["moment_reference_error"]<2e-13,"independent angular tensor")
    need(max(d[k] for k in ("local","global_group","local_vector","global_vector","external_bolometric"))<5e-9,"force closure")
    need(not z["hydro_backreaction"] and not z["force_is_heating"],"scope")
    return d

def two_stream(a,s,K,Y,em,l,r,n):
    """Exact homogeneous coupled ODE BVP in normalized depth, +/-1/sqrt(3).
    State ordered positive then negative; affine source and integral solved
    using an augmented matrix exponential, not the production sweep."""
    a,s,em,l,r=map(lambda x:np.asarray(x,float),(a,s,em,l,r));g=len(a);m=1/np.sqrt(3)
    q=Y*a[None,:]+K*s[None,:];D=np.diag(a+s)
    M=np.block([[q/2-D,q/2],[-q/2,D-q/2]])/m
    b=np.r_[em,-em]/(4*np.pi*m)
    A=np.zeros((2*g+1,2*g+1));A[:-1,:-1]=M;A[:-1,-1]=b
    T=expm(A)
    minus=np.linalg.solve(T[g:2*g,g:2*g],r-T[g:2*g,:g]@l-T[g:2*g,-1])
    x=np.r_[l,minus,1.]
    B=np.zeros((4*g+1,4*g+1));B[:2*g+1,:2*g+1]=A;B[2*g+1:,:2*g]=np.eye(2*g)
    step=expm(B/n)
    faces=[x[:-1].copy()];avg=[]
    for _ in range(n):
        y=step@np.r_[x,np.zeros(2*g)]
        avg.append(y[2*g+1:]*n);x=y[:2*g+1];faces.append(x[:-1].copy())
    return np.asarray(faces),np.asarray(avg)

def check_bvp(z,a,s,K,Y,em,l,r,e):
    n=len(z["path_rows"]);g=len(a);f,avg=two_stream(a,s,K,Y,em,l,r,n)
    # Independent signed flux/pressure and per-process column force.
    en=np.asarray(e);m=1/np.sqrt(3);flux=2*np.pi*m*(avg[:,:g]-avg[:,g:])*en
    P=2*np.pi*m*m*(f[:,:g]+f[:,g:])*en/C_CM_S
    ref=np.stack([flux*np.asarray(a)/n/C_CM_S,flux*np.asarray(s)/n/C_CM_S])
    actual=z["layer_force_per_area_dyn_cm2"]@z["slab_normal"]
    actual=np.stack([actual[0],actual[1:4].sum(axis=0)])
    scale=max(np.max(P),1e-300)
    return max(err(P,z["face_normal_pressure_dyn_cm2"],scale),err(ref,actual,scale))

def campaign(lib):
    c={};p=path_fixture(5,diagonal=True);grid=EnergyGrid([12,24,48]);a=np.array([.32,1.17]);l=np.array([2.,.7]);r=np.array([.1,.3])
    z=electron(p,grid,a,0,0,l,r,lib=lib,order=24)
    d=diagnostics(z);mu,w=leggauss(24);pos=mu>0
    ref=2*np.pi/C_CM_S*((w[pos]*mu[pos]**2)[:,None]*(-np.expm1(-a[None]/mu[pos,None]))*(l-r)).sum(axis=0)
    measured=z["integrated_process_force_dyn_cm2"][0]@z["slab_normal"]
    d["analytic_force_error"]=err(ref,measured);need(d["analytic_force_error"]<2e-13,"pure absorption tilted normal")
    need(np.count_nonzero(z["layer_pressure_tensor_dyn_cm2"][...,0,1])>0,"rotated off diagonal")
    c["tilted_absorption"]=d
    # Pure scattering, mixed true absorption and independent emission:
    # exact continuous two-stream solutions with different depths.
    for name,a,s,em in [("conservative_thomson",0.,1.55,0.),("mixed_thomson",.47,.91,.29)]:
        errors=[]
        for n in (16,64,128):
            p=path_fixture(n);z=electron(p,EnergyGrid([15,30]),a,s,em,[1.3],[.23],lib=lib,order=2)
            errors.append(check_bvp(z,[a],[s],np.ones((1,1)),np.zeros((1,1)),[em],[1.3],[.23],[1.]))
        d=diagnostics(z);d["bvp_error"]=errors[-1];d["bvp_refinement_errors"]=errors;d["layers"]=[16,64,128]
        need(errors[-1]<2e-5 and errors[0]>errors[1]>errors[2],"two stream force convergence")
        need(d["process_normal_force"][1]>0,"scattering momentum")
        if a==0:need(d["process_normal_force"][0]==0 and np.all(z["transport"]["integrated_true_absorption"]==0),"elastic scattering no absorption")
        c[name]=d
    z=resonance(lib);d=diagnostics(z);force=np.array(d["process_normal_force"])
    d["albedo_partition_error"]=abs(force[2]/(force[0]+force[2])-.63)
    need(d["albedo_partition_error"]<1e-13 and force[2]>0,"CRD process partition")
    c["isolated_line_crd"]=d
    # New asymmetric two-sided noncoherent exact coupled BVPs.
    for up in (False,True):
        k=kernels(up);a=[.12,.54,.83];s=[.71,.33,1.19];em=[.08,.03,.14];l=[3.1,.2,.12] if up else [.7,.2,1.1];r=[.15,.32,.06]
        errors=[]
        for n in (16,64,128):
            p=path_fixture(n);z=redistribute(p,k,a,s,em,l,r,lib=lib,order=2)
            errors.append(check_bvp(z,a,s,k.scatter,k.reprocess,em,l,r,k.representative_eV*EV_ERG))
        d=diagnostics(z);d["bvp_error"]=errors[-1];d["bvp_refinement_errors"]=errors;d["layers"]=[16,64,128]
        need(errors[-1]<2e-5 and errors[0]>errors[1]>errors[2],"noncoherent BVP convergence")
        d["signed_scatter_energy_exchange"]=float(z["transport"]["scattering_exchange_energy_flux"].sum())
        need(d["process_normal_force"][3]>0 and d["process_normal_force"][4:]==[0,0],"prescribed process partition")
        need((d["signed_scatter_energy_exchange"]<0)==up,"signed reservoir exchange")
        c["prescribed_reservoir" if up else "passive_cascade"]=d
    # Symmetry, reversed ray and exact dark/vacuum limits.
    p=path_fixture(5);k=kernels()
    z=redistribute(p,k,[.2,.4,.9],.56,.22,[1,.3,.5],[1,.3,.5],lib=lib,order=12)
    d=diagnostics(z);scale=float(np.sum(z["face_normal_pressure_dyn_cm2"][0]))
    d["symmetric_force_residual"]=abs(z["total_normal_force_dyn_cm2"])/scale
    need(d["symmetric_force_residual"]<2e-10,"symmetric force")
    c["symmetric_illumination"]=d
    z=redistribute(p,k,.35,.67,.1,[.5,.8,1.2],[.1,.2,.3],lib=lib)
    zr=redistribute(path_fixture(5,reverse=True),k,.35,.67,.1,[.5,.8,1.2],[.1,.2,.3],lib=lib)
    d=diagnostics(zr);d["orientation_error"]=err(zr["total_integrated_force_dyn_cm2"],-z["total_integrated_force_dyn_cm2"])
    need(d["orientation_error"]<2e-13,"ray reversal")
    c["reversed_normal"]=d
    z=redistribute(p,k,0,0,.3,[0,0,0],[0,0,0],lib=lib)
    d=diagnostics(z);need(np.all(z["force_density_dyn_cm3"]==0),"vacuum emission recoil")
    c["emitting_vacuum"]=d
    # Angular convergence against continuous analytic hemisphere integral.
    a=.073;truth=2*np.pi/C_CM_S*quad(lambda m:m*m*(-np.expm1(-a/m)),0,1,epsabs=1e-13)[0]
    rows=[]
    for o in (8,16,32,64):
        z=electron(p,EnergyGrid([10,20]),a,0,0,[1],[0],lib=lib,order=o)
        rows.append(dict(order=o,error=abs(z["total_normal_force_dyn_cm2"]/truth-1),**diagnostics(z)))
    need(rows[-1]["error"]<5e-5 and rows[-1]["error"]<rows[0]["error"],"angular force convergence")
    c["angular_continuum"]=dict(rows=rows,analytic_normal_force_dyn_cm2=truth,gate=5e-5)
    return c

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--report",type=Path,required=True);ap.add_argument("--library",type=Path,required=True);a=ap.parse_args();lib=str(a.library.resolve());start=time.monotonic()
    prior=ROOT/"frozen-references/v0.6.13-M12.13.4"
    for k,v in json.loads((prior/"SHA256SUMS.json").read_text()).items():need(sha(prior/k)==v,"prior receipt identity")
    c=campaign(lib)
    for k,v in c.items():print("PASS_FORCE_"+k.upper(),json.dumps(v,allow_nan=False),flush=True)
    r=dict(status="PASS_M12135_SCOPED_STATIC_FORCE",scope="static slab moments and signed process-resolved force, no hydro backreaction",
      prior_acceptance_sha256=sha(prior/"ACCEPTANCE.json"),library_sha256=sha(lib),prior_science_repeated=False,native_build_repeated=False,cases=c,elapsed_seconds=time.monotonic()-start)
    a.report.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n");print(r["status"])
if __name__=="__main__":main()
