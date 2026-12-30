#!/usr/bin/env python3
"""New manufactured noncoherent reprocessing and PIE moment interface gates."""
import argparse,hashlib,json,time
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from chianti_tools.rt import (LeafMesh,LeafIndex,Ray,trace_ray,CellField,EnergyGrid,
    IonLayout,RedistributionKernel,frequency_redistribution_slab,assess_redistribution_pie)
from chianti_tools.rt.spectral import SpectralKernels
from chianti_tools.rt.sed import EV_ERG
ROOT=Path(__file__).resolve().parents[2]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def need(x,msg):
    if not x:raise ValueError(msg)
def fixture(n=3,*,a=.25,s=.5,em=0.,exchange="passive",kernel=None):
    mesh=LeafMesh.uniform([0,0,0],[1e12,1,1],[n,1,1])
    p=trace_ray(LeafIndex(mesh),Ray([0,.5,.5],[1,0,0],1e12))
    if kernel is None:
        g=EnergyGrid([5,15,25,35]);e=np.array([10.,20.,30.])
        K=np.array([[1.,.3,.2],[0.,.7,.6],[0.,0.,.2]])
        if exchange=="prescribed_reservoir":K[:,0]=[.5,.5,0]
        Y=np.array([[0.,1.,2.],[0.,0.,.25],[0.,0.,0.]])
        kernel=RedistributionKernel(g,e,K,Y,exchange,"manufactured downscatter and cascade")
    ng=len(kernel.representative_eV)
    def field(x):return CellField(mesh,np.broadcast_to(np.asarray(x,float),(n,ng))/1e12)
    return p,kernel,field(a),field(s),field(em)
def run(f,*,l=None,r=None,order=8,lib=None,**kw):
    p,k,a,s,em=f;ng=len(k.representative_eV)
    if l is None:l=np.r_[np.zeros(ng-1),1.]
    if r is None:r=np.zeros(ng)
    return frequency_redistribution_slab(p,k,left_photon_intensity=l,right_photon_intensity=r,
        static_frame=True,true_absorption=a,scattering=s,intrinsic_emission=em,order=order,
        backend="native" if lib else "reference",library=lib,threads=2 if lib else 1,**kw)

def dense(f,l,r,order):
    """Direct independent n*ng source-response matrix (no source iteration)."""
    p,k,a,s,em=f;n=len(p.rows);g=len(k.representative_eV);mu,w=leggauss(order)
    aa=a.values[p.rows];ss=s.values[p.rows];kk=aa+ss;ds=p.length_cm
    def sweep(src,boundary):
        faces=np.zeros((order,n+1,g));avg=np.zeros((order,n,g))
        for j,m in enumerate(mu):
            x=((l if m>0 else r) if boundary else np.zeros(g)).copy()
            faces[j,0 if m>0 else n]=x
            for i in range(n) if m>0 else range(n-1,-1,-1):
                d=ds[i]/abs(m);t=kk[i]*d
                tr=np.exp(-t);phi=np.divide(-np.expm1(-t),t,out=np.ones_like(t),where=t>0)
                beta=np.empty_like(t);q=t<1e-4
                beta[q]=.5-t[q]/6+t[q]**2/24-t[q]**3/120
                beta[~q]=(1-phi[~q])/t[~q]
                avg[j,i]=x*phi+src[i]*d*beta
                x=x*tr+src[i]*d*phi;faces[j,i+1 if m>0 else i]=x
        J=np.einsum("a,aig->ig",w/2,avg)
        # Explicit sums, not the production matrix operation.
        out=np.zeros_like(J)
        for i in range(n):
            for j in range(g):
                out[i,j]=sum(J[i,h]*(aa[i,h]*k.reprocess[j,h]+ss[i,h]*k.scatter[j,h]) for h in range(g))
        return out,avg,faces
    b=sweep(np.zeros((n,g)),True)[0]+em.values[p.rows]/(4*np.pi)
    mat=np.eye(n*g)
    # Scale basis by constant 1/cm to keep test intensity well-conditioned.
    for j in range(n*g):
        z=np.zeros(n*g);z[j]=1e-12
        mat[:,j]-=sweep(z.reshape(n,g),False)[0].ravel()/1e-12
    q=np.linalg.solve(mat,b.ravel()).reshape(n,g)
    return sweep(q,True)[1:]

def budget(z):
    ein=float(z["incoming_energy_flux"].sum()+z["intrinsic_emitted_energy_flux"].sum())
    pn=float(z["incoming_photon_flux"].sum()+z["intrinsic_emitted_photon_flux"].sum())
    out={k:float(z[v].sum()/ein) for k,v in [
       ("left","left_escape_energy_flux"),("right","right_escape_energy_flux"),("absorption","true_absorbed_energy_flux"),("intrinsic","intrinsic_emitted_energy_flux"),("reprocessed","reprocessed_emitted_energy_flux"),("scatter_in","scattering_removed_energy_flux"),("scatter_out","scattering_emitted_energy_flux"),("retained","absorption_retained_energy_flux"),("scatter_exchange","scattering_exchange_energy_flux")]}
    out.update(photons_out=float((z["left_escape_photon_flux"].sum()+z["right_escape_photon_flux"].sum())/pn),max_depth=float(max(z["normal_tau"])),iterations=z["iterations"],source_residual=z["source_residual"],
      global_photon=z["relative_global_photon_closure"],local_photon=float(max(z["relative_local_photon_closure"])),global_energy=z["relative_global_energy_closure"],local_energy=float(max(z["relative_local_energy_closure"])),external_energy=z["relative_external_energy_closure"],external_photon=z["relative_external_photon_closure"],scatter_photon=float(max(z["relative_scatter_photon_closure"])))
    return out

def smooth(n,o,ng,lib):
    g=EnergyGrid(np.linspace(5.,45.,ng+1));e=(g.edges_eV[:-1]+g.edges_eV[1:])/2
    lo=e<15;hi=e>=25
    prob=np.where(lo,np.diff(g.edges_eV)/10,0.)
    K=np.eye(ng);K[:,hi]=.5*K[:,hi]+.5*prob[:,None]
    Y=np.zeros((ng,ng));Y[:,hi]=1.5*prob[:,None]
    k=RedistributionKernel(g,e,K,Y,"passive","smooth manufactured bounded downconversion")
    f=fixture(n,a=(.08+.4*(e/45)**2),s=(.15+.5*e/45),em=.1*np.diff(g.edges_eV)/40,kernel=k)
    l=np.where(hi,np.diff(g.edges_eV)/20,0.)
    return budget(run(f,l=l,order=o,lib=lib))

def main():
    p=argparse.ArgumentParser();p.add_argument("--report",type=Path,required=True);p.add_argument("--library",type=Path,required=True);a=p.parse_args();start=time.monotonic();lib=str(a.library.resolve())
    prior=ROOT/"frozen-references/v0.6.13-M12.13.3"
    for k,v in json.loads((prior/"SHA256SUMS.json").read_text()).items():need(sha(prior/k)==v,"predecessor identity")
    c={}
    # Mixed nonuniform slab, two-sided illumination, intrinsic emission.
    f=fixture(a=np.array([[.1,.4,.2],[.2,.2,.8],[.3,.7,.5]]),s=np.array([[.1],[.6],[.2]]),em=[.1,.2,.3])
    l=np.array([.2,.3,1.]);r=np.array([.1,.1,.3])
    z=run(f,l=l,r=r,lib=lib);x,y=dense(f,l,r,8)
    err=float(max(np.max(abs(x-z["layer_average_photon_intensity"])),np.max(abs(y-z["face_photon_intensity"]))))
    need(err<2e-10,"dense mixed reference");c["mixed_dense"]=dict(**budget(z),max_absolute_intensity_error=err);print("PASS_MIXED_DENSE",err,flush=True)
    # Thicker mixed slab checks the same independent response method at a
    # different depth and angular order.
    f2=fixture(5,a=[.7,1.2,1.6],s=[2.2,1.5,2.4],em=[.1,.0,.2])
    z2=run(f2,l=l,r=r,order=16,lib=lib);x,y=dense(f2,l,r,16)
    err=float(max(np.max(abs(x-z2["layer_average_photon_intensity"])),np.max(abs(y-z2["face_photon_intensity"]))))
    need(err<2e-10,"thicker dense mixed reference");c["thicker_dense"]=dict(**budget(z2),max_absolute_intensity_error=err);print("PASS_THICKER_DENSE",err,flush=True)
    # Pure intrinsic emitting vacuum, exact angle-integrated photon escape.
    f=fixture(a=0,s=0,em=[.1,.2,.3]);z=run(f,l=[0,0,0],lib=lib)
    err=float(max(np.max(abs(z["left_escape_photon_flux"]-.5*z["intrinsic_emitted_photon_flux"].sum(0))),np.max(abs(z["right_escape_photon_flux"]-.5*z["intrinsic_emitted_photon_flux"].sum(0)))))
    need(err<1e-12,"intrinsic vacuum");c["vacuum_emission"]=dict(**budget(z),max_absolute_flux_error=err);print("PASS_VACUUM_EMISSION",err,flush=True)
    # One-way downshift 30->10 eV, no absorption. Photon number conserved,
    # scattering energy exchange equals 20 eV times number downshifted.
    grid=EnergyGrid([5,15,25,35]);e=np.array([10.,20.,30.]);K=np.eye(3);K[:,2]=[1,0,0]
    k=RedistributionKernel(grid,e,K,np.zeros((3,3)),"passive","one-way scatter")
    f=fixture(a=0,s=[0,0,1.],kernel=k);z=run(f,lib=lib)
    conv=float(z["scattering_removed_photon_flux"][:,2].sum())
    err=abs(float(z["scattering_exchange_energy_flux"].sum())/(20*EV_ERG*conv)-1)
    need(err<1e-12 and abs(budget(z)["photons_out"]-1)<5e-9,"downshift")
    c["downscatter"]=dict(**budget(z),exchange_relative_error=err);print("PASS_DOWNSCATTER",err,flush=True)
    # 30->2 x 10-eV reprocessed photon cascade; 10 eV retained per absorbed photon.
    Y=np.zeros((3,3));Y[0,2]=2
    k=RedistributionKernel(grid,e,np.eye(3),Y,"passive","two-photon cascade")
    f=fixture(a=[0,0,1],s=0,kernel=k);z=run(f,lib=lib)
    absorbed=float(z["true_absorbed_photon_flux"][:,2].sum())
    err=max(abs(float(z["reprocessed_emitted_photon_flux"].sum())/absorbed-2),abs(float(z["absorption_retained_energy_flux"].sum())/(10*EV_ERG*absorbed)-1))
    need(err<1e-12 and budget(z)["photons_out"]>1,"cascade")
    c["cascade"]=dict(**budget(z),yield_and_energy_relative_error=err);print("PASS_CASCADE",err,flush=True)
    # Explicit reservoir upscattering 10->30; negative material exchange.
    K=np.eye(3);K[:,0]=[0,0,1];k=RedistributionKernel(grid,e,K,np.zeros((3,3)),"prescribed_reservoir","externally supplied energy")
    f=fixture(a=0,s=[.7,0,0],kernel=k);z=run(f,l=[1,0,0],lib=lib)
    err=abs(float(z["scattering_exchange_energy_flux"].sum())/(-20*EV_ERG*z["scattering_removed_photon_flux"][:,0].sum())-1)
    need(err<1e-12 and budget(z)["scatter_exchange"]<0,"reservoir exchange")
    c["upscatter_reservoir"]=dict(**budget(z),exchange_relative_error=err);print("PASS_RESERVOIR",err,flush=True)
    # One-way PIE assessment: upshift into ionizing bin; threshold edge at 15 eV.
    grid=EnergyGrid([5,15,25,35]);sig=np.array([[0.,2e-18,1e-18],[0.,0.,0.]])
    mid=np.sqrt(grid.edges_eV[:-1]*grid.edges_eV[1:]);ex=sig*np.maximum(mid-15,0)*EV_ERG
    kernels=SpectralKernels(IonLayout((1,)),grid,sig,ex,"subshell")
    bridge=assess_redistribution_pie(z,kernels,library=lib)
    q=4*np.pi*z["mean_photon_intensity"];expected=q@sig.T
    h=(q*np.maximum(e-15,0)*EV_ERG)@sig.T
    err=max(float(np.max(abs(bridge["gamma_s"]-expected))/np.max(expected)),float(np.max(abs(bridge["primary_excess_erg_s_per_ion"]-h))/np.max(h)))
    need(err<1e-12 and np.all(expected[:,0]>0) and not bridge["feedback_enabled"],"PIE one-way moments")
    direct=run(fixture(a=0,s=0,kernel=k),l=[1,0,0],lib=lib)
    before=assess_redistribution_pie(direct,kernels,library=lib)
    need(np.all(before["gamma_s"]==0),"below-threshold direct baseline")
    c["pie_moments"]=dict(relative_rate_excess_error=err,max_gamma_s=float(np.max(expected)),max_primary_excess=float(np.max(h)),feedback_enabled=False,below_threshold_only_direct_gamma_s=float(np.max(before["gamma_s"])))
    print("PASS_PIE_MOMENTS",err,flush=True)
    # Independent spatial, angular, frequency quadrature refinements.
    for name,settings,gate in [
        ("spatial",[(8,32,32),(16,32,32),(32,32,32)],.001),
        ("angular",[(16,16,32),(16,32,32),(16,64,32)],.005),
        ("frequency",[(16,32,16),(16,32,32),(16,32,64)],.001)]:
        rows=[smooth(*s,lib) for s in settings]
        keys=("left","right","absorption","reprocessed","scatter_in","scatter_out","retained","scatter_exchange","photons_out")
        changes=[max(abs(a[k]-b[k]) for k in keys) for a,b in zip(rows,rows[1:])]
        print("CHECK_CONVERGENCE",name,changes,flush=True)
        need(changes[-1]<=gate and changes[-1]<changes[0],"convergence "+name)
        c[name]=dict(settings=settings,rows=rows,changes=changes,gate=gate)
    report=dict(status="PASS_M12134_PRESCRIBED_NONCOHERENT_ENERGY",scope="prescribed static group noncoherent scattering and passive reprocessing; energy reservoir ledger; one-way PIE primary diagnostics only",
        prior_acceptance_sha256=sha(prior/"ACCEPTANCE.json"),library_sha256=sha(lib),prior_science_repeated=False,cases=c,elapsed_seconds=time.monotonic()-start)
    a.report.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n");print(report["status"])
if __name__=="__main__":main()
