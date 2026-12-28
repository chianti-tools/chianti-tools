"""M12.13.4: prescribed static finite-group noncoherent transfer.

Photon-number transport at explicit representative energies. Separate true
absorption, externally prescribed intrinsic emission, reprocessing yields and
photon-conserving scattering. Energy exchange is a signed material/reservoir
ledger, NOT a heat or ionization model. No atomic yield inference, physical
Compton kernel, moving media, or coupled PIE iteration.
"""
from dataclasses import dataclass
import numpy as np
from .energy import EnergyGrid
from .sed import EV_ERG
from .state import RadiationField
from .amr_geometry import _readonly
from .amr_rays import RayPath
from .amr_transfer import CellField
from .amr_scattering import angular_quadrature,_factors,TWOPI
from .resonant_scattering import _int

CLOSURE_TOL=5e-9
MAX_GROUPS=512
MAX_DEPTH=10.
SCOPE="prescribed static isotropic finite-group redistribution and passive reprocessing; no thermal/PIE feedback"

@dataclass(frozen=True,eq=False)
class RedistributionKernel:
    """Common material kernels on exact group ordering; rows out, columns in.

    Scatter is a probability with one outgoing photon per interaction.
    Reprocess is the expected number of outgoing photons per true absorption
    (may exceed one for cascades). The latter is passive per input column.
    Up-scattering requires explicit external reservoir declaration, not a
    solved electron/thermal distribution. No physical rates are inferred.
    """
    grid: EnergyGrid
    representative_eV: np.ndarray
    scatter: np.ndarray
    reprocess: np.ndarray
    exchange_model: str
    provenance: str

    def __post_init__(self):
        if not isinstance(self.grid,EnergyGrid) or not isinstance(self.provenance,str) or not self.provenance.strip():
            raise ValueError("grid and kernel provenance required")
        if self.exchange_model not in ("passive","prescribed_reservoir"):
            raise ValueError("explicit passive or prescribed_reservoir exchange model required")
        e=self.grid.edges_eV;g=len(e)-1
        if g>MAX_GROUPS:raise ValueError("group cap exceeded")
        x=np.asarray(self.representative_eV,float)
        s=np.asarray(self.scatter,float);r=np.asarray(self.reprocess,float)
        if x.shape!=(g,) or not np.isfinite(x).all() or np.any(x<e[:-1]) or np.any(x>e[1:]) or np.any(np.diff(x)<=0):
            raise ValueError("ordered representative energies within groups required")
        if s.shape!=(g,g) or r.shape!=(g,g) or not np.isfinite(s).all() or not np.isfinite(r).all() or np.any(s<0) or np.any(r<0):
            raise ValueError("nonnegative square yield matrices required")
        n=s.sum(axis=0)
        if not np.isfinite(n).all() or np.any(abs(n-1)>1e-13):
            raise ValueError("scatter columns must preserve one photon")
        s=s/n # only binary64 normalization of checked probabilities
        upward=x[:,None]>x[None,:]
        if self.exchange_model=="passive" and np.any(s[upward]>0):
            raise ValueError("up-scattering requires prescribed reservoir")
        with np.errstate(over="ignore",invalid="ignore"):
            re=r.T@x
        if not np.isfinite(re).all() or np.any(re>x*(1+1e-13)) or np.any(r[upward]>0):
            raise ValueError("passive reprocessing cannot create energy")
        object.__setattr__(self,"representative_eV",_readonly(x))
        object.__setattr__(self,"scatter",_readonly(s))
        object.__setattr__(self,"reprocess",_readonly(r))

def frequency_redistribution_slab(path,kernel,*,left_photon_intensity,right_photon_intensity,
        static_frame,true_absorption=None,scattering=None,intrinsic_emission=None,
        order=8,tolerance=1e-12,max_iterations=10000,max_bytes=128*1024**2,
        backend="reference",library=None,threads=1):
    """Plane-parallel scalar transfer with fixed coefficients and kernels.

    Boundary inputs [photons cm^-2 s^-1 sr^-1 group^-1] per inward
    hemisphere. Absorption/scattering CellFields [cm^-1]; intrinsic emission
    CellField [photons cm^-3 s^-1 group^-1], summed over solid angle.
    All returned interaction and emission budgets integrate over layer depth
    per slab area. No spontaneous source inferred from destruction.
    Incomplete support raises for the entire coupled window.
    """
    if static_frame is not True:raise ValueError("explicit static-frame declaration required")
    if not isinstance(path,RayPath) or not len(path.rows) or not isinstance(kernel,RedistributionKernel):
        raise ValueError("nonempty path and declared redistribution kernel required")
    if backend not in ("reference","native"):raise ValueError("backend")
    o=_int(order,2,64,"even angular order 2..64 required")
    if o%2:raise ValueError("even angular order required")
    lim=_int(max_iterations,1,2**31-1,"iteration limit")
    cap=_int(max_bytes,1,2**63-1,"memory budget")
    if not np.isfinite(tolerance) or not 0<tolerance<=1e-10:raise ValueError("source tolerance")
    e=kernel.representative_eV;eg=e*EV_ERG;g=len(e);n=len(path.rows);ds=path.length_cm
    if 8*(40*o*(n+1)*g+8*g*g)>cap:raise ValueError("slab memory budget exceeded")
    def field(f,name):
        if f is None:return np.zeros((n,g))
        if not isinstance(f,CellField) or f.mesh is not path.mesh or f.values.shape[1]!=g:
            raise ValueError(name+" mesh/group mismatch")
        if not f.supported[path.rows].all():raise ValueError(name+" incomplete coupled window")
        return f.values[path.rows]
    a=field(true_absorption,"absorption");s=field(scattering,"scattering");em=field(intrinsic_emission,"emission")
    k=a+s; tau=(k*ds[:,None]).sum(axis=0)
    if not np.isfinite(tau).all() or np.max(tau)>MAX_DEPTH:raise ValueError("normal depth exceeds scoped limit")
    def bnd(x):
        x=np.asarray(x,float)
        if x.shape!=(g,) or not np.isfinite(x).all() or np.any(x<0):raise ValueError("boundary photon vector")
        return x
    l,r=bnd(left_photon_intensity),bnd(right_photon_intensity)
    mu,w,_=angular_quadrature(o,"isotropic");pos=mu>0
    L=np.ascontiguousarray(pos[:,None]*l);R=np.ascontiguousarray((~pos)[:,None]*r)
    d=ds[None,:,None]/abs(mu[:,None,None]);t=d*k[None]
    if not np.isfinite(t).all() or np.any((k[None]>0)&(t==0)):raise ValueError("nonrepresentable slant depth")
    att,phi,beta=_factors(t);faces=np.zeros((o,n+1,g));avg=np.zeros((o,n,g))
    if backend=="native":
        from .amr_fused import NativeSlabSweep
        native=NativeSlabSweep(mu,d,t,att,phi,beta,L,R,library=library,threads=threads)
        def sweep(q):native.sweep(q,faces,avg)
    else:
        def sweep(q):
            for j in range(o):
                cur=(L[j] if pos[j] else R[j]).copy()
                faces[j,0 if pos[j] else n]=cur
                for i in range(n) if pos[j] else range(n-1,-1,-1):
                    v=q[j,i]*d[j,i]
                    avg[j,i]=cur*phi[j,i]+v*beta[j,i]
                    cur=cur*att[j,i]+v*phi[j,i]
                    faces[j,i+1 if pos[j] else i]=cur
    j0=em/(2*TWOPI);source=j0.copy()
    for iteration in range(1,lim+1):
        sweep(np.ascontiguousarray(np.broadcast_to(source,(o,n,g))))
        J=np.einsum("a,aig->ig",w/2,avg)
        A=a*J;S=s*J
        new=j0+A@kernel.reprocess.T+S@kernel.scatter.T
        if not np.isfinite(new).all() or not np.isfinite(faces).all() or not np.isfinite(avg).all():raise ArithmeticError("nonfinite redistribution")
        scale=max(float(np.max(new)),float(np.max(source)),np.finfo(float).tiny)
        residual=float(np.max(abs(new-source))/scale)
        if residual<=tolerance:break
        source=new
    else:raise RuntimeError("redistribution source failed to converge; no partial solution accepted")
    flux=TWOPI*np.einsum("a,aig->ig",w*mu,faces)
    unsigned=TWOPI*np.einsum("a,aig->ig",w*abs(mu),faces)
    inc=TWOPI*np.sum(w[pos]*mu[pos])*(l+r)
    le=-TWOPI*np.einsum("a,ag->g",w[~pos]*mu[~pos],faces[~pos,0])
    re=TWOPI*np.einsum("a,ag->g",w[pos]*mu[pos],faces[pos,-1])
    absorbed=2*TWOPI*A*ds[:,None];scattered=2*TWOPI*S*ds[:,None]
    intrinsic=em*ds[:,None]
    rep=absorbed@kernel.reprocess.T;sc_out=scattered@kernel.scatter.T
    # Energy difference by input/output groups; no automatic heat assignment.
    absorption_retained=absorbed@eg-rep@eg
    scatter_exchange=scattered@eg-sc_out@eg
    net_exchange=absorption_retained+scatter_exchange
    local=flux[:-1]-flux[1:]+intrinsic+rep+sc_out-absorbed-scattered
    global_group=inc+np.sum(intrinsic+rep+sc_out-absorbed-scattered,axis=0)-le-re
    local_e=local@eg
    global_e=float(inc@eg+np.sum(intrinsic@eg)-le@eg-re@eg-np.sum(net_exchange))
    ls=unsigned[:-1]+unsigned[1:]+intrinsic+rep+sc_out+absorbed+scattered
    gs=inc+le+re+np.sum(intrinsic+rep+sc_out+absorbed+scattered,axis=0)
    def scaled(err,den):
        return np.divide(abs(err),den,out=np.where(err==0,0.,np.inf),where=den>0)
    lp=scaled(np.sum(abs(local),axis=1),np.sum(ls,axis=1))
    gp=float(scaled(np.sum(abs(global_group)),np.sum(gs)))
    el=scaled(local_e,ls@eg)
    ge=float(scaled(global_e,gs@eg))
    # Additional external boundary energy check, not diluted by cycling.
    # Upscatter reservoir supply is included only when the ledger is negative.
    external_scale=float(inc@eg+np.sum(intrinsic@eg)+np.sum(np.maximum(-scatter_exchange,0.)))
    ext=float(scaled(global_e,external_scale))
    external_photon=float(scaled(np.sum(global_group),np.sum(inc)+np.sum(intrinsic)+np.sum(rep)+np.sum(absorbed)))
    scatter_number=scaled(scattered.sum(1)-sc_out.sum(1),scattered.sum(1)+sc_out.sum(1))
    diagnostics=[lp,gp,el,ge,ext,external_photon,scatter_number]
    if any(not np.isfinite(x).all() or np.max(x)>CLOSURE_TOL for x in diagnostics):raise ArithmeticError("photon/energy ledger closure failed")
    if not all(np.isfinite(x).all() for x in (inc,le,re,absorbed,scattered,intrinsic,rep,sc_out,net_exchange)):
        raise ArithmeticError("nonfinite redistribution ledger")
    return dict(scope=SCOPE,grid_edges_eV=kernel.grid.edges_eV.copy(),representative_eV=e.copy(),path_rows=path.rows.copy(),path_leaf_ids=path.ids.copy(),path_length_cm=ds.copy(),
        exchange_model=kernel.exchange_model,kernel_provenance=kernel.provenance,mu=mu,weights=w,
        iterations=iteration,source_residual=residual,normal_tau=tau,
        face_photon_intensity=faces,layer_average_photon_intensity=avg,mean_photon_intensity=J,
        incoming_photon_flux=inc,left_escape_photon_flux=le,right_escape_photon_flux=re,
        intrinsic_emitted_photon_flux=intrinsic,true_absorbed_photon_flux=absorbed,
        scattering_removed_photon_flux=scattered,scattering_emitted_photon_flux=sc_out,
        reprocessed_emitted_photon_flux=rep,
        intrinsic_emitted_energy_flux=intrinsic*eg,true_absorbed_energy_flux=absorbed*eg,
        scattering_removed_energy_flux=scattered*eg,scattering_emitted_energy_flux=sc_out*eg,
        reprocessed_emitted_energy_flux=rep*eg,
        incoming_energy_flux=inc*eg,left_escape_energy_flux=le*eg,right_escape_energy_flux=re*eg,
        absorption_retained_energy_flux=absorption_retained,scattering_exchange_energy_flux=scatter_exchange,
        material_reservoir_exchange_energy_flux=net_exchange,energy_exchange_is_heat=False,
        local_group_photon_closure=local,global_group_photon_closure=global_group,
        global_energy_closure=global_e,relative_local_photon_closure=lp,relative_global_photon_closure=gp,
        relative_local_energy_closure=el,relative_global_energy_closure=ge,relative_external_energy_closure=ext,
        relative_scatter_photon_closure=scatter_number,relative_external_photon_closure=external_photon)

def redistribution_radiation_field(result):
    """One-way layer-average scalar moments, NOT net flux or a full AMR field.

    Caller must retain path row/leaf identity; no automatic mapping of layers
    to cells or replacement of the accepted radial/AMR PIE radiation solver.
    """
    if result.get("scope")!=SCOPE:raise ValueError("qualified redistribution result required")
    e=np.asarray(result["representative_eV"])
    q=2*TWOPI*np.asarray(result["mean_photon_intensity"])
    return RadiationField(result["grid_edges_eV"],q,q*e*EV_ERG)

def assess_redistribution_pie(result,kernels,*,library=None,threads=1):
    """Evaluate existing primary photoionization/excess kernels on slab moments.

    No ionic state changes, Auger/secondary rates, recombination emissivity
    update, or thermal iteration. Cross sections are supplied/qualified by
    caller. A matching grid alone does not establish physical completeness.
    """
    from .spectral import SpectralKernels
    if not isinstance(kernels,SpectralKernels):raise TypeError("SpectralKernels required")
    field=redistribution_radiation_field(result)
    gamma,excess=kernels.rates(field,library=library,threads=threads)
    return dict(status="ONE_WAY_PRIMARY_DIAGNOSTICS_ONLY",field=field,
        path_rows=np.asarray(result["path_rows"]).copy(),path_leaf_ids=np.asarray(result["path_leaf_ids"]).copy(),
        gamma_s=gamma,primary_excess_erg_s_per_ion=excess,feedback_enabled=False)
