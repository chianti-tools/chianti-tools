"""M12.9.5 advanced direct extinction and static plane-parallel scattering.

No change to qualified atomic kernels. Energy group intensities are integrated
over energy. The column solver is an infinite plane-parallel representation of
a supplied AMR ray, not global multidimensional diffuse transfer.
"""
from dataclasses import dataclass
import operator
import numpy as np
from scipy.special import wofz
from numpy.polynomial.legendre import leggauss
from .amr_geometry import _readonly
from .amr_rays import RayPath
from .amr_transfer import CellField
from .amr_spectral import (DopplerLine, FixedIonicState, C_CM_S, H_EV_S, SIGMA_NU)
from .energy import EnergyGrid
from .radial_opacity import PreparedIonicOpacity
from .state import PlasmaState
from .compton import SIGMA_T

MEC2_EV=510998.95
KB_EV_K=8.617333262145e-5
FOURPI=4*np.pi
TWOPI=2*np.pi
PROCESSES=("true_absorption","electron_scattering","resonant_scattering")


@dataclass(frozen=True)
class VoigtLine:
    """Qualified transition/populations with supplied damping [s^-1].

    Gamma is the total Lorentz damping rate (frequency HWHM Gamma/4pi).
    Albedo is an explicit probability of same-group re-emission versus true
    destruction; not an automatically derived collisional branching ratio.
    """
    line: DopplerLine
    damping_s: float
    scattering_albedo: float
    provenance: str

    def __post_init__(self):
        if not isinstance(self.line,DopplerLine) or not self.provenance:
            raise ValueError("qualified DopplerLine and damping provenance required")
        if not np.isfinite(self.damping_s) or self.damping_s<0 or not np.isfinite(self.scattering_albedo) or not 0<=self.scattering_albedo<=1:
            raise ValueError("invalid damping or scattering albedo")

    def opacity(self,path,grid,*,backend="reference",library=None,threads=1):
        """Group representative geometric midpoint Voigt extinction cm^-1.

        Require the existing Gaussian-core grid criterion. Lorentz wing
        convergence must also be checked by refining the observer grid.
        """
        if backend=='native':
            from .amr_fused import voigt_opacity_native
            return voigt_opacity_native(path,grid,self,library=library,threads=threads)
        if backend!='reference':raise ValueError('Voigt backend')
        ok,c,b,n=self.line._profile(path)
        e=grid.edges_eV;mid=np.sqrt(e[:-1])*np.sqrt(e[1:]);de=np.diff(e)
        out=np.zeros((len(path.rows),len(mid)))
        for i in np.flatnonzero(ok&(n>0)):
            band=(e[:-1]<c[i]+6*b[i])&(e[1:]>c[i]-6*b[i])
            if np.any(de[band]>b[i]/4*(1+1e-8)):
                raise ValueError("unresolved Voigt core: refine energy grid")
            a=H_EV_S*self.damping_s/(4*np.pi*b[i])
            x=(mid-c[i])/b[i]
            if not np.isfinite(a) or not np.isfinite(x).all():
                raise ValueError("nonrepresentable Voigt argument")
            out[i]=n[i]*self.line.transition.f_lu*SIGMA_NU*H_EV_S/(np.sqrt(np.pi)*b[i])*np.real(wofz(x+1j*a))
        if not np.isfinite(out).all() or (out<0).any():
            raise ValueError("invalid Voigt coefficient")
        return out,ok


@dataclass(frozen=True,eq=False)
class AdvancedOpacity:
    """Ordered path coefficients (process, segment, group), per-process mask."""
    path: RayPath
    grid: EnergyGrid
    coefficients_cm1: np.ndarray
    supported: np.ndarray
    provenance: tuple
    static_lines: bool = True

    def __post_init__(self):
        if not isinstance(self.path,RayPath) or not isinstance(self.grid,EnergyGrid):
            raise TypeError("RayPath and EnergyGrid required")
        shape=(3,len(self.path.rows),len(self.grid.edges_eV)-1)
        a=np.asarray(self.coefficients_cm1,float);ok=np.asarray(self.supported)
        if a.shape!=shape or ok.shape!=shape or ok.dtype.kind!="b" or not np.isfinite(a[ok]).all() or (a[ok]<0).any():
            raise ValueError("invalid path opacity/support")
        if not self.provenance or not isinstance(self.static_lines,(bool,np.bool_)):
            raise ValueError("opacity provenance and static-line flag required")
        object.__setattr__(self,"coefficients_cm1",_readonly(np.where(ok,a,np.nan)))
        object.__setattr__(self,"supported",_readonly(ok))


def _path_field(path,grid,field):
    shape=(len(path.rows),len(grid.edges_eV)-1)
    if field is None: return np.zeros(shape),np.ones(shape,bool)
    if not isinstance(field,CellField) or field.mesh is not path.mesh or field.values.shape[1]!=shape[1]:
        raise ValueError("field mesh/grid mismatch")
    ok=field.supported[path.rows]
    return np.where(ok,field.values[path.rows],0.),ok


def _subset(state,ix):
    s=state.plasma
    return PlasmaState(s.layout,s.temperature_K[ix],s.hydrogen_density_cm3[ix],
                       s.abundance_per_H,s.fractions[ix],s.temperature_origin)


def prepare_advanced_opacity(path,grid,*,state=None,prepared=None,
        true_absorption=None,include_thomson=False,lines=(),
        supplied_electron=None,supplied_resonance=None):
    """Build path-local extinction without recomputing ionic populations.

    User-supplied CellFields are additional explicitly modeled coefficients.
    Physical Thomson is from the fixed ionic state; supplied electron
    coefficient is instead an abstract test/externally qualified coefficient.
    Unsupported opacity remains unavailable; no silent transparent fallback.
    """
    if not isinstance(path,RayPath) or not isinstance(grid,EnergyGrid):
        raise TypeError("RayPath and EnergyGrid required")
    if state is not None and (not isinstance(state,FixedIonicState) or state.mesh is not path.mesh):
        raise ValueError("state/path mesh mismatch")
    if not isinstance(include_thomson,(bool,np.bool_)):raise ValueError("include_thomson must be boolean")
    if include_thomson and supplied_electron is not None:
        raise ValueError("duplicate physical/supplied electron scattering")
    a,ao=_path_field(path,grid,true_absorption);e,eo=_path_field(path,grid,supplied_electron);r,ro=_path_field(path,grid,supplied_resonance)
    rows=path.rows
    provenance=["explicit zero for omitted mechanisms; caller-supplied fields are declared scope"]
    if prepared is not None:
        if state is None or not isinstance(prepared,PreparedIonicOpacity) or prepared.layout!=state.plasma.layout or not np.array_equal(prepared.grid.edges_eV,grid.edges_eV):
            raise ValueError("qualified opacity/state/grid mismatch")
        ok=state.supported[rows]
        if ok.any(): a[ok]+=prepared.opacity(_subset(state,rows[ok]),backend="numpy")
        ao&=ok[:,None];provenance.append(("Verner",prepared.source_sha256))
    if include_thomson:
        if state is None: raise ValueError("fixed ionic state required for Thomson")
        ok=state.supported[rows]
        st=_subset(state,rows[ok]) if ok.any() else None
        if st is not None:
            charges=np.concatenate([np.arange(z+1) for z in st.layout.atomic_numbers])
            abund=np.repeat(st.abundance_per_H,np.diff(st.layout.offsets))
            ne=st.hydrogen_density_cm3*(st.fractions@(charges*abund))
            active=ne>0
            # Conservative low-energy/cold-electron scope, not a universal
            # replacement for Compton scattering; fail instead of clipping.
            if active.any() and (grid.edges_eV[-1]>.01*MEC2_EV or np.any(KB_EV_K*st.temperature_K[active]>.01*MEC2_EV)):
                raise ValueError("outside elastic Thomson scope; Compton redistribution required")
            e[ok]+=ne[:,None]*SIGMA_T
        eo&=ok[:,None];provenance.append("charge-neutral fixed-state Thomson; sigma_T from accepted compton.py")
    static=True; seen=set()
    for v in lines:
        if not isinstance(v,VoigtLine):raise TypeError("VoigtLine required")
        l=v.line;t=l.transition
        key=(t.Z,t.q,t.lower,t.upper,t.wavelength_A)
        if key in seen:raise ValueError("duplicate Voigt transition")
        seen.add(key)
        k,ok=v.opacity(path,grid)
        if state is not None:
            s=state.plasma;both=ok&state.supported[rows]
            if t.Z is not None:
                stage=s.layout.stage_index(t.Z,t.q);ab=s.abundance_per_H[s.layout.atomic_numbers.index(t.Z)]
                ni=s.hydrogen_density_cm3[rows]*s.fractions[rows,stage]*ab
                if np.any((l.lower_cm3[rows][both]+l.upper_cm3[rows][both])>ni[both]*(1+1e-10)):
                    raise ValueError("line level populations exceed supplied ion density")
            ok=both
        static &= bool(np.all(l.velocity_cm_s[rows[ok]]==0))
        # Unknown albedo-split process only when that process is in scope.
        if v.scattering_albedo<1:
            a+=k*(1-v.scattering_albedo);ao&=ok[:,None]
        if v.scattering_albedo>0:
            r+=k*v.scattering_albedo;ro&=ok[:,None]
        provenance.append((t.provenance,v.provenance,v.damping_s,v.scattering_albedo))
    return AdvancedOpacity(path,grid,np.stack((a,e,r)),np.stack((ao,eo,ro)),tuple(provenance),static)


def _nonnegative(a,shape,name):
    x=np.asarray(a,float)
    if x.shape!=shape or not np.isfinite(x).all() or (x<0).any():
        raise ValueError("invalid "+name)
    return x


def direct_beam_force(opacity,incident_flux):
    """Uncollided pencil-beam budget and first-interaction force density.

    Incident spectrum is flux normal to the beam [erg s^-1 cm^-2 group^-1].
    Pure absorption is energy deposition, scattering removal is NOT heating.
    Force from removed beam momentum, valid for zero-first-moment phase
    functions; no force from diffuse radiation is included here.
    """
    if not isinstance(opacity,AdvancedOpacity):raise TypeError("AdvancedOpacity required")
    path=opacity.path;ds=path.length_cm;ng=len(opacity.grid.edges_eV)-1
    inc=_nonnegative(incident_flux,(ng,),"incident beam flux")
    k=np.where(opacity.supported,opacity.coefficients_cm1,0.)
    complete=opacity.supported.all(axis=(0,1))
    tau=k*ds[None,:,None];total=tau.sum(axis=0)
    if not np.isfinite(total).all() or np.any((k>0)&(tau==0)):raise ValueError("nonrepresentable optical depth")
    frac=np.divide(tau,total[None],out=np.zeros_like(tau),where=total[None]>0)
    cur=inc.copy();faces=[cur.copy()];loss=np.zeros_like(tau)
    for i in range(len(ds)):
        removed=cur*(-np.expm1(-total[i]))
        loss[:,i]=frac[:,i]*removed
        transmitted=cur*np.exp(-total[i])
        thick=(total[i]>700)&(cur>0)
        transmitted[thick]=np.exp(np.log(cur[thick])-total[i,thick])
        cur=transmitted;faces.append(cur.copy())
    loss[:,:,~complete]=np.nan;face=np.asarray(faces);face[:,~complete]=np.nan
    force=(loss/ds[None,:,None]/C_CM_S)[...,None]*path.ray.direction
    return dict(complete=complete,faces_erg_s_cm2=face,removed_erg_s_cm2=loss,
                force_density_dyn_cm3=force,absorbed_erg_s_cm2=loss[0],
                scattered_out_erg_s_cm2=loss[1:],
                closure_erg_s_cm2=np.where(complete,inc-face[-1]-loss.sum(axis=(0,1)),np.nan),
                missing_length_cm=(~opacity.supported*ds[None,:,None]).sum(axis=1),
                known_tau=tau.sum(axis=1))


def angular_quadrature(order,phase):
    """Azimuth-averaged normalized phase function on even Gauss-Legendre nodes.

    q(mu)=alpha_s/2 sum_j w_j P(mu,mu_j) I(mu_j); the weighted
    outgoing angular average of P is exactly one.
    """
    if isinstance(order,bool) or operator.index(order)!=order or order<2 or order>64 or order%2:
        raise ValueError("even angular order 2..64 required")
    mu,w=leggauss(order)
    if phase=="isotropic":p=np.ones((order,order))
    elif phase=="dipole":
        a=mu[:,None]**2;b=mu[None,:]**2
        p=.75*(1+a*b+.5*(1-a)*(1-b))
    else:raise ValueError("phase must be isotropic or dipole")
    if np.max(abs(w@p/2-1))>1e-13 or np.max(abs((w*mu)@p))>1e-13:
        raise ArithmeticError("phase quadrature normalization")
    return mu,w,p


def _factors(t):
    loss=-np.expm1(-t)
    phi=np.divide(loss,t,out=np.ones_like(t),where=t>0)
    beta=np.divide(1-phi,t,out=np.full_like(t,.5),where=t>0)
    s=t<1e-3;z=t[s]
    beta[s]=.5+z*(-1/6+z*(1/24+z*(-1/120+z/720)))
    return np.exp(-t),phi,beta


def solve_scattering_slab(opacity,*,left_intensity,right_intensity,
        emission_power=None,order=8,resonance_phase="isotropic",
        tolerance=1e-10,max_iterations=10000,max_bytes=512*1024**2,
        sweep_backend="reference",library=None,threads=1):
    """Static, elastic, discrete-ordinate plane-parallel multiple scattering.

    Each material segment is one homogeneous layer normal to the original ray.
    Boundaries are intensities per ordinate and energy group; only inward
    directions are used, outward entries must be zero. Isotropic spontaneous
    emission is angle-integrated erg/s/cm^3/group, not an intensity. Unknown
    groups stay NaN. No polarization, frequency redistribution, angular
    velocity dependence, or feedback on ion populations/temperature.
    """
    if not isinstance(opacity,AdvancedOpacity) or not opacity.static_lines:
        raise ValueError("static line opacity required for slab angular sweeps")
    if not np.isfinite(tolerance) or not 0<tolerance<1 or isinstance(max_iterations,bool) or operator.index(max_iterations)<1:
        raise ValueError("invalid iteration controls")
    if isinstance(max_bytes,bool) or operator.index(max_bytes)<=0:raise ValueError("invalid memory limit")
    mu,w,pe=angular_quadrature(order,"dipole");_,_,pr=angular_quadrature(order,resonance_phase)
    path=opacity.path;ds=path.length_cm;n=len(ds);ng=len(opacity.grid.edges_eV)-1
    if (n+1)*order*ng*8*16>max_bytes:raise ValueError("slab memory budget exceeded")
    left=_nonnegative(left_intensity,(order,ng),"left boundary intensity")
    right=_nonnegative(right_intensity,(order,ng),"right boundary intensity")
    pos=mu>0
    if np.any(left[~pos]) or np.any(right[pos]):raise ValueError("outward boundary entries must be zero")
    em,emok=_path_field(path,opacity.grid,emission_power)
    complete=opacity.supported.all(axis=(0,1))&emok.all(axis=0)
    ids=np.flatnonzero(complete)
    k=opacity.coefficients_cm1[:,:,ids];p=em[:,ids]
    total=k.sum(axis=0);d=ds[None,:,None]/abs(mu[:,None,None]);t=d*total[None]
    if not np.isfinite(t).all() or np.any((total[None]>0)&(t==0)):raise ValueError("nonrepresentable slant optical depth")
    atten,phi,beta=_factors(t)
    faces=np.zeros((order,n+1,len(ids)));avg=np.zeros((order,n,len(ids)))
    j0=np.broadcast_to(p[None]/FOURPI,avg.shape)
    source=j0.copy()
    ae=k[1];ar=k[2]
    pe=pe*w[None,:]/2;pr=pr*w[None,:]/2
    def scatter(i):
        return ae[None]*np.einsum("ij,jng->ing",pe,i)+ar[None]*np.einsum("ij,jng->ing",pr,i)
    def sweep(q):
        for j in range(order):
            steps=range(n) if pos[j] else range(n-1,-1,-1)
            cur=left[j,ids].copy() if pos[j] else right[j,ids].copy()
            faces[j,0 if pos[j] else n]=cur
            for x in steps:
                emit=q[j,x]*d[j,x]
                tr=cur*atten[j,x];thick=(t[j,x]>700)&(cur>0)
                tr[thick]=np.exp(np.log(cur[thick])-t[j,x,thick])
                avg[j,x]=cur*phi[j,x]+emit*beta[j,x]
                cur=tr+emit*phi[j,x]
                faces[j,x+1 if pos[j] else x]=cur
        if not np.isfinite(avg).all() or not np.isfinite(faces).all():raise ValueError("nonrepresentable slab intensities")
    if sweep_backend=='native':
        from .amr_fused import NativeSlabSweep
        native_sweep=NativeSlabSweep(mu,d,t,atten,phi,beta,left[:,ids],right[:,ids],library=library,threads=threads)
        def sweep(q):native_sweep.sweep(q,faces,avg)
    elif sweep_backend!='reference':raise ValueError('sweep backend')
    residual=0.
    if len(ids):
        for iteration in range(1,max_iterations+1):
            sweep(source);new=j0+scatter(avg)
            if not np.isfinite(new).all():raise ValueError("nonrepresentable scattering source")
            scale=np.maximum(np.max(np.maximum(abs(new),abs(source)),axis=(0,1),initial=0),np.finfo(float).tiny)
            residual=float(np.max(np.max(abs(new-source),axis=(0,1),initial=0)/scale,initial=0))
            if residual<=tolerance:break
            source=new
        else:raise RuntimeError("scattering source failed to converge; no partial solution accepted")
    else:iteration=0
    flux=TWOPI*np.einsum("i,ing->ng",w*mu,avg)
    density=TWOPI*np.einsum("i,ing->ng",w,avg)
    ff=TWOPI*np.einsum("i,ing->ng",w*mu,faces)
    pressure=TWOPI/C_CM_S*np.einsum("i,ing->ng",w*mu**2,faces)
    absorption=k[0]*density
    force=k*flux[None]/C_CM_S
    # Momentum of isotropic/dipole emission is identically zero.
    local_energy=ff[:-1]-ff[1:]+(p-absorption)*ds[:,None]
    local_momentum=pressure[:-1]-pressure[1:]-force.sum(axis=0)*ds[:,None]
    incoming=TWOPI*(np.sum(w[pos,None]*mu[pos,None]*left[pos][:,ids],axis=0)
                     -np.sum(w[~pos,None]*mu[~pos,None]*right[~pos][:,ids],axis=0))
    outgoing=TWOPI*(np.sum(w[pos,None]*mu[pos,None]*faces[pos,-1],axis=0)
                     -np.sum(w[~pos,None]*mu[~pos,None]*faces[~pos,0],axis=0))
    energy=incoming+np.sum((p-absorption)*ds[:,None],axis=0)-outgoing
    def fill(x):
        out=np.full(x.shape[:-1]+(ng,),np.nan);out[...,ids]=x;return out
    return dict(mu=mu,weights=w,complete=complete,iterations=iteration,source_residual=residual,
        face_intensity=fill(faces),layer_average_intensity=fill(avg),mean_intensity=fill(density/FOURPI),flux_erg_s_cm2=fill(flux),
        face_flux_erg_s_cm2=fill(ff),face_pressure_dyn_cm2=fill(pressure),
        absorption_power_erg_s_cm3=fill(absorption),
        scattering_event_power_erg_s_cm3=fill(k[1:]*density[None]),
        force_density_dyn_cm3=fill(force)[...,None]*path.ray.direction,
        incoming_flux_erg_s_cm2=fill(incoming),outgoing_flux_erg_s_cm2=fill(outgoing),
        energy_closure_erg_s_cm2=fill(energy),local_energy_closure_erg_s_cm2=fill(local_energy),
        local_momentum_closure_dyn_cm2=fill(local_momentum),
        missing_length_cm=((~opacity.supported.all(axis=0)|~emok)*ds[:,None]).sum(axis=0))
