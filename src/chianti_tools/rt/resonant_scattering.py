"""M12.13.3: isolated static line, isotropic complete redistribution (CRD).

Photon-number intensities integrated per energy group, not energy intensity.
Finite-window conditional emission profile; physical extinction is never
renormalized. No PRD, moving medium, polarization, branching to other lines,
stimulated emission, continuum coupling or thermodynamic feedback.
"""
import operator
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import wofz
from .amr_scattering import VoigtLine, angular_quadrature, _factors, TWOPI
from .amr_spectral import H_EV_S, SIGMA_NU, HC_EV_A
from .amr_rays import RayPath
from .energy import EnergyGrid

MAX_TAIL = 1e-3
MAX_LINE_DEPTH = 10.
MAX_WINDOW_FRACTION = .02
CLOSURE_TOL = 5e-9
SCOPE = "static isolated line; isotropic finite-window conditional CRD or same-bin coherent limit; photon number only"

def _int(v, lo, hi, name):
    if isinstance(v, (bool, np.bool_)):
        raise ValueError(name)
    try: v = operator.index(v)
    except TypeError as exc: raise ValueError(name) from exc
    if not lo <= v <= hi:
        raise ValueError(name)
    return v

def resonance_profile_kernel(path, grid, line, *, static_frame, max_bytes=128*1024**2):
    """Return bin-integrated Voigt masses, conditional CRD probabilities and
    unrenormalized piecewise-constant extinction. The unmodeled tail is explicit.
    R[g_out,g_in] = probability[g_out] for every absorbed photon in CRD.
    Unsupported population anywhere makes the coupled window unavailable.
    """
    if not isinstance(path, RayPath) or not isinstance(grid, EnergyGrid) or not isinstance(line, VoigtLine):
        raise TypeError("RayPath, EnergyGrid and isolated VoigtLine required")
    if static_frame is not True:
        raise ValueError("explicit static-frame declaration required")
    l = line.line
    if l.mesh is not path.mesh or not len(path.rows):
        raise ValueError("nonempty line/path mesh required")
    t = l.transition
    from .state import _integer
    z,q,lo,up = map(_integer,(t.Z,t.q,t.lower,t.upper))
    if not 1<=z<=118 or not 0<=q<z or not 1<=lo<up:
        raise ValueError("identified directed transition required")
    cap = _int(max_bytes,1,2**63-1,"memory budget")
    n,ng = len(path.rows),len(grid.edges_eV)-1
    if 8*(8*n*ng + 100*ng)>cap:
        raise ValueError("profile memory budget exceeded")
    rows=path.rows
    if not l.supported[rows].all():
        raise ValueError("incomplete line population: coupled window unavailable")
    if np.any(l.velocity_cm_s[rows] != 0):
        raise ValueError("moving-medium redistribution is unsupported")
    if np.any(l.upper_cm3[rows] != 0):
        raise ValueError("nonzero upper population: stimulated/emissive model not qualified")
    ok,c,b,density=l._profile(path)
    rest=HC_EV_A/t.wavelength_A
    edges=grid.edges_eV; de=np.diff(edges)
    if not edges[0]<rest<edges[-1] or np.max(abs(edges/rest-1))>MAX_WINDOW_FRACTION:
        raise ValueError("require narrow rest-centered line window within 2 percent")
    masses=np.zeros((n,ng));prob=np.zeros_like(masses);tail=np.zeros(n);err=np.zeros(n)
    k=np.zeros_like(masses)
    # At zero physical population the profile need not be resolved and no
    # photon can scatter. Return zero kernel row, not a fictitious probability.
    active=density>0
    nodes={o:leggauss(o) for o in (8,16)}
    for i in np.flatnonzero(active):
        x=(edges-c[i])/b[i];dx=np.diff(x)
        a=H_EV_S*line.damping_s/(4*np.pi*b[i])
        if not np.isfinite(x).all() or not np.isfinite(a) or np.any(dx<=0):
            raise ValueError("nonrepresentable profile")
        core=(x[:-1]<6)&(x[1:]>-6)
        if np.any(dx[core]>.25*(1+1e-9)):
            raise ValueError("unresolved Voigt core")
        def integrate(order):
            u,w=nodes[order]
            samples=x[:-1,None]+dx[:,None]*(u+1)/2
            return dx/2*(np.real(wofz(samples+1j*a))@w)/np.sqrt(np.pi)
        p=integrate(16);p8=integrate(8)
        err[i]=np.sum(abs(p-p8))
        if not np.isfinite(p).all() or np.any(p<0) or err[i]>1e-9:
            raise ValueError("profile quadrature inconsistent: refine bins")
        captured=p.sum()
        if not 0<captured<=1+1e-10 or 1-captured>MAX_TAIL:
            raise ValueError("finite profile window omits too much probability")
        masses[i]=p;prob[i]=p/captured;tail[i]=max(0.,1-captured)
        k[i]=(density[i]*t.f_lu*SIGMA_NU*H_EV_S/de)*p
    # Permit binary64 underflow only for negligible far-tail bin masses;
    # do not allow an entire nonzero absorber row to become transparent.
    if not np.isfinite(k).all() or np.any((masses>1e-280)&active[:,None]&(k<=0)) or np.any(active & ~np.any(k>0,axis=1)):
        raise ValueError("nonrepresentable opacity")
    return dict(profile_mass=masses,probability=prob,omitted_probability=tail,
                quadrature_l1_error=err,extinction_cm1=k,active=active,
                transition_key=(z,q,lo,up),window_edges_eV=edges.copy(),scope=SCOPE)

def resonant_scattering_slab(path, grid, line, *, left_photon_intensity,
        right_photon_intensity, static_frame, redistribution="crd", order=8,
        tolerance=1e-12,max_iterations=10000,max_bytes=128*1024**2,
        backend="reference",library=None,threads=1):
    """Fixed-population isotropic line transfer in plane-parallel layers.

    Boundary vectors are inward hemisphere photon intensities integrated per
    bin [photons s^-1 cm^-2 sr^-1]. Albedo is a supplied photon survival
    probability, not a derived atomic branching ratio. Photon destruction,
    repeated scattering events and escape are separate. No energy/heating claim.
    An incomplete coupled window raises; it is never replaced by transparency.
    """
    if redistribution not in ("crd","coherent_group"):
        raise ValueError("only static CRD and same-group coherent limit supported")
    if backend not in ("native","reference"):raise ValueError("backend")
    o=_int(order,2,64,"even angular order 2..64 required")
    if o%2:raise ValueError("even angular order 2..64 required")
    limit=_int(max_iterations,1,2**31-1,"iteration limit")
    cap=_int(max_bytes,1,2**63-1,"memory budget")
    if not np.isfinite(tolerance) or not 0<tolerance<=1e-10:
        raise ValueError("source tolerance must be positive and <= 1e-10")
    if not isinstance(path,RayPath) or not isinstance(grid,EnergyGrid):
        raise TypeError("RayPath and EnergyGrid required")
    ds=path.length_cm;n=len(ds);ng=len(grid.edges_eV)-1
    if 8*(32*o*(n+1)*ng+100*ng)>cap:raise ValueError("slab memory budget exceeded")
    v=resonance_profile_kernel(path,grid,line,static_frame=static_frame,max_bytes=cap)
    k=v["extinction_cm1"];p=v["probability"];albedo=line.scattering_albedo
    tau=(ds[:,None]*k).sum(axis=0)
    if not np.isfinite(tau).all() or np.max(tau)>MAX_LINE_DEPTH:
        raise ValueError("line optical depth exceeds scoped limit 10")
    mu,w,_=angular_quadrature(o,"isotropic");pos=mu>0
    def boundary(x,name):
        a=np.asarray(x,float)
        if a.shape!=(ng,) or not np.isfinite(a).all() or np.any(a<0):
            raise ValueError(name+" must be nonnegative group photon vector")
        return a
    l=boundary(left_photon_intensity,"left");r=boundary(right_photon_intensity,"right")
    left=np.ascontiguousarray(pos[:,None]*l);right=np.ascontiguousarray((~pos)[:,None]*r)
    d=ds[None,:,None]/abs(mu[:,None,None]);t=d*k[None]
    if not np.isfinite(t).all() or np.any((k[None]>np.finfo(float).tiny)&(t==0)):
        raise ValueError("nonrepresentable slant depth")
    atten,phi,beta=_factors(t)
    faces=np.zeros((o,n+1,ng));avg=np.zeros((o,n,ng))
    if backend=="native":
        from .amr_fused import NativeSlabSweep
        native=NativeSlabSweep(mu,d,t,atten,phi,beta,left,right,library=library,threads=threads)
        def sweep(q):native.sweep(q,faces,avg)
    else:
        def sweep(q):
            for j in range(o):
                cur=(left[j] if pos[j] else right[j]).copy()
                faces[j,0 if pos[j] else n]=cur
                for i in range(n) if pos[j] else range(n-1,-1,-1):
                    emit=q[j,i]*d[j,i]
                    avg[j,i]=cur*phi[j,i]+emit*beta[j,i]
                    cur=cur*atten[j,i]+emit*phi[j,i]
                    faces[j,i+1 if pos[j] else i]=cur
    source=np.zeros((n,ng))
    for iteration in range(1,limit+1):
        sweep(np.ascontiguousarray(np.broadcast_to(source,(o,n,ng))))
        J=np.einsum("a,aig->ig",w/2,avg)
        removed=k*J
        new=albedo*(removed.sum(axis=1)[:,None]*p if redistribution=="crd" else removed)
        if not np.isfinite(new).all() or not np.isfinite(faces).all() or not np.isfinite(avg).all():
            raise ArithmeticError("nonfinite line transfer")
        scale=max(float(np.max(new)),float(np.max(source)),np.finfo(float).tiny)
        residual=float(np.max(abs(new-source))/scale)
        if residual<=tolerance:break
        source=new
    else:raise RuntimeError("resonant source failed to converge; no partial solution accepted")
    flux=TWOPI*np.einsum("a,aig->ig",w*mu,faces)
    incoming=TWOPI*(w[pos]*mu[pos]).sum()*(l+r)
    left_escape=-TWOPI*np.einsum("a,ag->g",w[~pos]*mu[~pos],faces[~pos,0])
    right_escape=TWOPI*np.einsum("a,ag->g",w[pos]*mu[pos],faces[pos,-1])
    interactions=2*TWOPI*removed*ds[:,None]
    destroyed=(1-albedo)*interactions
    scattered=albedo*interactions
    emitted=(scattered.sum(axis=1)[:,None]*p if redistribution=="crd" else scattered)
    closure=flux[:-1]-flux[1:]-interactions+emitted
    supplied=float(incoming.sum())
    global_res=float(supplied-left_escape.sum()-right_escape.sum()-destroyed.sum())
    scale=max(supplied,np.finfo(float).tiny)
    local_scale=np.sum(abs(flux[:-1])+abs(flux[1:])+interactions+emitted,axis=1)
    local_rel=np.divide(np.sum(abs(closure),axis=1),local_scale,out=np.zeros(n),where=local_scale>0)
    rel=abs(global_res)/scale
    if not np.isfinite(rel) or not np.isfinite(local_rel).all() or max(rel,np.max(local_rel))>CLOSURE_TOL:
        raise ArithmeticError("photon conservation failed")
    return dict(**v,redistribution=redistribution,mu=mu,weights=w,iterations=iteration,
        source_residual=residual,normal_tau=tau,face_photon_intensity=faces,layer_average_photon_intensity=avg,
        incoming_photon_flux=incoming,left_escape_photon_flux=left_escape,right_escape_photon_flux=right_escape,
        destroyed_photon_flux=destroyed,scattering_event_photon_flux=scattered,redistributed_photon_flux=emitted,
        local_group_photon_closure=closure,relative_local_photon_closure=local_rel,
        global_photon_closure=global_res,relative_global_photon_closure=rel)
