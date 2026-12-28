"""M12.13.2 scoped static, unpolarized, elastic Thomson slab transfer.

Plane-parallel azimuth-averaged dipole phase; no 3D angular transport,
frequency redistribution, polarization, heating feedback or hydro force
coupling. User declares static material; all columns and groups explicit.
"""
import operator
import numpy as np
from .amr_spectral import FixedIonicState
from .amr_rays import RayPath
from .energy import EnergyGrid
from .amr_scattering import (prepare_advanced_opacity, solve_scattering_slab,
    angular_quadrature, SIGMA_T, MEC2_EV, KB_EV_K, C_CM_S, TWOPI)

# Conservative scope guards, not rigorous error bounds on Compton effects.
MAX_TAU_T=3.
MAX_ELASTIC_PROXY=.01
CLOSURE_TOL=5e-9
SCOPE="static plane-parallel unpolarized elastic Thomson, azimuth-averaged dipole; no redistribution"


def _orders(order):
    if isinstance(order,(bool,np.bool_)):
        raise ValueError("even angular order 2..64 required")
    try:o=operator.index(order)
    except TypeError as exc:raise ValueError("even angular order 2..64 required") from exc
    if o<2 or o>64 or o%2:raise ValueError("even angular order 2..64 required")
    return o


def _boundary(a,g,name):
    x=np.asarray(a,float)
    if x.shape!=(g,) or not np.isfinite(x).all() or np.any(x<0):
        raise ValueError(name+" must be nonnegative group-integrated hemispheric intensity")
    return x


def electron_scattering_slab(path,grid,state,*,left_intensity,right_intensity,
        static_frame, true_absorption=None, emission_power=None, order=16,
        tolerance=1e-12,max_iterations=10000,max_bytes=512*1024**2,
        backend="reference",library=None,threads=1):
    """Bounded physical electron opacity and same-group angular transfer.

    Inputs left/right are constant intensity over their respective inward
    hemispheres, erg s^-1 cm^-2 sr^-1 per energy group. Optional independent
    absorption [cm^-1] and isotropic angle-integrated emission [erg/s/cm^3]
    use exact mesh/group CellFields. No inferred thermal absorption.
    Unknown ionic state or opacity/emission remains unavailable.
    """
    if static_frame is not True:raise ValueError("explicit static-frame declaration required")
    if not isinstance(path,RayPath) or not isinstance(grid,EnergyGrid) or not isinstance(state,FixedIonicState) or path.mesh is not state.mesh:
        raise ValueError("fixed state/path/grid identity")
    o=_orders(order);g=len(grid.edges_eV)-1
    L,R=_boundary(left_intensity,g,"left"),_boundary(right_intensity,g,"right")
    # Charge-neutral ne from exact, prescribed ion abundances. Unknown rows
    # cannot enter the scope estimate as proved zero; closure masks below.
    s=state.plasma;rs=path.rows;ok=state.supported[rs]
    q=np.concatenate([np.arange(z+1) for z in s.layout.atomic_numbers])
    ab=np.repeat(s.abundance_per_H,np.diff(s.layout.offsets))
    ne=s.hydrogen_density_cm3[rs]*(s.fractions[rs]@(q*ab))
    if not np.isfinite(ne[ok]).all() or np.any(ne[ok]<0):raise ValueError("invalid charge-derived electron density")
    alpha=ne[ok]*SIGMA_T;ds=path.length_cm
    tau=float(alpha@ds[ok])
    if not np.isfinite(tau) or tau>MAX_TAU_T:raise ValueError("outside bounded Thomson depth scope")
    active=ok&(ne>0)
    # Sum of recoil+thermal scales times a conservative characteristic
    # interaction-count proxy. Not a theorem bounding rare long histories.
    proxy=np.zeros(g)
    if active.any():
        theta=4*KB_EV_K*np.max(s.temperature_K[rs[active]])
        proxy=(grid.edges_eV[1:]+theta)/MEC2_EV*(1+tau)**2
        if np.any(proxy>MAX_ELASTIC_PROXY):
            raise ValueError("outside elastic Thomson energy/temperature/depth scope")
    op=prepare_advanced_opacity(path,grid,state=state,true_absorption=true_absorption,include_thomson=True)
    mu,w,_=angular_quadrature(o,"dipole");pos=mu>0
    left=np.where(pos[:,None],L[None],0.)
    right=np.where(~pos[:,None],R[None],0.)
    r=solve_scattering_slab(op,left_intensity=left,right_intensity=right,
           emission_power=emission_power,order=o,tolerance=tolerance,
           max_iterations=max_iterations,max_bytes=max_bytes,
           sweep_backend=backend,library=library,threads=threads)
    faces=r["face_intensity"];complete=r["complete"]
    esc_l=TWOPI*np.sum((-w[~pos]*mu[~pos])[:,None]*faces[~pos,0],axis=0)
    esc_r=TWOPI*np.sum((w[pos]*mu[pos])[:,None]*faces[pos,-1],axis=0)
    abs_power=ds@r["absorption_power_erg_s_cm3"]
    sc_power=ds@r["scattering_event_power_erg_s_cm3"][0]
    em=np.zeros(g) if emission_power is None else ds@emission_power.values[rs]
    em=np.where(complete,em,np.nan)
    supplied=r["incoming_flux_erg_s_cm2"]+em
    def scaled(err,scale):
        return np.divide(abs(err),scale,out=np.where(err==0,0.,np.inf),where=scale>0)
    e=scaled(r["energy_closure_erg_s_cm2"],supplied)
    # Normal scale: sum of unsigned incoming/outgoing flux and emitted or
    # absorbed energy locally; pressure+force scale for momentum.
    unsigned=TWOPI*np.einsum("i,ifg->fg",w*abs(mu),faces)
    local_em=np.zeros((len(ds),g)) if emission_power is None else emission_power.values[rs]*ds[:,None]
    local_a=r["absorption_power_erg_s_cm3"]*ds[:,None]
    ls=unsigned[:-1]+unsigned[1:]+local_em+local_a
    le=scaled(r["local_energy_closure_erg_s_cm2"],ls)
    pr=r["face_pressure_dyn_cm2"]
    # Signed normal force reconstructed via the supplied path direction.
    fn=np.einsum("pngd,d->png",r["force_density_dyn_cm3"],path.ray.direction).sum(axis=0)*ds[:,None]
    lm=scaled(r["local_momentum_closure_dyn_cm2"],pr[:-1]+pr[1:]+abs(fn))
    global_m=pr[0]-pr[-1]-fn.sum(axis=0)
    gm=scaled(global_m,pr[0]+pr[-1]+np.sum(abs(fn),axis=0))
    for name,err in (("energy",e),("local energy",le),("local momentum",lm),("global momentum",gm)):
        v=err[...,complete]
        if not np.isfinite(v).all() or np.any(v>CLOSURE_TOL):raise ArithmeticError(name+" closure")
    if np.any(complete):
        assert_close=abs(esc_l+esc_r-r["outgoing_flux_erg_s_cm2"])
        if np.any(assert_close[complete]>CLOSURE_TOL*supplied[complete]):raise ArithmeticError("hemisphere flux closure")
    r.update(scope=SCOPE,thomson_tau_known=tau,thomson_tau_complete=float(tau) if ok.all() else float("nan"),
       elastic_proxy=proxy,elastic_proxy_complete=bool(ok.all()),electron_density_cm3=np.where(ok,ne,np.nan),
       left_escape_flux=esc_l,right_escape_flux=esc_r,integrated_true_absorption=abs_power,
       integrated_scattering_events=sc_power,integrated_emission=em,supplied_flux=supplied,
       relative_energy_closure=np.where(complete,e,np.nan),
       relative_local_energy_closure=np.where(complete[None],le,np.nan),
       relative_local_momentum_closure=np.where(complete[None],lm,np.nan),
       relative_global_momentum_closure=np.where(complete,gm,np.nan),
       global_momentum_closure_dyn_cm2=global_m,
       angular_order=o)
    return r


def electron_angular_convergence(path,grid,state,*,orders=(8,16,32,64),
                                 angular_tolerance=5e-3,**kwargs):
    """Converge fixed layers across explicit even angular orders.

    Compare independent hemispheric outgoing flux, true absorption and
    layer moments. Differences are normalized per group by supplied flux
    (integrated ledgers) or a max magnitude across the layer array (moments).
    Report nonpass rather than falsely promoting the finest order.
    No layer or frequency convergence implied.
    """
    seq=tuple(_orders(o) for o in orders)
    if len(seq)<2 or any(a>=b for a,b in zip(seq,seq[1:])) or not np.isfinite(angular_tolerance) or not 0<angular_tolerance<1:
        raise ValueError("ascending angular orders and tolerance required")
    if "order" in kwargs:raise ValueError("use explicit orders sequence")
    previous=None;history=[]
    for o in seq:
        r=electron_scattering_slab(path,grid,state,order=o,**kwargs)
        if previous is not None:
            if not np.array_equal(r["complete"],previous["complete"]):raise ArithmeticError("angular support changed")
            # Hemispheric quadrature changes incoming flux slightly for
            # constant intensity. Compare normalized budgets, not raw input.
            c=r["complete"];metrics={}
            for k in ("left_escape_flux","right_escape_flux","integrated_true_absorption","integrated_scattering_events"):
                a,b=r[k][c],previous[k][c];sa,sb=r["supplied_flux"][c],previous["supplied_flux"][c]
                x=np.divide(a,sa,out=np.zeros_like(a),where=sa>0);y=np.divide(b,sb,out=np.zeros_like(b),where=sb>0)
                metrics[k]=float(np.max(abs(x-y),initial=0))
            for k in ("mean_intensity","flux_erg_s_cm2","face_pressure_dyn_cm2"):
                a,b=r[k][...,c],previous[k][...,c]
                scale=np.max(np.maximum(abs(a),abs(b)),axis=0,initial=0)
                if k=="flux_erg_s_cm2":
                    scale=np.maximum(scale,np.maximum(r["supplied_flux"][c],previous["supplied_flux"][c]))
                diff=np.max(abs(a-b),axis=0,initial=0)
                metrics[k]=float(np.max(np.divide(diff,scale,out=np.zeros_like(diff),where=scale>0),initial=0))
            history.append(dict(from_order=previous["angular_order"],to_order=o,metrics=metrics,max_change=max(metrics.values())))
        previous=r
    status="PASS_ANGULAR_CONVERGENCE" if r["complete"].all() and history[-1]["max_change"]<=angular_tolerance else ("INCOMPLETE_SUPPORT" if not r["complete"].all() else "NOT_CONVERGED")
    return dict(status=status,angular_tolerance=float(angular_tolerance),orders=seq,history=history,finest=r)
