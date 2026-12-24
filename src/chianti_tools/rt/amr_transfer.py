"""M12.9.1 fixed-state column/opacity contracts and analytic transfer fixtures.

No physical spectral opacities are built here. Callers supply nonnegative
per-leaf number densities (cm^-3), absorption (cm^-1), and/or constant
emission coefficient (intensity per cm). Groups are independent, with no
frequency or angle redistribution. Unknown material is not vacuum.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .amr_geometry import LeafMesh, _readonly
from .amr_rays import RayPath


@dataclass(frozen=True, eq=False)
class CellField:
    mesh: LeafMesh
    values: np.ndarray
    supported: np.ndarray | None = None

    def __post_init__(self):
        if not isinstance(self.mesh,LeafMesh):
            raise TypeError("LeafMesh required")
        a=np.asarray(self.values,float)
        if a.ndim==1:
            a=a[:,None]
        if a.ndim!=2 or a.shape[0]!=self.mesh.nleaf or a.shape[1]==0:
            raise ValueError("expected (leaf, channel) values in mesh row order")
        if self.supported is None:
            ok=np.ones(a.shape,bool)
        else:
            ok=np.asarray(self.supported)
            if ok.dtype.kind!="b":
                raise ValueError("support mask must be boolean")
            if ok.ndim==1 and ok.shape==(self.mesh.nleaf,):
                ok=np.broadcast_to(ok[:,None],a.shape)
            if ok.shape!=a.shape:
                raise ValueError("field/support shape mismatch")
        if not np.all(np.isfinite(a[ok])) or np.any(a[ok]<0):
            raise ValueError("invalid supported field")
        # Clear unsupported values to an explicit NaN sentinel.
        object.__setattr__(self,"values",_readonly(np.where(ok,a,np.nan)))
        object.__setattr__(self,"supported",_readonly(ok))


@dataclass(frozen=True)
class ColumnLedger:
    segment_known: np.ndarray
    segment_supported: np.ndarray
    known_total: np.ndarray
    total: np.ndarray
    missing_length_cm: np.ndarray


def integrate_column(path,field):
    """Linear path integral; total is NaN if any material is unsupported.

    Density yields cm^-2, opacity yields dimensionless tau. Known partial
    contribution and missing path length are distinct, vacuum contributes 0.
    """
    if not isinstance(path,RayPath) or not isinstance(field,CellField) or path.mesh is not field.mesh:
        raise ValueError("path/field mesh identity mismatch")
    ok=field.supported[path.rows]
    with np.errstate(over="ignore",invalid="ignore"):
        delta=np.where(ok,field.values[path.rows],0.)*path.length_cm[:,None]
        known=delta.sum(axis=0)
        missing=((~ok)*path.length_cm[:,None]).sum(axis=0)
    if (not np.isfinite(delta).all() or not np.isfinite(known).all() or not np.isfinite(missing).all()
            or np.any(ok & (field.values[path.rows]>0) & (delta==0))):
        raise ValueError("nonrepresentable column integral")
    return ColumnLedger(*map(_readonly,(delta,ok,known,np.where(missing==0,known,np.nan),missing)))


@dataclass(frozen=True)
class TransferLedger:
    incident: np.ndarray
    outgoing: np.ndarray
    complete: np.ndarray
    optical_depth: ColumnLedger
    missing_emission_length_cm: np.ndarray
    entering: np.ndarray
    exiting: np.ndarray
    emitted: np.ndarray
    absorbed_incident: np.ndarray
    absorbed_local_emission: np.ndarray
    closure_error: np.ndarray


def formal_transfer(path, opacity, incident, *, emission=None):
    """Ordered piecewise-constant gray/group formal solution.

    Iout = Iin exp(-tau) + j ds [-expm1(-tau)/tau].
    The tau=0 limit is Iin+j ds. Unsupported groups return NaN throughout
    the transfer ledger, not a deceptively transparent result. No thermal,
    ionization or scattering update. Vacuum and outside portions unchanged.
    """
    tau=integrate_column(path,opacity)
    ng=opacity.values.shape[1]
    inc=np.asarray(incident,float)
    if inc.ndim==0 and ng==1:
        inc=inc.reshape(1)
    if inc.shape!=(ng,) or not np.isfinite(inc).all() or np.any(inc<0):
        raise ValueError("incident intensity must be finite nonnegative per group")
    if emission is None:
        emission=CellField(path.mesh,np.zeros((path.mesh.nleaf,ng)))
    if not isinstance(emission,CellField) or emission.mesh is not path.mesh or emission.values.shape!=opacity.values.shape:
        raise ValueError("emission/opacity mesh or channel mismatch")
    em=integrate_column(path,emission)
    complete=(tau.missing_length_cm==0)&(em.missing_length_cm==0)
    n=len(path.rows)
    entering=np.full((n,ng),np.nan); exiting=entering.copy()
    produced=entering.copy(); absorbed=entering.copy(); absorbed_em=entering.copy()
    current=inc.copy()
    k=np.flatnonzero(complete)
    for i in range(n):
        t=tau.segment_known[i,k]
        incoming=current[k]
        emit=em.segment_known[i,k]
        loss=-np.expm1(-t)
        transmitted=incoming*np.exp(-t)
        # Protect representable luminosity when exp(-tau) underflows first.
        thick=(t>700)&(incoming>0)
        transmitted[thick]=np.exp(np.log(incoming[thick])-t[thick])
        phi=np.divide(loss,t,out=np.ones_like(t),where=t>0)
        local=emit*phi
        # Stable small-tau absorbed local emission (1-phi).
        small=t<1e-3
        z=t[small]
        one_minus_phi=1-phi
        one_minus_phi[small]=z*(.5+z*(-1/6+z*(1/24+z*(-1/120+z/720))))
        current[k]=transmitted+local
        entering[i,k]=incoming;exiting[i,k]=current[k]
        produced[i,k]=emit;absorbed[i,k]=incoming*loss
        absorbed_em[i,k]=emit*one_minus_phi
    out=np.where(complete,current,np.nan)
    closure=np.full(ng,np.nan)
    with np.errstate(over="ignore",invalid="ignore"):
        supplied=inc[k]+produced[:,k].sum(axis=0)
        accounted=out[k]+(absorbed[:,k]+absorbed_em[:,k]).sum(axis=0)
    if not np.isfinite(supplied).all() or not np.isfinite(accounted).all():
        raise ValueError("nonrepresentable transfer budget")
    closure[k]=accounted-supplied
    if np.any(np.abs(closure[k])>2e-12*supplied):
        raise ValueError("formal transfer conservation failure")
    return TransferLedger(*map(_readonly,(inc,out,complete)),tau,em.missing_length_cm,
                          *map(_readonly,(entering,exiting,produced,absorbed,absorbed_em,closure)))
