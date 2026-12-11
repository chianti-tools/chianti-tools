"""M12.5h opt-in cold atomic electron cooling, 100--10000 K.

Numerical evaluation is not atomic-fit validity certification. Warm models
are selected at the accepted boundary; cold node failures never remove a
warm model. No interpolation across missing nodes or extrapolation of GF2012.
Neutral-particle excitation, molecules, dust and CX product partition are absent.
"""
from dataclasses import dataclass
from types import MappingProxyType
import numpy as np
from .state import IonLayout, PlasmaState
from .cooling_stationary import RobustChiantiCooling
from .cooling_compat import CompatibleChiantiCoolingRates
from .electron_rates import _K, _EV, _RYD, _di_parameters, _split_di_rate, _ea_rate
from .thermal_losses import RecombinationThermalLosses, modern_thermal_losses, _density
from .continuum_losses import ChiantiContinuumLosses

def _readonly(x):
    a=np.array(x,copy=True,order="C");a.setflags(write=False);return a

COLD_SCOPE = 'cold_diagnostic'
COLD_NODES = (100.,200.,300.,500.,1000.,2000.,3000.,5000.,8000.,10000.)


def _cold_nodes(t):
    t=np.asarray(t,float)
    if t.ndim!=1 or not len(t) or not np.isfinite(t).all() or np.any((t<100)|(t>1e4)) or np.any(np.diff(t)<=0):
        raise ValueError('require increasing cold diagnostic nodes in 100–10000 K')
    return t


class ColdCoolingNodes:
    """Exact-node coefficients and node-specific CEL omissions/fit audit.

    missing_cel and partial_cel have shape (nT,nstage), unlike warm tables.
    scups_outside counts retained collision records outside supplied knot span.
    Physical validity below 1e4 K is not inferred from SCUPS coordinates.
    """
    def __init__(self,layout,t,coefficients,missing,partial,outside,issues,source):
        if not isinstance(layout,IonLayout):raise ValueError('require IonLayout')
        self.layout=layout;self.temperature_K=_readonly(_cold_nodes(t));shape=(len(t),layout.nstages)
        a=np.asarray(coefficients,float);m=np.asarray(missing,bool);p=np.asarray(partial,bool);o=np.asarray(outside,int)
        if a.shape!=shape+(3,) or any(x.shape!=shape for x in (m,p,o)) or not np.isfinite(a).all() or np.any(a<0) or np.any(a[:,:,0][m]) or np.any(m&p) or np.any(o<0):raise ValueError('invalid cold coefficient ledger')
        bare=np.asarray(layout.offsets[1:])-1
        if np.any(a[:,bare]) or np.any(m[:,bare]) or np.any(p[:,bare]) or np.any(o[:,bare]):raise ValueError('bare CEL/DI/EA stages must be zero and unmasked')
        self.coefficients=_readonly(a);self.missing_cel=_readonly(m);self.partial_cel=_readonly(p);self.scups_outside=_readonly(o)
        self.issues=MappingProxyType(dict(issues));self.source_sha256=MappingProxyType(dict(source))

    def _indices(self,t):
        t=np.asarray(t,float);i=np.searchsorted(self.temperature_K,t)
        if np.any(i>=len(self.temperature_K)) or not np.array_equal(self.temperature_K[i],t):raise ValueError('cold cooling requires an exact prepared temperature node')
        return i

    def evaluate(self,t):return self.coefficients[self._indices(t)]

    def volume_rates(self,state):
        if not isinstance(state,PlasmaState) or state.layout!=self.layout:raise ValueError('cold layout mismatch')
        i=self._indices(state.temperature_K);n,ne,_=_density(state);p=n[:,:,None]*ne[:,None,None]*self.coefficients[i]
        if not np.isfinite(p).all():raise ValueError('nonfinite cold cooling')
        return CompatibleChiantiCoolingRates(*map(_readonly,(ne,p[:,:,0].sum(1),p[:,:,1].sum(1),p[:,:,2].sum(1),p.sum(2),p.sum((1,2)))),self.missing_cel[i],_readonly(p),self.partial_cel[i])


def scups_domain_counts(model,t):
    """Count retained collision fits requiring endpoint continuation."""
    t=np.asarray(t,float);count=np.zeros(len(t),int)
    for row in model.rows:
        u=_K*t/(_EV*_RYD*row.delta_e_ryd);c=row.c_param
        x=1-np.log(c)/np.log(u+c) if row.spline_type in (1,4) else u/(u+c)
        count+=(x<row.scaled_x[0])|(x>row.scaled_x[-1])
    return count


class ColdAtomicCooling:
    """Explicit numerical extension of the accepted warm atomic model.

    Select warm models once at 10000 K, then evaluate each cold node. A failed
    metastable solve is omitted only at that node (or raises). DI/EA use the
    accepted threshold approximation. No cold fit is asserted physically valid.
    """
    def __init__(self,root):
        self.warm_provider=RobustChiantiCooling(root)

    def prepare_nodes(self,layout,temperature_K=COLD_NODES,*,missing='raise',exclude_inverted_radiative=False,generalized_metastable=False):
        if missing not in ('raise','partial'):raise ValueError('invalid cold missing policy')
        t=_cold_nodes(temperature_K);p=self.warm_provider
        warm=p.prepare_table(layout,[1e4,10100.],missing=missing,exclude_inverted_radiative=exclude_inverted_radiative,generalized_metastable=generalized_metastable);self.warm_table=warm
        a=np.zeros((len(t),layout.nstages,3));m=np.broadcast_to(warm.missing_cel,a.shape[:2]).copy();partial=np.broadcast_to(warm.partial_cel,a.shape[:2]).copy();outside=np.zeros(a.shape[:2],int);issues={}
        for z in layout.atomic_numbers:
            for q in range(z):
                j=layout.stage_index(z,q);ip=p.provider._ip[z,q];n=z-q
                fits,ea=_di_parameters(p.provider._file(z,q,'diparams'),z,q,interpolation='local_pchip');seq=(n==1 and z>=6) or (n==2 and z>=10)
                a[:,j,1]=_split_di_rate(t,ip,fits,z=z,n=n,sequence=seq,order=24,negative='error')*ip*_EV
                if ea.size and not seq:a[:,j,2]=_ea_rate(p.provider._file(z,q,'easplups'),ea,t)*ip*_EV
                if (z,q) not in p.models:
                    for k,T in enumerate(t):issues[(float(T),z,q)]=p.issues.get((z,q),'warm model omitted')
                    continue
                model=p.models[z,q];outside[:,j]=scups_domain_counts(model,t)
                meta=p.metastable_models.get((z,q))
                if meta is None:
                    # Standard ground excitation has no stationary-class solve.
                    try:a[:,j,0]=model.low_density(t)
                    except (ValueError,ArithmeticError) as exc:
                        if missing=='raise':raise
                        for k,T in enumerate(t):
                            try:a[k,j,0]=model.low_density([T])[0]
                            except (ValueError,ArithmeticError) as node_exc:m[k,j]=True;partial[k,j]=False;issues[(float(T),z,q)]=str(node_exc)
                else:
                    for k,T in enumerate(t):
                        try:a[k,j,0]=meta.evaluate(T)[0]
                        except (ValueError,ArithmeticError) as exc:
                            if missing=='raise':raise
                            m[k,j]=True;partial[k,j]=False;issues[(float(T),z,q)]=str(exc)
        # Record independently calculated boundary discrepancy BEFORE preserving
        # exact warm coefficients. This is not a forced continuity gate.
        at=np.flatnonzero(t==1e4);self.boundary_error=None
        if len(at):
            k=at[0];self.boundary_error=float(np.max(abs(a[k]-warm.coefficients[0])/np.maximum(abs(warm.coefficients[0]),1e-300)))
            if not np.array_equal(m[k],warm.missing_cel) or self.boundary_error>1e-10:raise ValueError('cold/warm direct boundary replay failed')
            a[k]=warm.coefficients[0]
        return ColdCoolingNodes(layout,t,a,m,partial,outside,issues,p.provider.source_sha256)


@dataclass(frozen=True)
class ColdThermalDiagnostic:
    rates: object
    mao_used: np.ndarray
    gaunt_outside: np.ndarray
    scups_outside: np.ndarray
    fit_validity_unverified: np.ndarray


def cold_thermal_losses(state,nodes,recombination,continuum,*,missing='raise',gaunt_outside='raise',mao_unavailable='derivative',cx=None,ip=None,cx_outside='raise',cx_invalid='raise'):
    """Evaluate one exact temperature (possibly multiple cells) at a time.

    Node-specific masks prevent a low-T failure from suppressing other nodes.
    TR omitted, CX unresolved, no GF2012 or neutral/molecular/dust cooling.
    Mao fallback and Gaunt clipping are distinct policies; strict Gaunt bounds
    are the default. The default Mao policy retains the fitted derivative
    moment outside Mao coverage, without asserting physical validity.
    """
    if not isinstance(state,PlasmaState) or state.layout!=nodes.layout:raise ValueError('cold layout mismatch')
    if missing not in ('raise','partial'):raise ValueError('invalid cold missing policy')
    t=state.temperature_K;i=nodes._indices(t)
    if missing=='raise' and (nodes.missing_cel[i].any() or nodes.partial_cel[i].any()):raise ValueError('unresolved or partial cold CEL stages')
    if np.any(t!=t[0]):raise ValueError('cold diagnostic requires one temperature per call')
    rec=recombination.evaluate(state.layout,t,missing=missing,total_policy='omit',temperature_scope=COLD_SCOPE)
    rec,used=continuum.apply_mao(rec,unavailable=mao_unavailable,temperature_scope=COLD_SCOPE)
    g,out=continuum.gaunt_factor(state.layout,t,outside=gaunt_outside,temperature_scope=COLD_SCOPE)
    v=modern_thermal_losses(state,nodes,rec,gaunt_factor=g,cx=cx,ip=ip,cx_outside=cx_outside,cx_invalid=cx_invalid,temperature_scope=COLD_SCOPE)
    return ColdThermalDiagnostic(v,used,out,nodes.scups_outside[i],_readonly(t<1e4))
