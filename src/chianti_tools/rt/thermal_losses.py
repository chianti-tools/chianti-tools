"""M12.5g restricted opt-in thermal losses; no binding-energy photon budget.

Maxwellian kinetic moments assume temperature-independent microscopic cross
sections. Fitted rates are approximations to those moments, not independently
measured energy-loss data. TR overrides are explicitly flagged. Electron-ion
free-free is bolometric, nonrelativistic and optically thin. CX defects are
NOT automatically identified with heat; caller must declare a partition model.
"""
from dataclasses import dataclass
from types import MappingProxyType
import numpy as np
from .electron_rates import (_rr, _dr, _records, _numbers, _identity, _K, _EV,
                             ChiantiElectronRates, _SYMBOLS)
from .state import IonLayout, PlasmaState, _array
from .relaxation import IonizationPotentials

FF_CONSTANT = 1.426e-27  # erg cm^3 s^-1 K^-1/2; rounded nonrelativistic Kramers prefactor


def rr_kinetic_moment(path, z, q, temperature_K, *, temperature_scope="warm"):
    """Return RR rate and kinetic-loss coefficient from raw fit (CGS)."""
    t = _temperature(temperature_K, temperature_scope)
    rate = _rr(path,z,q,t)
    lines = _records(path); kind = int(lines[0])
    widths={1:[5]*3+[12,10,12,12],2:[5]*3+[12,10,11,11,10,12],3:[5]*2+[12,12]}
    v = _numbers(lines[1],widths[kind])
    if kind == 3:
        slope = -v[3] + np.zeros_like(t)
    else:
        _, b, t0, t1 = v[3:7]
        bp = np.zeros_like(t)
        if kind == 2:
            e = v[8]/t; be = v[7]*np.exp(-e); b = b+be; bp=be*e
        x=np.sqrt(t/t0); y=np.sqrt(t/t1)
        slope=-.5-.5*(1-b)*x/(1+x)-.5*(1+b)*y/(1+y)+bp*(np.log1p(x)-np.log1p(y))
    return rate, _K*t*rate*(1.5+slope)


def dr_kinetic_moment(path,z,q,temperature_K, *, temperature_scope="warm"):
    """Return DR rate and resonance-weighted kinetic-loss coefficient (CGS)."""
    t=_temperature(temperature_K, temperature_scope);rate=_dr(path,z,q,t)
    lines=_records(path);kind=int(lines[0])
    if kind==1:
        try:
            n=(len(lines[1])-10)//12
            e=_numbers(lines[1],[5,5]+[12]*n);c=_numbers(lines[2],[5,5]+[12]*n)
        except ValueError:
            e=_numbers(lines[1]);c=_numbers(lines[2])
        _identity(e,z,q);_identity(c,z,q)
        energy=e[2:];coeff=c[2:]
    else:
        v=_numbers(lines[1],[5,5]+[12]*4);_identity(v,z,q)
        a,b,e0,e1=v[2:];energy=np.array([e0,e0+e1]);coeff=np.array([a,a*b])
    if np.any(energy<0):raise ValueError('negative DR resonance energy')
    moment=(np.exp(-energy[None,:]/t[:,None])@(coeff*energy))*_K/t**1.5
    return rate,moment


def _temperature(value, scope="warm"):
    t=_array(value,1,'temperature_K')
    if scope not in ("warm", "cold_diagnostic"): raise ValueError("invalid thermal temperature scope")
    lower = 1e4 if scope == "warm" else 100.
    if np.any((t<lower)|(t>1e8)):raise ValueError(f"restricted temperature window {lower:g}–1e8 K")
    return t


def _density(state):
    q=np.concatenate([np.arange(z+1) for z in state.layout.atomic_numbers])
    n=state.hydrogen_density_cm3[:,None]*state.fractions*np.repeat(state.abundance_per_H,np.diff(state.layout.offsets))
    return n,n@q,q


@dataclass(frozen=True)
class RecombinationThermalCoefficients:
    layout: IonLayout
    temperature_K: np.ndarray
    rr_rate: np.ndarray
    dr_rate: np.ndarray
    rr_loss: np.ndarray
    dr_loss: np.ndarray
    total_override: np.ndarray
    missing_moment: np.ndarray
    source_sha256: object
    issues: object


class RecombinationThermalLosses:
    """Read raw RR/DR fits independently of CEL/DI/EA. Never use IP as heat."""
    def __init__(self,root):
        self.provider=ChiantiElectronRates(root)

    def evaluate(self,layout,temperature_K,*,missing='raise',total_policy='omit',temperature_scope='warm'):
        """Return direct node values; TR stages omitted or diagnostic RR+DR.

        total_policy='omit' excludes RR/DR moments where the accepted balance
        selects TR. 'rr_dr_diagnostic' explicitly retains unmatched moments.
        Negative fitted moments are rejected or masked for the entire stage.
        """
        if missing not in ('raise','partial') or total_policy not in ('omit','rr_dr_diagnostic'):raise ValueError('invalid thermal-loss policy')
        t=_temperature(temperature_K, temperature_scope);shape=(len(t),layout.nstages)
        rr,dr,rl,dl=(np.zeros(shape) for _ in range(4));tr=np.zeros(layout.nstages,bool);mask=np.zeros((layout.nstages,2),bool);issues={}
        for z in layout.atomic_numbers:
            for q in range(1,z+1):
                j=layout.stage_index(z,q);name=f'{_SYMBOLS[z]}_{q+1}'
                if (self.provider.root/_SYMBOLS[z]/name/f'{name}.trparams').is_file():
                    self.provider._file(z,q,'trparams');tr[j]=True
                for k,(ext,fn,rates,loss) in enumerate((('rrparams',rr_kinetic_moment,rr,rl),('drparams',dr_kinetic_moment,dr,dl))):
                    if k==1 and q==z:continue
                    try:
                        rate,moment=fn(self.provider._file(z,q,ext),z,q,t,temperature_scope=temperature_scope)
                        rates[:,j]=rate
                        if not np.isfinite(moment).all() or np.any(moment<0):raise ValueError('negative/nonfinite fitted kinetic moment')
                        loss[:,j]=moment
                    except (ValueError,FileNotFoundError) as exc:
                        if missing=='raise':raise
                        mask[j,k]=True;issues[(z,q,k)]=str(exc)
                if tr[j] and total_policy=='omit':
                    rl[:,j]=0;dl[:,j]=0;mask[j,0]=True
                    if q<z:mask[j,1]=True
                    issues[(z,q,'TR')]='selected total recombination has no separately qualified thermal moment'
        if missing=='raise' and mask.any():raise ValueError('unresolved recombination thermal moments')
        for a in (rr,dr,rl,dl,tr,mask):a.setflags(write=False)
        return RecombinationThermalCoefficients(layout,t,rr,dr,rl,dl,tr,mask,MappingProxyType(self.provider.source_sha256),MappingProxyType(issues))


def free_free_coefficients(layout,temperature_K,*,gaunt_factor,temperature_scope="warm"):
    """Bolometric electron-ion Kramers cooling, explicit positive mean Gaunt factor.

    Factor may be scalar or broadcastable to (nT,nstage); not a spectral table.
    Neutral and bare stages are handled by ionic charge, not nuclear charge.
    """
    t=_temperature(temperature_K, temperature_scope);q=np.concatenate([np.arange(z+1) for z in layout.atomic_numbers]);g=np.broadcast_to(np.asarray(gaunt_factor,float),(len(t),layout.nstages))
    if not np.isfinite(g).all() or np.any(g<=0):raise ValueError('positive finite bolometric Gaunt factor required')
    return FF_CONSTANT*np.sqrt(t[:,None])*q[None,:]**2*g


@dataclass(frozen=True)
class ChargeExchangeEnergyRates:
    keys: tuple
    event_rate: np.ndarray
    ground_defect_eV: np.ndarray
    potential_power: np.ndarray
    signed_thermal_cooling: np.ndarray | None
    valid: np.ndarray
    source_sha256: object


def charge_exchange_energy_rates(state,cx,ip,*,thermal_model='unresolved',outside='raise',invalid='raise',temperature_scope='warm'):
    """Positive defect = ionic potential increases; negative = release.

    'ground_state_kinetic' assumes ground-state products and all energy defect
    exchanged with thermal motion, not an atomic branching prediction.
    Default reports only the potential-energy ledger, with thermal power None.
    """
    if thermal_model not in ('unresolved','ground_state_kinetic'):raise ValueError('invalid CX thermal model')
    _temperature(state.temperature_K, temperature_scope);n,_,_=_density(state)
    keys,rates,valid=cx.evaluate(state.layout,state.temperature_K,outside=outside,invalid=invalid)
    event=np.empty_like(rates);defect=np.empty(len(keys))
    for j,(zr,qr,zi,qi) in enumerate(keys):
        event[:,j]=rates[:,j]*n[:,state.layout.stage_index(zr,qr)]*n[:,state.layout.stage_index(zi,qi)]
        defect[j]=ip.energy_eV(zi,qi,qi+1)-ip.energy_eV(zr,qr-1,qr)
    power=event*defect*_EV
    if not np.isfinite(power).all():raise ValueError('nonfinite CX energy power')
    return ChargeExchangeEnergyRates(keys,event,defect,power,power.copy() if thermal_model=='ground_state_kinetic' else None,valid,MappingProxyType({'cx':cx.sha256,'ip':ip.sha256}))


@dataclass(frozen=True)
class ModernThermalLossRates:
    baseline: object
    recombination: RecombinationThermalCoefficients
    ion_rr_power: np.ndarray
    ion_dr_power: np.ndarray
    ion_free_free_power: np.ndarray
    cx: ChargeExchangeEnergyRates | None
    electron_cooling: np.ndarray
    signed_partial_cooling: np.ndarray | None


def modern_thermal_losses(state,baseline_table,recombination,*,gaunt_factor,cx=None,ip=None,cx_thermal_model='unresolved',cx_outside='raise',cx_invalid='raise',temperature_scope='warm'):
    """Combine disjoint CEL/DI/EA, RR, DR and free-free ledgers, not GF2012.

    Recombination moments are evaluated at exact state temperatures. CX is
    separate; signed total is unavailable unless its thermal model is explicit.
    No thermal root solve or complete-physics assertion is made.
    """
    if not isinstance(state,PlasmaState) or state.layout!=recombination.layout or not np.array_equal(state.temperature_K,recombination.temperature_K):raise ValueError('recombination state mismatch')
    if (cx is None)!=(ip is None):raise ValueError('CX and ionization potentials must be supplied together')
    b=baseline_table.volume_rates(state)
    if not hasattr(b,'ion_process_power'):raise ValueError('modern CEL/DI/EA baseline required, not aggregate GF2012')
    n,ne,_=_density(state);weight=n*ne[:,None]
    rr=weight*recombination.rr_loss;dr=weight*recombination.dr_loss;ff=weight*free_free_coefficients(state.layout,state.temperature_K,gaunt_factor=gaunt_factor,temperature_scope=temperature_scope)
    electron=b.total_power+rr.sum(1)+dr.sum(1)+ff.sum(1)
    if not np.isfinite(electron).all():raise ValueError('nonfinite thermal ledger')
    c=None if cx is None else charge_exchange_energy_rates(state,cx,ip,thermal_model=cx_thermal_model,outside=cx_outside,invalid=cx_invalid,temperature_scope=temperature_scope)
    signed=None if c is None or c.signed_thermal_cooling is None else electron+c.signed_thermal_cooling.sum(1)
    return ModernThermalLossRates(b,recombination,rr,dr,ff,c,electron,signed)
