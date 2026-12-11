"""M12.5b: partial fixed-temperature electron thermal diagnostics.

Only FS10 primary/mean-Auger heat and GF2012 aggregate cooling are included.
No thermal root, Compton exchange, CX energetics or radiation transport.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .cooling import IonCoolingTable, IonCoolingRates, _readonly
from .coupled import CoupledEquilibriumResult, SecondaryFeedback
from .auger_deposition import AugerDepositionLedger

KB_ERG_K = 1.380649e-16
__all__ = ['ThermalDiagnostics', 'fixed_temperature_diagnostics']

@dataclass(frozen=True)
class ThermalDiagnostics:
    """Partial local ledger (erg cm^-3 s^-1); times in seconds.

    Thermal energy is ideal monatomic ions/atoms plus free electrons,
    at one common temperature. Times are instantaneous, not evolution times.
    Zero denominator is represented by infinity (including 0/0).
    """
    cooling: IonCoolingRates
    primary_heat: np.ndarray
    auger_heat: np.ndarray
    total_heat: np.ndarray
    net_power: np.ndarray
    thermal_energy_density: np.ndarray
    heating_time_s: np.ndarray
    cooling_time_s: np.ndarray
    net_time_s: np.ndarray


def fixed_temperature_diagnostics(result: CoupledEquilibriumResult, cooling_table: IonCoolingTable):
    """Evaluate partial H-C on the final state, without re-solving populations.

    Requires the separate primary/Auger deposition ledger. Never promotes
    fluorescence, excitation, ionization or unresolved energy to heat.
    Reject inconsistent arrays, charge or unconverged results. Historical
    cooling extrapolation remains flagged in the returned cooling ledger.
    """
    if not isinstance(result, CoupledEquilibriumResult) or not isinstance(cooling_table, IonCoolingTable):
        raise TypeError('require coupled equilibrium result and ion cooling table')
    led = result.auger_deposition
    if not isinstance(led, AugerDepositionLedger) or not isinstance(result.secondary, SecondaryFeedback):
        raise ValueError('require combined primary/Auger deposition ledger')
    state = result.equilibrium.state
    c = cooling_table.volume_rates(state)
    shape = state.temperature_K.shape
    def vector(x, name):
        a = np.asarray(x, dtype=float)
        if a.shape != shape or not np.isfinite(a).all() or np.any(a < 0):
            raise ValueError(f'invalid {name}')
        return a
    def consistent(a,b):
        return np.all(np.abs(a-b) <= 2e-10*np.maximum(np.abs(a),np.abs(b)))
    for x in (result.stationarity_residual,result.feedback_rate_error):
        if np.any(vector(x,'equilibrium residual') > 1e-9):
            raise ValueError('equilibrium residual exceeds qualified tolerance')
    if not consistent(vector(result.equilibrium.electron_density_cm3,'electron density'),c.electron_density_cm3):
        raise ValueError('inconsistent electron density')
    p=vector(led.primary.heat_power,'primary heat'); a=vector(led.auger.heat_power,'Auger heat')
    h=vector(result.secondary.heat_power,'combined heat')
    if not consistent(p+a,h):
        raise ValueError('primary and Auger heat do not close')
    with np.errstate(over='ignore',invalid='ignore'):
        net=h-c.total_power
        u=1.5*KB_ERG_K*state.temperature_K*(c.electron_density_cm3+state.hydrogen_density_cm3*state.abundance_per_H.sum())
    if not np.isfinite(net).all() or not np.isfinite(u).all():
        raise ValueError('nonrepresentable thermal diagnostic')
    def times(power):
        with np.errstate(over='ignore',divide='ignore',invalid='ignore'):
            return np.divide(u,power,out=np.full(shape,np.inf),where=power>0)
    return ThermalDiagnostics(c,*map(_readonly,(p,a,h,net,u,times(h),times(c.total_power),times(abs(net)))))
