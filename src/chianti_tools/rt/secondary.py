"""Diagnostic high-energy electron partition, not a coupled thermal solver."""
import numpy as np

def secondary_energy_partition(power_erg_cm3_s,ionized_fraction,*,assume_high_energy=False):
    """Shull & van Steenberg (1985) asymptotic fits for H/He gas.

    Caller must isolate high-energy electron power (roughly >=300 eV),
    and adopt the common H/He ionization approximation. Remaining energy
    is not automatically heat. Outputs are volumetric powers and event rates.
    No feedback onto ionization or electron density is inferred here.
    """
    if assume_high_energy is not True: raise ValueError('explicit high-energy approximation required')
    p,x=np.broadcast_arrays(np.asarray(power_erg_cm3_s,float),np.asarray(ionized_fraction,float))
    if np.any(~np.isfinite(p)) or np.any(~np.isfinite(x)) or np.any(p<0) or np.any((x<0)|(x>1)): raise ValueError('invalid power or ionization fraction')
    h=.3908*(1-x**.4092)**1.7592;he=.0554*(1-x**.4614)**1.666;heat=.9971*(1-(1-x**.2663)**1.3163)
    remainder=1-h-he-heat
    return dict(hydrogen_ionization_power=p*h,helium_ionization_power=p*he,heat_power=p*heat,remaining_power=p*remainder,hydrogen_events_cm3_s=p*h/(13.6*1.602176634e-12),helium_events_cm3_s=p*he/(24.6*1.602176634e-12))
