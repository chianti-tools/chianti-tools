#!/usr/bin/env python3
"""Prescribed H/He ionic fractions and photon-conserving radial attenuation."""
from pathlib import Path
import numpy as np
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED
from chianti_tools.rt.state import IonLayout, PlasmaState
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity

def main():
    atomic = Path(__file__).resolve().parents[1] / "atomic"
    layout = IonLayout((1, 2))
    prepared = PreparedIonicOpacity(
        atomic, layout, EnergyGrid.logarithmic(10., 1000., 30),
        align_thresholds=True)
    shells = SphericalShellGrid(np.geomspace(1e18, 1e19, 129))
    n = shells.nshells
    x = np.linspace(0.01, 0.95, n)
    fractions = np.column_stack((x, 1-x, x, 0.5*(1-x), 0.5*(1-x)))
    plasma = PlasmaState(layout, np.full(n, 1e4), np.geomspace(100., 1., n),
                         [1., 0.1], fractions)
    sed = SED([10., 1000.], [1e38, 1e36])
    source = prepared.grid.bin(sed)
    result = prepared.transport(shells, plasma, source, threads=1)
    print("shells, groups:", result.opacity_cm1.shape)
    print("incident photons/s:", source.photon_rate_s.sum())
    print("escaping photons/s:", result.photons.escaped_photon_rate_s.sum())
    print("maximum group closure:", np.max(np.abs(result.photons.group_relative_closure)))

if __name__ == "__main__":
    main()
