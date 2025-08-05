"""H I recombination examples for multiple Balmer and Paschen lines.

This example requires AtomNeb/rc2atomneb ``rc_data``.  Use a bundled
``rc_data`` folder, call ``rc.set_rc_root(...)``, set ``RC_ROOT``, or run
``ct.download_rc()`` before using the example.

The default H I source is SH95 case B.  PPB91 can be used for wavelengths
that are explicitly listed in the PPB91 H I table.
"""

from __future__ import annotations

import os

from chianti_tools import rc


def maybe_set_rc_root_from_env() -> None:
    root = os.environ.get("RC_ROOT")
    if root:
        # rc.set_rc_root(root)  # Optional: uncomment to override saved datapath.
        pass  # use saved datapath; uncomment the line above to override for this run


def main() -> None:
    maybe_set_rc_root_from_env()

    temperature = 10000.0
    density = 5000.0

    # Representative H I lines.  SH95 supports the hydrogenic transition grid
    # used by h_i_wavelength_to_transition(), including Balmer and Paschen lines
    # up to n_upper=25.
    lines = [
        ("H alpha", 6562.77),
        ("H beta", 4861.33),
        ("H gamma", 4340.47),
        ("H delta", 4101.74),
        ("P10", 9014.91),
    ]

    print("H I SH95 case-B emissivities for selected lines")
    print(f"T={temperature:g} K, ne={density:g} cm^-3")
    for label, wave in lines:
        emiss = rc.calc_emiss_h_i_rl(temperature, density, wavelength=wave)
        upper, lower = rc.h_i_wavelength_to_transition(wave)
        print(f"{label:8s} {upper:2d}->{lower:<2d} {wave:9.2f} A  {emiss:.6e} erg cm^3 s^-1")

    print("\nVectorized H I call")
    waves = [wave for _, wave in lines]
    print(rc.calc_emiss_h_i_rl(temperature, density, wavelength=waves))

    print("\nAvailable H I wavelength helpers")
    info = rc.get_h_i_wavelengths(return_info=True)
    balmer = [i for i, lo in enumerate(info["lower"]) if int(lo) == 2]
    print("First five Balmer wavelengths [A]:", info["wavelength"][balmer][:5])
    print("First five Balmer wavelengths [um]:", rc.get_h_i_wavelengths(unit="um", return_info=True)["wavelength"][balmer][:5])
    print("First five Balmer photon energies [eV]:", rc.get_h_i_energies(return_info=True)["energy"][balmer][:5])

    print("\nGeneric dispatcher")
    print("H beta:", rc.calc_emiss_rl("h_i", temperature, density, 4861.33))
    print("H I energies [keV], first five:", rc.get_rl_energies("h_i", unit="keV")[:5])

    # PPB91 is optional and contains only the wavelengths listed in its table.
    try:
        ppb_waves = rc.get_h_i_wavelengths(source="PPB91")
        if len(ppb_waves):
            wave = float(ppb_waves[0])
            emiss = rc.calc_emiss_h_i_rl(temperature, density, wavelength=wave, h_i_source="PPB91")
            print(f"\nPPB91 example at {wave:.2f} A: {emiss:.6e} erg cm^3 s^-1")
    except Exception as exc:  # noqa: BLE001 - example should remain optional
        print("\nPPB91 H I example skipped:", exc)


if __name__ == "__main__":
    main()
