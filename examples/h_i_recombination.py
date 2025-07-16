"""H I recombination-line emissivity and wavelength/energy helper example.

This example requires AtomNeb/rc2atomneb rc_data.  Use either a bundled
``rc_data`` folder, ``rc.set_rc_root(...)``, or ``ct.download_rc()``.
"""

from chianti_tools import rc


def main() -> None:
    temperature = 10000.0
    density = 5000.0

    # H beta is the default H I line; SH95 case B is the default source.
    j_hbeta = rc.calc_emiss_h_i_rl(temperature, density)
    j_halpha = rc.calc_emiss_h_i_rl(temperature, density, wavelength=6562.8)

    print("H I SH95 case-B emissivities")
    print(f"H beta  4861.33 A: {j_hbeta:.6e} erg cm^3 s^-1")
    print(f"H alpha 6562.80 A: {j_halpha:.6e} erg cm^3 s^-1")

    print("\nSelected Balmer and Paschen lines")
    for label, wave in [("H gamma", 4340.47), ("H delta", 4101.74), ("P10", 9014.91)]:
        upper, lower = rc.h_i_wavelength_to_transition(wave)
        emiss = rc.calc_emiss_h_i_rl(temperature, density, wavelength=wave)
        print(f"{label:8s} {upper}->{lower} {wave:.2f} A: {emiss:.6e} erg cm^3 s^-1")

    print("\nGeneric dispatcher")
    print(rc.calc_emiss_rl("h_i", temperature, density, 4861.33))

    print("\nWavelength/energy helpers")
    print("First five H I wavelengths [A]:", rc.get_h_i_wavelengths()[:5])
    print("First five H I wavelengths [um]:", rc.get_h_i_wavelengths(unit="um")[:5])
    print("First five H I photon energies [eV]:", rc.get_h_i_energies()[:5])
    print("First five generic H I photon energies [keV]:", rc.get_rl_energies("h_i", unit="keV")[:5])


if __name__ == "__main__":
    main()
