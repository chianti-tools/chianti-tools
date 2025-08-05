"""List available CHIANTI CEL wavelengths and photon energies.

This example shows how to inspect the transition wavelengths available for an
ion without using print_ionic().  Set CHIANTI_ROOT to a CHIANTI database root,
or use the bundled/saved data root managed by chianti-tools.
"""

import os

import chianti_tools as ct


if "CHIANTI_ROOT" in os.environ:
    # ct.set_root(os.environ["CHIANTI_ROOT"])  # Optional: uncomment to override saved datapath.
    pass  # use saved datapath; uncomment the line above to override for this run

ion = "o_iii"

print("--- All O III transition wavelengths in the CHIANTI .wgfa file ---")
print(ct.get_wavelengths(ion))

print("\n--- O III wavelengths restricted to the first five levels ---")
print(ct.get_wavelengths(ion, level_num=5))

print("\n--- The same first-five-level wavelengths in microns ---")
print(ct.get_wavelengths(ion, level_num=5, unit="um"))

print("\n--- Photon energies for the same transitions, in eV and keV ---")
print(ct.get_energies(ion, level_num=5))
print(ct.get_energies(ion, level_num=5, unit="keV"))

print("\n--- Transition metadata ---")
info = ct.get_wavelengths(ion, level_num=5, return_info=True)
for lo, up, wave, aval in zip(info["level1"], info["level2"], info["wavelength"], info["a_value"]):
    print(f"{up:2d}->{lo:<2d}  {wave:10.4f} A  A={aval:.3e} s^-1")
