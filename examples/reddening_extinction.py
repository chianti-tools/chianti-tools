#!/usr/bin/env python3
"""Reddening/extinction examples.

This example shows two ways to set the intrinsic Balmer decrement used to
estimate c(Hbeta) from an observed Halpha/Hbeta ratio:

1. the common fixed case-B approximation, Halpha/Hbeta = 2.86; and
2. a temperature- and density-dependent value from the H I recombination
   emissivities in ``chianti_tools.rc``.

The H I recombination example requires AtomNeb/rc2atomneb ``rc_data``.  Use a
bundled ``rc_data`` folder, ``rc.set_rc_root(...)``, or ``ct.download_rc()``.
"""

from __future__ import annotations

import numpy as np
from chianti_tools import ext, rc


def main() -> None:
    waves = np.array([3727.0, 4861.0, 5007.0, 6563.0])
    relflux = np.array([100.0, 100.0, 1200.0, 286.0])
    c_hbeta = 1.0

    print("f(lambda), GAL:", ext.redlaw(waves, ext_law="GAL"))
    print("f(lambda), GAL using law= alias:", ext.redlaw(waves, law="GAL"))
    print("X(lambda), GAL2:", ext.redlaw_x(waves, law="GAL2"))
    print("f(lambda), FM AVGLMC:", ext.redlaw(waves, law="FM", fmlaw="AVGLMC"))
    print("f(lambda), CCM:", ext.redlaw_ccm(waves, rv=3.1))
    print("deredden relative flux:", ext.deredden_relflux(waves, relflux, c_hbeta))
    print("dereddened intensity alias:", ext.deredden_intensity(waves, relflux, c_hbeta))


    print("\nRadio--Hbeta extinction from 5 GHz free-free continuum")
    c_radio = ext.c_hbeta_from_radio_hbeta(
        s_5ghz_jy=0.10,
        hbeta_flux=1.0e-11,
        temperature=10000.0,
        he_abund=0.11,
        he2_fraction=0.0,
    )
    print("S_5GHz, F(Hbeta)    : 0.10 Jy, 1.0e-11 erg cm^-2 s^-1")
    print("c(Hbeta) radio      :", c_radio)

    obs_ha_hb = 4.0

    print("\nBalmer decrement from a fixed intrinsic ratio")
    int_ha_hb_fixed = 2.86
    c_fixed = ext.c_hbeta_from_balmer(
        observed_ratio=obs_ha_hb,
        intrinsic_ratio=int_ha_hb_fixed,
        wavelength_num=6562.77,
        wavelength_den=4861.33,
    )
    print(f"observed Halpha/Hbeta  : {obs_ha_hb:.4f}")
    print(f"intrinsic Halpha/Hbeta : {int_ha_hb_fixed:.4f}  (fixed case-B approximation)")
    print("c(Hbeta):", c_fixed)
    print("E(B-V):", ext.ebv_from_c_hbeta(c_fixed))

    print("\nBalmer decrement from H I recombination emissivities")
    temperature = 10000.0
    density = 1000.0
    try:
        j_halpha = rc.calc_emiss_h_i_rl(temperature, density, wavelength=6562.77)
        j_hbeta = rc.calc_emiss_h_i_rl(temperature, density, wavelength=4861.33)
    except ValueError as exc:
        print("H I recombination data are not available:", exc)
        print("Use a bundled rc_data folder, rc.set_rc_root(...), or ct.download_rc().")
        return

    int_ha_hb_hi = j_halpha / j_hbeta
    c_hi = ext.c_hbeta_from_balmer(
        observed_ratio=obs_ha_hb,
        intrinsic_ratio=int_ha_hb_hi,
        wavelength_num=6562.77,
        wavelength_den=4861.33,
    )
    print(f"T_e, n_e              : {temperature:.1f} K, {density:.1f} cm^-3")
    print(f"Halpha emissivity     : {j_halpha:.6e} erg cm^3 s^-1")
    print(f"Hbeta emissivity      : {j_hbeta:.6e} erg cm^3 s^-1")
    print(f"intrinsic Halpha/Hbeta: {int_ha_hb_hi:.6f}  (SH95 H I case-B emissivities)")
    print("c(Hbeta):", c_hi)
    print("E(B-V):", ext.ebv_from_c_hbeta(c_hi))


if __name__ == "__main__":
    main()
