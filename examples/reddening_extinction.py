#!/usr/bin/env python3
"""Reddening/extinction examples."""

from __future__ import annotations

import numpy as np
from chianti_tools import ext


def main() -> None:
    waves = np.array([3727.0, 4861.0, 5007.0, 6563.0])
    relflux = np.array([100.0, 100.0, 1200.0, 286.0])
    c_hbeta = 1.0

    print("f(lambda), GAL:", ext.redlaw(waves, ext_law="GAL"))
    print("f(lambda), CCM:", ext.redlaw_ccm(waves, rv=3.1))
    print("deredden relative flux:", ext.deredden_relflux(waves, relflux, c_hbeta))

    obs_ha_hb = 4.0
    int_ha_hb = 2.86
    c = ext.c_hbeta_from_balmer(
        observed_ratio=obs_ha_hb,
        intrinsic_ratio=int_ha_hb,
        wavelength_num=6563.0,
        wavelength_den=4861.0,
    )
    print("c(Hbeta) from Halpha/Hbeta:", c)
    print("E(B-V):", ext.ebv_from_c_hbeta(c))


if __name__ == "__main__":
    main()
