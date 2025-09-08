#!/usr/bin/env python3
"""Demonstrate CEL ionic-abundance Monte Carlo propagation.

This example shows the public API for propagating line-intensity, H-beta,
Te, and ne uncertainties into a CEL ionic abundance.  It requires CHIANTI
atomic data and AtomNeb/rc2atomneb H I recombination data for H-beta.

For production observational work, pass the physical-condition distributions
returned by ``ct.calc_temperature(..., error_method="mc")`` and
``ct.calc_density(..., error_method="mc")`` as the ``temperature`` and
``density`` arguments.
"""

from __future__ import annotations

import chianti_tools as ct


def main() -> int:
    te = ct.DiagnosticResult(
        value=14000.0,
        err_minus=100.0,
        err_plus=120.0,
        unit="K",
        samples=None,
    )
    ne = ct.DiagnosticResult(
        value=2000.0,
        err_minus=300.0,
        err_plus=400.0,
        unit="cm^-3",
        samples=None,
    )

    try:
        abund = ct.calc_abundance(
            "o_iii",
            temperature=te,
            density=ne,
            wave=5007.0,
            line_flux=(1200.0, 30.0),
            hbeta_flux=(100.0, 2.0),
            error_method="mc",
            nsample=1000,
            sample_distribution="normal",
            ci=68,
            random_seed=123,
            level_num=5,
        )
    except Exception as exc:
        print("Could not run CEL abundance MC example:")
        print(f"  {exc}")
        print("Check that CHIANTI and rc_data roots are configured.")
        return 0

    print("O++/H+ from [O III] 5007:", abund)
    print("nominal I(5007)/I(Hbeta):", abund.ratio)
    print("samples kept:", abund.samples is not None)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
