"""Delgado-Inglada et al. (2014) PN ionization-correction-factor example.

This example starts from already-derived ionic abundances relative to H+.
Use chianti_tools CEL/RL abundance functions to derive those ionic abundances
from spectra, then use chianti_tools.icf to estimate total elemental abundances.

Unlike ``pn_icf_abundance_workflow.py``, which demonstrates the classical
Kingsburgh & Barlow-style prescriptions, this example uses
``scheme="DMS14"``.  The DMS14 scheme implements the optical model-grid ICFs
of Delgado-Inglada, Morisset & Stasińska (2014, MNRAS, 440, 536).  DMS14 ICFs
use the oxygen ionization degree

    omega = O++ / (O+ + O++)

and, where needed, the helium ionization degree

    upsilon = He++ / (He+ + He++).

The returned objects include validity warnings when a requested DMS14 formula is
used outside its recommended ionization domain.
"""

import chianti_tools as ct
from chianti_tools import icf


# Example ionic abundances relative to H+.
# Replace these numbers with ionic abundances derived from your spectrum.
# The DMS14 optical ICFs generally require O+ and O++ because omega is used by
# the model-grid corrections.  Helium ions are optional for many no-He-II cases,
# but including He+ and He++ lets the O/Ne/S/Cl branches use upsilon where needed.
ions = {
    "He+": 0.105,
    "He++": 0.004,
    "O+": 1.2e-5,
    "O++": 3.5e-4,
    "N+": 2.4e-6,
    "Ne++": 7.0e-5,
    "S+": 1.5e-7,
    "S++": 4.5e-6,
    "Ar++": 8.0e-7,
    "Ar3+": 2.0e-7,
    "Cl++": 1.0e-8,
    "C++": 2.2e-4,
}

print("Available ICF schemes:", icf.list_icf_schemes())
print("Selected scheme: DMS14")
print()

omega = ions["O++"] / (ions["O+"] + ions["O++"])
upsilon = ions["He++"] / (ions["He+"] + ions["He++"])
print("DMS14 ionization variables")
print(f"omega   = O++/(O+ + O++)     = {omega:.4f}")
print(f"upsilon = He++/(He+ + He++)  = {upsilon:.4f}")
print()

print("DMS14 elemental abundances")
for element in ["He", "O", "N", "Ne", "S", "Ar", "Cl", "C"]:
    try:
        result = icf.calc_element_abundance(element, ions, scheme="DMS14")
    except Exception as exc:
        print(f"{element:>2s}: skipped ({exc})")
        continue
    print(
        f"{element:>2s}/H = {result.value:.4e}  "
        f"ICF={result.icf:.4g}  observed={result.observed:.4e}"
    )
    print(f"      {result.formula}")
    if result.note:
        print(f"      note: {result.note}")
    if result.warning:
        print(f"      warning: {result.warning}")

print()
print("DMS14 abundance ratios")
for ratio in ["N/O", "Ne/O", "C/O"]:
    try:
        result = icf.calc_element_abundance(ratio, ions, scheme="DMS14")
    except Exception as exc:
        print(f"{ratio:>4s}: skipped ({exc})")
        continue
    print(f"{ratio:>4s} = {result.value:.4e}  factor={result.icf:.4g}")
    print(f"       {result.formula}")
    if result.warning:
        print(f"       warning: {result.warning}")

print()
print("DMS14 total-abundance dictionary")
totals = icf.calc_total_abundances(
    ions,
    elements=("He", "O", "N", "Ne", "S", "Ar", "Cl", "C", "N/O", "Ne/O", "C/O"),
    scheme="DMS14",
    skip_missing=True,
)
for name, result in totals.items():
    print(f"{name:<4s} {result.value:.4e}")

print()
print("ADF helper")
cel_o2 = 3.5e-4
orl_o2 = 7.0e-4
print(f"ADF(O++) = ORL/CEL = {ct.calc_adf(orl_o2, cel_o2):.3f}")
print(f"log10 ADF(O++) = {ct.calc_log_adf(orl_o2, cel_o2):.3f}")

print()
print("Monte Carlo note")
print("Use icf.calc_total_abundances_mc(..., scheme='DMS14') or")
print("icf.calc_element_abundance_mc(..., scheme='DMS14') when the ionic")
print("abundances are DiagnosticResult objects or sample arrays from CEL/RL MC runs.")
