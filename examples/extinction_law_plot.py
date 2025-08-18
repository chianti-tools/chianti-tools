"""Plot selected chianti-tools extinction laws as X(lambda)=A(lambda)/E(B-V).

This example compares a small set of available historical and IRAF-compatible
extinction laws.  The y-axis follows the common convention

    X(lambda) = A(lambda) / E(B-V) = R_V * A(lambda) / A(V)

The script writes ``extinction_law_plot.png`` in the current directory.
"""

import numpy as np
import matplotlib.pyplot as plt

import chianti_tools as ct
from chianti_tools import ext


wavelength = np.linspace(1000.0, 10000.0, 1200)

curves = [
    ("CCM", {"law": "CCM"}),
    ("IRAF_GAL", {"law": "IRAF_GAL"}),
    ("IRAF_GAL2", {"law": "IRAF_GAL2"}),
    ("IRAF_GAL3", {"law": "IRAF_GAL3"}),
    ("SMC", {"law": "SMC"}),
    ("LMC", {"law": "LMC"}),
    ("IRAF_SMC", {"law": "IRAF_SMC"}),
    ("IRAF_LMC", {"law": "IRAF_LMC"}),
]

plt.figure(figsize=(9, 7))
for label, kwargs in curves:
    x_lambda = ext.redlaw_x(wavelength, **kwargs)
    plt.plot(wavelength, x_lambda, label=label)

plt.xlabel("Wavelength (A)")
plt.ylabel(r"X($\lambda$) = A($\lambda$) / E(B-V)")
plt.title("Selected chianti-tools extinction laws")
plt.xlim(1000.0, 10000.0)
plt.ylim(-1.0, 18.0)
plt.legend()
plt.tight_layout()
plt.savefig("extinction_law_plot.png", dpi=150)
plt.close()

print("Saved extinction_law_plot.png")
print("Available laws:")
print(ct.list_ext_laws())
