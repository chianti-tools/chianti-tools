# Gnat & Ferland ion-by-ion cooling

Original files from the supplied Athena++ superwind atomic archive (`cooling/`),
retained byte-for-byte. Gnat, O. & Ferland, G. J. 2012, ApJS 199, 20,
[doi:10.1088/0067-0049/199/1/20](https://doi.org/10.1088/0067-0049/199/1/20).
See the original `ReadMe` for the elemental file map and abundance references.
The coefficient units are erg cm^3 s^-1 (the original ReadMe's coefficient
unit text is inconsistent with its stated volumetric expression).
Each numerical row: T [K], Z+1 ionic coefficients ordered neutral to bare,
then the elemental CIE coefficient. No abundance factor is applied to the
individual ionic coefficients. The CIE column is diagnostic only.

Cloudy 10.00 low-density optically thin electron kinetic cooling includes
collisional excitation, collisional ionization, recombination kinetic loss
(excluding ionization-potential radiation), and thermal bremsstrahlung.
Do not add overlapping CHIANTI/continuum losses. This is a mixed atomic-model
approximation when paired with modern CHIANTI fractions. No density-dependent,
neutral collision, molecular, dust or external PIE validation is implied.

`rt.GnatFerlandCooling` uses positive log-log interpolation of the printed
nodes, exact at nodes. Strict default bounds 10^4–10^8 K; `outside="superwind"`
explicitly holds the lowest coefficient fixed and scales the highest as
sqrt(T/Tmax), marked outside the table. Not physically qualified extrapolation.
Original hashes: `qualification/rt/m12_5a_atomic_sha256.json`.
Original numerical files and ReadMe are private pending redistribution review.
