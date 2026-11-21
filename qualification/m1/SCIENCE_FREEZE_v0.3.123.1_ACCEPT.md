# CHIANTI-tools v0.3.123.1 — M0 real-data qualification closure

Date: 2026-12-09. Disposition: ACCEPT for packaging scientific-regression baseline on the tested Linux x86-64 host, using the supplied cleaned CHIANTI 11.0.2 tree and full O II recombination data. This is not a blanket validation of all scientific methods or platforms.

## Evidence

User-provided qualification-results-scipy.tar.gz SHA-256:
35d9b052740335b20d3fc28aa0762f3ed1095ff53532c815e11c5401f6969c55.

Reference v0.3.122; candidate v0.3.123.1. Python 3.13.2, NumPy 2.5.5, pytest 9.2.0, GCC/GFortran 8.5.0 reported. SciPy installed for rerun, version not recorded. Linux EL8 x86-64. Baseline make reused existing libraries; candidate all three native libraries compiled, with clock-skew warnings. No source commit identity independently verified. Both captures report native C++/Fortran CEL usable, 9/9 and 8/8 symbols respectively; PIE capture enforces actual C++ evaluation.

Both runs: 351/351 tests passed, 71 capture cases, no capture errors, 1,000 MC samples. All 15,199 numeric leaves exactly equal; entire science JSON equal. Atomic manifests identical: 873 CHIANTI files (cleaned tree, not full original distribution), 66 RC files, including OIIlines_ABC and optical cache. Seven observational table SHA-256 hashes supplied. All nine observational/example logs identical except elapsed-time lines.

## Scientific reference values

O II 4649 emissivity at Te=10000 K/ne=5000 cm^-3: 4.663115107934914e-25 erg cm^3 s^-1; abundance for capture flux=1: 0.002659166611370957. Fixed-input O III Te=12772.008781021614 K; S II ne=1710.187561199068 cm^-3, identical across backends. Scalar O III abundance NumPy=3.5129728789898834e-5, C++/Fortran=3.5129728789899105e-5. Te/ne MC sample arrays identical across backends; abundance MC max relative difference 1.7844523466883685e-14.

PB6 C++ diagnostics: N II Te 11302 K; O III Te 14107 K; S II ne 1974; Ar IV ne 1671; Cl III ne 2441 cm^-3. He I mean Te 5695 K. ADF(O++)=4.02989, ADF(N++)=24.4687. O/H=3.93646e-4. Deterministic PIE ICF(O)=2.271955615871345, ICF(Ne)=1.9804861036430905. Hybrid PIE: 18 objects/components, 15 successful, all rows unchanged; PB6 Teff=230005 K.

## Frozen limitations (not regressions)

- Coupled MC NumPy vs native differs: Te median 70710.678 K in all, at upper search boundary; 778 NumPy and 725 native draws equal the maximum, respectively. Density medians 5140.669 vs 5054.797 cm^-3; sample-level max relative difference 4.7053 (Te) and 1.8819 (ne). C++ and Fortran agree exactly; each backend is exactly preserved across versions. Do not treat the coupled fixture as cross-backend scientific equivalence; investigate in a separate science revision.
- Hybrid PIE incomplete/non-success cases: Hb 4 shell, Hen 2-142, M 3-30. Missing optional fields contain NaNs by design in the printed output; no new status changes.
- Published PB6 differences remain, including Fe III abundances -79.05% and -73.20%, O+ -31.47%, Cl/H +42.63%, Ne/H -15.12%, Ar/H -12.30%. Reasons require separate scientific investigation; not assumed to be solely atomic-data versions. DMS14 formula-specific elemental ADF rows not calculated by this example. Preservation of existing outputs, not exact reproduction of paper, is the acceptance gate.
- SciPy absence reproduced five baseline failures in sandbox; installed SciPy resolves them. Require SciPy in scientific qualification and packaging runtime metadata; no scientific fallback changes within packaging campaign.
- Build provenance: baseline make did not force rebuild, candidate compiled with clock-skew warning; all tests passed. Rebuild from clean tree and check timestamps in M1. Upstream reference Git commit still unverified.
- No macOS, Windows, ARM or installed-package qualification yet; 10,000-sample and uncleaned database checks not required to establish the present 1,000-sample regression freeze.

## Performance (single workstation measurements, not formal performance gates)

Wall seconds baseline/candidate: capture 259.50/253.84; coupled MC NumPy 232.309/229.235, C++ 2.616/2.621, Fortran 2.403/2.410; PB6 equib diagnostics 29.27/29.99, C++ 1.70/1.68, Fortran 1.66/1.70; multi-object PIE 28.69/29.24. Capture peak RSS 77620/77656 KiB. Highest measured stage RSS CEL ionic-abundance example 111532/111348 KiB. No material overall regression apparent; noise and differing build provenance preclude strict performance claims.

## Next milestone
Freeze v0.3.122 as scientific algorithm reference and v0.3.123.1 as qualified packaging base. Proceed to v0.3.124 M1 platform-aware GNU Make. Keep exact frozen per-backend outputs and existing tolerances, all original science tests, and record new platform results. Use shorter MC qualification during intermediate milestones and retain full 1000-sample reference for final distribution closure. No change to source or release archive was made in this review.
