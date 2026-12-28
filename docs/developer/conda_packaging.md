# Conda packaging (v0.6.12 draft)

This milestone adapts XSTAR-tools' conda-forge v1 (rattler-build) recipe.
It is a candidate recipe, not a published conda-forge package.

## Source and version policy

The v0.6.12 recipe is a draft pinned to the version, with an intentionally invalid SHA-256 placeholder until the exact qualified sdist is available on PyPI. Replace it with the SHA-256 of that artifact, not the GitHub archive or an independently built sdist. Conda-forge review/qualification is separate. The installed recipe test checks the three native ABIs with manufactured rates; it does not repeat scientific campaigns.

## Architecture

- GNU Make builds C++ CEL, C++ PIE and Fortran CEL. No CMake or Ninja.
- conda-forge C++ and Fortran compiler activation supplies the compiler and
  system runtime dependencies; the compiler run exports handle runtime pinning.
- Build flags preserve the C++17/PIC/free-form Fortran and qualified FP controls.
- pip installs the sdist source locally with no dependency resolution or build
  isolation; no auditwheel/delocate or vendored PyPI runtime libraries.
- Full CHIANTI, RC and supplementary rate-fit tables are external; provenance metadata is included.
- GPL-3.0-only; recipe license points to the sdist LICENSE.
- Linux x86-64, Linux ARM64, macOS Intel and macOS ARM64 are intended native
  targets. The existing native build validates host architecture. No cross build
  is accepted silently. Windows is explicitly skipped and remains on PyPI.

## Build and test

In an available native conda/mamba environment:
```bash
conda create -n ct-conda-build -c conda-forge rattler-build
conda activate ct-conda-build
rattler-build build --recipe conda/recipe/recipe.yaml -c conda-forge
```
Run on the four target architectures, or use staged-recipes/feedstock CI.
The recipe runs import/pip-check and installed native ABI smoke checks (CEL C++/Fortran vs NumPy, an artificial adjacent-chain PIE probe, and doctor), without external data. No conda package is qualified until it builds and passes those tests. Manually test an installed candidate using:

```bash
python conda/recipe/test_native.py 0.6.12
```

Prior scientific captures remain privately frozen and are not replayed for this release.

## Staged-recipes and feedstock

Submit conda/recipe/ (recipe.yaml, build.sh, test_native.py) to conda-forge
staged-recipes. The feedstock configuration under conda/feedstock/ is a proposal
for native providers on all four targets; apply and rerender after feedstock
creation and confirm the resulting CI matrix. Native runners must be available.
Verify runtime linkage and actual public channel installation on each target.
Do not claim channel availability until CI builds and publishes the packages.
