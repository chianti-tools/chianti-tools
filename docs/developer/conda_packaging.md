# Conda packaging (v0.3.137)

This milestone adapts XSTAR-tools' conda-forge v1 (rattler-build) recipe.
It is a candidate recipe, not a published conda-forge package.

## Source and version policy

The recipe packages the existing v0.3.136.2 PyPI sdist, not a PyPI wheel.
The SHA-256 in the recipe matches the sdist and SHA256SUMS in the retained
v0.3.136.2 release bundle:

`349d63b396b5beceddd47881979a8dda0825da4b22a3de23e3bc6b1cc427aef0`

Before submission confirm PyPI serves exactly that file and hash:
```bash
python -m pip download --no-deps --no-binary=:all: chianti-tools==0.3.136.2 -d /tmp/ct-source
sha256sum /tmp/ct-source/chianti_tools-0.3.136.2.tar.gz
```
On macOS use `shasum -a 256`. Do not substitute a locally regenerated sdist.
The development source version v0.3.137 is not required on PyPI for this
first conda-forge submission. For a later release update the recipe version
and SHA-256 together to match the actual public sdist.

## Architecture

- GNU Make builds C++ CEL, C++ PIE and Fortran CEL. No CMake or Ninja.
- conda-forge C++ and Fortran compiler activation supplies the compiler and
  system runtime dependencies; the compiler run exports handle runtime pinning.
- Build flags preserve the C++17/PIC/free-form Fortran and qualified FP controls.
- pip installs the sdist source locally with no dependency resolution or build
  isolation; no auditwheel/delocate or vendored PyPI runtime libraries.
- Full CHIANTI and RC data are external; the compact atomic tables are included.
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
The recipe runs import/pip-check and installed native science smoke checks
(CEL C++/Fortran vs NumPy, PIE C++ vs Python, doctor and compact data).
No conda package is considered qualified until it builds and passes those tests.

After installing the built package into a clean Python 3.12 environment with
NumPy 2.3.5, SciPy 1.17.0 and pytest, run the frozen full reference replay from
a v0.3.137 checkout:
```bash
python qualification/conda/qualify_installed.py 0.3.136.2 conda-qualification-results
```
This compares both fixed captures against the original v0.3.122 baseline,
requires exact repeatability and retains only the previously authorized seven
Linux ARM64 NumPy exceptions. It is separate from the per-variant smoke gate
so later interpreter/NumPy variants are not forced to use reference versions.

## Staged-recipes and feedstock

Submit conda/recipe/ (recipe.yaml, build.sh, test_native.py) to conda-forge
staged-recipes. The feedstock configuration under conda/feedstock/ is a proposal
for native providers on all four targets; apply and rerender after feedstock
creation and confirm the resulting CI matrix. Native runners must be available.
Verify runtime linkage and actual public channel installation on each target.
Do not claim channel availability until CI builds and publishes the packages.
