# Conda packaging

The v0.6.15 recipe under `conda/recipe/` is a private review candidate for
M12.15.4, not a published feedstock update. The recipe is delivered alongside
the GitHub source, outside the sdist, so its source hash is not self-referential.

## Source and version policy

Use the exact **approved, published PyPI sdist**, not wheels or a regenerated
archive. The staged recipe version is 0.6.15, build number 0; its checksum
identifies the locally built review sdist only. Once publication is approved,
download the actual PyPI sdist, compare SHA-256 with the approved artifact
and update the feedstock only with that verified hash. Do not submit this
recipe or start public feedstock builds while review is pending.

## Native architecture

GNU Make builds C++ CEL, C++ PIE and Fortran CEL. Conda compiler activation
supplies compiler and runtime dependencies; no wheel-repair vendoring. The
optional standalone RT backend remains separate. The five targets are:

- Linux x86-64 (`linux-64`) and Linux ARM64 (`linux-aarch64`)
- macOS Intel (`osx-64`) and Apple Silicon (`osx-arm64`)
- Windows x86-64 (`win-64`), native MinGW-w64 UCRT64 toolchain

The native build and installed-library tests must pass individually, including
both module and command-line doctor invocations on Windows. Do not waive a
nonzero doctor result. The full CHIANTI and RC datasets remain external.
Source-specific redistribution review of supplementary tables remains pending.

## Build and qualification

On a native target with rattler-build and conda-forge compilers, use the
approved recipe after its PyPI source is available. For private prepublication
testing, copy the recipe and replace the remote URL with a local absolute
file URI to the exact staged sdist, keeping the hash. Never commit this local
URI to the feedstock.

```bash
rattler-build build --recipe conda/recipe/recipe.yaml -c conda-forge
```

The recipe checks imports, pip metadata, installed C++/Fortran CEL and C++ PIE
smokes, and both doctor invocations. The feedstock config is a proposal for
native providers; rerender with conda-smithy and verify all five build and
test results and available versions on the channel after approval. Neither
PyPI publication nor the proposed config alone establishes Conda availability.
