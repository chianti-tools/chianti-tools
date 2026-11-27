# M10 — Conda recipe architecture and documentation closure

Development version: v0.3.137. Base: user-supplied chianti-tools(3).zip
(v0.3.136.2, with successful Read the Docs build and generated oxygen figures).

## Implemented
- XSTAR-style v1 Conda recipe, pinned to the accepted v0.3.136.2 release sdist
  SHA-256 from its release manifest; verify exact public PyPI bytes before submission.
- Native C++/Fortran Make build uses conda compiler activation and runtime pinning.
- Four native build targets; Windows skipped; no CMake/Ninja.
- Installed test exercises all three native libraries and compact atomic data.
- Separate installed reference science capture/replay with frozen tolerances.
- Proposed four-platform feedstock settings; not an active feedstock.
- PyPI and Read the Docs links in README and project metadata; existing successful
  documentation configuration and figures retained.

## Local checks
- Original source/tests/baseline/atomic/figure files verified unchanged (190 files,
  excluding the intended package version constant).
- Recipe source SHA-256, source structure, license and version verified against
  the actual retained v0.3.136.2 release sdist.
- YAML and shell syntax, flag propagation and wrong-target/fast-math rejection pass.
- Installed native smoke against accepted manylinux x86-64 PyPI wheel passes.
  This validates test logic, not a conda-built artifact.
- Both Sphinx configs load and report 0.3.137; user reported successful hosted build.
- New sdist builds and contents/metadata pass. All existing release gates retained.

## Pending acceptance
- No Conda/rattler-build/compiler runtime environment available locally;
  actual Conda builds, linkage checks, frozen replay on new packages and public
  feedstock CI remain pending on all four platforms. No Conda package claim.
- Live PyPI lookup was unavailable; compare actual public sdist to the recipe
  hash before submitting. The development version need not be published first.
- Fresh v0.3.137 Sphinx HTML build not executed locally (Sphinx unavailable).
  No changes to accepted documentation configuration or figures.
