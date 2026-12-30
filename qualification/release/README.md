# PyPI release-candidate qualification

**v0.6.15:** M12.15.4 is provisional. Do not publish before M12.15.5 and explicit maintainer approval. The manual workflow is unchanged, including archive + SHA-256 evidence transport. The technical checks described below originated in M9; previous results do not qualify new builds.

Development base v0.3.134 technically accepted on all five platforms (run
48592782029, commit f72f2f45b92e0483cd6922ec7d2a3872c83d9a2b).
See M5_ACCEPT_v0.3.132.1.json for independently verified wheel hashes and
frozen scientific comparisons.

Run **PyPI cross-platform release** manually. The single
`.github/workflows/pypi-release.yml` workflow integrates the M5 portable
wheel build and consumer jobs directly, with versioned release-wheel artifact
names and no dependency on other workflow YAML files. Scientific consumer
qualification is unchanged. It builds five repaired wheels and runs the full 29-case,
596-value Python 3.12 frozen qualification, including the sole authorized
ARM64 exception. Each repaired wheel is then installed via pip's local
index selection on Python 3.10, 3.11, 3.12 and 3.13 on its native host
(20 combinations). Compatibility smoke checks exercise both CEL native
solvers and native PIE against Python, the atomic table payload, package
metadata, and console doctor. This is a compatibility smoke, not a new
scientific freeze for each NumPy release. The Linux consumer job tests a clean
compiler-free container; other compatibility jobs do not compile.

The source job builds an isolated PEP 517 sdist, inspects its boundary and
metadata, checks it with Twine, then installs it with pip in two independent
environments: native required and explicit CHIANTI_TOOLS_NATIVE=off.
The assembly job independently replays both frozen captures from every portable
qualification artifact, verifies exact repeatability, wheel RECORD and bundled runtime
hashes, matching run and commit, and every compatibility/source test.
It stages exactly five platform wheels and one sdist, plus SHA256SUMS and
qualification evidence. No py3-none-any fallback wheel is staged.

**No upload to PyPI or TestPyPI is performed by the build workflow.** The build and assembly jobs have read-only permissions; consolidated evidence also uses actions:read and never deletes artifacts. There is no publishing action or publishing credential. Candidate artifact
contains NOT_FOR_UPLOAD.txt. Before any public distribution, inspect precise
runtime source provenance, obtain or retain corresponding sources including
distribution patches/build scripts and review redistribution obligations.
The M5 notices are not a certification of those obligations. The macOS
minimum remains 15.0; only advertised CPython 3.10–3.13 are smoke-tested.
Conda-forge follows manual public release.

## Downloadable artifacts

- `chianti-tools-0.3.137-pypi-release`: the verified candidate, with five
  repaired wheels, one sdist, SHA256SUMS, qualification.json and
  NOT_FOR_UPLOAD.txt. Available only after successful assembly and Twine checks.
- `release-qualification-0.3.137`: available diagnostic evidence
  in its original directory, without duplicate distributions, plus job outcomes, commit and run ID.
  Collection runs even if qualification fails; missing/failed job evidence
  is not treated as a pass. Individual wheel/sdist artifacts remain available; redundant evidence artifacts remain on failed runs.

The release artifact follows the XSTAR-tools naming convention, but remains
an unpublished candidate until runtime redistribution obligations are reviewed.

## M7 release consolidation (v0.3.137)

The successful run retains five release-wheel-* artifacts, release-sdist,
release-qualification and the versioned PyPI release. Five platform jobs
each run all four Python versions in independent venvs. The native consumer
science gates and frozen comparator remain unchanged. The aggregate accepts
only matching same-run evidence and wheel hashes.

The diagnostic bundle contains no duplicate wheels/sdist. Starting with the
v0.6.14 public-source correction, the workflow packages the complete consolidated
evidence directory (including hidden files) as consolidated-evidence.tar.gz and
uploads that archive with its SHA256 sidecar. It downloads both and verifies
the sidecar and archive bytes. No automatic cleanup or artifact deletion is
performed; the original wheels, source, candidate and qualification artifacts
are retained subject to GitHub's normal retention settings. The historical
cleanup function remains fail-closed for explicit maintainer use, but is not
called by the workflow. This verification does not change scientific gates
or authorize publication.

See RUNTIME_REVIEW.md. The technical runtime inventory is not a legal
approval; publication is intentionally disabled.

## M9 — Manual publication

See TESTPYPI.md and the README for the manual TestPyPI/PyPI procedure.
The sole workflow is `.github/workflows/pypi-release.yml`. The former
development workflows are not required for this release workflow. There is no
automated publishing workflow. Existing v0.3.135 distributions can be
reviewed and published unchanged; a source-only v0.3.137 update does not
establish a v0.3.137 binary release. All prepublication scientific and
compatibility gates remain unchanged.
