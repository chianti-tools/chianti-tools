# Manual TestPyPI/PyPI and runtime redistribution review

Only one expensive native build is needed. The existing **PyPI cross-platform
release** action builds/repairs all five wheels, runs the manufactured installed-backend smoke
and 20 compatibility gates (no scientific campaign replay), builds the sdist, and produces the existing eight
artifacts. It does NOT publish. Keep that successful run and its artifacts.

## 1. Review and preserve exact source
Download the versioned pypi-release and release-qualification artifacts.
The former contains runtime-audit.json and runtime-source-approval.template.json.
The template binds every vendored library to the exact wheel SHA256, runtime
member hash, candidate original-file hash, build commit and run. It is PENDING,
not permission to publish. Never reuse an approval from a different build.

Use the original runtime provenance and actual vendor packages, not simply
the compiler version. Obtain and retain complete corresponding source (including
distribution patches and build scripts where applicable), required notices and
instructions; arrange public source access as required before distribution.
Review the exact runtime licenses, including LGPL rights. Source archives
are distinct from the CHIANTI atomic data and are not embedded in wheels.

For the accepted v0.3.134 evidence, starting points (do not assume unchanged):
- AlmaLinux 8.5.0-28.el8_10.alma.1 gcc source RPM, not GCC-toolset 14.2.1.
  Locate the exact SRPM in the AlmaLinux source repositories or vault.
- Homebrew GCC 16.2.0: upstream archive plus the exact formula, bottle receipt,
  patch files and applicable build scripts. Use the metadata in provenance.json.
- MSYS2 UCRT64 GCC 16.2.0-7 and winpthreads 14.0.0.r777.g38da246f8-2:
  exact source packages/PKGBUILD, patches and upstream sources.
  https://packages.msys2.org/ and https://github.com/msys2/MINGW-packages

Verify any downloaded source hash against trusted vendor records where
available; do not approve a mutable master branch URL or generic upstream
directory as corresponding source. Mirror/retain reviewed archives and
maintain access for recipients as required by applicable terms.

## 2. Complete the receipt (maintainer review)
Copy the generated template to
`qualification/release/runtime-source-approval-<version>.json` in the
repository (use the exact built version). For each binary select the actual original
candidate hash, enter exact package identity, notes explaining the mapping
and all corresponding source IDs. Sources are a dictionary keyed by ID:
```json
{
  "example-id": {
    "url": "https://your-public-source-host/exact-source-archive.tar.gz",
    "sha256": "REPLACE_WITH_ACTUAL_64_HEX_SHA256",
    "description": "Exact source, patches and build scripts for package/version",
    "source_and_patches_reviewed": false
  }
}
```
Multiple binaries may share source IDs. Map all binaries, no extras.
Set the review flags true and status APPROVED only after actual review;
include reviewer identity and explicit authorization. The local verifier
downloads every referenced archive without executing/extracting it and
verifies its hash. Human review remains required; checksums alone do not
establish legal compliance. The receipt is intentionally absent in this
source release, so the documented prepublication verification fails until it is completed. Manual Twine publication must not bypass this check.

Make the reviewed receipt and source availability information accessible
to recipients at the link in wheel runtime notices and package metadata.
Keep the approved record for each version.

## 3. Manual publication (v0.3.136 procedure)

No dedicated TestPyPI action or Trusted Publishing account linkage is
needed. Follow the root README. Use Twine with separate TestPyPI and PyPI
credentials, keeping tokens outside the repository. Use the exact same
approved dist/ files on both indexes. The receipt filename must match the
actual built version (v0.3.135 or later), not the documentation version.

Before production publication, verify the index inventory; optionally select
and hash-check a wheel for an additional local smoke test. From the source checkout, after
approval and TestPyPI upload, run:

```bash
python qualification/release/index_download.py inventory "$VERSION" "$BUNDLE/approval.json"
python qualification/release/index_download.py "$VERSION" "$BUNDLE/approval.json" /tmp/ct-index-wheel
```

The first verifies all six published hashes and actual sdist bytes; the
second selects the appropriate wheel and verifies its exact hash. Use a
fresh environment for the existing pip_smoke.py and, on compatible hosts,
qualify_wheel.py to repeat the unchanged frozen protocol if desired.
For v0.3.135 science capture, use v0.3.135 source fixtures/scripts rather
than the v0.3.136 version-specific portable guard.

Only local index testing is required for the agreed XSTAR-style manual
procedure; the five-platform prepublication CI qualification is retained.
Do not claim all five platforms were installed directly from TestPyPI
unless such tests were actually run. Do not repeat native builds solely
for publication.
