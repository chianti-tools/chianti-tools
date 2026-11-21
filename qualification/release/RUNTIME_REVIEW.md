# M7 runtime redistribution readiness

The release job inventories every vendored runtime binary by wheel member and
SHA-256, checks the project License-Expression and existing license texts,
and emits runtime-audit.json. Unknown runtime families or hash mismatches fail.
This is a technical inventory, NOT legal clearance.

The accepted v0.3.133.2 evidence shows Linux GCC-toolset 14.2.1 compilers
alongside AlmaLinux 8.5.0 runtime packages; do not infer the runtime source
solely from compiler version. macOS Homebrew GCC 16.2.0 includes formula
patches; Windows MSYS2 GCC 16.2.0-7 and winpthreads
14.0.0.r777.g38da246f8-2 have different package provenance. These values
are historical, not pins for subsequent builds.

For each new wheel, use provenance.json (including candidate original file
hashes and package ownership), repair output and runtime-audit.json. Verify
the actual originating binary, exact package version, source archive hash,
distribution patch set and build scripts; preserve the complete corresponding
source as applicable and document accessible distribution alongside binaries.
Candidate paths are not proof of identity after repair. If origin mapping is
ambiguous, resolve it with builder evidence before approval. Review vendor
copyright notices, LGPL terms for libquadmath, and winpthreads notices.
The GCC exception does not by itself establish that separately bundled
runtime libraries need no source review.

References:
- https://www.gnu.org/licenses/gpl-3.0.html (GPLv3, section 6)
- https://www.gnu.org/licenses/gcc-exception-3.1-faq.html
- https://gcc.gnu.org/onlinedocs/gfortran/Link-Options.html
- https://github.com/Homebrew/homebrew-core
- https://github.com/msys2/MINGW-packages

## Publication gate

No publishing job is enabled in v0.3.134. NOT_FOR_UPLOAD.txt remains present.
Corresponding-source review is PENDING until the maintainer verifies the
exact artifacts and makes the required source available. Technical M7 CI
success does not override this gate. Do not publish to TestPyPI or PyPI
until review and explicit authorization.

## Manual publication from v0.3.136 onward

See [TESTPYPI.md](TESTPYPI.md) and the root README for the current manual
procedure. The automated TestPyPI workflow is superseded. The versioned
approval file for a v0.3.135 release, once reviewed and committed, is
[runtime-source-approval-0.3.135.json](runtime-source-approval-0.3.135.json).
For subsequent release versions, use their corresponding versioned file.
Do not publicly distribute before source review and approval. The build
workflow never publishes; no GitHub/PyPI account linkage is required.
