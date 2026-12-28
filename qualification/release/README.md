# v0.6.12 release-candidate qualification

The scientific M12.12.1–6 freeze is accepted and kept private. The existing
historical 29-case frozen comparator and its baseline hash are retained as
historical scientific evidence, not rerun in this public closeout. The earlier
portable science gate is not claimed to have passed for the new wheels.

## Portable release gate

Run **PyPI cross-platform release** (manual workflow_dispatch) on the exact
public candidate commit. It builds and repairs native wheels for Linux x86_64
and aarch64, macOS x86_64 and arm64 (15.0+), and Windows x86_64; verifies
wheel tags, RECORD, architecture, vendored-library hashes, native symbol
loading and dependency resolution. The consumer test uses manufactured
population-rate and adjacent-chain ABI probes and verifies absence of external
atomic payloads. It runs the same native smoke on CPython 3.10–3.13 on all
five targets (20 combinations). Linux consumer runs without compiler tools.
Source installs exercise native-required and explicit Python-only modes.
The same-run assembly checks all artifacts, receipts and hashes.
The summary explicitly records science_cases=0. No scientific campaigns
are repeated.

Download five versioned release-wheel artifacts, release-sdist, consolidated
release-qualification evidence, and assembled candidate. Require same commit
and run ID and successful source, five portable and 20 compatibility receipts.
No automatic publication is enabled. Follow RUNTIME_REVIEW.md and TESTPYPI.md:
complete actual binary runtime-source review and explicit approval before
upload. NOT_FOR_UPLOAD.txt must remain until the reviewed artifact is approved.

## Local installation check

From the clean checkout, using Python 3.12, NumPy and SciPy, and installed
setuptools/wheel, build an off-mode wheel (not a release native wheel):

```bash
CHIANTI_TOOLS_NATIVE=off python -m pip wheel --no-deps --no-build-isolation . -w wheelhouse
python -m venv /tmp/ct-off
/tmp/ct-off/bin/python -m pip install wheelhouse/chianti_tools-0.6.12-py3-none-any.whl
/tmp/ct-off/bin/python qualification/release/pip_smoke.py 0.6.12 off.json --mode off --distribution wheelhouse/chianti_tools-0.6.12-py3-none-any.whl
/tmp/ct-off/bin/python qualification/release/test_external_atomic_path.py
python qualification/release/test_pip_smoke_isolation.py
```

Source structural guard: `python qualification/release/check_sdist.py 0.6.12 dist/chianti_tools-0.6.12.tar.gz`.
No external data or scientific campaign is needed for these checks. Research
tests requiring authorized source files or private scientific receipts are
separate from release CI. The full historical freeze remains untouched.
