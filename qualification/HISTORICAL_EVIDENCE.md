# Historical qualification evidence (v0.3.136.2)

The historical M1–M3 raw evidence from v0.3.136.1 is retained separately in
`CHIANTI_TOOLS_HISTORICAL_EVIDENCE_v0.3.136.1.zip`: 1,093 files,
18,326,577 uncompressed bytes, with original repository-relative paths.
Archive SHA-256:
`6c312eed15cf2b2e8fbebb38eae32e012b393b11bfb23f1aeaa0c67cc00f92a6`.

The archive contains the complete original `qualification/m1/evidence/`,
`qualification/m2/evidence/`, and `qualification/native/evidence/` trees,
including failed-run diagnostics. SHA256SUMS covers every evidence file.
Keep it outside the source checkout and do not publish it as a wheel or sdist.

From the source checkout, to verify and replay historical evidence:

```bash
unzip ../CHIANTI_TOOLS_HISTORICAL_EVIDENCE_v0.3.136.1.zip -d ../historical-evidence
(cd ../historical-evidence && sha256sum -c SHA256SUMS)
python qualification/native/check_closure_audit.py --evidence-root ../historical-evidence
python qualification/native/check_arm64_exception.py --evidence-root ../historical-evidence
```

Use GNU sha256sum or, on macOS, shasum -a 256 -c SHA256SUMS.
The scripts also accept the legacy in-tree layout for old checkouts.
These are historical replays, not qualification of new binaries.
The release workflow independently generates and verifies current-run evidence.
Retain all scientific tests, baseline files, authorized ARM64 exception,
acceptance summaries, licensing notices, and scientific tolerances.

For existing Git checkouts, remove the three tracked evidence directories
when updating to v0.3.136.2; .gitignore does not untrack existing files.
No Git history rewrite is required.
