# v0.3.130 — M3.5 five-platform native qualification closure
Date: 2026-12-09. **Implementation complete; five-platform native CI closure pending.** Development base v0.3.129.2 (M3.4 accepted for packaging with explicit CT-M3.4-ARM64-NUMPY-001 exception).

## Scope
GNU Make only, GPL-3.0-only. No changes to scientific algorithms, native source, Makefiles, loaders, existing tests, datasets, frozen v0.3.122 baseline or strict comparator. No pip/conda release yet. Existing native platform workflows remain available.

## Unified manual workflow
GitHub Actions -> Five-platform native qualification closure -> Run workflow on the v0.3.130 commit.

| Artifact | Runner | Compiler |
|---|---|---|
| native-linux-x86_64 | ubuntu-24.04 | GCC/GFortran |
| native-linux-arm64 | ubuntu-24.04-arm | GCC/GFortran |
| native-macos-x86_64 | macos-15-intel | Apple Clang/GFortran |
| native-macos-arm64 | macos-15 | Apple Clang/GFortran |
| native-windows-x86_64 | windows-2025 | MinGW-w64 UCRT64 GCC/GFortran |
| native-closure-summary | ubuntu-24.04 | independent replay audit |

Python 3.12 native architecture; NumPy 2.3.5, SciPy 1.17.0, pytest 9.2.0. All jobs reuse the existing proven native runners; fail-fast disabled for Linux and macOS matrices. Each successful job records checked-out Git SHA and workflow run/attempt, actual doctor version/platform/architecture, frozen baseline hash. Final audit requires all jobs successful and all reports from one source version, commit, run and attempt; if rerunning, **rerun all jobs**, not only failed jobs. Artifact uploads run even on failure. Workflow does not publish distributions.

## Gates
- Clean native compilation and binary architecture/dependency inspection, 22 required symbols, 3 usable native libraries.
- 361 or more tests passed, zero failures/errors/skips; verify JUnit.
- Frozen comparisons twice, complete 596 numeric leaves; exact repeated 29-entry science, including 13 fixed MC cases.
- Linux ARM64 only: original strict failures remain explicitly reported. Separate policy allows CT-M3.4-ARM64-NUMPY-001 only for the seven recorded paths and corresponding observed values within existing rtol=1e-10. All other errors fail. If ARM64 strictly passes, no exception used. No exception on other platforms.
- Audit independently reruns original comparator on all captures, replays exception policy, validates doctor, ABI, clean state, DLL dependency report, hashes, test XML, and exact repeatability. Requires matching per-run reports and provenance.
- Expected disposition PASS_WITH_AUTHORIZED_EXCEPTION if the known ARM64 discrepancy recurs; otherwise PASS. Strict scientific failures are not relabeled as passes.

## Local verification
Clean v0.3.130 Linux x86-64 native qualification passed: 361 tests, zero skips, 22 symbols, 3 native libraries, 2 x 596 exact numeric leaves, exact 29-case/13-MC repeatability. All three native binary SHA-256 hashes unchanged from v0.3.129.2. Historical five-platform artifact replay passed under original versions; wrong version and mixed attempt rejected. ARM64 exception negative tests passed. Workflow YAML validated. Historical evidence not counted as same-version closure.

## Pending native verification
Run the new unified workflow and return the five native artifact ZIPs and native-closure-summary.zip, even when a job fails. No external atomic database required. Formal v0.3.130 acceptance after actual same-version evidence reviewed. Full 1000-sample external-data freeze remains v0.3.123.1 reference; repeat during final distribution qualification. M4 packaging work follows closure, no scientific solver modification in this campaign.
