# Public source vs private development evidence

Keep qualification scripts, compact frozen M0 numerical baseline, public milestone status files, and runtime release/legal checks tracked. Research snapshots, production emission stores, figures, raw workstation archives and all `qualification/synth/evidence*` directories remain local. Private planning lives in `qualification/private/planning/`. The existing evidence paths are retained so historical reproduction commands continue to work. A fresh public checkout will not contain these products; restore them from your private archive if reproducing real-data qualification.

`.gitignore` prevents adding **untracked** research products. It cannot untrack files already committed or erase prior Git history. `MANIFEST.in` separately excludes private research outputs from source distributions. Do not use `git add -f` on the ignored paths. Verify the compact baseline and public qualification tools are retained.

From a real Git checkout, first back up all local evidence outside Git. Review tracked ignored files under qualification:

```bash
git ls-files -ci --exclude-standard -- qualification/
```

After reviewing that list, untrack only those files without deleting working-tree copies:

```bash
git ls-files -ci --exclude-standard -z -- qualification/ | xargs -0 -r git rm --cached --
git status --short
git diff --cached --stat
```

Commit the reviewed changes; this does not reclaim space from past Git commits. Coordinate any history rewrite separately. Never upload unpublished research artifacts to a public GitHub release or Actions artifact. The complete local accepted archive includes private evidence; use the separate public-source archive for repository synchronization, and use the release workflow to build distributable wheels/sdist.

## M12.10.9 public source cleanup (26 December 2026)

Retain the public unit tests and all qualification Python/shell programs for
regressions, documented examples and CI. The immutable science baseline
qualification/baseline/scientific-baseline-full.json remains required
by the release gate. The full maintainer archive preserves frozen references
as well as legacy source manifests/deltas and baseline-run diagnostics.
The public checkout and sdist remove the superseded AMR source-manifest
JSONs and old baseline run outputs (not the pinned baseline); synth
historical evidence checksum lists are private, while acceptance summaries
remain public. The private-only manifest auditor requires the restored
private frozen-references tree. Public tests needing those receipts may
skip rather than regenerate them. No earlier science is requalified.

## M12.11.8 public source closeout

Keep all public qualification Python/shell programs, release and portable
checks, license notices, public status summaries and the pinned M0 baseline.
Exclude ignored historical checksums, source deltas, raw evidence, generated
outputs; these remain in
the private freeze. The compact M12.11.7 receipt audit passed without reruns.

## v0.6.14 / M12.14.5 public source candidate

All historical private frozen references, root candidate/freeze manifests, qualification receipt/evidence directories, generated logs, and obsolete baseline diagnostics remain solely in the maintainer archive. The compact M0 numerical baseline and public milestone status, release scripts, reusable qualification code, mathematical fixtures and tests are kept. Historical physical campaign drivers are retained as reproducibility source, not standalone CI commands; they require the exact private source and receipts plus external inputs. Public-only tests explicitly skip private-receipt gates when the entire private reference tree is absent; an incomplete or corrupt supplied private tree still fails. No private physical gate has been replaced by a synthetic PASS.
