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
