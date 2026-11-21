# v0.3.123.1 — Full atomic data qualification (pending)
 
Use Linux with GNU Make, GCC/GFortran, Python, NumPy, pytest and GNU time. No CMake is needed. Use two fresh source trees (original v0.3.122 and candidate v0.3.123.1). The runner configures and restores their datapath files. Keep databases outside both trees; do not include databases in the returned results.

## 1. Prepare data
Use exactly the same database files for both versions. Prefer your existing full CHIANTI 11.0.2 uncleaned tree and full rc_data directory (including OIIlines_ABC). Record the CHIANTI version (VERSION or other release metadata), source URL and archive SHA256 if available. The runner records per-file SHA256 in its captures. For other releases, qualify separately and label the results.

If downloading on your machine:
- Official CHIANTI download page: https://www.chiantidatabase.org/chianti_download.html (follow current database link; the sandbox page linked to https://zenodo.org/records/24761971/files/CHIANTI_11.0.2_database.tar.gz ).
- rc_data repository: https://github.com/atomneb/rc2atomneb — the base repository is not the full SSB17 table.
- Optional SSB17: https://cdsarc.cds.unistra.fr/ftp/VI/150/DataFiles/OIIlines_ABC — place in rc_data/rc_o_iii_SSB17/OIIlines_ABC.
- Observations: https://doi.org/10.26093/cds/vizier.22570058 — obtain original uncompressed table4.dat, table6.dat, table7.dat, table8.dat, table11.dat, table12.dat and table13.dat from J/ApJS/257/58.

Use the package downloader for recombination data if needed (from source with PYTHONPATH=src):
```python
import chianti_tools as ct
from chianti_tools import rc
ct.download_rc()
ct.download_rc_oii()
```
For pre-existing OIIlines_ABC, build the Case-B cache once **before both captures** (avoids data manifest changes between runs):
```python
from chianti_tools import rc
rc.build_o_ii_ssb17_orl_b_cache(source="/absolute/path/rc_data/rc_o_iii_SSB17/OIIlines_ABC", overwrite=False)
```
Do not treat OIIlines_ABC.txt as the full data. The download registry's old direct CHIANTI URL returned 404 in this environment; no registry or downloader changes were made in this scientific milestone.

## 2. Run
On Fedora if dependencies are missing:
```bash
sudo dnf install gcc-c++ gcc-gfortran make time python3 python3-pip
python3 -m venv ~/venvs/chianti-qual
source ~/venvs/chianti-qual/bin/activate
python -m pip install numpy pytest
```
Extract both source archives in separate directories. Set absolute paths below to your existing files. From the candidate root:
```bash
NSAMPLE=1000 bash qualification/real_data/run_local.sh \
    /path/to/chianti-tools-v0.3.122 \
    /path/to/chianti \
    /path/to/rc_data \
    /path/to/ApJS257_58 \
    /path/to/qualification-results
```
This builds both native libraries, runs existing regressions and captures real-data CEL populations, emissivities, diagnostics, scalar/MC abundances, cross diagnostics, RL emissivities/abundances and PIE with fixed seeds. It runs observational PB6 workflows, ORL MC, and the multi-object PIE reference example, logs wall time/peak RSS per example, and compares frozen capture results. Scripts that print failures or skip rows can exit zero; inspect their logs rather than interpreting process exit status as scientific acceptance. The capture stops the runner if any requested case fails. The full-data branch and observational runner have not been executed in this sandbox; if errors occur, send the logs without changing scientific code.

For final qualification, repeat with NSAMPLE=10000 and a fresh results directory. Avoid other heavy jobs or concurrent tests. If native libraries were built previously with different compilers, use fresh extracted trees.

## 3. Send evidence
```bash
tar -czf chianti-qualification-results.tar.gz -C /path/to qualification-results
```
Send this archive only (not the multi-GB data). Include database release metadata and the archive hashes separately if available. Inspect PB6 results against published intervals with atomic-data differences in mind; exact reproduction of the published analysis is not assumed. Review all observations and cross-backend diagnostic outputs; capture parity is not by itself full qualification. Do not proceed to M1 until reviewed.

## Sandbox evidence
- Disk space: approximately 19 GB free.
- Direct official CHIANTI download URL returned HTTP 404. Official HTML provided an alternative Zenodo link; download transferred 82,062,324 of 607,363,221 bytes in 100 seconds before the attempt timed out (roughly 10–11 more minutes estimated). The incomplete tarball was not used.
- rc2atomneb ZIP downloaded successfully, Git archive comment 639c7e35278c4d580a24a603f7d2195f1a76816a; 5.9 MB extracted rc_data. Full SSB17 and CDS table4 attempts returned 404. No real observational table was available.
- Original v0.3.122 and candidate v0.3.123.1: 53 captured numeric values exactly identical across 18 successful cases (15 RL and 3 PIE). Both produced zero O II emissivity and nonfinite abundance using the incomplete repository fixture. The ORL MC example also produced NaN for O II; no failure is waived.
- Candidate regression: 351 passed, 0 failed, 0 skipped after adapting only the version-format test to allow the requested fourth version component. Scientific tests, algorithms, native Makefiles and libraries' source unchanged.
- Full CHIANTI CEL, full SSB17 O II, observational comparison: NOT RUN. M0 extension remains PENDING, not accepted.
