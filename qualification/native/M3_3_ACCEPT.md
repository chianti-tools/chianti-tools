# M3.3 ACCEPT — chianti-tools v0.3.128.1
Date: 2026-12-09. Native Windows x86-64 UCRT64 ACCEPT; v0.3.128.1 is the accepted development base.

Maintainer artifact native-windows-x86_64(1).zip, SHA-256 d552d6457f1a098ed5c06d44d17beeea3470f76d65ee54c885a2a1b9d1b7dcba. Evidence under evidence/windows-x86-64-v0.3.128.1.
Windows AMD64, UCRT64 GCC/GFortran 16.2.0-7, binutils 2.47-5, native CPython 3.12.10, NumPy 2.3.5, SciPy 1.17.0, pytest 9.2.0.
- Clean compilation, PE32+ x86-64 DLL headers, all three usable backends; exports 9 C++ CEL, 8 Fortran CEL, 5 PIE.
- Runtime dependency checks PASS, GNU runtime DLLs resolved from UCRT64 bin.
- JUnit independently checked: 361 passed, no failures/errors/skips.
- Both captures v0.3.128.1 independently compared against unchanged v0.3.122 frozen science: 596 numeric leaves each, max relative difference 4.2204950966546565e-16 each.
- Complete science dictionaries exactly equal across both captures: 29 cases, including 13 MC cases.
- No full external database rerun on Windows; M0 real-data qualification remains the reference.
- Previous failed v0.3.128 artifact retained; this acceptance supersedes pending status in M3_3_FIX_STATUS.md. No scientific algorithms or tolerances changed.
