"""Photoionization-equilibrium (PIE) ion fractions and ICFs.

This module provides the reusable implementation behind the versioned
``pie_icf_from_oxygen`` command-line scripts.  It is intended to be imported
directly by user scripts and, later, by the package-level public API::

    from pie import calc_icfs, calc_ion_fractions

The two public routines serve different use cases.

``calc_icfs``
    Computes final, validity-filtered ionization correction factors (ICFs) from
    observed O+, O++, He+, and He++ ionic abundances.  The current scientific
    model is a two-zone O/He-constrained PIE solution: the code finds low- and
    high-ionization zones whose weighted mixture reproduces the observed
    ``O++/O+`` and ``He++/He+`` constraints, then evaluates ICFs for the
    requested elements.  Monte Carlo uncertainty propagation is available with
    ``error_method="mc"`` and ``mc_mode="solution_resample"``.

``calc_ion_fractions``
    Computes one-zone PIE ion fractions for a selected element or ion at a
    specified ionization parameter ``logu``/``u``, or from ``Q(H)``, radius, and
    density.  This is the PIE analogue of a CIE ion-fraction helper; unlike CIE,
    PIE depends on the radiation field in addition to ``Te`` and ``ne``.

Public result objects use readable attributes such as ``result.icf["O"]`` and
``result.two_zone.logu_high``.  Internally, ion arrays are indexed by
bound-electron number ``N=0..Z``: ``N=Z`` is neutral and ``N=0`` is fully
stripped.  Public dictionaries use spectroscopic labels such as ``O+``, ``O++``,
``He+``, and ``He++``.

Atomic data used by this module
-------------------------------

The rate-equation machinery follows the same atomic-data conventions used in
the Athena++ superwind PIE/NEI development branch.  The main data sources are:

* Voronov (1997), ADNDT, 65, 1:
  electron-impact collisional ionization fits.
* Badnell (2006), ApJS, 167, 334:
  radiative recombination fits.
* High-temperature dielectronic recombination fits distributed with Verner's
  atomic-data pages, based primarily on Aldrovandi & Pequignot (1973), Shull &
  van Steenberg (1982), and Arnaud & Rothenflug (1985).
* Low-temperature dielectronic recombination fits distributed with Verner's
  atomic-data pages, based primarily on Nussbaumer & Storey (1983, 1986, 1987).
* Verner & Yakovlev (1995), A&AS, 109, 125:
  partial/subshell photoionization cross-section fits.
* Verner et al. (1996), ApJ, 465, 487:
  total ground-state photoionization cross-section fits.
* Optional charge-transfer rates from the MAPPINGS V ``CHXDAT.txt`` tables,
  including Kingdon & Ferland (1996)-style H/H+ charge transfer and related
  He/He+ fits.  Charge exchange is off by default for ionized-nebula ICF work.
* Optional chlorine diagnostics may use NORAD ground-state photoionization
  tables for Cl II/III, CHIANTI 11 Cl RR/DR data, and Cloudy/Badnell
  ``badnell_rr.dat`` / ``badnell_dr.dat`` recombination tables.  These are not
  required for normal validity-filtered ICF production runs.

The default ICF output is not a raw unconstrained PIE value.  It is filtered
through DMS14-inspired validity limits in

    ``R_O = O++/O+`` and ``R_He = He++/He+``.

Outside the adopted validity domain, the returned ICF is replaced by the
selected classical/identity fallback.  Raw unstable values are only diagnostic
quantities and should not be used as final abundance corrections.
"""

from __future__ import annotations

import argparse
import json
import math
import ctypes
import time
import csv
import statistics
import random
import numpy as np
from dataclasses import dataclass, asdict, field
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

C_CGS = 2.99792458e10
H_CGS = 6.62607015e-27
EV_TO_ERG = 1.602176634e-12
KB_EV_PER_K = 8.617333262145e-5

ATOMIC_NUMBERS = {
    "H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8,
    "F": 9, "Ne": 10, "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15,
    "S": 16, "Cl": 17, "Ar": 18, "K": 19, "Ca": 20, "Sc": 21, "Ti": 22,
    "V": 23, "Cr": 24, "Mn": 25, "Fe": 26, "Co": 27, "Ni": 28, "Cu": 29,
    "Zn": 30,
}
SYMBOLS = {v: k for k, v in ATOMIC_NUMBERS.items()}

DEFAULT_OBSERVED_CHARGES = {
    "N": [1],       # N+
    "Ne": [2],      # Ne++
    "S": [1, 2],    # S+ + S++
    "Cl": [2, 3],   # Cl++ + Cl3+
    "Ar": [2, 3],   # Ar++ + Ar3+
    "C": [2],       # C++ as a common first option
}


@dataclass(frozen=True)
class ColFit:
    Z: int
    N: int
    dE_eV: float
    P: float
    A: float
    X: float
    K: float


@dataclass(frozen=True)
class RRFit:
    Z: int
    N_before: int
    A: float
    B: float
    T0: float
    T1: float
    C: Optional[float] = None
    T2: Optional[float] = None


@dataclass(frozen=True)
class HDRFit:
    Z: int
    N_after: int
    A: float
    B: float
    T0: float
    T1: float


@dataclass(frozen=True)
class LDRFit:
    Z: int
    N_after: int
    a: float
    b: float
    c: float
    d: float
    f: float
    order: int = 0


@dataclass(frozen=True)
class V96:
    Z: int
    N: int
    Eth: float
    Emax: float
    E0: float
    sigma0: float
    ya: float
    P: float
    yw: float
    y0: float
    y1: float


@dataclass(frozen=True)
class V95:
    Z: int
    N: int
    n: int
    l: int
    Eth: float
    E0: float
    sigma0: float
    ya: float
    P: float
    yw: float



@dataclass(frozen=True)
class ChiantiDRFit:
    """CHIANTI total dielectronic recombination fit.

    CHIANTI type-1 drparams store two arrays for total DR:
    E_i [K] and c_i [cm^3 s^-1 K^(3/2)] such that

        alpha_DR(T) = T^(-3/2) sum_i c_i exp(-E_i/T).

    The key used by this solver is alpha[N_after] for recombination
    N_after-1 -> N_after.  For a CHIANTI ion file cl_k, the recombining
    ion is Cl k, charge q=k-1, and N_before=Z-q, so N_after=N_before+1.
    """
    Z: int
    ion_number: int
    N_after: int
    energies_K: Tuple[float, ...]
    coeffs: Tuple[float, ...]
    source: str = "CHIANTI drparams"


@dataclass(frozen=True)
class BadnellDRFit:
    """Cloudy/Badnell total dielectronic recombination fit.

    Cloudy's badnell_dr.dat stores C_i and E_i rows keyed by nuclear charge
    Z and the number of core/bound electrons before recombination N_before.
    This solver stores the rate as alpha[N_after] for recombination
    N_after-1 -> N_after, where N_after=N_before+1.

        alpha_DR(T) = T^(-3/2) sum_i C_i exp(-E_i/T).
    """
    Z: int
    N_before: int
    N_after: int
    energies_K: Tuple[float, ...]
    coeffs: Tuple[float, ...]
    source: str = "Cloudy badnell_dr.dat"


@dataclass(frozen=True)
class NoradGroundPI:
    """Ground-state NORAD total photoionization cross section.

    The key is the initial ion bound-electron count N used by this solver.
    For chlorine, cl2.px.gd.txt is Cl II -> Cl III, i.e. initial N=16,
    and cl3.px.gd.txt is Cl III -> Cl IV, i.e. initial N=15.
    Energies are photon energies in eV and sigmas are total radiation-damped
    cross sections in cm^2.
    """
    Z: int
    N_initial: int
    energies_eV: Tuple[float, ...]
    sigmas_cm2: Tuple[float, ...]
    source: str = "NORAD px.gd"


@dataclass(frozen=True)
class ChargeExchangeRate:
    cx_type: int  # 0=H0 recomb, 1=He0 recomb, 2=H+ ion, 3=He+ ion
    Z: int
    ion_stage: int  # MAPPINGS convention: neutral=1, charge=ion_stage-1
    logT0: float
    logT1: float
    a: float
    b: float
    c: float
    d: float
    e4: float


@dataclass
class AtomicRateData:
    col: Dict[Tuple[int, int], ColFit]
    rr: Dict[Tuple[int, int], RRFit]
    hdr: Dict[Tuple[int, int], HDRFit]
    ldr: Dict[Tuple[int, int], List[LDRFit]]
    v96: Dict[Tuple[int, int], V96]
    v95: List[V95]
    # Indexed Verner & Yakovlev (1995) subshell rows for exact
    # superwind.cpp-style hybrid cross sections:
    #   E <= Verner96 Emax : Verner96 total ground-state fit
    #   E >  Verner96 Emax : sum Verner95 partial/subshell fits
    v95_by_zn: Dict[Tuple[int, int], List[V95]]
    norad_ground_pi: Dict[Tuple[int, int], NoradGroundPI]
    cl_photo_mode: str
    cl_chianti_dr: Dict[Tuple[int, int], ChiantiDRFit]
    cl_chianti_mode: str
    cl_badnell_dr: Dict[Tuple[int, int], BadnellDRFit]
    cl_recomb_mode: str
    # For low-ionization ions not covered by Badnell table1.dat, v1.05 can
    # optionally use the nearest available same-element RR fit as an approximate
    # fallback.  This prevents missing RR from artificially overionizing S/Ar/Cl,
    # but the output is flagged as approximate.
    rr_n_before_by_Z: Dict[int, List[int]]
    charge_exchange: List[ChargeExchangeRate]


@dataclass
class UeffSolution:
    logu_eff: float
    u_eff: float
    oxygen_ratio_observed: float
    oxygen_ratio_model: float
    teff: float
    te: float
    ne: float
    n_h: float
    sed: str
    oxygen_fractions: Dict[str, float]
    converged: bool
    message: str = ""


@dataclass
class PieIcfResult:
    solution: UeffSolution
    fractions: Dict[str, Dict[str, float]]
    icfs: Dict[str, float]
    icf_details: Dict[str, Dict[str, object]]
    oxygen_zone_icfs: Dict[str, float]
    oxygen_zone_details: Dict[str, Dict[str, object]]
    empirical_icfs: Dict[str, float]
    empirical_icf_details: Dict[str, Dict[str, object]]
    recommended_icfs: Dict[str, float]
    recommended_icf_details: Dict[str, Dict[str, object]]
    reference_icfs: Dict[str, float]
    he_plus: float
    he_plusplus: float
    he_plusplus_over_he_plus: Optional[float]
    he_total_over_he_plus: Optional[float]
    he_power_2_3_icf_o: Optional[float]
    oxygen_zone_icf_mode: str
    u_scaled_oxygen_target: Optional[Dict[str, object]]
    two_zone_model: Optional[Dict[str, object]]
    calibration_factors: Dict[str, Dict[str, float]]
    reference_comparisons: Dict[str, Dict[str, Dict[str, float]]]
    observed_charges: Dict[str, List[int]]
    coverage: Dict[str, Dict[str, object]]


def find_file(root: Path, candidates: Sequence[str]) -> Path:
    root = Path(root)
    for name in candidates:
        path = root / name
        if path.exists():
            return path
    basenames = {Path(x).name for x in candidates}
    for path in root.rglob("*"):
        if path.is_file() and path.name in basenames:
            return path
    raise FileNotFoundError(f"Could not find one of {candidates} under {root}")




def bundled_atomic_path() -> Path:
    """Return the nearest bundled PIE atomic-data directory.

    Source-tree installs keep the PIE atomic data at ``<project-root>/atomic``.
    Editable/source users may call this helper explicitly, but the public APIs
    also use it as a fallback when ``atomic_data_root`` is not provided.
    """
    here = Path(__file__).resolve()
    candidates = [
        here.parents[2] / "atomic" if len(here.parents) > 2 else None,
        here.parents[1] / "atomic" if len(here.parents) > 1 else None,
        Path.cwd() / "atomic",
    ]
    for cand in candidates:
        if cand is not None and cand.exists():
            return cand
    return Path("atomic")


def find_ctpie_library(pie_cpp_lib: Optional[str | Path] = None) -> Optional[Path]:
    """Locate the optional ``libctpie`` C++ PIE backend.

    Search order when ``pie_cpp_lib`` is not supplied:

    1. ``src/chianti_tools/cpp/libctpie.so`` beside this module;
    2. ``./libctpie.so`` in the current working directory;
    3. the legacy development names, if present, for backward compatibility.

    The caller may pass an explicit path to override discovery.  The function
    returns ``None`` when no candidate is found; higher-level code then falls
    back to the pure-Python backend.
    """
    if pie_cpp_lib not in (None, "", "auto"):
        return Path(pie_cpp_lib)
    here = Path(__file__).resolve()
    candidates = [
        here.parent / "cpp" / "libctpie.so",
        Path.cwd() / "libctpie.so",
        here.parent / "cpp" / "libpieicf_hheo_v1_41.so",
        Path.cwd() / "libpieicf_hheo_v1_41.so",
        Path.cwd() / "libpieicf_hheo.so",
    ]
    for cand in candidates:
        if cand.exists():
            return cand
    return None

def parse_col(path: Path) -> Dict[Tuple[int, int], ColFit]:
    data = {}
    with open(path) as f:
        for line in f:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split()
            try:
                Z = int(parts[-9]); N = int(parts[-8])
                dE = float(parts[-7]); P = float(parts[-6]); A = float(parts[-5])
                X = float(parts[-4]); K = float(parts[-3])
            except Exception:
                continue
            data[(Z, N)] = ColFit(Z, N, dE, P, A, X, K)
    return data


def parse_rec(path: Path) -> Dict[Tuple[int, int], RRFit]:
    data = {}
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("-") or s.startswith("Z|") or "|" not in s:
                continue
            parts = [p.strip() for p in s.split("|")]
            if len(parts) < 6:
                continue
            try:
                Z = int(parts[0]); N = int(parts[1])
                A = float(parts[2]); B = float(parts[3]); T0 = float(parts[4]); T1 = float(parts[5])
                C = float(parts[6]) if len(parts) > 6 and parts[6] else None
                T2 = float(parts[7]) if len(parts) > 7 and parts[7] else None
            except Exception:
                continue
            data[(Z, N)] = RRFit(Z, N, A, B, T0, T1, C, T2)
    return data


def parse_hdr(path: Path) -> Dict[Tuple[int, int], HDRFit]:
    data = {}
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 6:
                continue
            try:
                Z, N = int(parts[0]), int(parts[1])
                A, B, T0, T1 = map(float, parts[2:6])
            except Exception:
                continue
            data[(Z, N)] = HDRFit(Z, N, A, B, T0, T1)
    return data


def parse_ldr(path: Path) -> Dict[Tuple[int, int], List[LDRFit]]:
    data: Dict[Tuple[int, int], List[LDRFit]] = {}
    order_count: Dict[Tuple[int, int], int] = {}
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 7:
                continue
            try:
                Z, N = int(parts[0]), int(parts[1])
                a, b, c, d, ff = map(float, parts[2:7])
            except Exception:
                continue
            key = (Z, N)
            order = order_count.get(key, 0)
            order_count[key] = order + 1
            data.setdefault(key, []).append(LDRFit(Z, N, a, b, c, d, ff, order))
    return data


def parse_v96(path: Path) -> Dict[Tuple[int, int], V96]:
    data = {}
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 11:
                continue
            try:
                Z, N = int(parts[0]), int(parts[1])
                Eth, Emax, E0, sigma0, ya, P, yw, y0, y1 = map(float, parts[2:11])
            except Exception:
                continue
            data[(Z, N)] = V96(Z, N, Eth, Emax, E0, sigma0, ya, P, yw, y0, y1)
    return data


def parse_v95(path: Path) -> List[V95]:
    rows = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 10:
                continue
            try:
                Z, N, n, l = int(parts[0]), int(parts[1]), int(parts[2]), int(parts[3])
                Eth, E0, sigma0, ya, P, yw = map(float, parts[4:10])
            except Exception:
                continue
            rows.append(V95(Z, N, n, l, Eth, E0, sigma0, ya, P, yw))
    return rows


def parse_norad_px_gd(path: Path, *, Z: int, N_initial: int) -> NoradGroundPI:
    """Parse one compact NORAD *.px.gd.txt ground-state total PI file.

    Only the first ground-state block is used.  Columns are photon energy [Ry],
    photoelectron energy [Ry], sigma without damping [Mb], and total sigma with
    radiation damping [Mb].  Column 4 is converted from Mb to cm^2.
    """
    lines = Path(path).read_text(encoding="utf-8", errors="ignore").splitlines()
    i0 = None
    ntg = None
    for i, line in enumerate(lines):
        parts = line.split()
        if len(parts) == 3:
            try:
                z0, residual_n, ntg0 = map(int, parts)
            except ValueError:
                continue
            if z0 == Z and ntg0 > 0:
                i0 = i
                ntg = ntg0
                break
    if i0 is None or ntg is None:
        raise ValueError(f"could not find NORAD data block in {path}")
    idx = i0 + 1
    nread = 0
    while idx < len(lines) and nread < ntg:
        for tok in lines[idx].split():
            try:
                float(tok)
                nread += 1
            except ValueError:
                pass
        idx += 1
    idx += 1  # level-ID line
    if idx >= len(lines):
        raise ValueError(f"missing BE/ntot line in {path}")
    be_parts = lines[idx].split()
    if len(be_parts) < 2:
        raise ValueError(f"bad BE/ntot line in {path}: {lines[idx]!r}")
    ntot = int(float(be_parts[1]))
    idx += 2  # skip BE/ntot and ac
    ry_to_ev = 13.605693122994
    mb_to_cm2 = 1.0e-18
    energies: List[float] = []
    sigmas: List[float] = []
    for line in lines[idx:idx + ntot]:
        parts = line.split()
        if len(parts) < 4:
            continue
        try:
            e_ry = float(parts[0])
            sig_mb = float(parts[3])
        except ValueError:
            continue
        if e_ry > 0.0 and sig_mb >= 0.0:
            energies.append(e_ry * ry_to_ev)
            sigmas.append(sig_mb * mb_to_cm2)
    if len(energies) < 2:
        raise ValueError(f"NORAD file {path} yielded too few cross-section points")
    pairs = sorted(zip(energies, sigmas))
    e2: List[float] = []
    s2: List[float] = []
    for e, sig in pairs:
        if e2 and abs(e - e2[-1]) <= 1e-12 * max(1.0, e):
            s2[-1] = sig
        else:
            e2.append(e)
            s2.append(sig)
    return NoradGroundPI(Z=Z, N_initial=N_initial, energies_eV=tuple(e2), sigmas_cm2=tuple(s2), source=str(path))


def load_norad_cl_ground_pi(root: Optional[str | Path]) -> Dict[Tuple[int, int], NoradGroundPI]:
    if root is None:
        return {}
    root = Path(root)
    out: Dict[Tuple[int, int], NoradGroundPI] = {}
    files = {
        (17, 16): "cl2.px.gd.txt",  # Cl II = Cl+ -> Cl III = Cl++
        (17, 15): "cl3.px.gd.txt",  # Cl III = Cl++ -> Cl IV = Cl3+
    }
    for key, name in files.items():
        path = root / name
        if path.exists():
            Z, N_initial = key
            out[key] = parse_norad_px_gd(path, Z=Z, N_initial=N_initial)
    return out





def _numeric_data_lines(path: Path) -> List[str]:
    out = []
    for line in Path(path).read_text(errors="ignore").splitlines():
        s = line.strip()
        if not s or s.startswith("%"):
            continue
        if s.startswith("-"):
            break
        out.append(s)
    return out


def parse_chianti_rrparams(path: Path) -> Optional[RRFit]:
    """Parse a CHIANTI rrparams file into the Badnell RRFit form.

    Only type 1/2 files with total RR fit parameters are used.  The CHIANTI
    ion number k means recombination of ion k to ion k-1.  For Cl, N_before is
    Z-(k-1).  This maps directly to the existing RRFit key (Z, N_before).
    """
    lines = _numeric_data_lines(path)
    if len(lines) < 2:
        return None
    try:
        fit_type = int(float(lines[0].split()[0]))
        vals = lines[1].split()
        Z = int(vals[0]); ion = int(vals[1])
        N_before = Z - (ion - 1)
        if fit_type == 1 and len(vals) >= 7:
            # Z ion 1 A B T0 T1
            A = float(vals[3]); B = float(vals[4]); T0 = float(vals[5]); T1 = float(vals[6])
            return RRFit(Z, N_before, A, B, T0, T1, None, None)
        if fit_type == 2 and len(vals) >= 9:
            # Z ion 1 A B T0 T1 C T2
            A = float(vals[3]); B = float(vals[4]); T0 = float(vals[5]); T1 = float(vals[6]); C = float(vals[7]); T2 = float(vals[8])
            return RRFit(Z, N_before, A, B, T0, T1, C, T2)
    except Exception:
        return None
    return None


def parse_chianti_drparams(path: Path) -> Optional[ChiantiDRFit]:
    """Parse CHIANTI type-1 total DR parameters.

    Type-1 drparams uses two rows after the type line: first row contains
    energies E_i [K], second row coefficients c_i.  Type-2 legacy files are
    skipped here because their older Landini form is not yet implemented; the
    existing fallback DR remains available for those stages.
    """
    lines = _numeric_data_lines(path)
    if len(lines) < 3:
        return None
    try:
        fit_type = int(float(lines[0].split()[0]))
        if fit_type != 1:
            return None
        eparts = lines[1].split(); cparts = lines[2].split()
        Z = int(eparts[0]); ion = int(eparts[1])
        Z2 = int(cparts[0]); ion2 = int(cparts[1])
        if Z2 != Z or ion2 != ion:
            return None
        energies = [float(x) for x in eparts[2:]]
        coeffs = [float(x) for x in cparts[2:]]
        pairs = [(e, c) for e, c in zip(energies, coeffs) if e > 0.0 and c > 0.0]
        if not pairs:
            return None
        # CHIANTI cl_k: recombination of ion k to ion k-1.
        # Initial bound electrons N_before = Z-(k-1); after recombination N_after=N_before+1.
        N_after = Z - (ion - 1) + 1
        if N_after < 1 or N_after > Z:
            return None
        return ChiantiDRFit(Z=Z, ion_number=ion, N_after=N_after,
                            energies_K=tuple(e for e, _ in pairs), coeffs=tuple(c for _, c in pairs),
                            source=str(path))
    except Exception:
        return None


def load_chianti_cl_ionrec(root: Optional[str | Path], mode: str = "off") -> Tuple[Dict[Tuple[int, int], RRFit], Dict[Tuple[int, int], ChiantiDRFit]]:
    """Load CHIANTI Cl RR/DR total ion-balance data for cl_2--cl_5.

    The root may contain subdirectories cl_2, cl_3, cl_4, cl_5, or be a
    CHIANTI-style directory tree where these directories can be found by rglob.
    Direct ionization / EA files are intentionally not applied in v1.34 because
    the existing nebular cases are photoionization dominated and the DI/EA spline
    format needs a separate validated implementation.  The loader nevertheless
    isolates the recombination fix that is expected to control the pathological
    low-excitation Cl ICFs.
    """
    if str(mode or "off").lower() in {"off", "none", "false", "0"} or root is None:
        return {}, {}
    root = Path(root)
    rr_out: Dict[Tuple[int, int], RRFit] = {}
    dr_out: Dict[Tuple[int, int], ChiantiDRFit] = {}
    for ion in (2, 3, 4, 5):
        candidates = [root / f"cl_{ion}" / f"cl_{ion}.rrparams", root / f"cl_{ion}.rrparams"]
        rr_path = next((q for q in candidates if q.exists()), None)
        if rr_path is None:
            found = list(root.rglob(f"cl_{ion}.rrparams")) if root.exists() else []
            rr_path = found[0] if found else None
        if rr_path is not None:
            rrfit = parse_chianti_rrparams(rr_path)
            if rrfit is not None:
                rr_out[(rrfit.Z, rrfit.N_before)] = rrfit
        candidates = [root / f"cl_{ion}" / f"cl_{ion}.drparams", root / f"cl_{ion}.drparams"]
        dr_path = next((q for q in candidates if q.exists()), None)
        if dr_path is None:
            found = list(root.rglob(f"cl_{ion}.drparams")) if root.exists() else []
            dr_path = found[0] if found else None
        if dr_path is not None:
            drfit = parse_chianti_drparams(dr_path)
            if drfit is not None:
                dr_out[(drfit.Z, drfit.N_after)] = drfit
    return rr_out, dr_out


def chianti_dr_rate(te: float, fit: Optional[ChiantiDRFit]) -> float:
    if fit is None or te <= 0.0:
        return 0.0
    total = 0.0
    for E, c in zip(fit.energies_K, fit.coeffs):
        arg = -E / te
        if arg < -700.0:
            continue
        total += c * math.exp(arg)
    val = total * (te ** -1.5)
    return val if math.isfinite(val) and val > 0.0 else 0.0


def _is_numeric_badnell_row(line: str) -> bool:
    parts = line.split()
    if len(parts) < 5:
        return False
    try:
        int(parts[0]); int(parts[1]); int(parts[2]); int(parts[3]); float(parts[4])
        return True
    except Exception:
        return False


def parse_badnell_rr(path: Path, only_Z: Optional[int] = None) -> Dict[Tuple[int, int], RRFit]:
    """Parse Cloudy/Badnell badnell_rr.dat into RRFit objects.

    The Badnell file rows have
        Z N M W A B T0 T1 [C T2]
    where N is the number of bound electrons before recombination.  This is
    the same key convention used by the existing RRFit table.  Only M=1 total
    rates are used, matching Cloudy's Badnell_rec_init behavior.
    """
    out: Dict[Tuple[int, int], RRFit] = {}
    if path is None or not Path(path).exists():
        return out
    for raw in Path(path).read_text(errors="ignore").splitlines():
        s = raw.strip()
        if not _is_numeric_badnell_row(s):
            continue
        parts = s.split()
        try:
            Z = int(parts[0]); N_before = int(parts[1]); M = int(parts[2])
            if M != 1 or (only_Z is not None and Z != only_Z):
                continue
            vals = [float(x) for x in parts[4:]]
            if len(vals) >= 6:
                fit = RRFit(Z, N_before, vals[0], vals[1], vals[2], vals[3], vals[4], vals[5])
            elif len(vals) >= 4:
                fit = RRFit(Z, N_before, vals[0], vals[1], vals[2], vals[3], None, None)
            else:
                continue
            out[(Z, N_before)] = fit
        except Exception:
            continue
    return out


def parse_badnell_dr(path: Path, only_Z: Optional[int] = None) -> Dict[Tuple[int, int], BadnellDRFit]:
    """Parse Cloudy/Badnell badnell_dr.dat into total DR fits.

    The file has two blocks with identical keys: C_i coefficients followed by
    E_i temperatures.  Rows are keyed by Z, N_before, M, W.  Cloudy uses M=1
    total rates and evaluates alpha=T^-3/2 sum C_i exp(-E_i/T).
    """
    out: Dict[Tuple[int, int], BadnellDRFit] = {}
    if path is None or not Path(path).exists():
        return out
    first: Dict[Tuple[int, int], Tuple[float, ...]] = {}
    for raw in Path(path).read_text(errors="ignore").splitlines():
        s = raw.strip()
        if not _is_numeric_badnell_row(s):
            continue
        parts = s.split()
        try:
            Z = int(parts[0]); N_before = int(parts[1]); M = int(parts[2])
            if M != 1 or (only_Z is not None and Z != only_Z):
                continue
            vals = tuple(float(x) for x in parts[4:] if float(x) != 0.0)
            if not vals:
                continue
            key0 = (Z, N_before)
            if key0 not in first:
                first[key0] = vals
            else:
                coeffs = first[key0]
                energies = vals
                pairs = [(e, c) for e, c in zip(energies, coeffs) if e > 0.0 and c != 0.0]
                N_after = N_before + 1
                if pairs and 1 <= N_after <= Z:
                    out[(Z, N_after)] = BadnellDRFit(
                        Z=Z, N_before=N_before, N_after=N_after,
                        energies_K=tuple(e for e, _ in pairs),
                        coeffs=tuple(c for _, c in pairs),
                        source=str(path),
                    )
        except Exception:
            continue
    return out


def badnell_dr_rate(te: float, fit: Optional[BadnellDRFit]) -> float:
    if fit is None or te <= 0.0:
        return 0.0
    total = 0.0
    for E, c in zip(fit.energies_K, fit.coeffs):
        arg = -E / te
        if arg < -700.0:
            continue
        total += c * math.exp(arg)
    val = total * (te ** -1.5)
    return val if math.isfinite(val) and val > 0.0 else 0.0


def load_badnell_cl_recomb(root: Optional[str | Path]) -> Tuple[Dict[Tuple[int, int], RRFit], Dict[Tuple[int, int], BadnellDRFit]]:
    """Load Cloudy/Badnell RR/DR rows for chlorine only (Z=17)."""
    if root is None:
        return {}, {}
    root = Path(root)
    rr_path = None
    dr_path = None
    for cand in [root / "badnell_rr.dat", root / "cloudy" / "badnell_rr.dat"]:
        if cand.exists():
            rr_path = cand; break
    if rr_path is None and root.exists():
        found = list(root.rglob("badnell_rr.dat"))
        rr_path = found[0] if found else None
    for cand in [root / "badnell_dr.dat", root / "cloudy" / "badnell_dr.dat"]:
        if cand.exists():
            dr_path = cand; break
    if dr_path is None and root.exists():
        found = list(root.rglob("badnell_dr.dat"))
        dr_path = found[0] if found else None
    rr = parse_badnell_rr(rr_path, only_Z=17) if rr_path is not None else {}
    dr = parse_badnell_dr(dr_path, only_Z=17) if dr_path is not None else {}
    return rr, dr

def parse_charge_exchange(path: Optional[Path]) -> List[ChargeExchangeRate]:
    """Read MAPPINGS V CHXDAT.txt charge-transfer data.

    The file contains four sections in this order:
      0 H I recombination, 1 He I recombination,
      2 H II ionization,   3 He II ionization.

    Data rows have columns:
      R At Ion Iso n id tlo thi a b c d e4
    where ``Ion`` follows the MAPPINGS convention neutral=1, charge=Ion-1.
    """
    if path is None or not Path(path).exists():
        return []
    rows: List[ChargeExchangeRate] = []
    lines = Path(path).read_text(errors="ignore").splitlines()
    # Strip comments/blank lines, but keep section titles.
    useful = []
    for line in lines:
        s = line.strip()
        if not s or s.startswith('%') or s.startswith('#'):
            continue
        useful.append(s)
    if not useful:
        return rows
    # Find the number of sections after the title.
    i = 0
    while i < len(useful):
        try:
            nsec = int(useful[i])
            if 1 <= nsec <= 10:
                i += 1
                break
        except Exception:
            pass
        i += 1
    else:
        return rows
    for sec in range(nsec):
        if i >= len(useful):
            break
        # section title
        i += 1
        if i >= len(useful):
            break
        try:
            nrows = int(useful[i].split()[0])
        except Exception:
            break
        i += 1
        cx_type = sec
        for _ in range(nrows):
            if i >= len(useful):
                break
            parts = useful[i].split()
            i += 1
            if len(parts) < 12:
                continue
            try:
                Z = int(parts[1])
                ion_stage = int(parts[2])
                logT0 = float(parts[5])
                logT1 = float(parts[6])
                a = float(parts[7])
                b = float(parts[8])
                c = float(parts[9])
                d = float(parts[10])
                e4 = float(parts[11])
            except Exception:
                continue
            rows.append(ChargeExchangeRate(cx_type, Z, ion_stage, logT0, logT1, a, b, c, d, e4))
    return rows


def charge_exchange_rate_coeff(cx: ChargeExchangeRate, te: float) -> float:
    """MAPPINGS/Kingdon-Ferland/Arnaud-Rothenflug CX coefficient [cm^3 s^-1]."""
    if te <= 0.0:
        return 0.0
    logT = math.log10(te)
    if logT < cx.logT0 or logT > cx.logT1:
        return 0.0
    T4 = max(te / 1.0e4, 1.0e-30)
    try:
        if cx.cx_type in (0, 1):
            # H I / He I charge-transfer recombination.
            k = 1.0e-9 * cx.a * (T4 ** cx.b) * (1.0 + cx.c * math.exp(cx.d * T4))
        elif cx.cx_type == 2:
            # H II charge-transfer ionization.
            e4 = max(cx.e4, 0.0)
            k = 1.0e-9 * cx.a * (T4 ** cx.b) * (1.0 + cx.c * math.exp(cx.d * T4)) * math.exp(-e4 / T4)
        elif cx.cx_type == 3:
            # He II charge-transfer ionization, Arnaud-Rothenflug form.
            e4 = max(cx.e4, 0.0)
            k = 1.0e-9 * cx.a * (T4 ** cx.b) * math.exp(-cx.c * T4) * math.exp(-e4 / T4)
        else:
            k = 0.0
    except Exception:
        return 0.0
    return k if math.isfinite(k) and k > 0.0 else 0.0


def charge_exchange_frequencies(
    Z: int,
    te: float,
    data: AtomicRateData,
    n_h0: float = 0.0,
    n_hp: float = 0.0,
    n_he0: float = 0.0,
    n_hep: float = 0.0,
) -> Tuple[List[float], List[float]]:
    """Return charge-exchange ionization Icx[N] and recombination Rcx[N] [s^-1]."""
    I = [0.0] * (Z + 1)
    R = [0.0] * (Z + 1)
    if not data.charge_exchange:
        return I, R
    for cx in data.charge_exchange:
        if cx.Z != Z:
            continue
        charge = cx.ion_stage - 1
        Ninit = Z - charge
        if Ninit < 0 or Ninit > Z:
            continue
        kcx = charge_exchange_rate_coeff(cx, te)
        if kcx <= 0.0:
            continue
        if cx.cx_type == 0:
            # X^q + H0 -> X^(q-1) + H+ ; N -> N+1.
            if Ninit + 1 <= Z:
                R[Ninit + 1] += n_h0 * kcx
        elif cx.cx_type == 1:
            # X^q + He0 -> X^(q-1) + He+ ; N -> N+1.
            if Ninit + 1 <= Z:
                R[Ninit + 1] += n_he0 * kcx
        elif cx.cx_type == 2:
            # X^q + H+ -> X^(q+1) + H0 ; N -> N-1.
            if Ninit >= 1:
                I[Ninit] += n_hp * kcx
        elif cx.cx_type == 3:
            # X^q + He+ -> X^(q+1) + He0 ; N -> N-1.
            if Ninit >= 1:
                I[Ninit] += n_hep * kcx
    return I, R


def load_atomic_rate_data(root: Optional[str | Path] = None, charge_exchange_path: Optional[str | Path] = None, cl_photo_mode: str = "verner", cl_photo_root: Optional[str | Path] = None, cl_chianti_mode: str = "off", cl_chianti_root: Optional[str | Path] = None, cl_recomb_mode: str = "current", badnell_data_root: Optional[str | Path] = None) -> AtomicRateData:
    root = bundled_atomic_path() if root is None else Path(root)
    col_path = find_file(root, ["col/cfit.dat", "cfit.dat", "col/cfit.txt", "cfit.txt"])
    rec_path = find_file(root, ["rec/table1.dat", "rec/table1.txt", "table1.dat", "table1.txt"])
    hdr_path = find_file(root, ["die/hdr.dat", "die/hdr.txt", "hdr.dat", "hdr.txt"])
    ldr_path = find_file(root, ["die/ldr.dat", "die/ldr.txt", "ldr.dat", "ldr.txt"])
    v96_path = find_file(root, ["photo/verner96/photo.dat", "photo/verner96/photo.txt", "verner96/photo.dat", "verner96/photo.txt", "photo/photo.dat", "photo.dat", "heating/verner96/photo.dat"])
    v95_path = find_file(root, ["photo/verner95/table1.dat", "photo/verner95/table1.txt", "verner95/table1.dat", "verner95/table1.txt", "photo/table1.dat", "table1.dat", "heating/verner95/table1.dat"])
    cx_path = None
    if charge_exchange_path is not None:
        cx_path = Path(charge_exchange_path)
    else:
        try:
            cx_path = find_file(root, ["ionization/CHXDAT.txt", "CHXDAT.txt"])
        except FileNotFoundError:
            cx_path = None
    v95_rows = parse_v95(v95_path)
    v95_by_zn: Dict[Tuple[int, int], List[V95]] = {}
    for row in v95_rows:
        v95_by_zn.setdefault((row.Z, row.N), []).append(row)
    rr = parse_rec(rec_path)
    mode_rec = str(cl_recomb_mode or "current").lower()
    # Backward compatibility: --cl-chianti-mode ionrec implies CHIANTI recombination
    # unless an explicit --cl-recomb-mode is supplied.
    chianti_enabled = str(cl_chianti_mode or "off").lower() not in {"off", "none", "false", "0"}
    if mode_rec in {"current", "off", "none", "false", "0"}:
        mode_rec = "chianti" if chianti_enabled else "current"

    cl_chianti_rr, cl_chianti_dr = load_chianti_cl_ionrec(cl_chianti_root if cl_chianti_root is not None else root, "ionrec" if mode_rec in {"chianti", "badnell_plus_chianti"} else "off")
    cl_badnell_rr, cl_badnell_dr = load_badnell_cl_recomb(badnell_data_root if badnell_data_root is not None else root) if mode_rec in {"badnell", "badnell_plus_chianti"} else ({}, {})

    # Priority for Cl RR: existing generic table < CHIANTI cl_2--cl_5 < Cloudy/Badnell.
    # Thus Badnell is used if available; otherwise CHIANTI is used if requested;
    # otherwise the generic/nearest-lower fallback remains.
    if mode_rec in {"chianti", "badnell_plus_chianti"}:
        rr.update(cl_chianti_rr)
    if mode_rec in {"badnell", "badnell_plus_chianti"}:
        rr.update(cl_badnell_rr)

    rr_n_before_by_Z: Dict[int, List[int]] = {}
    for Z, n_before in rr:
        rr_n_before_by_Z.setdefault(Z, []).append(n_before)
    for Z in rr_n_before_by_Z:
        rr_n_before_by_Z[Z] = sorted(set(rr_n_before_by_Z[Z]))
    return AtomicRateData(
        col=parse_col(col_path),
        rr=rr,
        hdr=parse_hdr(hdr_path),
        ldr=parse_ldr(ldr_path),
        v96=parse_v96(v96_path),
        v95=v95_rows,
        v95_by_zn=v95_by_zn,
        norad_ground_pi=load_norad_cl_ground_pi(cl_photo_root),
        cl_photo_mode=str(cl_photo_mode or "verner"),
        cl_chianti_dr=cl_chianti_dr,
        cl_chianti_mode=str(cl_chianti_mode or "off"),
        cl_badnell_dr=cl_badnell_dr,
        cl_recomb_mode=mode_rec,
        rr_n_before_by_Z=rr_n_before_by_Z,
        charge_exchange=parse_charge_exchange(cx_path),
    )


def col_rate(te: float, fit: Optional[ColFit]) -> float:
    if fit is None or te <= 0.0:
        return 0.0
    tev = te * KB_EV_PER_K
    if tev <= 0.0:
        return 0.0
    u = fit.dE_eV / tev
    if u > 700.0:
        return 0.0
    try:
        val = fit.A * (1.0 + fit.P * math.sqrt(u)) / (fit.X + u) * (u ** fit.K) * math.exp(-u)
    except Exception:
        return 0.0
    return max(val, 0.0)


def rr_rate(te: float, fit: Optional[RRFit]) -> float:
    if fit is None or te <= 0.0:
        return 0.0
    B = fit.B
    if fit.C is not None and fit.T2 is not None:
        B = B + fit.C * math.exp(-fit.T2 / te)
    x0 = math.sqrt(te / fit.T0)
    x1 = math.sqrt(te / fit.T1)
    den = x0 * ((1.0 + x0) ** (1.0 - B)) * ((1.0 + x1) ** (1.0 + B))
    return fit.A / den if den > 0.0 else 0.0


def hdr_rate(te: float, fit: Optional[HDRFit]) -> float:
    if fit is None or te <= 0.0:
        return 0.0
    if fit.T0 / te > 700.0:
        return 0.0
    val = fit.A * (te ** -1.5) * math.exp(-fit.T0 / te) * (1.0 + fit.B * math.exp(-fit.T1 / te))
    return max(val, 0.0)


def ldr_rate(te: float, fits: Optional[List[LDRFit]]) -> float:
    if not fits or te <= 0.0:
        return 0.0
    # Match the convention used in the existing generator for the special O cases.
    if len(fits) == 2 and fits[0].Z == 8 and fits[0].N_after in (5, 8):
        use = [fits[0] if te < 2.0e4 else fits[1]]
    else:
        use = fits
    t = te / 1.0e4
    total = 0.0
    for fit in use:
        poly = fit.a / t + fit.b + fit.c * t + fit.d * t * t
        arg = -fit.f / t
        if arg < -700.0:
            continue
        val = 1.0e-12 * poly * (t ** -1.5) * math.exp(arg)
        if val > 0.0:
            total += val
    return total


def rr_fit_for_alpha(
    Z: int,
    N: int,
    data: AtomicRateData,
    missing_rr_mode: str = "nearest_lower",
) -> Tuple[Optional[RRFit], bool]:
    """Return the RR fit for recombination N-1 -> N and whether it is a fallback.

    Badnell table1.dat stores N_before, the number of bound electrons before
    recombination.  Therefore the exact RR fit for alpha[N] is keyed by
    (Z, N-1).

    The Badnell table in the current atomic bundle stops at Na-like ions for
    many elements.  For low-ionization nebular stages such as S II/S III or
    Ar III/Ar IV, missing RR can otherwise make the ion chain collapse to
    unrealistically high ionization.  In ``nearest_lower`` mode, use the nearest
    available same-element N_before below the requested one.
    """
    exact_key = (Z, N - 1)
    if exact_key in data.rr:
        return data.rr[exact_key], False
    if missing_rr_mode in ("zero", "strict", "none"):
        return None, False
    if missing_rr_mode not in ("nearest_lower", "nearest"):
        raise ValueError(f"Unknown missing_rr_mode={missing_rr_mode!r}")
    available = data.rr_n_before_by_Z.get(Z, [])
    candidates = [nb for nb in available if nb < N - 1]
    if not candidates:
        return None, False
    return data.rr.get((Z, max(candidates))), True


def total_recombination_rate(
    Z: int,
    N: int,
    te: float,
    data: AtomicRateData,
    missing_rr_mode: str = "nearest_lower",
) -> float:
    """Return alpha_N for recombination N-1 -> N [cm^3 s^-1]."""
    rr_fit, _ = rr_fit_for_alpha(Z, N, data, missing_rr_mode=missing_rr_mode)
    rr_val = rr_rate(te, rr_fit)

    # Cl-specific DR priority, matching the requested development path:
    #   Badnell DR if available -> CHIANTI DR if available -> existing HDR/LDR.
    badnell_dr = 0.0
    if Z == 17 and getattr(data, "cl_badnell_dr", None) and getattr(data, "cl_recomb_mode", "current") in {"badnell", "badnell_plus_chianti"}:
        badnell_dr = badnell_dr_rate(te, data.cl_badnell_dr.get((Z, N)))
    if badnell_dr > 0.0:
        dr_val = badnell_dr
    else:
        chianti_dr = chianti_dr_rate(te, data.cl_chianti_dr.get((Z, N))) if getattr(data, "cl_chianti_dr", None) else 0.0
        if Z == 17 and chianti_dr > 0.0:
            dr_val = chianti_dr
        else:
            dr_val = hdr_rate(te, data.hdr.get((Z, N))) + ldr_rate(te, data.ldr.get((Z, N)))
    return rr_val + dr_val


def sigma_1996(Eev: float, row: V96) -> float:
    if Eev < row.Eth or Eev > row.Emax or Eev <= 0.0 or row.E0 <= 0.0:
        return 0.0
    x = Eev / row.E0 - row.y0
    y = math.sqrt(x * x + row.y1 * row.y1)
    if y <= 0.0 or row.ya <= 0.0:
        return 0.0
    F = ((x - 1.0) * (x - 1.0) + row.yw * row.yw) * (y ** (0.5 * row.P - 5.5)) * ((1.0 + math.sqrt(y / row.ya)) ** (-row.P))
    return max(row.sigma0 * F * 1.0e-18, 0.0)


def sigma_1995(Eev: float, row: V95) -> float:
    if Eev < row.Eth or Eev <= 0.0 or row.E0 <= 0.0:
        return 0.0
    y = Eev / row.E0
    if y <= 0.0 or row.ya <= 0.0:
        return 0.0
    Q = 5.5 + row.l - 0.5 * row.P
    F = ((y - 1.0) * (y - 1.0) + row.yw * row.yw) * (y ** (-Q)) * ((1.0 + math.sqrt(y / row.ya)) ** (-row.P))
    return max(row.sigma0 * F * 1.0e-18, 0.0)


def sigma_norad_ground(Eev: float, row: NoradGroundPI) -> float:
    if Eev <= 0.0:
        return 0.0
    xs = row.energies_eV
    ys = row.sigmas_cm2
    if not xs or Eev < xs[0] or Eev > xs[-1]:
        return 0.0
    import bisect
    j = bisect.bisect_left(xs, Eev)
    if j == 0:
        return ys[0]
    if j < len(xs) and xs[j] == Eev:
        return ys[j]
    if j >= len(xs):
        return ys[-1]
    x0, x1 = xs[j - 1], xs[j]
    y0, y1 = ys[j - 1], ys[j]
    if x1 <= x0:
        return max(y0, 0.0)
    t = (Eev - x0) / (x1 - x0)
    return max(y0 + t * (y1 - y0), 0.0)


def sigma_hybrid(Eev: float, Z: int, N: int, data: AtomicRateData) -> Tuple[float, float]:
    """Return hybrid photoionization cross section [cm^2] and threshold [eV].

    Verner96 is the preferred source for total ground-state cross sections.
    Verner95 subshell rows are used in two cases:

    * If a Verner96 row exists and E > Verner96 Emax, sum matching Verner95
      partial/subshell cross sections, matching the superwind.cpp high-energy
      hybrid behavior.
    * If a Verner96 row is missing but Verner95 rows exist for (Z, N), use the
      summed Verner95 partial/subshell cross sections as a fallback over their
      valid energy ranges. This improves ICF coverage for ions such as Cl.

    N is the bound-electron count: N=Z is neutral, N=0 fully stripped.
    """
    if N <= 0 or N > Z:
        return 0.0, 0.0

    # Optional Cl-specific NORAD ground-state total PI replacement.
    # This is intentionally restricted to cl2.px.gd.txt and cl3.px.gd.txt:
    #   (Z,N)=(17,16): Cl+  -> Cl++
    #   (Z,N)=(17,15): Cl++ -> Cl3+
    norad_row = data.norad_ground_pi.get((Z, N)) if getattr(data, "norad_ground_pi", None) else None
    cl_mode = str(getattr(data, "cl_photo_mode", "verner") or "verner").lower()
    if norad_row is not None and cl_mode in {"norad_ground", "hybrid"}:
        if cl_mode == "norad_ground":
            return sigma_norad_ground(Eev, norad_row), norad_row.energies_eV[0] if norad_row.energies_eV else 0.0
        # hybrid: use NORAD over its tabulated range, otherwise fall through to
        # Verner/Verner95 for energies outside the NORAD file.
        if norad_row.energies_eV and norad_row.energies_eV[0] <= Eev <= norad_row.energies_eV[-1]:
            return sigma_norad_ground(Eev, norad_row), norad_row.energies_eV[0]

    rows95 = data.v95_by_zn.get((Z, N), [])
    row96 = data.v96.get((Z, N))

    if row96 is not None:
        Eth = row96.Eth
        if Eev <= row96.Emax:
            return sigma_1996(Eev, row96), Eth
        sigma = 0.0
        for row in rows95:
            sigma += sigma_1995(Eev, row)
        return sigma, Eth

    # Fallback: Verner96 has no total row, but Verner95 has subshell rows.
    # Use the lowest subshell threshold as the effective ion threshold.
    if rows95:
        Eth = min(row.Eth for row in rows95)
        sigma = 0.0
        for row in rows95:
            sigma += sigma_1995(Eev, row)
        return sigma, Eth

    return 0.0, 0.0


def logspace(lo: float, hi: float, n: int) -> List[float]:
    if n < 2:
        return [10.0 ** lo]
    return [10.0 ** (lo + (hi - lo) * i / (n - 1)) for i in range(n)]


def blackbody_fnu_shape(Eev: float, teff: float) -> float:
    """Return a blackbody F_nu shape proportional to B_nu, constants omitted."""
    if Eev <= 0.0 or teff <= 0.0:
        return 0.0
    x = Eev / (KB_EV_PER_K * teff)
    if x > 700.0:
        return 0.0
    # B_nu ∝ nu^3/(exp(hnu/kT)-1) ∝ E^3/(exp(E/kT)-1).
    if x < 1.0e-6:
        denom = x
    else:
        denom = math.expm1(x)
    return (Eev ** 3) / denom if denom > 0.0 else 0.0


def trapezoid_integral(xs: Sequence[float], ys: Sequence[float]) -> float:
    total = 0.0
    for x0, x1, y0, y1 in zip(xs[:-1], xs[1:], ys[:-1], ys[1:]):
        if x1 > x0:
            total += 0.5 * (y0 + y1) * (x1 - x0)
    return total


def make_energy_grid(
    data: AtomicRateData,
    elements: Iterable[int],
    emin_eV: float = 1.0,
    emax_eV: float = 1.0e4,
    n_energy: int = 2200,
) -> List[float]:
    values = set(logspace(math.log10(emin_eV), math.log10(emax_eV), n_energy))
    for Z in elements:
        for N in range(1, Z + 1):
            row = data.v96.get((Z, N))
            if row is not None and emin_eV < row.Eth < emax_eV:
                # Add points around thresholds to stabilize integration.
                values.add(row.Eth * 0.999999)
                values.add(row.Eth)
                values.add(row.Eth * 1.000001)
            norad_row = getattr(data, "norad_ground_pi", {}).get((Z, N)) if getattr(data, "norad_ground_pi", None) else None
            if norad_row is not None and str(getattr(data, "cl_photo_mode", "verner") or "verner").lower() in {"norad_ground", "hybrid"}:
                # These compact ground-state files are modest (~13k points each).
                # Include their native photon grid to preserve near-threshold
                # resonances in the rate integral for Cl II/III.
                for e in norad_row.energies_eV:
                    if emin_eV < e < emax_eV:
                        values.add(e)
    return sorted(x for x in values if x > 0.0)


def photoionization_rates_for_u(
    Z: int,
    teff: float,
    u_eff: float,
    n_h: float,
    data: AtomicRateData,
    energy_grid: Optional[Sequence[float]] = None,
) -> List[float]:
    """Return Gamma_N for N -> N-1 [s^-1], indexed by N=0..Z."""
    if u_eff < 0.0 or n_h <= 0.0:
        raise ValueError("u_eff must be non-negative and n_h must be positive")
    if energy_grid is None:
        energy_grid = make_energy_grid(data, [Z])

    dnu_dEev = EV_TO_ERG / H_CGS
    fnu_shape = [blackbody_fnu_shape(E, teff) for E in energy_grid]
    photon_shape = [s / (E * EV_TO_ERG) * dnu_dEev if E > 0.0 else 0.0 for E, s in zip(energy_grid, fnu_shape)]

    # Normalize to hydrogen-ionizing photon flux Phi_H = U n_H c.
    h_ion_photons = [p if E >= 13.6 else 0.0 for E, p in zip(energy_grid, photon_shape)]
    norm_int = trapezoid_integral(energy_grid, h_ion_photons)
    if norm_int <= 0.0:
        raise ValueError(f"Blackbody Teff={teff:g} K produces no usable H-ionizing photon integral")
    amplitude = u_eff * n_h * C_CGS / norm_int

    gamma = [0.0] * (Z + 1)
    for N in range(1, Z + 1):
        integrand = []
        for E, p in zip(energy_grid, photon_shape):
            sigma, _ = sigma_hybrid(E, Z, N, data)
            integrand.append(amplitude * p * sigma)
        gamma[N] = max(trapezoid_integral(energy_grid, integrand), 0.0)
    return gamma


def solve_pie_ion_fractions_for_element(
    Z: int,
    te: float,
    ne: float,
    teff: float,
    u_eff: float,
    n_h: float,
    rate_data: AtomicRateData,
    sed: str = "blackbody",
    energy_grid: Optional[Sequence[float]] = None,
    missing_rr_mode: str = "nearest_lower",
    include_charge_exchange: bool = False,
    n_h0: float = 0.0,
    n_hp: float = 0.0,
    n_he0: float = 0.0,
    n_hep: float = 0.0,
) -> List[float]:
    if sed != "blackbody":
        raise NotImplementedError("Only sed='blackbody' is implemented in this v1 module")
    if te <= 0.0 or ne <= 0.0:
        raise ValueError("te and ne must be positive")

    gamma = photoionization_rates_for_u(Z, teff, u_eff, n_h, rate_data, energy_grid=energy_grid)
    q = [0.0] * (Z + 1)
    if include_charge_exchange:
        Icx, Rcx = charge_exchange_frequencies(Z, te, rate_data, n_h0=n_h0, n_hp=n_hp, n_he0=n_he0, n_hep=n_hep)
    else:
        Icx, Rcx = [0.0] * (Z + 1), [0.0] * (Z + 1)

    for N in range(1, Z + 1):
        C_N = col_rate(te, rate_data.col.get((Z, N)))
        alpha_N = total_recombination_rate(Z, N, te, rate_data, missing_rr_mode=missing_rr_mode)
        denom_N = ne * alpha_N + Rcx[N]
        if denom_N <= 0.0:
            q[N] = 0.0
        else:
            q[N] = (ne * C_N + gamma[N] + Icx[N]) / denom_N
            if not math.isfinite(q[N]) or q[N] < 0.0:
                q[N] = 0.0

    # Work in log space for numerical stability:
    # f[N-1] = q[N] f[N], starting with log f[Z] = 0.
    logf = [-math.inf] * (Z + 1)
    logf[Z] = 0.0
    for N in range(Z, 0, -1):
        if q[N] > 0.0 and math.isfinite(logf[N]):
            logf[N - 1] = logf[N] + math.log(q[N])

    maxlog = max(x for x in logf if math.isfinite(x))
    f = [0.0] * (Z + 1)
    for N, val in enumerate(logf):
        if math.isfinite(val):
            f[N] = math.exp(val - maxlog)
    total = sum(f)
    if total <= 0.0:
        raise RuntimeError(f"Could not normalize ion fractions for Z={Z}")
    return [x / total for x in f]


def rate_balance_diagnostics_for_element(
    elem: str,
    te: float,
    ne: float,
    teff: float,
    u_eff: float,
    n_h: float,
    rate_data: AtomicRateData,
    sed: str = "blackbody",
    energy_grid: Optional[Sequence[float]] = None,
    missing_rr_mode: str = "nearest_lower",
    include_charge_exchange: bool = False,
    n_h0: float = 0.0,
    n_hp: float = 0.0,
    n_he0: float = 0.0,
    n_hep: float = 0.0,
) -> List[Dict[str, object]]:
    """Return adjacent-stage PIE rate-budget diagnostics for one element.

    Rows are keyed by bound-electron number N and describe the balance
    N -> N-1 versus N-1 -> N:

        q_N = f[N-1]/f[N] = (ne*C_N + Gamma_N + I_CX_N) / (ne*alpha_N + R_CX_N).

    N=Z is neutral; N=0 is fully stripped.  The row labelled, for example,
    S III -> S IV corresponds to ionizing S++ (bound N=14 for S) to S3+.
    """
    if sed != "blackbody":
        raise NotImplementedError("Only sed='blackbody' is implemented in this v1 module")
    elem = elem.strip()
    Z = ATOMIC_NUMBERS[elem]
    if energy_grid is None:
        energy_grid = make_energy_grid(rate_data, [Z])
    gamma = photoionization_rates_for_u(Z, teff, u_eff, n_h, rate_data, energy_grid=energy_grid)
    if include_charge_exchange:
        Icx, Rcx = charge_exchange_frequencies(
            Z, te, rate_data, n_h0=n_h0, n_hp=n_hp, n_he0=n_he0, n_hep=n_hep
        )
    else:
        Icx, Rcx = [0.0] * (Z + 1), [0.0] * (Z + 1)

    rows: List[Dict[str, object]] = []
    for N in range(Z, 0, -1):
        charge = Z - N
        C_N = col_rate(te, rate_data.col.get((Z, N)))
        rr_fit, used_rr_fallback = rr_fit_for_alpha(Z, N, rate_data, missing_rr_mode=missing_rr_mode)
        rr_N = rr_rate(te, rr_fit)
        hdr_N = hdr_rate(te, rate_data.hdr.get((Z, N)))
        ldr_N = ldr_rate(te, rate_data.ldr.get((Z, N)))
        chianti_dr_N = chianti_dr_rate(te, rate_data.cl_chianti_dr.get((Z, N))) if getattr(rate_data, "cl_chianti_dr", None) else 0.0
        alpha_N = rr_N + hdr_N + ldr_N + chianti_dr_N
        ion_freq = ne * C_N + gamma[N] + Icx[N]
        rec_freq = ne * alpha_N + Rcx[N]
        q_N = ion_freq / rec_freq if rec_freq > 0.0 else math.inf
        rows.append({
            "element": elem,
            "Z": Z,
            "N": N,
            "ion": ion_label(elem, charge),
            "to_ion": ion_label(elem, charge + 1),
            "charge": charge,
            "photo_s_inv": float(gamma[N]),
            "coll_coeff_cm3_s": float(C_N),
            "coll_s_inv": float(ne * C_N),
            "cx_ion_s_inv": float(Icx[N]),
            "rr_cm3_s": float(rr_N),
            "dr_high_cm3_s": float(hdr_N),
            "dr_low_cm3_s": float(ldr_N),
            "alpha_total_cm3_s": float(alpha_N),
            "recomb_s_inv": float(ne * alpha_N),
            "cx_recomb_s_inv": float(Rcx[N]),
            "ion_total_s_inv": float(ion_freq),
            "recomb_total_s_inv": float(rec_freq),
            "q_f_Nminus1_over_f_N": float(q_N),
            "rr_fallback": bool(used_rr_fallback),
            "has_v96": bool((Z, N) in rate_data.v96),
            "has_v95": bool(rate_data.v95_by_zn.get((Z, N), [])),
            "has_col": bool((Z, N) in rate_data.col),
            "has_hdr": bool((Z, N) in rate_data.hdr),
            "has_ldr": bool((Z, N) in rate_data.ldr),
        })
    return rows


def rate_balance_diagnostics(
    elements: Iterable[str],
    te: float,
    ne: float,
    teff: float,
    u_eff: float,
    n_h: float,
    rate_data: AtomicRateData,
    n_energy: int = 2200,
    missing_rr_mode: str = "nearest_lower",
    include_charge_exchange: bool = False,
    h_neutral_fraction: float = 0.0,
    h_ionized_fraction: float = 1.0,
    he_neutral: float = 0.0,
    he_plus: float = 0.10,
) -> Dict[str, List[Dict[str, object]]]:
    elems = list(dict.fromkeys(e.strip() for e in elements if e.strip()))
    Z_list = [ATOMIC_NUMBERS[e] for e in elems]
    energy_grid = make_energy_grid(rate_data, Z_list, n_energy=n_energy)
    n_h0 = max(h_neutral_fraction, 0.0) * n_h
    n_hp = max(h_ionized_fraction, 0.0) * n_h
    n_he0 = max(he_neutral, 0.0) * n_h
    n_hep = max(he_plus, 0.0) * n_h
    return {
        e: rate_balance_diagnostics_for_element(
            e, te=te, ne=ne, teff=teff, u_eff=u_eff, n_h=n_h,
            rate_data=rate_data, energy_grid=energy_grid,
            missing_rr_mode=missing_rr_mode,
            include_charge_exchange=include_charge_exchange,
            n_h0=n_h0, n_hp=n_hp, n_he0=n_he0, n_hep=n_hep,
        )
        for e in elems
    }


def print_rate_diagnostics(diagnostics: Mapping[str, Sequence[Mapping[str, object]]]) -> None:
    for elem, rows in diagnostics.items():
        print(f"\nRate-budget diagnostics for {elem}:")
        print("  q_N = f(N-1)/f(N) = (photo + coll + CX_ion)/(recomb + CX_rec)")
        header = (
            "  {ion:<8s} -> {to:<8s} {N:>3s} "
            "{photo:>11s} {coll:>11s} {cxion:>11s} "
            "{rec:>11s} {cxrec:>11s} {q:>11s} {flags}"
        )
        print(header.format(
            ion="ion", to="to", N="N", photo="photo", coll="ne*C", cxion="CX_ion",
            rec="ne*alpha", cxrec="CX_rec", q="q_N", flags="flags"
        ))
        for r in rows:
            flags = []
            if r.get("rr_fallback"):
                flags.append("RRfb")
            if not r.get("has_v96") and r.get("has_v95"):
                flags.append("V95")
            if not r.get("has_col"):
                flags.append("noC")
            if not (r.get("has_hdr") or r.get("has_ldr")):
                flags.append("noDR")
            print(
                "  {ion:<8s} -> {to:<8s} {N:3d} "
                "{photo:11.3e} {coll:11.3e} {cxion:11.3e} "
                "{rec:11.3e} {cxrec:11.3e} {q:11.3e} {flags}".format(
                    ion=str(r["ion"]),
                    to=str(r["to_ion"]),
                    N=int(r["N"]),
                    photo=float(r["photo_s_inv"]),
                    coll=float(r["coll_s_inv"]),
                    cxion=float(r["cx_ion_s_inv"]),
                    rec=float(r["recomb_s_inv"]),
                    cxrec=float(r["cx_recomb_s_inv"]),
                    q=float(r["q_f_Nminus1_over_f_N"]),
                    flags=",".join(flags),
                )
            )


def ion_label(symbol: str, charge: int) -> str:
    roman = [
        "I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X",
        "XI", "XII", "XIII", "XIV", "XV", "XVI", "XVII", "XVIII", "XIX", "XX",
        "XXI", "XXII", "XXIII", "XXIV", "XXV", "XXVI", "XXVII", "XXVIII", "XXIX", "XXX", "XXXI",
    ]
    stage = charge + 1
    if 1 <= stage <= len(roman):
        return f"{symbol} {roman[stage - 1]}"
    return f"{symbol} charge {charge}"


def fractions_to_labels(symbol: str, Z: int, f_N: Sequence[float]) -> Dict[str, float]:
    out = {}
    for N in range(Z, -1, -1):
        charge = Z - N
        out[ion_label(symbol, charge)] = float(f_N[N])
    return out


def bisection_root(func, lo: float, hi: float, tol: float = 1.0e-5, maxiter: int = 100) -> float:
    flo = func(lo)
    fhi = func(hi)
    if not math.isfinite(flo) or not math.isfinite(fhi):
        raise ValueError("Root bracket produced non-finite objective values")
    if flo == 0.0:
        return lo
    if fhi == 0.0:
        return hi
    if flo * fhi > 0.0:
        raise ValueError("Root is not bracketed")
    a, b = lo, hi
    fa, fb = flo, fhi
    for _ in range(maxiter):
        m = 0.5 * (a + b)
        fm = func(m)
        if abs(fm) < tol or abs(b - a) < tol:
            return m
        if fa * fm <= 0.0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return 0.5 * (a + b)


def solve_u_eff_from_oxygen(
    teff: float,
    ne: float,
    te: float = 1.0e4,
    o_plusplus_over_o_plus: Optional[float] = None,
    o_plusplus: Optional[float] = None,
    o_plus: Optional[float] = None,
    n_h: Optional[float] = None,
    electron_per_h: float = 1.0,
    he_plus: float = 0.10,
    he_plusplus: float = 0.0,
    he_plusplus_over_he_plus: Optional[float] = None,
    logu_bounds: Tuple[float, float] = (-6.0, 0.0),
    sed: str = "blackbody",
    rate_data: Optional[AtomicRateData] = None,
    atomic_data_root: Optional[str | Path] = None,
    rtol: float = 1.0e-5,
    n_energy: int = 2200,
    missing_rr_mode: str = "nearest_lower",
    include_charge_exchange: bool = False,
    h_neutral_fraction: float = 0.0,
    h_ionized_fraction: float = 1.0,
    he_neutral: float = 0.0,
    charge_exchange_path: Optional[str | Path] = None,
    cl_photo_mode: str = "verner",
    cl_photo_root: Optional[str | Path] = None,
    cl_chianti_mode: str = "off",
    cl_chianti_root: Optional[str | Path] = None,
    cl_recomb_mode: str = "current",
    badnell_data_root: Optional[str | Path] = None,
) -> UeffSolution:
    """Solve U_eff from the observed O++/O+ ratio."""
    if rate_data is None:
        rate_data = load_atomic_rate_data(atomic_data_root, charge_exchange_path=charge_exchange_path, cl_photo_mode=cl_photo_mode, cl_photo_root=cl_photo_root, cl_chianti_mode=cl_chianti_mode, cl_chianti_root=cl_chianti_root, cl_recomb_mode=cl_recomb_mode, badnell_data_root=badnell_data_root)

    if o_plusplus_over_o_plus is None:
        if o_plusplus is None or o_plus is None:
            raise ValueError("Provide either o_plusplus_over_o_plus or both o_plusplus and o_plus")
        if o_plus <= 0.0:
            raise ValueError("o_plus must be positive")
        o_plusplus_over_o_plus = o_plusplus / o_plus

    if o_plusplus_over_o_plus <= 0.0:
        raise ValueError("O++/O+ must be positive")
    if teff <= 0.0 or te <= 0.0 or ne <= 0.0:
        raise ValueError("teff, te, and ne must be positive")

    if n_h is None:
        if electron_per_h <= 0.0:
            raise ValueError("electron_per_h must be positive")
        n_h = ne / electron_per_h
    if n_h <= 0.0:
        raise ValueError("n_h must be positive")

    n_h0 = max(h_neutral_fraction, 0.0) * n_h
    n_hp = max(h_ionized_fraction, 0.0) * n_h
    n_he0 = max(he_neutral, 0.0) * n_h
    n_hep = max(he_plus, 0.0) * n_h

    energy_grid = make_energy_grid(rate_data, [8], n_energy=n_energy)
    log_R_obs = math.log10(o_plusplus_over_o_plus)

    def model_ratio(logu: float) -> float:
        u = 10.0 ** logu
        fO = solve_pie_ion_fractions_for_element(
            Z=8, te=te, ne=ne, teff=teff, u_eff=u, n_h=n_h,
            rate_data=rate_data, sed=sed, energy_grid=energy_grid,
            missing_rr_mode=missing_rr_mode,
            include_charge_exchange=include_charge_exchange,
            n_h0=n_h0, n_hp=n_hp, n_he0=n_he0, n_hep=n_hep,
        )
        f_o_plus = fO[7]
        f_o_plusplus = fO[6]
        if f_o_plus <= 0.0 or f_o_plusplus <= 0.0:
            return math.nan
        return f_o_plusplus / f_o_plus

    def objective(logu: float) -> float:
        R = model_ratio(logu)
        if not math.isfinite(R) or R <= 0.0:
            raise ValueError(f"Invalid model O++/O+ at logU={logu:g}")
        return math.log10(R) - log_R_obs

    lo, hi = logu_bounds
    glo = objective(lo)
    ghi = objective(hi)
    if glo * ghi > 0.0:
        msg = (
            "Observed O++/O+ is outside the model bracket. "
            f"model({lo:g})={model_ratio(lo):.6e}, "
            f"model({hi:g})={model_ratio(hi):.6e}, "
            f"observed={o_plusplus_over_o_plus:.6e}."
        )
        raise ValueError(msg)

    logu_eff = bisection_root(objective, lo, hi, tol=rtol)
    u_eff = 10.0 ** logu_eff
    fO = solve_pie_ion_fractions_for_element(
        Z=8, te=te, ne=ne, teff=teff, u_eff=u_eff, n_h=n_h,
        rate_data=rate_data, sed=sed, energy_grid=energy_grid,
        missing_rr_mode=missing_rr_mode,
        include_charge_exchange=include_charge_exchange,
        n_h0=n_h0, n_hp=n_hp, n_he0=n_he0, n_hep=n_hep,
    )
    R_model = fO[6] / fO[7]
    oxygen_fractions = fractions_to_labels("O", 8, fO)
    return UeffSolution(
        logu_eff=float(logu_eff),
        u_eff=float(u_eff),
        oxygen_ratio_observed=float(o_plusplus_over_o_plus),
        oxygen_ratio_model=float(R_model),
        teff=float(teff),
        te=float(te),
        ne=float(ne),
        n_h=float(n_h),
        sed=sed,
        oxygen_fractions=oxygen_fractions,
        converged=True,
        message="",
    )


def solve_u_for_raw_oxygen_icf_target(
    target_icf_o: float,
    teff: float,
    ne: float,
    te: float,
    n_h: float,
    rate_data: AtomicRateData,
    electron_per_h: float = 1.0,
    he_plus: float = 0.10,
    logu_bounds: Tuple[float, float] = (-6.0, 0.0),
    sed: str = "blackbody",
    n_energy: int = 2200,
    missing_rr_mode: str = "nearest_lower",
    include_charge_exchange: bool = False,
    h_neutral_fraction: float = 0.0,
    h_ionized_fraction: float = 1.0,
    he_neutral: float = 0.0,
) -> Dict[str, object]:
    """Find logU where raw PIE ICF(O)=1/[f(O+)+f(O++)] reaches target.

    This is a diagnostic calibration, not the oxygen-ratio U_eff solution.  It
    deliberately allows O++/O+ to move away from the observed value so we can
    quantify how much U would be required to reproduce a chosen hidden-oxygen
    correction.
    """
    if not math.isfinite(target_icf_o) or target_icf_o <= 0.0:
        return {"available": False, "reason": "target_icf_o is not positive/finite"}

    n_h0 = max(h_neutral_fraction, 0.0) * n_h
    n_hp = max(h_ionized_fraction, 0.0) * n_h
    n_he0 = max(he_neutral, 0.0) * n_h
    n_hep = max(he_plus, 0.0) * n_h
    energy_grid = make_energy_grid(rate_data, [8], n_energy=n_energy)

    def oxygen_quantities(logu: float) -> Tuple[float, float, Dict[str, float]]:
        fO = solve_pie_ion_fractions_for_element(
            Z=8, te=te, ne=ne, teff=teff, u_eff=10.0**logu, n_h=n_h,
            rate_data=rate_data, sed=sed, energy_grid=energy_grid,
            missing_rr_mode=missing_rr_mode,
            include_charge_exchange=include_charge_exchange,
            n_h0=n_h0, n_hp=n_hp, n_he0=n_he0, n_hep=n_hep,
        )
        f_obs = fO[7] + fO[6]
        icf_o = (1.0 / f_obs) if f_obs > 0.0 else float("inf")
        ratio = (fO[6] / fO[7]) if fO[7] > 0.0 else float("inf")
        return icf_o, ratio, fractions_to_labels("O", 8, fO)

    lo, hi = logu_bounds
    # Search the bracket for a sign change because ICF(O) may not be strictly
    # monotonic over the full range.
    samples = [lo + (hi - lo) * i / 240.0 for i in range(241)]
    vals = []
    for x in samples:
        try:
            icf, _, _ = oxygen_quantities(x)
            vals.append((x, math.log10(icf) - math.log10(target_icf_o)))
        except Exception:
            vals.append((x, float("nan")))

    bracket = None
    best = None
    for x, y in vals:
        if math.isfinite(y):
            if best is None or abs(y) < abs(best[1]):
                best = (x, y)
    for (x0, y0), (x1, y1) in zip(vals[:-1], vals[1:]):
        if not (math.isfinite(y0) and math.isfinite(y1)):
            continue
        if y0 == 0.0:
            bracket = (x0, x0)
            break
        if y0 * y1 <= 0.0:
            bracket = (x0, x1)
            break

    if bracket is None:
        out = {"available": False, "target_icf_o": float(target_icf_o),
               "reason": "target ICF(O) not bracketed over logU range"}
        if best is not None:
            icf, ratio, fr = oxygen_quantities(best[0])
            out.update({"nearest_logu": float(best[0]), "nearest_u": float(10.0**best[0]),
                        "nearest_icf_o": float(icf), "nearest_o_plusplus_over_o_plus": float(ratio),
                        "nearest_oxygen_fractions": fr})
        return out

    if bracket[0] == bracket[1]:
        root = bracket[0]
    else:
        def obj(logu: float) -> float:
            icf, _, _ = oxygen_quantities(logu)
            return math.log10(icf) - math.log10(target_icf_o)
        root = bisection_root(obj, bracket[0], bracket[1], tol=1.0e-5, maxiter=100)
    icf, ratio, fr = oxygen_quantities(root)
    return {"available": True, "target_icf_o": float(target_icf_o),
            "logu": float(root), "u": float(10.0**root),
            "icf_o": float(icf), "o_plusplus_over_o_plus": float(ratio),
            "oxygen_fractions": fr,
            "note": "Diagnostic U-scaling solution; it does not preserve the observed O++/O+ constraint."}


def compute_pie_fractions_from_u_eff(
    elements: Iterable[str],
    teff: float,
    ne: float,
    u_eff: float,
    te: float = 1.0e4,
    n_h: Optional[float] = None,
    electron_per_h: float = 1.0,
    he_plus: float = 0.10,
    he_plusplus: float = 0.0,
    sed: str = "blackbody",
    rate_data: Optional[AtomicRateData] = None,
    atomic_data_root: Optional[str | Path] = None,
    n_energy: int = 2200,
    missing_rr_mode: str = "nearest_lower",
    include_charge_exchange: bool = False,
    h_neutral_fraction: float = 0.0,
    h_ionized_fraction: float = 1.0,
    he_neutral: float = 0.0,
    charge_exchange_path: Optional[str | Path] = None,
    cl_photo_mode: str = "verner",
    cl_photo_root: Optional[str | Path] = None,
    cl_chianti_mode: str = "off",
    cl_chianti_root: Optional[str | Path] = None,
    cl_recomb_mode: str = "current",
    badnell_data_root: Optional[str | Path] = None,
) -> Dict[str, Dict[str, float]]:
    if rate_data is None:
        rate_data = load_atomic_rate_data(atomic_data_root, charge_exchange_path=charge_exchange_path, cl_photo_mode=cl_photo_mode, cl_photo_root=cl_photo_root, cl_chianti_mode=cl_chianti_mode, cl_chianti_root=cl_chianti_root, cl_recomb_mode=cl_recomb_mode, badnell_data_root=badnell_data_root)
    if n_h is None:
        if electron_per_h <= 0.0:
            raise ValueError("electron_per_h must be positive")
        n_h = ne / electron_per_h

    n_h0 = max(h_neutral_fraction, 0.0) * n_h
    n_hp = max(h_ionized_fraction, 0.0) * n_h
    n_he0 = max(he_neutral, 0.0) * n_h
    n_hep = max(he_plus, 0.0) * n_h

    Z_list = [ATOMIC_NUMBERS[e] for e in elements]
    energy_grid = make_energy_grid(rate_data, Z_list, n_energy=n_energy)
    out: Dict[str, Dict[str, float]] = {}
    for elem in elements:
        Z = ATOMIC_NUMBERS[elem]
        f_N = solve_pie_ion_fractions_for_element(
            Z=Z, te=te, ne=ne, teff=teff, u_eff=u_eff, n_h=n_h,
            rate_data=rate_data, sed=sed, energy_grid=energy_grid,
            missing_rr_mode=missing_rr_mode,
            include_charge_exchange=include_charge_exchange,
            n_h0=n_h0, n_hp=n_hp, n_he0=n_he0, n_hep=n_hep,
        )
        out[elem] = fractions_to_labels(elem, Z, f_N)
    return out


def _fraction_for_charge(fractions_for_element: Mapping[str, float], elem: str, charge: int) -> float:
    return float(fractions_for_element.get(ion_label(elem, charge), 0.0))



def rate_coverage_report(
    elements: Iterable[str],
    te: float,
    rate_data: AtomicRateData,
    alpha_floor: float = 1.0e-30,
    missing_rr_mode: str = "nearest_lower",
) -> Dict[str, Dict[str, object]]:
    """Return simple atomic-rate coverage diagnostics for requested elements.

    This is not a physics validation.  It flags missing photoionization entries
    and missing/nearly-zero recombination coefficients that can make an ICF
    formally huge or infinite.
    """
    report: Dict[str, Dict[str, object]] = {}
    for elem in elements:
        Z = ATOMIC_NUMBERS[elem]
        missing_photo = []
        weak_recomb = []
        v95_fallback_photo = []
        rr_fallback_N = []
        for N in range(1, Z + 1):
            has_v96 = (Z, N) in rate_data.v96
            has_v95 = bool(rate_data.v95_by_zn.get((Z, N), []))
            if not has_v96 and not has_v95:
                missing_photo.append(N)
            elif not has_v96 and has_v95:
                v95_fallback_photo.append(N)
            rr_fit, used_rr_fallback = rr_fit_for_alpha(Z, N, rate_data, missing_rr_mode=missing_rr_mode)
            if used_rr_fallback:
                rr_fallback_N.append(N)
            alpha_N = (
                rr_rate(te, rr_fit)
                + hdr_rate(te, rate_data.hdr.get((Z, N)))
                + ldr_rate(te, rate_data.ldr.get((Z, N)))
            )
            if alpha_N <= alpha_floor:
                weak_recomb.append(N)
        report[elem] = {
            "missing_photo_N": missing_photo,
            "v95_fallback_photo_N": v95_fallback_photo,
            "weak_or_missing_recombination_N": weak_recomb,
            "rr_fallback_N": rr_fallback_N,
            "complete_photo": len(missing_photo) == 0,
            "complete_recombination": len(weak_recomb) == 0,
        }
    return report


def format_coverage_warning(elem: str, info: Mapping[str, object]) -> Optional[str]:
    missing_photo = list(info.get("missing_photo_N", []))
    v95_fallback = list(info.get("v95_fallback_photo_N", []))
    weak_recomb = list(info.get("weak_or_missing_recombination_N", []))
    rr_fallback = list(info.get("rr_fallback_N", []))
    if not missing_photo and not v95_fallback and not weak_recomb and not rr_fallback:
        return None
    parts = []
    if missing_photo:
        parts.append(f"missing photoionization cross sections for bound-electron N={missing_photo}")
    if v95_fallback:
        parts.append(f"using Verner95 fallback photoionization for bound-electron N={v95_fallback}")
    if rr_fallback:
        parts.append(f"using approximate nearest-lower RR fallback for bound-electron N={rr_fallback}")
    if weak_recomb:
        parts.append(f"weak/missing recombination coefficients at Te for bound-electron N={weak_recomb}")
    return f"WARNING: ICF({elem}) may be unreliable: " + "; ".join(parts)


def compute_icfs(
    fractions: Mapping[str, Mapping[str, float]],
    observed_charges: Mapping[str, Sequence[int]],
    min_observed_fraction: float = 1.0e-3,
) -> Tuple[Dict[str, float], Dict[str, Dict[str, object]]]:
    """Compute ICFs and validity diagnostics.

    The ICF is mathematically 1/sum(f_observed), but very small observed-stage
    fractions make enormous formal ICFs that should not be interpreted as usable
    nebular corrections.  We therefore return both the numerical value and a
    detail record with a validity flag.
    """
    icfs: Dict[str, float] = {}
    details: Dict[str, Dict[str, object]] = {}
    for elem, charges in observed_charges.items():
        if elem not in fractions:
            continue
        stage_fractions = {
            ion_label(elem, int(q)): _fraction_for_charge(fractions[elem], elem, int(q))
            for q in charges
        }
        observed_fraction = float(sum(stage_fractions.values()))
        icf = float("inf") if observed_fraction <= 0.0 else 1.0 / observed_fraction
        reliable = bool(observed_fraction >= min_observed_fraction and math.isfinite(icf))
        reason = "ok" if reliable else (
            "observed-stage model fraction is zero"
            if observed_fraction <= 0.0
            else f"observed-stage model fraction < {min_observed_fraction:g}"
        )
        icfs[elem] = icf
        details[elem] = {
            "observed_fraction": observed_fraction,
            "stage_fractions": stage_fractions,
            "min_observed_fraction": float(min_observed_fraction),
            "reliable": reliable,
            "reason": reason,
        }
    return icfs, details




def compute_oxygen_zone_template_icfs(
    oxygen_ratio_observed: float,
    observed_charges: Mapping[str, Sequence[int]],
    oxygen_total_icf: float,
) -> Tuple[Dict[str, float], Dict[str, Dict[str, object]]]:
    """Compute simple oxygen-zone template ICFs.

    These are not a replacement for the raw PIE ICFs.  They are simple
    oxygen-zone templates commonly used for sanity checks and calibration:

      N+        -> O/O+   = ICF(O) * (1 + O++/O+)
      Ne++      -> O/O++  = ICF(O) * (1 + O++/O+) / (O++/O+)
      S+ + S++  -> O/(O+ + O++) = ICF(O) as a simple template
      Ar++ + Ar3+ -> O/(O+ + O++) = ICF(O) as a simple template

    The template is intentionally transparent and observer-facing.  More
    sophisticated prescriptions can be supplied through reference ICFs.
    """
    R = float(oxygen_ratio_observed)
    if R <= 0.0:
        raise ValueError("oxygen_ratio_observed must be positive")
    icf_o = float(oxygen_total_icf)
    out: Dict[str, float] = {"O": icf_o}
    details: Dict[str, Dict[str, object]] = {
        "O": {"formula": "ICF(O) for O+ + O++", "oxygen_ratio": R}
    }
    for elem, charges0 in observed_charges.items():
        charges = tuple(int(q) for q in charges0)
        if elem == "N" and charges == (1,):
            out[elem] = icf_o * (1.0 + R)
            details[elem] = {"formula": "O/O+ = template ICF(O)*(1+O++/O+)", "oxygen_ratio": R}
        elif elem == "Ne" and charges == (2,):
            out[elem] = icf_o * (1.0 + R) / R
            details[elem] = {"formula": "O/O++ = template ICF(O)*(1+O++/O+)/(O++/O+)", "oxygen_ratio": R}
        elif elem in {"S", "Ar", "Cl"} and charges in {(1, 2), (2, 3), (2, 3, 4)}:
            out[elem] = icf_o
            details[elem] = {"formula": "O/(O+ + O++) = template ICF(O) simple zone template", "oxygen_ratio": R}
        elif elem == "C" and charges == (2,):
            out[elem] = icf_o * (1.0 + R) / R
            details[elem] = {"formula": "O/O++ template for C++", "oxygen_ratio": R}
    return out, details



def compute_empirical_icfs(
    fractions: Mapping[str, Mapping[str, float]],
    cl_icf_mode: str = "empirical_s_over_splusplus",
) -> Tuple[Dict[str, float], Dict[str, Dict[str, object]]]:
    """Compute optional empirical/zone ICFs not taken from raw same-element PIE.

    Currently implemented:
      Cl: ICF(Cl) = S/S++ = 1/f(S++), where S++ is S III.

    This is intended as a nebular empirical fallback for Cl, because the direct
    Cl PIE result can be strongly fallback-dependent when low-ion Cl atomic data
    are incomplete.  It is printed separately from the raw PIE ICF.
    """
    mode = str(cl_icf_mode or "none").strip().lower()
    out: Dict[str, float] = {}
    details: Dict[str, Dict[str, object]] = {}

    if mode in {"none", "off", "false", "0"}:
        return out, details
    if mode not in {"empirical_s_over_splusplus", "s_over_splusplus", "s_over_spp"}:
        raise ValueError(
            "Unknown cl_icf_mode={!r}; supported: none, empirical_s_over_splusplus".format(cl_icf_mode)
        )

    s_fracs = fractions.get("S")
    if not s_fracs:
        details["Cl"] = {
            "formula": "ICF(Cl) = S/S++",
            "available": False,
            "reason": "S fractions are not available",
        }
        return out, details

    s_pp = _fraction_for_charge(s_fracs, "S", 2)  # S++ = S III
    if s_pp > 0.0 and math.isfinite(s_pp):
        out["Cl"] = 1.0 / s_pp
        details["Cl"] = {
            "formula": "ICF(Cl) = S/S++ = 1/f(S++)",
            "source": "empirical sulfur-zone relation",
            "s_plusplus_fraction": float(s_pp),
            "available": True,
            "recommended_for_cl": True,
        }
    else:
        details["Cl"] = {
            "formula": "ICF(Cl) = S/S++",
            "s_plusplus_fraction": float(s_pp),
            "available": False,
            "reason": "S++ model fraction is zero or non-finite",
        }
    return out, details



def mix_fraction_dicts(
    low: Mapping[str, Mapping[str, float]],
    high: Mapping[str, Mapping[str, float]],
    weight_high: float,
) -> Dict[str, Dict[str, float]]:
    """Linearly mix ion-fraction dictionaries element by element."""
    w = max(0.0, min(1.0, float(weight_high)))
    out: Dict[str, Dict[str, float]] = {}
    for elem in sorted(set(low) | set(high)):
        labels = set(low.get(elem, {})) | set(high.get(elem, {}))
        rec: Dict[str, float] = {}
        for label in labels:
            rec[label] = (1.0 - w) * float(low.get(elem, {}).get(label, 0.0)) + w * float(high.get(elem, {}).get(label, 0.0))
        # Renormalize defensively in case one zone lacks a few labels.
        total = sum(v for v in rec.values() if math.isfinite(v) and v > 0.0)
        if total > 0.0:
            rec = {k: float(v) / total for k, v in rec.items()}
        out[elem] = rec
    return out


def compute_two_zone_weighted_model(
    low_fractions: Mapping[str, Mapping[str, float]],
    high_fractions: Mapping[str, Mapping[str, float]],
    observed_charges: Mapping[str, Sequence[int]],
    target_icf_o: float,
    min_observed_fraction: float = 1.0e-3,
) -> Dict[str, object]:
    """Mix U_eff and U_target fractions to reproduce a target oxygen ICF.

    The model mixes ion fractions, not ICFs:

        f_mix = (1-w) f_low + w f_high

    The high-zone weight w is chosen so that

        1 / [f_mix(O+) + f_mix(O++)] = target_icf_o.

    This is an experimental diagnostic: it does not by itself enforce the
    observed O++/O+ ratio after mixing.
    """
    o_low = low_fractions.get("O", {})
    o_high = high_fractions.get("O", {})
    a1 = _fraction_for_charge(o_low, "O", 1) + _fraction_for_charge(o_low, "O", 2)
    a2 = _fraction_for_charge(o_high, "O", 1) + _fraction_for_charge(o_high, "O", 2)
    if target_icf_o <= 0.0 or not math.isfinite(target_icf_o):
        return {"available": False, "reason": "target ICF(O) is not finite/positive"}
    at = 1.0 / float(target_icf_o)
    denom = a2 - a1
    if abs(denom) <= 1.0e-30:
        return {
            "available": False,
            "reason": "low and high zones have indistinguishable O+ + O++ fractions",
            "a_low": float(a1),
            "a_high": float(a2),
            "a_target": float(at),
        }
    w_unclamped = (at - a1) / denom
    w = max(0.0, min(1.0, float(w_unclamped)))
    mixed = mix_fraction_dicts(low_fractions, high_fractions, w)
    icfs, details = compute_icfs(mixed, observed_charges, min_observed_fraction=min_observed_fraction)
    o_mix = mixed.get("O", {})
    oplus = _fraction_for_charge(o_mix, "O", 1)
    opp = _fraction_for_charge(o_mix, "O", 2)
    oxygen_ratio_mix = float("inf") if oplus <= 0.0 else opp / oplus
    oxygen_icf_mix = float("inf") if (oplus + opp) <= 0.0 else 1.0 / (oplus + opp)
    return {
        "available": True,
        "weight_high": float(w),
        "weight_low": float(1.0 - w),
        "weight_high_unclamped": float(w_unclamped),
        "target_icf_o": float(target_icf_o),
        "a_low": float(a1),
        "a_high": float(a2),
        "a_target": float(at),
        "oxygen_icf_mix": float(oxygen_icf_mix),
        "oxygen_ratio_mix": float(oxygen_ratio_mix),
        "fractions": mixed,
        "icfs": icfs,
        "icf_details": details,
        "note": "experimental two-zone diagnostic: mixes U_eff and U_target ion fractions; does not enforce observed O++/O+ after mixing",
    }



def compute_two_zone_solve_o_ratio_and_icf(
    *,
    elements: Sequence[str],
    high_fractions: Mapping[str, Mapping[str, float]],
    observed_charges: Mapping[str, Sequence[int]],
    target_icf_o: float,
    observed_o_ratio: float,
    teff: float,
    ne: float,
    te: float,
    n_h: float,
    rate_data: AtomicRateData,
    logu_bounds: Tuple[float, float] = (-6.0, 0.0),
    sed: str = "blackbody",
    n_energy: int = 2200,
    missing_rr_mode: str = "nearest_lower",
    include_charge_exchange: bool = False,
    h_neutral_fraction: float = 0.0,
    h_ionized_fraction: float = 1.0,
    he_neutral: float = 0.0,
    he_plus: float = 0.10,
    he_plusplus: float = 0.0,
    electron_per_h: float = 1.0,
    min_observed_fraction: float = 1.0e-3,
    pie_backend: str = "python",
    pie_cpp_lib: Optional[str | Path] = None,
) -> Dict[str, object]:
    """Solve a two-zone mixture using two oxygen constraints.

    Fixed:
        high_fractions = high-ionization zone, normally U_target.

    Unknowns:
        logU_low and w_high.

    Constraints:
        1/[f_mix(O+) + f_mix(O++)] = target_icf_o
        f_mix(O++)/f_mix(O+) = observed_o_ratio

    For each trial logU_low, the oxygen-ICF constraint gives w_high
    algebraically.  We then root-solve logU_low so that the mixed O++/O+
    ratio matches the observed value.  This is more constrained than the
    v1.17 one-weight diagnostic, which kept U_low fixed at U_eff.
    """
    if not (math.isfinite(target_icf_o) and target_icf_o > 0.0):
        return {"available": False, "reason": "target ICF(O) is not positive/finite"}
    if not (math.isfinite(observed_o_ratio) and observed_o_ratio > 0.0):
        return {"available": False, "reason": "observed O++/O+ is not positive/finite"}
    if "O" not in high_fractions:
        return {"available": False, "reason": "high-zone oxygen fractions are unavailable"}

    target_a = 1.0 / float(target_icf_o)
    log_ratio_obs = math.log10(float(observed_o_ratio))
    # Always include O in the low-zone solve and final fraction set.
    solve_elements = list(dict.fromkeys(list(elements) + ["O"]))

    def oxygen_mix_for_low_logu(logu_low: float) -> Dict[str, object]:
        low_o = compute_pie_fractions_from_u_eff(
            elements=["O"], teff=teff, ne=ne, u_eff=10.0**logu_low,
            te=te, n_h=n_h, electron_per_h=electron_per_h,
            he_plus=he_plus, he_plusplus=he_plusplus, sed=sed,
            rate_data=rate_data, n_energy=n_energy,
            missing_rr_mode=missing_rr_mode,
            include_charge_exchange=include_charge_exchange,
            h_neutral_fraction=h_neutral_fraction,
            h_ionized_fraction=h_ionized_fraction,
            he_neutral=he_neutral,
        )
        o_low = low_o.get("O", {})
        o_high = high_fractions.get("O", {})
        a_low = _fraction_for_charge(o_low, "O", 1) + _fraction_for_charge(o_low, "O", 2)
        a_high = _fraction_for_charge(o_high, "O", 1) + _fraction_for_charge(o_high, "O", 2)
        denom = a_high - a_low
        if abs(denom) <= 1.0e-30:
            return {"valid": False, "reason": "low and high O+ + O++ fractions are indistinguishable"}
        w_unclamped = (target_a - a_low) / denom
        if not math.isfinite(w_unclamped):
            return {"valid": False, "reason": "non-finite weight"}
        # For the two-constraint physical solve we require a true mixture.
        if w_unclamped < -1.0e-10 or w_unclamped > 1.0 + 1.0e-10:
            return {
                "valid": False,
                "reason": "oxygen-ICF constraint requires weight outside [0,1]",
                "weight_high_unclamped": float(w_unclamped),
                "a_low": float(a_low),
                "a_high": float(a_high),
                "a_target": float(target_a),
            }
        w = max(0.0, min(1.0, float(w_unclamped)))
        mixed_o = mix_fraction_dicts(low_o, {"O": o_high}, w).get("O", {})
        oplus = _fraction_for_charge(mixed_o, "O", 1)
        opp = _fraction_for_charge(mixed_o, "O", 2)
        if oplus <= 0.0 or opp <= 0.0:
            return {"valid": False, "reason": "mixed oxygen O+ or O++ is zero"}
        ratio = opp / oplus
        icf = 1.0 / (oplus + opp)
        return {
            "valid": True,
            "logu_low": float(logu_low),
            "u_low": float(10.0**logu_low),
            "weight_high": float(w),
            "weight_low": float(1.0 - w),
            "weight_high_unclamped": float(w_unclamped),
            "a_low": float(a_low),
            "a_high": float(a_high),
            "a_target": float(target_a),
            "oxygen_ratio_mix": float(ratio),
            "oxygen_icf_mix": float(icf),
            "oxygen_fractions_mix": mixed_o,
            "objective": math.log10(ratio) - log_ratio_obs,
        }

    lo, hi = logu_bounds
    # Scan for a valid sign-change region.  The valid interval can be much
    # smaller than the user bracket because the weight must stay in [0,1].
    nsamp = 260
    samples = [lo + (hi - lo) * i / float(nsamp) for i in range(nsamp + 1)]
    vals = []
    best = None
    for x in samples:
        rec = oxygen_mix_for_low_logu(x)
        if rec.get("valid") and math.isfinite(float(rec.get("objective"))):
            y = float(rec["objective"])
            vals.append((x, y, rec))
            if best is None or abs(y) < abs(best[1]):
                best = (x, y, rec)
        else:
            vals.append((x, float("nan"), rec))

    bracket = None
    for (x0, y0, _), (x1, y1, _) in zip(vals[:-1], vals[1:]):
        if not (math.isfinite(y0) and math.isfinite(y1)):
            continue
        if y0 == 0.0:
            bracket = (x0, x0)
            break
        if y0 * y1 <= 0.0:
            bracket = (x0, x1)
            break

    if bracket is None:
        out = {
            "available": False,
            "reason": "No valid logU_low root found that satisfies both O++/O+ and ICF(O) with 0<=weight_high<=1",
            "target_icf_o": float(target_icf_o),
            "observed_o_ratio": float(observed_o_ratio),
            "a_target": float(target_a),
        }
        if best is not None:
            out["nearest_valid"] = best[2]
        return out

    if bracket[0] == bracket[1]:
        root = bracket[0]
    else:
        def obj(logu_low: float) -> float:
            rec = oxygen_mix_for_low_logu(logu_low)
            if not rec.get("valid"):
                raise ValueError(str(rec.get("reason", "invalid two-zone state")))
            return float(rec["objective"])
        root = bisection_root(obj, bracket[0], bracket[1], tol=1.0e-5, maxiter=100)

    root_o = oxygen_mix_for_low_logu(root)
    if not root_o.get("valid"):
        return {"available": False, "reason": "root became invalid", "root_state": root_o}

    low_all = compute_pie_fractions_from_u_eff(
        elements=solve_elements, teff=teff, ne=ne, u_eff=float(root_o["u_low"]),
        te=te, n_h=n_h, electron_per_h=electron_per_h,
        he_plus=he_plus, he_plusplus=he_plusplus, sed=sed,
        rate_data=rate_data, n_energy=n_energy,
        missing_rr_mode=missing_rr_mode,
        include_charge_exchange=include_charge_exchange,
        h_neutral_fraction=h_neutral_fraction,
        h_ionized_fraction=h_ionized_fraction,
        he_neutral=he_neutral,
    )
    # Ensure high zone has the same elements.  If any are missing, compute them
    # at the high-zone U supplied by the caller only if recorded elsewhere is
    # impossible; otherwise missing labels are handled as zero by the mixer.
    mixed = mix_fraction_dicts(low_all, high_fractions, float(root_o["weight_high"]))
    icfs, details = compute_icfs(mixed, observed_charges, min_observed_fraction=min_observed_fraction)
    o_mix = mixed.get("O", {})
    oplus = _fraction_for_charge(o_mix, "O", 1)
    opp = _fraction_for_charge(o_mix, "O", 2)
    ratio_mix = float("inf") if oplus <= 0.0 else opp / oplus
    icf_mix = float("inf") if (oplus + opp) <= 0.0 else 1.0 / (oplus + opp)
    return {
        "available": True,
        "mode": "solve_o_ratio_and_o_icf",
        "note": "two-constraint two-zone solve: logU_low and weight_high chosen to match mixed O++/O+ and mixed ICF(O)",
        "target_icf_o": float(target_icf_o),
        "observed_o_ratio": float(observed_o_ratio),
        "logu_low": float(root_o["logu_low"]),
        "u_low": float(root_o["u_low"]),
        "weight_high": float(root_o["weight_high"]),
        "weight_low": float(root_o["weight_low"]),
        "weight_high_unclamped": float(root_o["weight_high_unclamped"]),
        "a_target": float(target_a),
        "oxygen_icf_mix": float(icf_mix),
        "oxygen_ratio_mix": float(ratio_mix),
        "fractions_low": low_all,
        "fractions": mixed,
        "icfs": icfs,
        "icf_details": details,
    }



class HHeOPIEBackend:
    """Fast precomputed PIE ion-fraction evaluator used by solve_o_he_family.

    Python reads atomic data and precomputes rate arrays once.  The optional
    C++ shared library then evaluates the adjacent ion-chain fractions for each
    trial U.  If the C++ library is unavailable, the same precomputed arrays are
    solved by a Python fallback.  v1.30 generalizes this class beyond H/He/O so
    heavy elements can reuse precomputed photoionization/recombination arrays.
    """
    def __init__(self, *, teff: float, te: float, ne: float, n_h: float,
                 rate_data: AtomicRateData, n_energy: int = 2200,
                 missing_rr_mode: str = "nearest_lower",
                 include_charge_exchange: bool = False,
                 h_neutral_fraction: float = 0.0,
                 h_ionized_fraction: float = 1.0,
                 he_neutral: float = 0.0,
                 he_plus: float = 0.10,
                 backend: str = "python",
                 cpp_lib: Optional[str | Path] = None,
                 precompute_elements: Optional[Sequence[str]] = None):
        # Accept the public solver/backend convention used elsewhere in this
        # module.  ``auto`` tries the optional C++ adjacent-chain backend and
        # silently falls back to the pure-Python chain solver when the shared
        # library is not available.
        requested_backend = (backend or "python").lower()
        if requested_backend not in {"python", "cpp", "auto"}:
            raise ValueError("pie_backend must be 'python', 'cpp', or 'auto'")
        self.backend_requested = requested_backend
        self.backend = "cpp" if requested_backend == "auto" else requested_backend
        self.cpp_available = False
        self.cpp_error = ""
        self.lib = None
        self.cache: Dict[Tuple[str, float], Dict[str, float]] = {}
        self.arrays: Dict[str, Dict[str, object]] = {}
        self.eval_count = 0
        self.cpp_eval_count = 0
        self.python_eval_count = 0
        self.interp_eval_count = 0
        self.grid_cache: Dict[str, Dict[str, object]] = {}
        self.grid_enabled = False

        if precompute_elements is None:
            precompute_elements = ("H", "He", "O")
        # Preserve order and remove duplicates.
        precompute_elements = tuple(dict.fromkeys(str(e) for e in precompute_elements if str(e) in ATOMIC_NUMBERS))
        if not precompute_elements:
            raise ValueError("precompute_elements must contain at least one known element")
        energy_grid = make_energy_grid(rate_data, [ATOMIC_NUMBERS[e] for e in precompute_elements], n_energy=n_energy)
        n_h0 = max(h_neutral_fraction, 0.0) * n_h
        n_hp = max(h_ionized_fraction, 0.0) * n_h
        n_he0 = max(he_neutral, 0.0) * n_h
        n_hep = max(he_plus, 0.0) * n_h

        for elem in precompute_elements:
            Z = ATOMIC_NUMBERS[elem]
            gamma_per_u = photoionization_rates_for_u(Z, teff, 1.0, n_h, rate_data, energy_grid=energy_grid)
            if include_charge_exchange:
                Icx, Rcx = charge_exchange_frequencies(Z, te, rate_data, n_h0=n_h0, n_hp=n_hp, n_he0=n_he0, n_hep=n_hep)
            else:
                Icx, Rcx = [0.0] * (Z + 1), [0.0] * (Z + 1)
            ion_base = [0.0] * (Z + 1)
            rec_total = [0.0] * (Z + 1)
            for N in range(1, Z + 1):
                C_N = col_rate(te, rate_data.col.get((Z, N)))
                alpha_N = total_recombination_rate(Z, N, te, rate_data, missing_rr_mode=missing_rr_mode)
                ion_base[N] = ne * C_N + Icx[N]
                rec_total[N] = ne * alpha_N + Rcx[N]
            self.arrays[elem] = {"Z": Z, "gamma_per_u": gamma_per_u, "ion_base": ion_base, "rec_total": rec_total}

        if self.backend == "cpp":
            try:
                cpp_path = find_ctpie_library(cpp_lib)
                if cpp_path is None:
                    raise FileNotFoundError("libctpie.so was not found")
                self.lib = ctypes.CDLL(str(cpp_path))
                fn = self.lib.pieicf_solve_adjacent_chain
                fn.argtypes = [ctypes.c_int, ctypes.c_double,
                               ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                               ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
                fn.restype = ctypes.c_int
                if hasattr(self.lib, "pieicf_solve_adjacent_chain_many"):
                    fn_many = self.lib.pieicf_solve_adjacent_chain_many
                    fn_many.argtypes = [ctypes.c_int, ctypes.c_int,
                                        ctypes.POINTER(ctypes.c_double),
                                        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                                        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)]
                    fn_many.restype = ctypes.c_int
                if hasattr(self.lib, "pieicf_solve_ohe_family_grid"):
                    fn_family = self.lib.pieicf_solve_ohe_family_grid
                    fn_family.argtypes = [
                        ctypes.c_int, ctypes.c_double, ctypes.c_double,
                        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                        ctypes.c_double, ctypes.c_double,
                        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
                        ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int,
                        ctypes.POINTER(ctypes.c_int),
                        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                        ctypes.POINTER(ctypes.c_double),
                    ]
                    fn_family.restype = ctypes.c_int
                self.cpp_available = True
            except Exception as exc:
                self.cpp_error = str(exc)
                self.cpp_available = False
                if getattr(self, "backend_requested", "python") == "auto":
                    self.backend = "python"

    @staticmethod
    def _solve_python(Z: int, u_eff: float, gamma_per_u: Sequence[float], ion_base: Sequence[float], rec_total: Sequence[float]) -> List[float]:
        q = [0.0] * (Z + 1)
        for N in range(1, Z + 1):
            denom = rec_total[N]
            if denom > 0.0:
                val = (ion_base[N] + u_eff * gamma_per_u[N]) / denom
                q[N] = val if math.isfinite(val) and val > 0.0 else 0.0
        logf = [-math.inf] * (Z + 1)
        logf[Z] = 0.0
        for N in range(Z, 0, -1):
            if q[N] > 0.0 and math.isfinite(logf[N]):
                logf[N - 1] = logf[N] + math.log(q[N])
        maxlog = max(x for x in logf if math.isfinite(x))
        f = [0.0] * (Z + 1)
        for N, val in enumerate(logf):
            if math.isfinite(val):
                f[N] = math.exp(val - maxlog)
        total = sum(f)
        if total <= 0.0:
            raise RuntimeError(f"Could not normalize H/He/O backend fractions for Z={Z}")
        return [x / total for x in f]

    def _solve_cpp(self, Z: int, u_eff: float, gamma_per_u: Sequence[float], ion_base: Sequence[float], rec_total: Sequence[float]) -> List[float]:
        if not self.cpp_available or self.lib is None:
            raise RuntimeError(self.cpp_error or "C++ backend is not available")
        arr_t = ctypes.c_double * (Z + 1)
        gamma_arr = arr_t(*[float(x) for x in gamma_per_u])
        ion_arr = arr_t(*[float(x) for x in ion_base])
        rec_arr = arr_t(*[float(x) for x in rec_total])
        out_arr = arr_t(*([0.0] * (Z + 1)))
        ierr = self.lib.pieicf_solve_adjacent_chain(ctypes.c_int(Z), ctypes.c_double(float(u_eff)), gamma_arr, ion_arr, rec_arr, out_arr)
        if ierr != 0:
            raise RuntimeError(f"C++ pieicf_solve_adjacent_chain failed with code {ierr}")
        return [float(out_arr[i]) for i in range(Z + 1)]

    @staticmethod
    def _interp_vector(x: float, xs: Sequence[float], ys: Sequence[Sequence[float]]) -> List[float]:
        if not xs:
            raise RuntimeError("empty interpolation grid")
        if x <= xs[0]:
            return [float(v) for v in ys[0]]
        if x >= xs[-1]:
            return [float(v) for v in ys[-1]]
        # Uniform grid: compute index directly.
        dx = (xs[-1] - xs[0]) / float(len(xs) - 1)
        j = int((x - xs[0]) / dx)
        if j < 0:
            j = 0
        if j >= len(xs) - 1:
            j = len(xs) - 2
        x0, x1 = xs[j], xs[j + 1]
        t = 0.0 if x1 == x0 else (x - x0) / (x1 - x0)
        out = [(1.0 - t) * float(a) + t * float(b) for a, b in zip(ys[j], ys[j + 1])]
        total = sum(out)
        if total > 0.0 and math.isfinite(total):
            out = [max(0.0, v) / total for v in out]
        return out

    def _solve_many_cpp(self, Z: int, u_values: Sequence[float], gamma_per_u: Sequence[float], ion_base: Sequence[float], rec_total: Sequence[float]) -> List[List[float]]:
        if not self.cpp_available or self.lib is None or not hasattr(self.lib, "pieicf_solve_adjacent_chain_many"):
            raise RuntimeError(self.cpp_error or "C++ batch backend is not available")
        n_u = len(u_values)
        arr_z = ctypes.c_double * (Z + 1)
        arr_u = ctypes.c_double * n_u
        arr_out = ctypes.c_double * (n_u * (Z + 1))
        u_arr = arr_u(*[float(x) for x in u_values])
        gamma_arr = arr_z(*[float(x) for x in gamma_per_u])
        ion_arr = arr_z(*[float(x) for x in ion_base])
        rec_arr = arr_z(*[float(x) for x in rec_total])
        out_arr = arr_out(*([0.0] * (n_u * (Z + 1))))
        ierr = self.lib.pieicf_solve_adjacent_chain_many(ctypes.c_int(Z), ctypes.c_int(n_u), u_arr, gamma_arr, ion_arr, rec_arr, out_arr)
        if ierr != 0:
            raise RuntimeError(f"C++ pieicf_solve_adjacent_chain_many failed with code {ierr}")
        return [[float(out_arr[j * (Z + 1) + i]) for i in range(Z + 1)] for j in range(n_u)]

    def prepare_interpolation_grid(self, logu_min: float, logu_max: float, n_grid: int = 2001) -> None:
        """Precompute H/He/O fractions on a uniform logU grid.

        Root solving then uses cheap linear interpolation instead of thousands
        of scalar ctypes/Python calls.  The rate coefficients were already
        precomputed in __init__; this batches only the adjacent-chain solution.
        """
        n_grid = int(n_grid)
        if n_grid < 2:
            self.grid_enabled = False
            return
        lo, hi = float(logu_min), float(logu_max)
        if hi < lo:
            lo, hi = hi, lo
        xs = [lo + (hi - lo) * i / float(n_grid - 1) for i in range(n_grid)]
        u_values = [10.0 ** x for x in xs]
        self.grid_cache = {}
        for elem, data in self.arrays.items():
            Z = int(data["Z"])
            try:
                if self.backend == "cpp" and self.cpp_available:
                    y = self._solve_many_cpp(Z, u_values, data["gamma_per_u"], data["ion_base"], data["rec_total"])
                    self.cpp_eval_count += n_grid
                else:
                    y = [self._solve_python(Z, u, data["gamma_per_u"], data["ion_base"], data["rec_total"]) for u in u_values]
                    self.python_eval_count += n_grid
            except Exception:
                y = [self._solve_python(Z, u, data["gamma_per_u"], data["ion_base"], data["rec_total"]) for u in u_values]
                self.python_eval_count += n_grid
                self.cpp_available = False
            self.eval_count += n_grid
            self.grid_cache[elem] = {"xs": xs, "ys": y, "Z": Z}
        self.grid_enabled = True

    def fractions_for(self, logu: float, elems: Sequence[str]) -> Dict[str, Dict[str, float]]:
        out: Dict[str, Dict[str, float]] = {}
        u_eff = 10.0 ** float(logu)
        qlogu = round(float(logu), 10)
        for elem in elems:
            if elem not in self.arrays:
                raise ValueError(f"precomputed PIE backend cannot evaluate {elem}; available={sorted(self.arrays)}")
            key = (elem, qlogu)
            if key in self.cache:
                out[elem] = self.cache[key]
                continue
            if self.grid_enabled and elem in self.grid_cache:
                g = self.grid_cache[elem]
                f_N = self._interp_vector(float(logu), g["xs"], g["ys"])
                labels = fractions_to_labels(elem, int(g["Z"]), f_N)
                self.cache[key] = labels
                out[elem] = labels
                self.interp_eval_count += 1
                continue
            data = self.arrays[elem]
            Z = int(data["Z"])
            try:
                if self.backend == "cpp" and self.cpp_available:
                    f_N = self._solve_cpp(Z, u_eff, data["gamma_per_u"], data["ion_base"], data["rec_total"])
                    self.cpp_eval_count += 1
                else:
                    f_N = self._solve_python(Z, u_eff, data["gamma_per_u"], data["ion_base"], data["rec_total"])
                    self.python_eval_count += 1
            except Exception:
                f_N = self._solve_python(Z, u_eff, data["gamma_per_u"], data["ion_base"], data["rec_total"])
                self.python_eval_count += 1
                self.cpp_available = False
            self.eval_count += 1
            labels = fractions_to_labels(elem, Z, f_N)
            self.cache[key] = labels
            out[elem] = labels
        return out


    def solve_ohe_family_grid_cpp(self, *, observed_o_ratio: float, observed_he_ratio: float,
                                  logu_low_min: float, logu_low_max: float,
                                  logu_high_min: float, logu_high_max: float,
                                  n_high: int, nsamp: int = 80, tol: float = 1.0e-5) -> Optional[List[Dict[str, float]]]:
        """Use the C++ family kernel on the precomputed O/He grids.

        Returns records containing logu_low, logu_high, weight_high,
        oxygen_ratio_mix, helium_ratio_mix, and oxygen_icf_mix.  The caller
        remains responsible for heavy-element fractions/ICFs and for all
        fallback/diagnostic bookkeeping.
        """
        if not (self.cpp_available and self.lib is not None and hasattr(self.lib, "pieicf_solve_ohe_family_grid")):
            return None
        if not self.grid_enabled or "O" not in self.grid_cache or "He" not in self.grid_cache:
            return None
        go = self.grid_cache["O"]
        gh = self.grid_cache["He"]
        xs = list(go["xs"])
        if not xs or list(gh["xs"]) != xs:
            return None
        ngrid = len(xs)
        grid_min = float(xs[0])
        grid_max = float(xs[-1])
        o_ys = go["ys"]
        he_ys = gh["ys"]
        if len(o_ys) != ngrid or len(he_ys) != ngrid:
            return None
        o_flat_vals = [float(v) for row in o_ys for v in row]
        he_flat_vals = [float(v) for row in he_ys for v in row]
        max_records = max(2, int(n_high))
        arr_o = ctypes.c_double * len(o_flat_vals)
        arr_he = ctypes.c_double * len(he_flat_vals)
        arr_rec = ctypes.c_double * max_records
        o_arr = arr_o(*o_flat_vals)
        he_arr = arr_he(*he_flat_vals)
        out_n = ctypes.c_int(0)
        out_low = arr_rec(*([0.0] * max_records))
        out_high = arr_rec(*([0.0] * max_records))
        out_w = arr_rec(*([0.0] * max_records))
        out_wu = arr_rec(*([0.0] * max_records))
        out_or = arr_rec(*([0.0] * max_records))
        out_hr = arr_rec(*([0.0] * max_records))
        out_oi = arr_rec(*([0.0] * max_records))
        ierr = self.lib.pieicf_solve_ohe_family_grid(
            ctypes.c_int(ngrid), ctypes.c_double(grid_min), ctypes.c_double(grid_max),
            o_arr, he_arr,
            ctypes.c_double(float(observed_o_ratio)), ctypes.c_double(float(observed_he_ratio)),
            ctypes.c_double(float(logu_low_min)), ctypes.c_double(float(logu_low_max)),
            ctypes.c_double(float(logu_high_min)), ctypes.c_double(float(logu_high_max)),
            ctypes.c_int(int(n_high)), ctypes.c_int(int(nsamp)), ctypes.c_double(float(tol)),
            ctypes.c_int(max_records), ctypes.byref(out_n),
            out_low, out_high, out_w, out_wu, out_or, out_hr, out_oi,
        )
        if ierr != 0:
            raise RuntimeError(f"C++ pieicf_solve_ohe_family_grid failed with code {ierr}")
        records = []
        for i in range(int(out_n.value)):
            records.append({
                "valid": True,
                "logu_low": float(out_low[i]),
                "u_low": float(10.0 ** float(out_low[i])),
                "logu_high": float(out_high[i]),
                "u_high": float(10.0 ** float(out_high[i])),
                "weight_high": float(out_w[i]),
                "weight_low": float(1.0 - float(out_w[i])),
                "weight_high_unclamped": float(out_wu[i]),
                "oxygen_ratio_mix": float(out_or[i]),
                "helium_ratio_mix": float(out_hr[i]),
                "oxygen_icf_mix": float(out_oi[i]),
                "objective": math.log10(float(out_or[i])) - math.log10(float(observed_o_ratio)),
                "family_backend": "cpp",
            })
        return records

    def info(self) -> Dict[str, object]:
        return {
            "requested_backend": self.backend,
            "active_backend": "cpp" if (self.backend == "cpp" and self.cpp_available) else "python",
            "cpp_available": bool(self.cpp_available),
            "cpp_error": self.cpp_error,
            "cache_size": len(self.cache),
            "grid_enabled": bool(self.grid_enabled),
            "grid_size": int(len(next(iter(self.grid_cache.values()))["xs"])) if self.grid_cache else 0,
            "interp_eval_count": int(self.interp_eval_count),
            "eval_count": int(self.eval_count),
            "cpp_eval_count": int(self.cpp_eval_count),
            "python_eval_count": int(self.python_eval_count),
        }


# v1.44: reusable PIE backend cache for Monte Carlo calibration.
# When Teff, Te, ne, charge-exchange settings, atomic data, backend, and grid
# settings are unchanged, the expensive H/He/O grid and heavy-element rate arrays
# can be reused across MC calibration samples.  The cache is process-local and
# intentionally keyed on id(rate_data), since the MC entry point loads one shared
# AtomicRateData object.
_PIE_BACKEND_REUSE_CACHE: Dict[Tuple[object, ...], HHeOPIEBackend] = {}

def _cache_float(x: object, ndigits: int = 12) -> object:
    try:
        xf = float(x)
    except Exception:
        return x
    if not math.isfinite(xf):
        return xf
    return round(xf, ndigits)

def _pie_backend_reuse_key(
    *,
    role: str,
    precompute_elements: Sequence[str],
    teff: float,
    te: float,
    ne: float,
    n_h: float,
    rate_data: AtomicRateData,
    n_energy: int,
    missing_rr_mode: str,
    include_charge_exchange: bool,
    h_neutral_fraction: float,
    h_ionized_fraction: float,
    he_neutral: float,
    he_plus: float,
    backend: str,
    cpp_lib: Optional[str | Path],
    grid: Optional[Tuple[float, float, int]] = None,
) -> Tuple[object, ...]:
    elems = tuple(dict.fromkeys(str(e) for e in precompute_elements))
    # he_plus only affects the rate arrays through charge exchange.  If CX is
    # off, sampled He+/H+ should not break grid reuse.
    he_plus_key = _cache_float(he_plus) if include_charge_exchange else 0.0
    cx_key = (
        bool(include_charge_exchange),
        _cache_float(h_neutral_fraction),
        _cache_float(h_ionized_fraction),
        _cache_float(he_neutral),
        he_plus_key,
    )
    grid_key = None
    if grid is not None:
        grid_key = (_cache_float(grid[0]), _cache_float(grid[1]), int(grid[2]))
    return (
        str(role),
        id(rate_data),
        elems,
        _cache_float(teff), _cache_float(te), _cache_float(ne), _cache_float(n_h),
        int(n_energy), str(missing_rr_mode), cx_key,
        str(backend).lower(), str(cpp_lib) if cpp_lib is not None else None,
        grid_key,
    )

def _get_pie_backend_reused(
    *,
    cache_enabled: bool,
    role: str,
    precompute_elements: Sequence[str],
    teff: float,
    te: float,
    ne: float,
    n_h: float,
    rate_data: AtomicRateData,
    n_energy: int,
    missing_rr_mode: str,
    include_charge_exchange: bool,
    h_neutral_fraction: float,
    h_ionized_fraction: float,
    he_neutral: float,
    he_plus: float,
    backend: str,
    cpp_lib: Optional[str | Path],
    grid: Optional[Tuple[float, float, int]] = None,
) -> Tuple[HHeOPIEBackend, bool]:
    key = _pie_backend_reuse_key(
        role=role, precompute_elements=precompute_elements,
        teff=teff, te=te, ne=ne, n_h=n_h, rate_data=rate_data,
        n_energy=n_energy, missing_rr_mode=missing_rr_mode,
        include_charge_exchange=include_charge_exchange,
        h_neutral_fraction=h_neutral_fraction,
        h_ionized_fraction=h_ionized_fraction,
        he_neutral=he_neutral, he_plus=he_plus,
        backend=backend, cpp_lib=cpp_lib, grid=grid,
    )
    if cache_enabled and key in _PIE_BACKEND_REUSE_CACHE:
        return _PIE_BACKEND_REUSE_CACHE[key], True
    obj = HHeOPIEBackend(
        teff=teff, te=te, ne=ne, n_h=n_h, rate_data=rate_data,
        n_energy=n_energy, missing_rr_mode=missing_rr_mode,
        include_charge_exchange=include_charge_exchange,
        h_neutral_fraction=h_neutral_fraction,
        h_ionized_fraction=h_ionized_fraction,
        he_neutral=he_neutral, he_plus=he_plus,
        backend=backend, cpp_lib=cpp_lib,
        precompute_elements=precompute_elements,
    )
    if grid is not None:
        obj.prepare_interpolation_grid(float(grid[0]), float(grid[1]), int(grid[2]))
    if cache_enabled:
        _PIE_BACKEND_REUSE_CACHE[key] = obj
    return obj, False

def clear_pie_backend_reuse_cache() -> None:
    """Clear the process-local PIE backend reuse cache."""
    _PIE_BACKEND_REUSE_CACHE.clear()

def compute_two_zone_solve_o_he_family(
    *,
    elements: Sequence[str],
    observed_charges: Mapping[str, Sequence[int]],
    observed_o_ratio: float,
    observed_he_ratio: float,
    teff: float,
    ne: float,
    te: float,
    n_h: float,
    rate_data: AtomicRateData,
    logu_bounds: Tuple[float, float] = (-6.0, 0.0),
    logu_high_min: float = -4.0,
    logu_high_max: float = -2.0,
    n_high: int = 17,
    sed: str = "blackbody",
    n_energy: int = 2200,
    missing_rr_mode: str = "nearest_lower",
    include_charge_exchange: bool = False,
    h_neutral_fraction: float = 0.0,
    h_ionized_fraction: float = 1.0,
    he_neutral: float = 0.0,
    he_plus: float = 0.10,
    he_plusplus: float = 0.0,
    electron_per_h: float = 1.0,
    min_observed_fraction: float = 1.0e-3,
    pie_backend: str = "python",
    pie_cpp_lib: Optional[str | Path] = None,
    hheo_grid_size: int = 1001,
    heplusplus_mode: str = "auto_relaxed",
    heplusplus_zero_threshold: float = 0.02040816326530612,
    heplusplus_relaxed_threshold: float = 0.15,
    family_backend: str = "python",
    reuse_backend_cache: bool = False,
) -> Dict[str, object]:
    """Solve an O/He two-zone solution family without prescribing ICF(O).

    This is the v1.20 Method-B diagnostic.  For each trial high-zone ionization
    parameter logU_high, solve for logU_low and weight_high so that the mixed
    two-zone fractions match the observed O++/O+ and He++/He+ ratios:

        f_mix(O++)/f_mix(O+) = observed_o_ratio
        f_mix(He++)/f_mix(He+) = observed_he_ratio

    ICF(O) is then a prediction, not an input.  Since two observed constraints
    cannot uniquely determine (logU_low, logU_high, weight_high), this returns a
    family of valid solutions across the requested logU_high interval.
    """
    t_total_start = time.perf_counter()
    timing_breakdown: Dict[str, float] = {}
    if not (math.isfinite(observed_o_ratio) and observed_o_ratio > 0.0):
        return {"available": False, "reason": "observed O++/O+ is not positive/finite"}
    if not (math.isfinite(observed_he_ratio) and observed_he_ratio >= 0.0):
        return {"available": False, "reason": "observed He++/He+ is not non-negative/finite"}
    n_high = max(2, int(n_high))
    if logu_high_max < logu_high_min:
        logu_high_min, logu_high_max = logu_high_max, logu_high_min

    solve_elements_all = list(dict.fromkeys(list(elements) + ["O", "He"]))
    root_elements = ["O", "He"]
    log_ratio_obs = math.log10(float(observed_o_ratio))
    R_he_obs = float(observed_he_ratio)
    heplusplus_mode_l = str(heplusplus_mode or "auto").strip().lower()
    if heplusplus_mode_l not in {"exact", "upper_limit", "auto", "auto_relaxed"}:
        heplusplus_mode_l = "auto_relaxed"
    # DMS14 commonly uses upsilon = He++/(He+ + He++) = 0.02 as a
    # low-He++ boundary.  The corresponding raw ratio is 0.02/0.98.
    he_limit_threshold = float(heplusplus_zero_threshold)
    if not (math.isfinite(he_limit_threshold) and he_limit_threshold >= 0.0):
        he_limit_threshold = 0.02040816326530612
    he_relaxed_threshold = float(heplusplus_relaxed_threshold)
    if not (math.isfinite(he_relaxed_threshold) and he_relaxed_threshold >= he_limit_threshold):
        he_relaxed_threshold = max(0.15, he_limit_threshold)
    family_backend_l = str(family_backend or "python").strip().lower()
    if family_backend_l not in {"python", "cpp"}:
        family_backend_l = "python"

    t_backend_start = time.perf_counter()
    lo_bound, hi_bound = logu_bounds
    root_grid_min = min(float(lo_bound), float(logu_high_min))
    root_grid_max = max(float(logu_high_max), float(hi_bound))
    root_backend, root_backend_reused = _get_pie_backend_reused(
        cache_enabled=bool(reuse_backend_cache),
        role="root_hheo_grid",
        precompute_elements=("H", "He", "O"),
        teff=teff, te=te, ne=ne, n_h=n_h, rate_data=rate_data,
        n_energy=n_energy, missing_rr_mode=missing_rr_mode,
        include_charge_exchange=include_charge_exchange,
        h_neutral_fraction=h_neutral_fraction,
        h_ionized_fraction=h_ionized_fraction,
        he_neutral=he_neutral, he_plus=he_plus,
        backend=pie_backend, cpp_lib=pie_cpp_lib,
        grid=(root_grid_min, root_grid_max, int(hheo_grid_size)),
    )
    timing_breakdown["backend_init_seconds"] = 0.0 if root_backend_reused else float(time.perf_counter() - t_backend_start)
    timing_breakdown["root_backend_reused"] = 1.0 if root_backend_reused else 0.0

    def fractions_for(logu: float, elems: Sequence[str]) -> Dict[str, Dict[str, float]]:
        if all(e in {"H", "He", "O"} for e in elems):
            return root_backend.fractions_for(logu, elems)
        return compute_pie_fractions_from_u_eff(
            elements=elems, teff=teff, ne=ne, u_eff=10.0**float(logu),
            te=te, n_h=n_h, electron_per_h=electron_per_h,
            he_plus=he_plus, he_plusplus=he_plusplus, sed=sed,
            rate_data=rate_data, n_energy=n_energy,
            missing_rr_mode=missing_rr_mode,
            include_charge_exchange=include_charge_exchange,
            h_neutral_fraction=h_neutral_fraction,
            h_ionized_fraction=h_ionized_fraction,
            he_neutral=he_neutral,
        )

    def weight_from_he(low: Mapping[str, Mapping[str, float]], high: Mapping[str, Mapping[str, float]]) -> Optional[float]:
        he_l = low.get("He", {})
        he_h = high.get("He", {})
        # He+ is charge +1; He++ is charge +2.
        a = _fraction_for_charge(he_l, "He", 2)
        b = _fraction_for_charge(he_h, "He", 2)
        c = _fraction_for_charge(he_l, "He", 1)
        d = _fraction_for_charge(he_h, "He", 1)
        denom = (b - a) - R_he_obs * (d - c)
        if abs(denom) <= 1.0e-30:
            return None
        w = (R_he_obs * c - a) / denom
        if not math.isfinite(w):
            return None
        return float(w)

    def state_for(logu_low: float, high_root: Mapping[str, Mapping[str, float]]) -> Dict[str, object]:
        low_root = fractions_for(logu_low, root_elements)
        w_unclamped = weight_from_he(low_root, high_root)
        if w_unclamped is None:
            return {"valid": False, "reason": "cannot compute finite He weight"}
        if w_unclamped < -1.0e-10 or w_unclamped > 1.0 + 1.0e-10:
            return {"valid": False, "reason": "He constraint requires weight outside [0,1]", "weight_high_unclamped": float(w_unclamped)}
        w = max(0.0, min(1.0, float(w_unclamped)))
        mixed_root = mix_fraction_dicts(low_root, high_root, w)
        o_mix = mixed_root.get("O", {})
        he_mix = mixed_root.get("He", {})
        oplus = _fraction_for_charge(o_mix, "O", 1)
        opp = _fraction_for_charge(o_mix, "O", 2)
        hep = _fraction_for_charge(he_mix, "He", 1)
        hepp = _fraction_for_charge(he_mix, "He", 2)
        if oplus <= 0.0 or opp <= 0.0 or hep <= 0.0 or hepp < 0.0:
            return {"valid": False, "reason": "mixed O or He diagnostic fraction is zero"}
        o_ratio = opp / oplus
        he_ratio = hepp / hep
        return {
            "valid": True,
            "logu_low": float(logu_low),
            "u_low": float(10.0**float(logu_low)),
            "weight_high": float(w),
            "weight_low": float(1.0 - w),
            "weight_high_unclamped": float(w_unclamped),
            "oxygen_ratio_mix": float(o_ratio),
            "helium_ratio_mix": float(he_ratio),
            "oxygen_icf_mix": float(1.0 / (oplus + opp)) if (oplus + opp) > 0.0 else float("inf"),
            "objective": math.log10(o_ratio) - log_ratio_obs,
        }

    t_family_start = time.perf_counter()
    t_grid_start = time.perf_counter()
    records: List[Dict[str, object]] = []
    failures: List[Dict[str, object]] = []
    high_values = [logu_high_min + (logu_high_max - logu_high_min) * i / float(n_high - 1) for i in range(n_high)]
    # v1.44: the H/He/O interpolation grid may already be prepared and reused
    # from the MC backend cache.  If not reused, its construction time was
    # included in backend_init_seconds above.
    timing_breakdown["hheo_grid_seconds"] = 0.0 if root_backend_reused else float(time.perf_counter() - t_grid_start)

    # v1.30: precompute heavy-element rate arrays once.  Previous versions
    # called compute_pie_fractions_from_u_eff for N/Ne/S/Cl/Ar at every valid
    # low/high point, which repeated photoionization integrations and RR/CX
    # setup.  This backend reuses the same precomputed arrays and only solves
    # the adjacent ion chain for each accepted family member.
    t_heavy_backend_start = time.perf_counter()
    heavy_backend, heavy_backend_reused = _get_pie_backend_reused(
        cache_enabled=bool(reuse_backend_cache),
        role="heavy_rate_arrays",
        precompute_elements=solve_elements_all,
        teff=teff, te=te, ne=ne, n_h=n_h, rate_data=rate_data,
        n_energy=n_energy, missing_rr_mode=missing_rr_mode,
        include_charge_exchange=include_charge_exchange,
        h_neutral_fraction=h_neutral_fraction,
        h_ionized_fraction=h_ionized_fraction,
        he_neutral=he_neutral, he_plus=he_plus,
        backend=pie_backend, cpp_lib=pie_cpp_lib,
        grid=None,
    )
    timing_breakdown["heavy_backend_init_seconds"] = 0.0 if heavy_backend_reused else float(time.perf_counter() - t_heavy_backend_start)
    timing_breakdown["heavy_backend_reused"] = 1.0 if heavy_backend_reused else 0.0

    # v1.30: low-He++ / upper-limit branch.  DMS14 uses
    # upsilon=He++/(He+ + He++) = 0.02 as a useful low-He++ boundary,
    # corresponding to He++/He+ ~= 0.020408.  In auto mode, observed
    # ratios below this threshold are treated as an upper limit rather than
    # an exact equality.  The family degenerates to an oxygen-constrained
    # low-zone solution with weight_high=0, and the predicted He++/He+ is
    # checked against the adopted upper limit.
    use_low_he_upper_limit = (
        (heplusplus_mode_l == "upper_limit")
        or (heplusplus_mode_l in {"auto", "auto_relaxed"} and R_he_obs <= he_limit_threshold)
        or (R_he_obs <= 0.0)
    )
    if use_low_he_upper_limit:
        t_zero_start = time.perf_counter()
        he_upper_limit = he_limit_threshold if heplusplus_mode_l == "auto" else max(0.0, R_he_obs)
        if he_upper_limit <= 0.0:
            he_upper_limit = he_limit_threshold

        def oxygen_objective_zero(logu: float) -> float:
            fr = root_backend.fractions_for(float(logu), ["O"])
            o = fr.get("O", {})
            op = _fraction_for_charge(o, "O", 1)
            opp = _fraction_for_charge(o, "O", 2)
            if op <= 0.0 or opp <= 0.0:
                return float("nan")
            return math.log10(opp / op) - log_ratio_obs

        lo_bound_z, hi_bound_z = logu_bounds
        nsamp_z = 160
        xs_z = [lo_bound_z + (hi_bound_z - lo_bound_z) * i / float(nsamp_z) for i in range(nsamp_z + 1)]
        vals_z = []
        best_z = None
        for x in xs_z:
            y = oxygen_objective_zero(x)
            vals_z.append((x, y))
            if math.isfinite(y) and (best_z is None or abs(y) < abs(best_z[1])):
                best_z = (x, y)
        bracket_z = None
        for (x0, y0), (x1, y1) in zip(vals_z[:-1], vals_z[1:]):
            if not (math.isfinite(y0) and math.isfinite(y1)):
                continue
            if y0 == 0.0:
                bracket_z = (x0, x0)
                break
            if y0 * y1 <= 0.0:
                bracket_z = (x0, x1)
                break
        if bracket_z is None:
            timing_breakdown["family_loop_seconds"] = float(time.perf_counter() - t_zero_start)
            timing_breakdown["heavy_element_seconds"] = 0.0
            timing_breakdown["root_scan_seconds"] = timing_breakdown["family_loop_seconds"]
            timing_breakdown["family_seconds"] = float(time.perf_counter() - t_family_start)
            timing_breakdown["total_seconds"] = float(time.perf_counter() - t_total_start)
            return {
                "available": False,
                "mode": "solve_o_he_family",
                "reason": "He++/He+=0 branch could not solve the single-zone O++/O+ constraint",
                "observed_o_ratio": float(observed_o_ratio),
                "observed_he_ratio": float(observed_he_ratio),
                "zero_he_branch": True,
                "nearest": {"logu": best_z[0], "objective": best_z[1]} if best_z is not None else None,
                "backend_info": root_backend.info(),
                "heavy_backend_info": heavy_backend.info(),
                "timing": dict(timing_breakdown),
            }
        if bracket_z[0] == bracket_z[1]:
            root_low_z = bracket_z[0]
        else:
            root_low_z = bisection_root(oxygen_objective_zero, bracket_z[0], bracket_z[1], tol=1.0e-5, maxiter=100)

        t_heavy_start = time.perf_counter()
        low_all_z = heavy_backend.fractions_for(root_low_z, solve_elements_all)
        mixed_z = low_all_z
        icfs_z, details_z = compute_icfs(mixed_z, observed_charges, min_observed_fraction=min_observed_fraction)
        heavy_seconds_z = float(time.perf_counter() - t_heavy_start)
        o_z = mixed_z.get("O", {})
        he_z = mixed_z.get("He", {})
        op_z = _fraction_for_charge(o_z, "O", 1)
        opp_z = _fraction_for_charge(o_z, "O", 2)
        hep_z = _fraction_for_charge(he_z, "He", 1)
        hepp_z = _fraction_for_charge(he_z, "He", 2)
        he_ratio_z = float(hepp_z / hep_z) if hep_z > 0.0 else float("inf")
        he_limit_satisfied_z = bool(math.isfinite(he_ratio_z) and he_ratio_z <= he_upper_limit * (1.0 + 1.0e-6) + 1.0e-15)
        rec_z = {
            "valid": True,
            "zero_he_branch": bool(R_he_obs <= 0.0),
            "low_he_upper_limit_branch": True,
            "heplusplus_mode": heplusplus_mode_l,
            "heplusplus_upper_limit": float(he_upper_limit),
            "heplusplus_limit_satisfied": he_limit_satisfied_z,
            "note": "Low/zero He++ branch: single-zone oxygen-constrained solution with weight_high=0; He++ is treated as an upper limit",
            "logu_low": float(root_low_z),
            "u_low": float(10.0**float(root_low_z)),
            "logu_high": float("nan"),
            "u_high": float("nan"),
            "weight_high": 0.0,
            "weight_low": 1.0,
            "weight_high_unclamped": 0.0,
            "oxygen_ratio_observed": float(observed_o_ratio),
            "helium_ratio_observed": float(R_he_obs),
            "oxygen_ratio_mix": float(opp_z / op_z) if op_z > 0.0 else float("inf"),
            "helium_ratio_mix": he_ratio_z,
            "oxygen_icf_mix": float(1.0 / (op_z + opp_z)) if (op_z + opp_z) > 0.0 else float("inf"),
            "fractions": mixed_z,
            "icfs": icfs_z,
            "icf_details": details_z,
        }
        records_z = [rec_z]
        ranges_z = {}
        for elem, val in icfs_z.items():
            if math.isfinite(float(val)):
                ranges_z[elem] = {"min": float(val), "median": float(val), "max": float(val)}
        ranges_z["O_predicted"] = {"min": float(rec_z["oxygen_icf_mix"]), "median": float(rec_z["oxygen_icf_mix"]), "max": float(rec_z["oxygen_icf_mix"])}
        timing_breakdown["family_loop_seconds"] = float(time.perf_counter() - t_zero_start)
        timing_breakdown["heavy_element_seconds"] = float(heavy_seconds_z)
        timing_breakdown["root_scan_seconds"] = float(max(0.0, timing_breakdown["family_loop_seconds"] - heavy_seconds_z))
        timing_breakdown["family_seconds"] = float(time.perf_counter() - t_family_start)
        timing_breakdown["total_seconds"] = float(time.perf_counter() - t_total_start)
        return {
            "available": True,
            "mode": "solve_o_he_family",
            "note": "Low/zero He++ branch: single-zone oxygen-constrained solution; ICF(O) is predicted",
            "zero_he_branch": bool(R_he_obs <= 0.0),
            "low_he_upper_limit_branch": True,
            "heplusplus_mode": heplusplus_mode_l,
            "heplusplus_zero_threshold": float(he_limit_threshold),
            "heplusplus_relaxed_threshold": float(he_relaxed_threshold),
            "heplusplus_upper_limit": float(he_upper_limit),
            "heplusplus_limit_satisfied": he_limit_satisfied_z,
            "observed_o_ratio": float(observed_o_ratio),
            "observed_he_ratio": float(R_he_obs),
            "logu_high_min": float(logu_high_min),
            "logu_high_max": float(logu_high_max),
            "n_high": int(n_high),
            "n_valid": 1,
            "family": records_z,
            "ranges": ranges_z,
            "representative": rec_z,
            "backend_info": root_backend.info(),
            "heavy_backend_info": heavy_backend.info(),
            "timing": dict(timing_breakdown),
            "logu_low": float(rec_z["logu_low"]),
            "u_low": float(rec_z["u_low"]),
            "logu_high": float("nan"),
            "u_high": float("nan"),
            "weight_high": 0.0,
            "weight_low": 1.0,
            "weight_high_unclamped": 0.0,
            "oxygen_icf_mix": float(rec_z["oxygen_icf_mix"]),
            "oxygen_ratio_mix": float(rec_z["oxygen_ratio_mix"]),
            "helium_ratio_mix": float(rec_z["helium_ratio_mix"]),
            "fractions": rec_z["fractions"],
            "icfs": rec_z["icfs"],
            "icf_details": rec_z["icf_details"],
        }

    t_scan_start = time.perf_counter()
    heavy_seconds = 0.0
    cpp_family_records = None
    if family_backend_l == "cpp" and pie_backend == "cpp" and not use_low_he_upper_limit:
        try:
            cpp_family_records = root_backend.solve_ohe_family_grid_cpp(
                observed_o_ratio=float(observed_o_ratio),
                observed_he_ratio=float(observed_he_ratio),
                logu_low_min=float(lo_bound),
                logu_low_max=float(hi_bound),
                logu_high_min=float(logu_high_min),
                logu_high_max=float(logu_high_max),
                n_high=int(n_high),
                nsamp=80,
                tol=1.0e-5,
            )
            timing_breakdown["family_backend"] = "cpp" if cpp_family_records is not None else "python"
        except Exception as exc:
            timing_breakdown["family_backend"] = "python"
            timing_breakdown["family_cpp_error"] = str(exc)
            cpp_family_records = None
    else:
        timing_breakdown["family_backend"] = "python"

    if cpp_family_records is not None:
        for root_state in cpp_family_records:
            logu_high = float(root_state["logu_high"])
            root_low = float(root_state["logu_low"])
            t_heavy_start = time.perf_counter()
            low_all = heavy_backend.fractions_for(root_low, solve_elements_all)
            high_all = heavy_backend.fractions_for(logu_high, solve_elements_all)
            mixed = mix_fraction_dicts(low_all, high_all, float(root_state["weight_high"]))
            icfs, details = compute_icfs(mixed, observed_charges, min_observed_fraction=min_observed_fraction)
            heavy_seconds += float(time.perf_counter() - t_heavy_start)
            o_mix = mixed.get("O", {})
            he_mix = mixed.get("He", {})
            oplus = _fraction_for_charge(o_mix, "O", 1)
            opp = _fraction_for_charge(o_mix, "O", 2)
            hep = _fraction_for_charge(he_mix, "He", 1)
            hepp = _fraction_for_charge(he_mix, "He", 2)
            rec_full = dict(root_state)
            rec_full.update({
                "oxygen_ratio_observed": float(observed_o_ratio),
                "helium_ratio_observed": float(observed_he_ratio),
                "oxygen_ratio_mix": float(opp / oplus) if oplus > 0.0 else float("inf"),
                "helium_ratio_mix": float(hepp / hep) if hep > 0.0 else float("inf"),
                "oxygen_icf_mix": float(1.0 / (oplus + opp)) if (oplus + opp) > 0.0 else float("inf"),
                "fractions": mixed,
                "icfs": icfs,
                "icf_details": details,
            })
            records.append(rec_full)
    else:
        for logu_high in high_values:
            high_root = fractions_for(logu_high, root_elements)
            # Enforce an ordered two-zone interpretation: low zone should have lower U.
            hi_low_bound = min(float(logu_high) - 1.0e-4, hi_bound)
            if hi_low_bound <= lo_bound:
                failures.append({"logu_high": float(logu_high), "reason": "no allowed lower logU interval"})
                continue
            nsamp = 80
            xs = [lo_bound + (hi_low_bound - lo_bound) * i / float(nsamp) for i in range(nsamp + 1)]
            vals = []
            best = None
            for x in xs:
                rec = state_for(x, high_root)
                if rec.get("valid") and math.isfinite(float(rec.get("objective"))):
                    y = float(rec["objective"])
                    vals.append((x, y, rec))
                    if best is None or abs(y) < abs(best[1]):
                        best = (x, y, rec)
                else:
                    vals.append((x, float("nan"), rec))
            bracket = None
            for (x0, y0, _), (x1, y1, _) in zip(vals[:-1], vals[1:]):
                if not (math.isfinite(y0) and math.isfinite(y1)):
                    continue
                if y0 == 0.0:
                    bracket = (x0, x0)
                    break
                if y0 * y1 <= 0.0:
                    bracket = (x0, x1)
                    break
            if bracket is None:
                fail = {"logu_high": float(logu_high), "reason": "no logU_low root for O ratio with 0<=weight<=1"}
                if best is not None:
                    fail["nearest"] = best[2]
                failures.append(fail)
                continue
            if bracket[0] == bracket[1]:
                root_low = bracket[0]
            else:
                def obj(x: float) -> float:
                    rec = state_for(x, high_root)
                    if not rec.get("valid"):
                        raise ValueError(str(rec.get("reason", "invalid O/He family state")))
                    return float(rec["objective"])
                try:
                    root_low = bisection_root(obj, bracket[0], bracket[1], tol=1.0e-5, maxiter=100)
                except Exception as exc:
                    failures.append({"logu_high": float(logu_high), "reason": f"root solve failed: {exc}"})
                    continue
            root_state = state_for(root_low, high_root)
            if not root_state.get("valid"):
                failures.append({"logu_high": float(logu_high), "reason": "root state invalid", "state": root_state})
                continue
            # Compute full element fractions only for the accepted family member.
            t_heavy_start = time.perf_counter()
            low_all = heavy_backend.fractions_for(root_low, solve_elements_all)
            high_all = heavy_backend.fractions_for(logu_high, solve_elements_all)
            mixed = mix_fraction_dicts(low_all, high_all, float(root_state["weight_high"]))
            icfs, details = compute_icfs(mixed, observed_charges, min_observed_fraction=min_observed_fraction)
            heavy_seconds += float(time.perf_counter() - t_heavy_start)
            o_mix = mixed.get("O", {})
            he_mix = mixed.get("He", {})
            oplus = _fraction_for_charge(o_mix, "O", 1)
            opp = _fraction_for_charge(o_mix, "O", 2)
            hep = _fraction_for_charge(he_mix, "He", 1)
            hepp = _fraction_for_charge(he_mix, "He", 2)
            rec_full = dict(root_state)
            rec_full.update({
                "logu_high": float(logu_high),
                "u_high": float(10.0**float(logu_high)),
                "oxygen_ratio_observed": float(observed_o_ratio),
                "helium_ratio_observed": float(observed_he_ratio),
                "oxygen_ratio_mix": float(opp / oplus) if oplus > 0.0 else float("inf"),
                "helium_ratio_mix": float(hepp / hep) if hep > 0.0 else float("inf"),
                "oxygen_icf_mix": float(1.0 / (oplus + opp)) if (oplus + opp) > 0.0 else float("inf"),
                "fractions": mixed,
                "icfs": icfs,
                "icf_details": details,
            })
            records.append(rec_full)

    timing_breakdown["family_loop_seconds"] = float(time.perf_counter() - t_scan_start)
    timing_breakdown["heavy_element_seconds"] = float(heavy_seconds)
    timing_breakdown["root_scan_seconds"] = float(max(0.0, timing_breakdown["family_loop_seconds"] - heavy_seconds))

    if not records:
        # v1.32: auto-relaxed He++ mode.  For moderate He++ detections the
        # exact O/He equality can be too restrictive in this reduced blackbody
        # two-zone model.  If exact matching fails and the observed raw ratio is
        # below the relaxed threshold, retry with the same He++ value as an
        # upper limit.  This recovers cases such as Hb 4 without forcing all
        # high-He objects into the relaxed branch.
        if heplusplus_mode_l == "auto_relaxed" and R_he_obs <= he_relaxed_threshold:
            relaxed = compute_two_zone_solve_o_he_family(
                elements=elements,
                observed_charges=observed_charges,
                observed_o_ratio=observed_o_ratio,
                observed_he_ratio=observed_he_ratio,
                teff=teff, ne=ne, te=te, n_h=n_h, rate_data=rate_data,
                logu_bounds=logu_bounds,
                logu_high_min=logu_high_min, logu_high_max=logu_high_max, n_high=n_high,
                sed=sed, n_energy=n_energy, missing_rr_mode=missing_rr_mode,
                include_charge_exchange=include_charge_exchange,
                h_neutral_fraction=h_neutral_fraction, h_ionized_fraction=h_ionized_fraction,
                he_neutral=he_neutral, he_plus=he_plus, he_plusplus=he_plusplus,
                electron_per_h=electron_per_h, min_observed_fraction=min_observed_fraction,
                pie_backend=pie_backend, pie_cpp_lib=pie_cpp_lib, hheo_grid_size=hheo_grid_size,
                heplusplus_mode="upper_limit",
                heplusplus_zero_threshold=heplusplus_zero_threshold,
                heplusplus_relaxed_threshold=heplusplus_relaxed_threshold,
                family_backend=family_backend,
                reuse_backend_cache=reuse_backend_cache,
            )
            if relaxed.get("available"):
                relaxed["heplusplus_mode"] = "auto_relaxed"
                relaxed["heplusplus_exact_failed_then_relaxed"] = True
                relaxed["heplusplus_relaxed_threshold"] = float(he_relaxed_threshold)
                relaxed["exact_failure_summary"] = failures[:20]
                relaxed["note"] = (str(relaxed.get("note", "")) +
                    "; exact He++ equality failed, then auto_relaxed used He++ as an upper limit").strip("; ")
                rep_rel = relaxed.get("representative")
                if isinstance(rep_rel, dict):
                    rep_rel["heplusplus_mode"] = "auto_relaxed"
                    rep_rel["heplusplus_exact_failed_then_relaxed"] = True
                    rep_rel["heplusplus_relaxed_threshold"] = float(he_relaxed_threshold)
                return relaxed
        timing_breakdown["family_seconds"] = float(time.perf_counter() - t_family_start)
        timing_breakdown["total_seconds"] = float(time.perf_counter() - t_total_start)
        return {
            "available": False,
            "mode": "solve_o_he_family",
            "heplusplus_mode": heplusplus_mode_l,
            "heplusplus_zero_threshold": float(he_limit_threshold),
            "heplusplus_relaxed_threshold": float(he_relaxed_threshold),
            "reason": "no valid O/He two-zone family members found",
            "observed_o_ratio": float(observed_o_ratio),
            "observed_he_ratio": float(observed_he_ratio),
            "logu_high_min": float(logu_high_min),
            "logu_high_max": float(logu_high_max),
            "n_high": int(n_high),
            "failures": failures[:20],
            "backend_info": root_backend.info(),
            "timing": dict(timing_breakdown),
        }

    # Representative solution: median valid member by logU_high.
    records.sort(key=lambda r: float(r["logu_high"]))
    representative = records[len(records)//2]
    elems_for_ranges = sorted(set().union(*(set((r.get("icfs") or {}).keys()) for r in records)))
    ranges: Dict[str, Dict[str, float]] = {}
    for elem in elems_for_ranges:
        vals = [float((r.get("icfs") or {}).get(elem)) for r in records if elem in (r.get("icfs") or {}) and math.isfinite(float((r.get("icfs") or {}).get(elem)))]
        if vals:
            ranges[elem] = {"min": float(min(vals)), "max": float(max(vals)), "median": float(sorted(vals)[len(vals)//2])}
    ranges["O_predicted"] = {
        "min": float(min(float(r["oxygen_icf_mix"]) for r in records)),
        "max": float(max(float(r["oxygen_icf_mix"]) for r in records)),
        "median": float(sorted(float(r["oxygen_icf_mix"]) for r in records)[len(records)//2]),
    }

    timing_breakdown["family_seconds"] = float(time.perf_counter() - t_family_start)
    timing_breakdown["total_seconds"] = float(time.perf_counter() - t_total_start)

    return {
        "available": True,
        "mode": "solve_o_he_family",
        "family_backend": str(timing_breakdown.get("family_backend", "python")),
        "note": "O/He two-zone solution family: logU_high is scanned; logU_low and weight_high are solved from O++/O+ and He++/He+; ICF(O) is predicted, not prescribed",
        "observed_o_ratio": float(observed_o_ratio),
        "observed_he_ratio": float(observed_he_ratio),
        "logu_high_min": float(logu_high_min),
        "logu_high_max": float(logu_high_max),
        "n_high": int(n_high),
        "n_valid": int(len(records)),
        "family": records,
        "ranges": ranges,
        "representative": representative,
        "backend_info": root_backend.info(),
        "heavy_backend_info": heavy_backend.info() if 'heavy_backend' in locals() else {},
        "timing": dict(timing_breakdown),
        # For backward compatibility with reference-comparison and printing,
        # expose the representative solution as the main two_zone_model state.
        "logu_low": float(representative["logu_low"]),
        "u_low": float(representative["u_low"]),
        "logu_high": float(representative["logu_high"]),
        "u_high": float(representative["u_high"]),
        "weight_high": float(representative["weight_high"]),
        "weight_low": float(representative["weight_low"]),
        "weight_high_unclamped": float(representative["weight_high_unclamped"]),
        "oxygen_icf_mix": float(representative["oxygen_icf_mix"]),
        "oxygen_ratio_mix": float(representative["oxygen_ratio_mix"]),
        "helium_ratio_mix": float(representative["helium_ratio_mix"]),
        "fractions": representative["fractions"],
        "icfs": representative["icfs"],
        "icf_details": representative["icf_details"],
        "failures": failures[:20],
    }

def parse_reference_icfs(text: Optional[str]) -> Dict[str, float]:
    """Parse reference ICFs like 'N=3.022,O=1.459,Ne=2.820'."""
    if text is None or not str(text).strip():
        return {}
    out: Dict[str, float] = {}
    for item in str(text).replace(";", ",").split(","):
        item = item.strip()
        if not item:
            continue
        if "=" not in item:
            raise ValueError(f"Bad --reference-icfs entry {item!r}; expected Element=value")
        elem, val = item.split("=", 1)
        elem = elem.strip()
        if elem not in ATOMIC_NUMBERS:
            raise ValueError(f"Unknown element in --reference-icfs: {elem}")
        out[elem] = float(val)
    return out


def compute_reference_comparisons(
    reference_icfs: Mapping[str, float],
    model_sets: Mapping[str, Optional[Mapping[str, float]]],
) -> Dict[str, Dict[str, Dict[str, float]]]:
    """Compare selected reference ICFs against multiple model ICF sets.

    Returns
    -------
    dict
        out[element][model_name] contains model, reference/model, and model/reference.
    """
    out: Dict[str, Dict[str, Dict[str, float]]] = {}
    for elem, ref in reference_icfs.items():
        elem_out: Dict[str, Dict[str, float]] = {"reference": {"value": float(ref)}}
        for name, models in model_sets.items():
            if not models:
                continue
            val = models.get(elem)
            if val is None:
                continue
            try:
                v = float(val)
            except Exception:
                continue
            if math.isfinite(v) and v > 0.0 and math.isfinite(float(ref)) and float(ref) > 0.0:
                elem_out[name] = {
                    "model": v,
                    "reference_over_model": float(ref) / v,
                    "model_over_reference": v / float(ref),
                    "difference": v - float(ref),
                }
        out[elem] = elem_out
    return out


def compute_calibration_factors(
    reference_icfs: Mapping[str, float],
    raw_icfs: Mapping[str, float],
    oxygen_zone_icfs: Mapping[str, float],
) -> Dict[str, Dict[str, float]]:
    """Backward-compatible reference/raw and reference/template factors."""
    comparisons = compute_reference_comparisons(
        reference_icfs,
        {"raw_pie": raw_icfs, "oxygen_zone": oxygen_zone_icfs},
    )
    out: Dict[str, Dict[str, float]] = {}
    for elem, comp in comparisons.items():
        rec: Dict[str, float] = {"reference": float(comp.get("reference", {}).get("value", reference_icfs[elem]))}
        if "raw_pie" in comp:
            rec["reference_over_raw_pie"] = comp["raw_pie"]["reference_over_model"]
        if "oxygen_zone" in comp:
            rec["reference_over_oxygen_zone"] = comp["oxygen_zone"]["reference_over_model"]
        out[elem] = rec
    return out



def compute_recommended_icfs(
    raw_icfs: Mapping[str, float],
    raw_details: Mapping[str, Mapping[str, object]],
    oxygen_zone_icfs: Mapping[str, float],
    empirical_icfs: Mapping[str, float],
) -> Tuple[Dict[str, float], Dict[str, Dict[str, object]]]:
    """Select a transparent recommended ICF set for the v1.11 workflow.

    This is intentionally conservative and source-tagged:
      O, N, Ne use the U_eff-derived oxygen-zone template.
      S uses the raw PIE value if its observed-stage fraction is valid.
      Cl uses the empirical S/S++ fallback when available.
      Ar uses the oxygen-zone template because raw one-zone PIE can overionize Ar.

    Users should still compare with reference ICF prescriptions.
    """
    out: Dict[str, float] = {}
    details: Dict[str, Dict[str, object]] = {}

    for elem in ("O", "N", "Ne"):
        if elem in oxygen_zone_icfs and math.isfinite(float(oxygen_zone_icfs[elem])):
            out[elem] = float(oxygen_zone_icfs[elem])
            details[elem] = {"source": "template", "reason": "template ICF; see oxygen_zone_icf_mode for whether ICF(O) is He23 or raw PIE"}

    if "S" in raw_icfs and math.isfinite(float(raw_icfs["S"])):
        reliable = bool(raw_details.get("S", {}).get("reliable", False))
        if reliable:
            out["S"] = float(raw_icfs["S"])
            details["S"] = {"source": "raw_pie", "reason": "valid observed-stage fraction for S+ + S++"}
        elif "S" in oxygen_zone_icfs:
            out["S"] = float(oxygen_zone_icfs["S"])
            details["S"] = {"source": "template", "reason": "raw PIE S was flagged unreliable"}

    if "Cl" in empirical_icfs and math.isfinite(float(empirical_icfs["Cl"])):
        out["Cl"] = float(empirical_icfs["Cl"])
        details["Cl"] = {"source": "empirical", "reason": "ICF(Cl)=S/S++ fallback"}
    elif "Cl" in oxygen_zone_icfs:
        out["Cl"] = float(oxygen_zone_icfs["Cl"])
        details["Cl"] = {"source": "template", "reason": "empirical Cl unavailable"}

    if "Ar" in oxygen_zone_icfs:
        out["Ar"] = float(oxygen_zone_icfs["Ar"])
        details["Ar"] = {"source": "template", "reason": "raw one-zone PIE Ar can be overionized; placeholder until an Ar-specific prescription is added"}
    elif "Ar" in raw_icfs and math.isfinite(float(raw_icfs["Ar"])):
        out["Ar"] = float(raw_icfs["Ar"])
        details["Ar"] = {"source": "raw_pie", "reason": "oxygen-zone Ar unavailable"}

    return out, details




def helium_power_2_3_icf_o(
    he_plus: float,
    he_plusplus: float,
    he_plusplus_over_he_plus: Optional[float] = None,
) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    """Return ICF(O)=(He/He+)^(2/3) and related ratios.

    If he_plusplus_over_he_plus is supplied, it is used directly. Otherwise
    the ratio is computed from he_plusplus/he_plus.  Returns
    (icf_o, he_total_over_he_plus, he_plusplus_over_he_plus).
    """
    if he_plusplus_over_he_plus is not None:
        r = float(he_plusplus_over_he_plus)
    else:
        if he_plus <= 0.0:
            return None, None, None
        r = float(he_plusplus) / float(he_plus)
    if r < 0.0 or not math.isfinite(r):
        return None, None, None
    he_total_over_he_plus = 1.0 + r
    icf_o = he_total_over_he_plus ** (2.0 / 3.0)
    return float(icf_o), float(he_total_over_he_plus), float(r)

def pie_icf_from_oxygen(
    teff: float,
    ne: float,
    te: float = 1.0e4,
    o_plusplus_over_o_plus: Optional[float] = None,
    o_plusplus: Optional[float] = None,
    o_plus: Optional[float] = None,
    n_h: Optional[float] = None,
    electron_per_h: float = 1.0,
    he_plus: float = 0.10,
    he_plusplus: float = 0.0,
    he_plusplus_over_he_plus: Optional[float] = None,
    logu_bounds: Tuple[float, float] = (-6.0, 0.0),
    sed: str = "blackbody",
    elements: Sequence[str] = ("N", "Ne", "S", "Cl", "Ar"),
    observed_charges: Optional[Mapping[str, Sequence[int]]] = None,
    rate_data: Optional[AtomicRateData] = None,
    atomic_data_root: Optional[str | Path] = None,
    n_energy: int = 2200,
    min_icf_observed_fraction: float = 1.0e-3,
    missing_rr_mode: str = "nearest_lower",
    oxygen_zone_icf_o: Optional[float] = None,
    oxygen_zone_icf_mode: str = "he_power_2_3",
    reference_icfs: Optional[Mapping[str, float]] = None,
    cl_icf_mode: str = "empirical_s_over_splusplus",
    include_charge_exchange: bool = False,
    h_neutral_fraction: float = 0.0,
    h_ionized_fraction: float = 1.0,
    he_neutral: float = 0.0,
    charge_exchange_path: Optional[str | Path] = None,
    two_zone_mode: str = "oxygen_target",
    two_zone_target_o_mode: str = "he_power_2_3",
    two_zone_logu_high_min: float = -4.0,
    two_zone_logu_high_max: float = -2.0,
    two_zone_nhigh: int = 17,
    compute_auxiliary: bool = True,
    pie_backend: str = "python",
    pie_cpp_lib: Optional[str | Path] = None,
    hheo_grid_size: int = 2001,
    family_backend: str = "python",
    heplusplus_mode: str = "auto_relaxed",
    heplusplus_zero_threshold: float = 0.02040816326530612,
    heplusplus_relaxed_threshold: float = 0.15,
    cl_photo_mode: str = "verner",
    cl_photo_root: Optional[str | Path] = None,
    cl_chianti_mode: str = "off",
    cl_chianti_root: Optional[str | Path] = None,
    cl_recomb_mode: str = "current",
    badnell_data_root: Optional[str | Path] = None,
) -> PieIcfResult:
    if rate_data is None:
        rate_data = load_atomic_rate_data(atomic_data_root, charge_exchange_path=charge_exchange_path, cl_photo_mode=cl_photo_mode, cl_photo_root=cl_photo_root, cl_chianti_mode=cl_chianti_mode, cl_chianti_root=cl_chianti_root, cl_recomb_mode=cl_recomb_mode, badnell_data_root=badnell_data_root)

    solution = solve_u_eff_from_oxygen(
        teff=teff,
        ne=ne,
        te=te,
        o_plusplus_over_o_plus=o_plusplus_over_o_plus,
        o_plusplus=o_plusplus,
        o_plus=o_plus,
        n_h=n_h,
        electron_per_h=electron_per_h,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
        logu_bounds=logu_bounds,
        sed=sed,
        rate_data=rate_data,
        n_energy=n_energy,
        missing_rr_mode=missing_rr_mode,
        include_charge_exchange=include_charge_exchange,
        h_neutral_fraction=h_neutral_fraction,
        h_ionized_fraction=h_ionized_fraction,
        he_neutral=he_neutral,
        charge_exchange_path=charge_exchange_path,
        cl_photo_mode=cl_photo_mode,
        cl_photo_root=cl_photo_root,
        cl_chianti_mode=cl_chianti_mode,
        cl_chianti_root=cl_chianti_root,
        cl_recomb_mode=cl_recomb_mode,
        badnell_data_root=badnell_data_root,
    )

    if observed_charges is None:
        observed_charges = {e: DEFAULT_OBSERVED_CHARGES[e] for e in elements if e in DEFAULT_OBSERVED_CHARGES}
    else:
        observed_charges = {str(k): [int(x) for x in v] for k, v in observed_charges.items()}

    # Ensure elements include all requested ICF elements.  Empirical Cl = S/S++
    # requires S fractions even if the user did not request S explicitly.
    frac_elements_base = list(elements) + [e for e in observed_charges]
    if str(cl_icf_mode or "none").lower() not in {"none", "off", "false", "0"}:
        frac_elements_base.append("S")
    frac_elements = list(dict.fromkeys(frac_elements_base))
    raw_observed_charges = {k: list(v) for k, v in observed_charges.items()}
    raw_observed_charges.setdefault("O", [1, 2])

    # v1.30 compact modes: avoid evaluating the old raw PIE U_eff ICF set
    # for all elements when only the two selected two-zone methods are requested.
    # The selected methods compute their own element fractions internally.
    if compute_auxiliary:
        fractions = compute_pie_fractions_from_u_eff(
            elements=frac_elements,
            teff=teff,
            ne=ne,
            te=te,
            u_eff=solution.u_eff,
            n_h=solution.n_h,
            electron_per_h=electron_per_h,
            he_plus=he_plus,
            he_plusplus=he_plusplus,
            sed=sed,
            rate_data=rate_data,
            n_energy=n_energy,
            missing_rr_mode=missing_rr_mode,
            include_charge_exchange=include_charge_exchange,
            h_neutral_fraction=h_neutral_fraction,
            h_ionized_fraction=h_ionized_fraction,
            he_neutral=he_neutral,
            charge_exchange_path=charge_exchange_path,
        )
        fractions["O"] = solution.oxygen_fractions
        icfs, icf_details = compute_icfs(
            fractions, raw_observed_charges, min_observed_fraction=min_icf_observed_fraction
        )
    else:
        fractions = {"O": solution.oxygen_fractions}
        icfs, icf_details = compute_icfs(
            fractions, {"O": raw_observed_charges["O"]}, min_observed_fraction=min_icf_observed_fraction
        )
    # Template ICFs: this block may use either the raw PIE oxygen correction
    # from U_eff (mode=raw_pie) or the empirical He23 oxygen correction
    # (mode=he_power_2_3). Reference ICF values are comparison/calibration
    # targets only unless --oxygen-zone-icf-o is explicitly supplied.
    ref_icfs = dict(reference_icfs or {})
    raw_oxygen_observed_fraction = (
        solution.oxygen_fractions.get("O II", 0.0) + solution.oxygen_fractions.get("O III", 0.0)
    )
    raw_oxygen_icf = (1.0 / raw_oxygen_observed_fraction) if raw_oxygen_observed_fraction > 0.0 else float("inf")
    he_icf_o, he_total_over_he_plus, he_ratio_use = helium_power_2_3_icf_o(
        he_plus=he_plus,
        he_plusplus=he_plusplus,
        he_plusplus_over_he_plus=he_plusplus_over_he_plus,
    )

    # v1.15: Raw PIE ICF(O) is again the direct one-zone oxygen correction:
    #   ICF(O) = 1/[f(O+) + f(O++)].
    # The He23 factor is kept separate and can be used as a target for a
    # diagnostic U-scaling solve below.

    u_scaled_oxygen_target = None
    two_zone_mode_l_for_target = str(two_zone_mode or "none").strip().lower()
    needs_u_scaled_target = compute_auxiliary or two_zone_mode_l_for_target not in {"solve_o_he_family", "o_he_family", "family", "solve_o_he"}
    if needs_u_scaled_target and he_icf_o is not None and math.isfinite(raw_oxygen_icf):
        target_icf_o = raw_oxygen_icf * float(he_icf_o)
        u_scaled_oxygen_target = solve_u_for_raw_oxygen_icf_target(
            target_icf_o=target_icf_o,
            teff=teff, ne=ne, te=te, n_h=solution.n_h,
            rate_data=rate_data, electron_per_h=electron_per_h, he_plus=he_plus,
            # Search only above the oxygen-ratio U_eff because this diagnostic is
            # intended to quantify the upward U correction needed to put more
            # oxygen into higher stages.
            logu_bounds=(solution.logu_eff, logu_bounds[1]), sed=sed, n_energy=n_energy,
            missing_rr_mode=missing_rr_mode,
            include_charge_exchange=include_charge_exchange,
            h_neutral_fraction=h_neutral_fraction,
            h_ionized_fraction=h_ionized_fraction,
            he_neutral=he_neutral,
        )
        # v1.16: also compute the same raw PIE ICF set at U_target.  These
        # values are diagnostic only because U_target is chosen to reproduce
        # the hidden-oxygen correction, not the observed O++/O+ ratio.
        if u_scaled_oxygen_target.get("available"):
            target_elements = list(dict.fromkeys(list(frac_elements) + ["O"]))
            target_fractions = compute_pie_fractions_from_u_eff(
                elements=target_elements,
                teff=teff, ne=ne, u_eff=float(u_scaled_oxygen_target["u"]),
                te=te, n_h=solution.n_h, electron_per_h=electron_per_h,
                he_plus=he_plus, he_plusplus=he_plusplus, sed=sed,
                rate_data=rate_data, n_energy=n_energy,
                missing_rr_mode=missing_rr_mode,
                include_charge_exchange=include_charge_exchange,
                h_neutral_fraction=h_neutral_fraction,
                h_ionized_fraction=h_ionized_fraction,
                he_neutral=he_neutral,
            )
            if compute_auxiliary:
                target_icfs, target_icf_details = compute_icfs(
                    target_fractions, raw_observed_charges,
                    min_observed_fraction=min_icf_observed_fraction,
                )
                u_scaled_oxygen_target["raw_pie_icfs_at_u_target"] = target_icfs
                u_scaled_oxygen_target["raw_pie_icf_details_at_u_target"] = target_icf_details
            u_scaled_oxygen_target["fractions_at_u_target"] = target_fractions

    # v1.20: experimental two-zone models.  The older modes use a hidden-O
    # target.  solve_o_he_family is the new Method-B solution family: it uses
    # only O++/O+ and He++/He+ as constraints and predicts ICF(O).
    two_zone_model = None
    two_zone_mode_l = str(two_zone_mode or "none").strip().lower()
    if two_zone_mode_l not in {"none", "off", "false", "0"}:
        if two_zone_mode_l in {"solve_o_he_family", "o_he_family", "family", "solve_o_he"}:
            if he_ratio_use is None or not math.isfinite(float(he_ratio_use)) or float(he_ratio_use) < 0.0:
                two_zone_model = {"available": False, "mode": "solve_o_he_family", "reason": "solve_o_he_family requires non-negative He++/He+"}
            else:
                two_zone_model = compute_two_zone_solve_o_he_family(
                    elements=list(dict.fromkeys(list(frac_elements) + ["O", "He"])),
                    observed_charges=raw_observed_charges,
                    observed_o_ratio=float(solution.oxygen_ratio_observed),
                    observed_he_ratio=float(he_ratio_use),
                    teff=teff, ne=ne, te=te, n_h=solution.n_h,
                    rate_data=rate_data, logu_bounds=logu_bounds,
                    logu_high_min=float(two_zone_logu_high_min),
                    logu_high_max=float(two_zone_logu_high_max),
                    n_high=int(two_zone_nhigh), sed=sed, n_energy=n_energy,
                    missing_rr_mode=missing_rr_mode,
                    include_charge_exchange=include_charge_exchange,
                    h_neutral_fraction=h_neutral_fraction,
                    h_ionized_fraction=h_ionized_fraction,
                    he_neutral=he_neutral,
                    he_plus=he_plus, he_plusplus=he_plusplus, electron_per_h=electron_per_h,
                    min_observed_fraction=min_icf_observed_fraction,
                    pie_backend=pie_backend,
                    pie_cpp_lib=pie_cpp_lib,
                    hheo_grid_size=hheo_grid_size,
                    family_backend=family_backend,
                    heplusplus_mode=heplusplus_mode,
                    heplusplus_zero_threshold=heplusplus_zero_threshold,
                    heplusplus_relaxed_threshold=heplusplus_relaxed_threshold,
                )
                two_zone_model["target_o_mode"] = "none_predicted"
                two_zone_model["target_o_source"] = "predicted_from_o_he_family"
                two_zone_model["oxygen_ratio_observed"] = float(solution.oxygen_ratio_observed)
                two_zone_model["helium_ratio_observed"] = float(he_ratio_use)
        elif u_scaled_oxygen_target is not None and u_scaled_oxygen_target.get("available"):
            target_fracs = u_scaled_oxygen_target.get("fractions_at_u_target")
            target_o_mode = str(two_zone_target_o_mode or "he_power_2_3").strip().lower()
            if target_o_mode in {"he_power_2_3", "he23", "he", "helium"}:
                two_zone_target_icf_o = he_icf_o
                two_zone_target_source = "he_power_2_3"
            elif target_o_mode in {"raw_times_he23", "raw_pie_times_he23", "u_scaled_target"}:
                two_zone_target_icf_o = u_scaled_oxygen_target.get("target_icf_o")
                two_zone_target_source = "raw_pie_times_he23"
            elif target_o_mode in {"raw_pie", "ueff"}:
                two_zone_target_icf_o = raw_oxygen_icf
                two_zone_target_source = "raw_pie"
            else:
                raise ValueError("Unknown two_zone_target_o_mode={!r}; supported: he_power_2_3, raw_times_he23, raw_pie".format(two_zone_target_o_mode))
            if target_fracs and two_zone_target_icf_o is not None:
                if two_zone_mode_l in {"solve_o_ratio_and_o_icf", "solve", "two_constraint", "two_constraints"}:
                    two_zone_model = compute_two_zone_solve_o_ratio_and_icf(
                        elements=list(dict.fromkeys(list(frac_elements) + ["O"])),
                        high_fractions=target_fracs,
                        observed_charges=raw_observed_charges,
                        target_icf_o=float(two_zone_target_icf_o),
                        observed_o_ratio=float(solution.oxygen_ratio_observed),
                        teff=teff, ne=ne, te=te, n_h=solution.n_h,
                        rate_data=rate_data, logu_bounds=logu_bounds, sed=sed, n_energy=n_energy,
                        missing_rr_mode=missing_rr_mode,
                        include_charge_exchange=include_charge_exchange,
                        h_neutral_fraction=h_neutral_fraction,
                        h_ionized_fraction=h_ionized_fraction,
                        he_neutral=he_neutral,
                        he_plus=he_plus, he_plusplus=he_plusplus, electron_per_h=electron_per_h,
                        min_observed_fraction=min_icf_observed_fraction,
                    )
                else:
                    two_zone_model = compute_two_zone_weighted_model(
                        low_fractions=fractions,
                        high_fractions=target_fracs,
                        observed_charges=raw_observed_charges,
                        target_icf_o=float(two_zone_target_icf_o),
                        min_observed_fraction=min_icf_observed_fraction,
                    )
                    two_zone_model["u_low"] = float(solution.u_eff)
                    two_zone_model["logu_low"] = float(solution.logu_eff)
                two_zone_model["mode"] = two_zone_mode_l
                two_zone_model["target_o_mode"] = target_o_mode
                two_zone_model["target_o_source"] = two_zone_target_source
                two_zone_model["u_high"] = float(u_scaled_oxygen_target.get("u"))
                two_zone_model["logu_high"] = float(u_scaled_oxygen_target.get("logu"))
                two_zone_model["oxygen_ratio_observed"] = float(solution.oxygen_ratio_observed)
            else:
                two_zone_model = {"available": False, "reason": "missing high-zone fractions or oxygen target"}
        else:
            two_zone_model = {"available": False, "reason": "U_target solution is unavailable"}

    mode = str(oxygen_zone_icf_mode or "raw_pie").strip().lower()
    if oxygen_zone_icf_o is not None:
        oxygen_zone_icf_o_use = float(oxygen_zone_icf_o)
        oxygen_zone_icf_source = "manual"
    elif mode in {"he_power_2_3", "he23", "he", "helium"}:
        if he_icf_o is None:
            raise ValueError("oxygen_zone_icf_mode=he_power_2_3 requires he_plus>0 or he_plusplus_over_he_plus")
        oxygen_zone_icf_o_use = float(he_icf_o)
        oxygen_zone_icf_source = "he_power_2_3"
    elif mode in {"raw_pie", "pie", "ueff", "u_eff"}:
        oxygen_zone_icf_o_use = float(raw_oxygen_icf)
        oxygen_zone_icf_source = "raw_pie"
    else:
        raise ValueError("Unknown oxygen_zone_icf_mode={!r}; supported: raw_pie, he_power_2_3".format(oxygen_zone_icf_mode))
    oxygen_zone_icfs, oxygen_zone_details = compute_oxygen_zone_template_icfs(
        oxygen_ratio_observed=solution.oxygen_ratio_observed,
        observed_charges=observed_charges,
        oxygen_total_icf=oxygen_zone_icf_o_use,
    )
    if "O" in oxygen_zone_details:
        if oxygen_zone_icf_source == "he_power_2_3":
            oxygen_zone_details["O"].update({
                "formula": "ICF(O) = (He/He+)^(2/3)",
                "source": "he_power_2_3",
                "he_plus": float(he_plus),
                "he_plusplus": float(he_plusplus),
                "he_plusplus_over_he_plus": he_ratio_use,
                "he_total_over_he_plus": he_total_over_he_plus,
            })
        elif oxygen_zone_icf_source == "raw_pie":
            oxygen_zone_details["O"].update({
                "formula": "ICF(O) = 1/[f(O+) + f(O++)] from raw PIE oxygen fractions",
                "source": "raw_pie",
            })
        else:
            oxygen_zone_details["O"].update({
                "formula": "manual oxygen-zone ICF(O)",
                "source": "manual",
            })
    empirical_icfs, empirical_icf_details = compute_empirical_icfs(
        fractions=fractions,
        cl_icf_mode=cl_icf_mode,
    )
    calibration_factors = compute_calibration_factors(ref_icfs, icfs, oxygen_zone_icfs)
    recommended_icfs, recommended_icf_details = compute_recommended_icfs(
        raw_icfs=icfs,
        raw_details=icf_details,
        oxygen_zone_icfs=oxygen_zone_icfs,
        empirical_icfs=empirical_icfs,
    )
    model_sets_for_reference = {
        "raw_pie_at_u_eff": icfs,
        "template": oxygen_zone_icfs,
        "empirical": empirical_icfs,
        "recommended": recommended_icfs,
    }
    if u_scaled_oxygen_target is not None and u_scaled_oxygen_target.get("available"):
        target_icfs_for_ref = u_scaled_oxygen_target.get("raw_pie_icfs_at_u_target")
        if isinstance(target_icfs_for_ref, Mapping):
            model_sets_for_reference["raw_pie_at_u_target"] = target_icfs_for_ref
    if two_zone_model is not None and two_zone_model.get("available"):
        two_zone_icfs_for_ref = two_zone_model.get("icfs")
        if isinstance(two_zone_icfs_for_ref, Mapping):
            model_sets_for_reference["two_zone"] = two_zone_icfs_for_ref
    reference_comparisons = compute_reference_comparisons(ref_icfs, model_sets_for_reference)
    coverage = rate_coverage_report(frac_elements, te, rate_data, missing_rr_mode=missing_rr_mode)
    return PieIcfResult(
        solution=solution,
        fractions=fractions,
        icfs=icfs,
        icf_details=icf_details,
        oxygen_zone_icfs=oxygen_zone_icfs,
        oxygen_zone_details=oxygen_zone_details,
        empirical_icfs=empirical_icfs,
        empirical_icf_details=empirical_icf_details,
        recommended_icfs=recommended_icfs,
        recommended_icf_details=recommended_icf_details,
        reference_icfs=ref_icfs,
        he_plus=float(he_plus),
        he_plusplus=float(he_plusplus) if he_plusplus is not None else math.nan,
        he_plusplus_over_he_plus=he_ratio_use,
        he_total_over_he_plus=he_total_over_he_plus,
        he_power_2_3_icf_o=he_icf_o,
        oxygen_zone_icf_mode=str(oxygen_zone_icf_source),
        u_scaled_oxygen_target=u_scaled_oxygen_target,
        two_zone_model=two_zone_model,
        calibration_factors=calibration_factors,
        reference_comparisons=reference_comparisons,
        observed_charges={k: list(v) for k, v in raw_observed_charges.items()},
        coverage=coverage,
    )


def result_to_dict(result: PieIcfResult) -> Dict[str, object]:
    return {
        "solution": asdict(result.solution),
        "fractions": result.fractions,
        "raw_pie_icfs": result.icfs,
        "raw_pie_icf_details": result.icf_details,
        "template_icfs": result.oxygen_zone_icfs,
        "template_details": result.oxygen_zone_details,
        "oxygen_zone_icfs": result.oxygen_zone_icfs,
        "oxygen_zone_details": result.oxygen_zone_details,
        "empirical_icfs": result.empirical_icfs,
        "empirical_icf_details": result.empirical_icf_details,
        "recommended_icfs": result.recommended_icfs,
        "recommended_icf_details": result.recommended_icf_details,
        "reference_icfs": result.reference_icfs,
        "he_plus": result.he_plus,
        "he_plusplus": result.he_plusplus,
        "he_plusplus_over_he_plus": result.he_plusplus_over_he_plus,
        "he_total_over_he_plus": result.he_total_over_he_plus,
        "he_power_2_3_icf_o": result.he_power_2_3_icf_o,
        "oxygen_zone_icf_mode": result.oxygen_zone_icf_mode,
        "u_scaled_oxygen_target": result.u_scaled_oxygen_target,
        "two_zone_model": result.two_zone_model,
        "calibration_factors": result.calibration_factors,
        "reference_comparisons": result.reference_comparisons,
        "observed_charges": result.observed_charges,
        "coverage": result.coverage,
    }


def _parse_elements(s: str) -> List[str]:
    elems = [x.strip() for x in s.replace(";", ",").split(",") if x.strip()]
    for elem in elems:
        if elem not in ATOMIC_NUMBERS:
            raise ValueError(f"Unknown element symbol: {elem}")
    return elems



def _positive_normal_draw(rng: random.Random, value: Optional[float], sigma: Optional[float]) -> Optional[float]:
    """Draw from a truncated normal distribution for positive quantities."""
    if value is None:
        return None
    value = float(value)
    if sigma is None or float(sigma) <= 0.0:
        return value
    sigma = float(sigma)
    # Try a few times to avoid negative abundance/density/temperature draws.
    for _ in range(100):
        x = rng.gauss(value, sigma)
        if x > 0.0 and math.isfinite(x):
            return x
    return max(value, 1.0e-300)


def _extract_family_icfs(res: PieIcfResult) -> Dict[str, float]:
    tz = res.two_zone_model or {}
    if not tz.get("available"):
        return {}
    rep = tz.get("representative") or {}
    icfs = rep.get("icfs") or tz.get("icfs") or {}
    out = {}
    for k, v in icfs.items():
        try:
            out[str(k)] = float(v)
        except Exception:
            pass
    if "O" not in out:
        try:
            if rep.get("oxygen_icf_mix") is not None:
                out["O"] = float(rep.get("oxygen_icf_mix"))
            elif tz.get("oxygen_icf_mix") is not None:
                out["O"] = float(tz.get("oxygen_icf_mix"))
        except Exception:
            pass
    return out


def _extract_family_scalar(res: PieIcfResult, key: str, default: float = float("nan")) -> float:
    tz = res.two_zone_model or {}
    rep = tz.get("representative") or {}
    try:
        if key in rep and rep.get(key) is not None:
            return float(rep.get(key))
        if key in tz and tz.get(key) is not None:
            return float(tz.get(key))
    except Exception:
        return default
    return default




def _extract_family_icfs_from_tz(tz: Mapping[str, object]) -> Dict[str, float]:
    if not tz.get("available"):
        return {}
    rep = tz.get("representative") or {}
    icfs = (rep.get("icfs") if isinstance(rep, Mapping) else None) or tz.get("icfs") or {}
    out: Dict[str, float] = {}
    if isinstance(icfs, Mapping):
        for k, v in icfs.items():
            try:
                out[str(k)] = float(v)
            except Exception:
                pass
    if "O" not in out:
        try:
            if isinstance(rep, Mapping) and rep.get("oxygen_icf_mix") is not None:
                out["O"] = float(rep.get("oxygen_icf_mix"))
            elif tz.get("oxygen_icf_mix") is not None:
                out["O"] = float(tz.get("oxygen_icf_mix"))
        except Exception:
            pass
    return out


def _extract_family_scalar_from_tz(tz: Mapping[str, object], key: str, default: float = float("nan")) -> float:
    rep = tz.get("representative") or {}
    try:
        if isinstance(rep, Mapping) and key in rep and rep.get(key) is not None:
            return float(rep.get(key))
        if key in tz and tz.get(key) is not None:
            return float(tz.get(key))
    except Exception:
        return default
    return default

def _percentile(values: Sequence[float], p: float) -> float:
    arr = sorted(float(x) for x in values if x is not None and math.isfinite(float(x)))
    if not arr:
        return float("nan")
    if len(arr) == 1:
        return arr[0]
    pos = (len(arr) - 1) * (float(p) / 100.0)
    lo = int(math.floor(pos)); hi = int(math.ceil(pos))
    if lo == hi:
        return arr[lo]
    return arr[lo] * (hi - pos) + arr[hi] * (pos - lo)


def _summarize_mc_rows(rows: Sequence[Mapping[str, object]], elements: Sequence[str], ci: float = 68.0) -> Dict[str, object]:
    lo_p = 50.0 - float(ci) / 2.0
    hi_p = 50.0 + float(ci) / 2.0
    summary: Dict[str, object] = {
        "n_samples": len(rows),
        "ci": float(ci),
        "ci_low_percentile": lo_p,
        "ci_high_percentile": hi_p,
        "elements": {},
        "inputs": {},
    }
    for elem in elements:
        col = f"icf_{elem}"
        alt_col = f"ICF_{elem}"
        vals = []
        for r in rows:
            key = col if col in r else alt_col
            if key in r and r[key] not in (None, ""):
                try:
                    val = float(r[key])
                except Exception:
                    continue
                if math.isfinite(val):
                    vals.append(val)
        if vals:
            summary["elements"][elem] = {
                "n": len(vals),
                "median": _percentile(vals, 50.0),
                "mean": sum(vals) / len(vals),
                "std": statistics.pstdev(vals) if len(vals) > 1 else 0.0,
                "ci_low": _percentile(vals, lo_p),
                "ci_high": _percentile(vals, hi_p),
                "min": min(vals),
                "max": max(vals),
            }
    for key in ["teff", "te", "ne", "o_plus", "o_plusplus", "o_ratio", "he_plus", "he_plusplus", "he_ratio"]:
        vals = [float(r[key]) for r in rows if key in r and r[key] not in (None, "") and math.isfinite(float(r[key]))]
        if vals:
            summary["inputs"][key] = {
                "median": _percentile(vals, 50.0),
                "ci_low": _percentile(vals, lo_p),
                "ci_high": _percentile(vals, hi_p),
            }
    return summary




def _empty_mc_timing_accumulator() -> Dict[str, float]:
    """Accumulator for direct-MC per-sample timing diagnostics."""
    return {
        "sample_wall_s": 0.0,
        "solver_total_s": 0.0,
        "rate_grid_s": 0.0,
        "backend_init_s": 0.0,
        "hheo_grid_s": 0.0,
        "heavy_backend_init_s": 0.0,
        "family_kernel_s": 0.0,
        "heavy_element_s": 0.0,
        "mc_bookkeeping_s": 0.0,
        "solver_other_s": 0.0,
    }


def _add_sample_timing(acc: MutableMapping[str, float], row: MutableMapping[str, object], sample_elapsed: float, timing: Mapping[str, object]) -> None:
    """Add one MC calibration sample timing breakdown to row and accumulator.

    The solver reports timing for the O/He family calculation.  We group the
    currently available quantities into user-facing categories:

    * rate/grid build time = backend initialization + H/He/O grid construction
      + heavy-element backend/rate-array initialization.
    * C++/Python family solve time = root scan/interpolation and weight solve
      excluding heavy-element ICF evaluation.
    * heavy-element ICF time = final N/Ne/S/Cl/Ar fraction and ICF evaluation.
    * MC bookkeeping time = wall time outside the timed family solver call.
    """
    def f(key: str) -> float:
        try:
            return float(timing.get(key, 0.0) or 0.0)
        except Exception:
            return 0.0

    backend_init = f("backend_init_seconds")
    hheo_grid = f("hheo_grid_seconds")
    heavy_backend_init = f("heavy_backend_init_seconds")
    rate_grid = backend_init + hheo_grid + heavy_backend_init
    family_kernel = f("root_scan_seconds")
    heavy = f("heavy_element_seconds")
    solver_total = f("total_seconds")
    if solver_total <= 0.0:
        solver_total = f("family_seconds")
    bookkeeping = max(0.0, float(sample_elapsed) - solver_total)
    solver_other = max(0.0, solver_total - (rate_grid + family_kernel + heavy))

    vals = {
        "sample_wall_s": float(sample_elapsed),
        "solver_total_s": solver_total,
        "rate_grid_s": rate_grid,
        "backend_init_s": backend_init,
        "hheo_grid_s": hheo_grid,
        "heavy_backend_init_s": heavy_backend_init,
        "family_kernel_s": family_kernel,
        "heavy_element_s": heavy,
        "mc_bookkeeping_s": bookkeeping,
        "solver_other_s": solver_other,
    }
    for key, val in vals.items():
        acc[key] = float(acc.get(key, 0.0)) + float(val)
        row[f"timing_{key}"] = float(val)
    row["timing_family_backend"] = str(timing.get("family_backend", ""))


def _finalize_mc_timing_summary(summary: MutableMapping[str, object], acc: Mapping[str, float], n_calib: int, prefix: str = "") -> None:
    """Store total and per-sample timing diagnostics in an MC summary."""
    n = max(1, int(n_calib))
    block: Dict[str, object] = {}
    for key, total in acc.items():
        block[key] = {"total_s": float(total), "per_sample_s": float(total) / n}
    summary[f"{prefix}timing_breakdown"] = block



def _mc_ohe_family_only_solve(
    *,
    teff: float,
    te: float,
    ne: float,
    o_ratio: float,
    he_plus: float,
    he_plusplus: float,
    he_ratio: Optional[float],
    solver_kwargs: Mapping[str, object],
) -> Dict[str, object]:
    """Fast MC path for solve_o_he_family samples.

    The normal pie_icf_from_oxygen() entry point first solves a one-zone U_eff
    from O++/O+.  That diagnostic is useful for single-run reporting, but the
    O/He family solver only needs the observed O++/O+ and He++/He+ ratios.
    In MC calibration this U_eff solve was being repeated for every draw and
    appeared as "MC bookkeeping" in the timing breakdown.  This helper calls
    compute_two_zone_solve_o_he_family() directly and returns the same two-zone
    model dictionary needed by the MC extractor.
    """
    if he_ratio is None:
        he_ratio = (float(he_plusplus) / float(he_plus)) if float(he_plus) > 0.0 else 0.0
    electron_per_h = float(solver_kwargs.get("electron_per_h", 1.0) or 1.0)
    n_h_arg = solver_kwargs.get("n_h")
    n_h = float(n_h_arg) if n_h_arg is not None else float(ne) / max(electron_per_h, 1.0e-300)
    elements = list(solver_kwargs.get("elements") or ("N", "Ne", "S", "Cl", "Ar"))
    observed_charges = {e: list(DEFAULT_OBSERVED_CHARGES[e]) for e in elements if e in DEFAULT_OBSERVED_CHARGES}
    observed_charges.setdefault("O", [1, 2])
    if "He" not in elements:
        elements_for_solver = list(dict.fromkeys(list(elements) + ["O", "He"]))
    else:
        elements_for_solver = list(dict.fromkeys(list(elements) + ["O"]))
    primary_min = float(solver_kwargs.get("two_zone_logu_high_min", -4.0))
    primary_max = float(solver_kwargs.get("two_zone_logu_high_max", -2.0))
    primary_nhigh = int(solver_kwargs.get("two_zone_nhigh", 17))
    ranges = _parse_adaptive_logu_high_ranges(
        solver_kwargs.get("adaptive_logu_high_ranges", "default"),
        (primary_min, primary_max),
    )
    attempts: List[Dict[str, object]] = []
    last_tz: Dict[str, object] = {}
    for irange, (lo, hi, label) in enumerate(ranges):
        nhigh = _adaptive_nhigh_for_range(
            lo, hi, primary_min=primary_min, primary_max=primary_max,
            primary_nhigh=primary_nhigh,
            adaptive_nhigh=solver_kwargs.get("adaptive_nhigh"),
            is_primary=(irange == 0),
        )
        t0 = time.perf_counter()
        tz = compute_two_zone_solve_o_he_family(
            elements=elements_for_solver,
            observed_charges=observed_charges,
            observed_o_ratio=float(o_ratio),
            observed_he_ratio=float(he_ratio),
            teff=float(teff), ne=float(ne), te=float(te), n_h=float(n_h),
            rate_data=solver_kwargs["rate_data"],
            logu_bounds=solver_kwargs.get("logu_bounds", (-6.0, 0.0)),
            logu_high_min=float(lo),
            logu_high_max=float(hi),
            n_high=int(nhigh),
            sed="blackbody",
            n_energy=int(solver_kwargs.get("n_energy", 2200)),
            missing_rr_mode=str(solver_kwargs.get("missing_rr_mode", "nearest_lower")),
            include_charge_exchange=bool(solver_kwargs.get("include_charge_exchange", False)),
            h_neutral_fraction=float(solver_kwargs.get("h_neutral_fraction", 0.0)),
            h_ionized_fraction=float(solver_kwargs.get("h_ionized_fraction", 1.0)),
            he_neutral=float(solver_kwargs.get("he_neutral", 0.0)),
            he_plus=float(he_plus), he_plusplus=float(he_plusplus),
            electron_per_h=electron_per_h,
            min_observed_fraction=float(solver_kwargs.get("min_icf_observed_fraction", solver_kwargs.get("min_observed_fraction", 1.0e-3))),
            pie_backend=str(solver_kwargs.get("pie_backend", "python")),
            pie_cpp_lib=solver_kwargs.get("pie_cpp_lib"),
            hheo_grid_size=int(solver_kwargs.get("hheo_grid_size", 1001)),
            family_backend=str(solver_kwargs.get("family_backend", "python")),
            reuse_backend_cache=bool(solver_kwargs.get("mc_reuse_rate_grid_cache", True)),
            heplusplus_mode=str(solver_kwargs.get("heplusplus_mode", "auto_relaxed")),
            heplusplus_zero_threshold=float(solver_kwargs.get("heplusplus_zero_threshold", 0.02040816326530612)),
            heplusplus_relaxed_threshold=float(solver_kwargs.get("heplusplus_relaxed_threshold", 0.15)),
        )
        elapsed = time.perf_counter() - t0
        attempts.append(_adaptive_attempt_summary(tz, label, lo, hi, nhigh, elapsed))
        last_tz = dict(tz)
        if tz.get("available", False):
            tz["mc_solver_path"] = "ohe_family_only"
            tz["adaptive_attempts"] = attempts
            tz["adaptive_range_label"] = label
            tz["adaptive_logu_high_min"] = float(lo)
            tz["adaptive_logu_high_max"] = float(hi)
            tz["adaptive_nhigh"] = int(nhigh)
            return tz
    last_tz["mc_solver_path"] = "ohe_family_only"
    last_tz["adaptive_attempts"] = attempts
    return last_tz

def run_direct_mc(
    *,
    samples: int,
    seed: Optional[int],
    teff: float,
    teff_sigma: float,
    ne: float,
    ne_sigma: float,
    te: float,
    te_sigma: float,
    o_plus: Optional[float],
    o_plus_sigma: Optional[float],
    o_plusplus: Optional[float],
    o_plusplus_sigma: Optional[float],
    o_ratio: Optional[float],
    o_ratio_sigma: Optional[float],
    he_plus: float,
    he_plus_sigma: float,
    he_plusplus: float,
    he_plusplus_sigma: float,
    he_ratio: Optional[float],
    he_ratio_sigma: Optional[float],
    solver_kwargs: Mapping[str, object],
    elements: Sequence[str],
    ci: float = 68.0,
    csv_path: Optional[str | Path] = None,
) -> Dict[str, object]:
    """Direct Monte Carlo uncertainty propagation for the O/He-family solver.

    This is intentionally simple and robust: each draw perturbs the observed
    inputs, runs pie_icf_from_oxygen once, catches failures, and records the
    representative family ICFs. It is not a Markov-chain sampler; it is direct
    MC propagation, which is what is needed for observational errors.
    """
    rng = random.Random(seed)
    rows: List[Dict[str, object]] = []
    failures: List[Dict[str, object]] = []
    t0 = time.perf_counter()
    timing_acc = _empty_mc_timing_accumulator()
    elems_out = list(dict.fromkeys(["O"] + [str(e) for e in elements]))
    rate_data = solver_kwargs.get("rate_data")
    for i in range(int(samples)):
        sample_t0 = time.perf_counter()
        d_teff = _positive_normal_draw(rng, teff, teff_sigma)
        d_te = _positive_normal_draw(rng, te, te_sigma)
        d_ne = _positive_normal_draw(rng, ne, ne_sigma)
        d_he_plus = _positive_normal_draw(rng, he_plus, he_plus_sigma)
        d_he_plusplus = _positive_normal_draw(rng, he_plusplus, he_plusplus_sigma)
        d_he_ratio = _positive_normal_draw(rng, he_ratio, he_ratio_sigma) if he_ratio is not None else None
        d_o_plus = _positive_normal_draw(rng, o_plus, o_plus_sigma) if o_plus is not None else None
        d_o_plusplus = _positive_normal_draw(rng, o_plusplus, o_plusplus_sigma) if o_plusplus is not None else None
        d_o_ratio = _positive_normal_draw(rng, o_ratio, o_ratio_sigma) if o_ratio is not None else None
        if d_o_ratio is None and d_o_plus is not None and d_o_plusplus is not None:
            d_o_ratio = d_o_plusplus / d_o_plus
        row: Dict[str, object] = {
            "sample": i,
            "teff": d_teff,
            "te": d_te,
            "ne": d_ne,
            "o_plus": d_o_plus,
            "o_plusplus": d_o_plusplus,
            "o_ratio": d_o_ratio,
            "he_plus": d_he_plus,
            "he_plusplus": d_he_plusplus,
            "he_ratio": d_he_ratio if d_he_ratio is not None else (d_he_plusplus / d_he_plus if d_he_plus and d_he_plus > 0 else None),
        }
        try:
            # Fast MC calibration path: the O/He-family solver only requires
            # the observed O++/O+ and He++/He+ ratios.  Avoid the one-zone
            # U_eff diagnostic solve that pie_icf_from_oxygen() performs for
            # single-run reporting, because it dominated the previous
            # ``MC bookkeeping`` timing category.
            if (str(solver_kwargs.get("two_zone_mode", "")).lower() in {"solve_o_he_family", "o_he_family", "family", "solve_o_he"}
                    and bool(solver_kwargs.get("compute_auxiliary", False)) is False
                    and d_o_ratio is not None):
                tz = _mc_ohe_family_only_solve(
                    teff=float(d_teff), te=float(d_te), ne=float(d_ne),
                    o_ratio=float(d_o_ratio),
                    he_plus=float(d_he_plus), he_plusplus=float(d_he_plusplus),
                    he_ratio=float(d_he_ratio) if d_he_ratio is not None else None,
                    solver_kwargs=solver_kwargs,
                )
                row["mc_solver_path"] = "ohe_family_only"
                _add_sample_timing(timing_acc, row, time.perf_counter() - sample_t0, tz.get("timing") or {})
                row["ok"] = bool(tz.get("available"))
                row["n_valid_family"] = len(tz.get("family") or [])
                row["logu_low"] = _extract_family_scalar_from_tz(tz, "logu_low")
                row["logu_high"] = _extract_family_scalar_from_tz(tz, "logu_high")
                row["weight_high"] = _extract_family_scalar_from_tz(tz, "weight_high")
                row["oxygen_ratio_mix"] = _extract_family_scalar_from_tz(tz, "oxygen_ratio_mix")
                row["helium_ratio_mix"] = _extract_family_scalar_from_tz(tz, "helium_ratio_mix")
                icfs = _extract_family_icfs_from_tz(tz)
            else:
                res = pie_icf_from_oxygen(
                    teff=float(d_teff), ne=float(d_ne), te=float(d_te),
                    o_plusplus_over_o_plus=float(d_o_ratio) if d_o_ratio is not None else None,
                    o_plusplus=float(d_o_plusplus) if d_o_plusplus is not None else None,
                    o_plus=float(d_o_plus) if d_o_plus is not None else None,
                    he_plus=float(d_he_plus), he_plusplus=float(d_he_plusplus),
                    he_plusplus_over_he_plus=float(d_he_ratio) if d_he_ratio is not None else None,
                    **dict(solver_kwargs),
                )
                tz = res.two_zone_model or {}
                row["mc_solver_path"] = "full_pie_icf_from_oxygen"
                _add_sample_timing(timing_acc, row, time.perf_counter() - sample_t0, tz.get("timing") or {})
                row["ok"] = bool(tz.get("available"))
                row["n_valid_family"] = len(tz.get("family") or [])
                row["logu_low"] = _extract_family_scalar(res, "logu_low")
                row["logu_high"] = _extract_family_scalar(res, "logu_high")
                row["weight_high"] = _extract_family_scalar(res, "weight_high")
                row["oxygen_ratio_mix"] = _extract_family_scalar(res, "oxygen_ratio_mix")
                row["helium_ratio_mix"] = _extract_family_scalar(res, "helium_ratio_mix")
                icfs = _extract_family_icfs(res)
            for elem in elems_out:
                row[f"icf_{elem}"] = icfs.get(elem, float("nan"))
            if not row["ok"]:
                row["reason"] = tz.get("reason", "no_family")
                failures.append(dict(row))
            else:
                rows.append(row)
        except Exception as exc:
            _add_sample_timing(timing_acc, row, time.perf_counter() - sample_t0, {})
            row["ok"] = False
            row["reason"] = f"{type(exc).__name__}: {exc}"
            failures.append(dict(row))
    elapsed = time.perf_counter() - t0
    if csv_path:
        all_rows = rows + failures
        keys = []
        for r in all_rows:
            for k in r.keys():
                if k not in keys:
                    keys.append(k)
        with open(csv_path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for r in all_rows:
                w.writerow(r)
    summary = _summarize_mc_rows(rows, elems_out, ci=ci)
    summary["n_requested"] = int(samples)
    summary["n_ok"] = len(rows)
    summary["n_failed"] = len(failures)
    summary["runtime_s"] = elapsed
    summary["runtime_per_requested_sample_s"] = elapsed / max(1, int(samples))
    _finalize_mc_timing_summary(summary, timing_acc, int(samples))
    summary["failures_preview"] = failures[:10]
    return {"summary": summary, "samples": rows, "failures": failures}


def run_family_resample_mc(
    *,
    calibration_samples: int,
    samples: int,
    seed: Optional[int],
    teff: float,
    teff_sigma: float,
    ne: float,
    ne_sigma: float,
    te: float,
    te_sigma: float,
    o_plus: Optional[float],
    o_plus_sigma: Optional[float],
    o_plusplus: Optional[float],
    o_plusplus_sigma: Optional[float],
    o_ratio: Optional[float],
    o_ratio_sigma: Optional[float],
    he_plus: float,
    he_plus_sigma: float,
    he_plusplus: float,
    he_plusplus_sigma: float,
    he_ratio: Optional[float],
    he_ratio_sigma: Optional[float],
    solver_kwargs: Mapping[str, object],
    elements: Sequence[str],
    ci: float = 68.0,
    csv_path: Optional[str | Path] = None,
    resample_mode: str = "bootstrap",
) -> Dict[str, object]:
    """Two-stage MC approximation using solved-family resampling.

    Stage 1 runs a smaller direct MC calibration set and stores accepted
    representatives (logU_low, logU_high, weight_high, and ICFs). Stage 2
    draws with replacement from the accepted calibration samples. This keeps
    the empirical correlations among logU_low, logU_high, and weight_high, and
    is intended as a fast approximation to compare against full direct MC.

    The current implementation uses bootstrap resampling of the complete
    accepted calibration rows. It therefore does not re-run the family solver
    or recompute heavy-element ion fractions in the large resampling stage.
    """
    if resample_mode != "bootstrap":
        raise ValueError(f"unsupported --mc-family-resample-mode: {resample_mode!r}")
    t0 = time.perf_counter()
    calib = run_direct_mc(
        samples=int(calibration_samples),
        seed=seed,
        teff=teff, teff_sigma=teff_sigma,
        ne=ne, ne_sigma=ne_sigma,
        te=te, te_sigma=te_sigma,
        o_plus=o_plus, o_plus_sigma=o_plus_sigma,
        o_plusplus=o_plusplus, o_plusplus_sigma=o_plusplus_sigma,
        o_ratio=o_ratio, o_ratio_sigma=o_ratio_sigma,
        he_plus=he_plus, he_plus_sigma=he_plus_sigma,
        he_plusplus=he_plusplus, he_plusplus_sigma=he_plusplus_sigma,
        he_ratio=he_ratio, he_ratio_sigma=he_ratio_sigma,
        solver_kwargs=solver_kwargs,
        elements=elements,
        ci=ci,
        csv_path=None,
    )
    calib_runtime = float((calib.get("summary") or {}).get("runtime_s", 0.0))
    accepted = list(calib.get("samples") or [])
    failures = list(calib.get("failures") or [])
    elems_out = list(dict.fromkeys(["O"] + [str(e) for e in elements]))
    rng = random.Random(None if seed is None else int(seed) + 7919)
    t_resample0 = time.perf_counter()
    rows: List[Dict[str, object]] = []
    if accepted:
        for i in range(int(samples)):
            src = rng.choice(accepted)
            row = dict(src)
            row["sample"] = i
            row["calibration_sample"] = src.get("sample")
            row["mc_mode"] = "family_resample"
            row["mc_family_resample_mode"] = resample_mode
            rows.append(row)
    resample_runtime = time.perf_counter() - t_resample0
    if csv_path:
        all_rows = rows
        keys: List[str] = []
        for r in all_rows:
            for k in r.keys():
                if k not in keys:
                    keys.append(k)
        with open(csv_path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for r in all_rows:
                w.writerow(r)
    summary = _summarize_mc_rows(rows, elems_out, ci=ci)
    summary["mc_mode"] = "family_resample"
    summary["mc_family_resample_mode"] = resample_mode
    summary["n_requested"] = int(samples)
    summary["n_ok"] = len(rows)
    summary["n_failed"] = 0 if accepted else int(samples)
    summary["n_calibration_requested"] = int(calibration_samples)
    summary["n_calibration_ok"] = len(accepted)
    summary["n_calibration_failed"] = len(failures)
    summary["calibration_runtime_s"] = calib_runtime
    summary["resample_runtime_s"] = resample_runtime
    summary["runtime_s"] = time.perf_counter() - t0
    summary["runtime_per_requested_sample_s"] = summary["runtime_s"] / max(1, int(samples))
    summary["calibration_runtime_per_sample_s"] = calib_runtime / max(1, int(calibration_samples))
    summary["resample_runtime_per_sample_s"] = resample_runtime / max(1, int(samples))
    summary["failures_preview"] = failures[:10]
    calibration_summary = calib.get("summary") or {}
    summary["calibration_summary"] = calibration_summary
    if "timing_breakdown" in calibration_summary:
        summary["calibration_timing_breakdown"] = calibration_summary.get("timing_breakdown")
    return {"summary": summary, "samples": rows, "failures": [], "calibration": calib}


# -----------------------------------------------------------------------------
# Public package-style API
# -----------------------------------------------------------------------------

DEFAULT_ELEMENTS: Tuple[str, ...] = ("O", "N", "Ne", "S", "Cl", "Ar")
DEFAULT_RO_LIMITS: Dict[str, Tuple[float, float]] = {
    "O": (0.02040816326530612, 19.0),
    "N": (0.05263157894736842, 19.0),
    "Ne": (0.11111111111111112, 19.0),
    "S": (0.05263157894736842, 19.0),
    "Cl": (0.02040816326530612, 19.0),
    "Ar": (0.05263157894736842, 19.0),
    "C": (0.05263157894736842, 32.333333333333336),
}


@dataclass
class IcfValue:
    """Scalar ICF or Monte Carlo ICF summary.

    A deterministic calculation stores the final ICF in :attr:`value`.  A Monte
    Carlo calculation stores the median and central confidence interval in
    :attr:`median`, :attr:`lower`, :attr:`upper`, and :attr:`ci`.

    The value is the *final validity-filtered ICF*.  If an element is outside
    the adopted oxygen/helium ionization-validity range, the fallback ICF is
    stored here rather than the raw unstable solver value.
    """

    value: Optional[float] = None
    median: Optional[float] = None
    lower: Optional[float] = None
    upper: Optional[float] = None
    ci: Optional[float] = None
    n: Optional[int] = None

    def __float__(self) -> float:
        if self.value is not None:
            return float(self.value)
        if self.median is not None:
            return float(self.median)
        raise TypeError("IcfValue has no scalar value")


@dataclass
class TwoZoneSolution:
    """Representative O/He-constrained two-zone PIE solution.

    The two-zone model mixes a low-ionization zone and a high-ionization zone.
    ``logu_low`` and ``logu_high`` are the ionization parameters of those
    zones, and ``weight_high`` is the high-zone mixing fraction.  The solver may
    find more than one valid two-zone solution; these attributes describe the
    representative solution used for final ICF reporting.
    """

    logu_low: Optional[float] = None
    logu_high: Optional[float] = None
    weight_high: Optional[float] = None
    weight_low: Optional[float] = None
    n_valid: int = 0
    mode: str = "solve_o_he_family"


@dataclass
class TeffLogUSolution:
    """One-zone blackbody-PIE inverse solution for O/He ionic fractions.

    Returned by :func:`solve_teff_logu_from_o_he`.  The solution is a
    blackbody-equivalent effective temperature and ionization parameter for a
    single representative zone.  It is conditioned on the supplied electron
    temperature, electron density, atomic data, and SED family.
    """

    teff_bb: Optional[float] = None
    logu: Optional[float] = None
    u: Optional[float] = None
    success: bool = False
    message: str = ""
    cost: Optional[float] = None
    residuals: Tuple[float, float] = (math.nan, math.nan)
    nfev: int = 0
    te: Optional[float] = None
    ne: Optional[float] = None
    n_h: Optional[float] = None
    sed: str = "blackbody"
    f_o2_obs: Optional[float] = None
    f_he2_obs: Optional[float] = None
    f_o2_model: Optional[float] = None
    f_he2_model: Optional[float] = None
    o2_over_o1_obs: Optional[float] = None
    he2_over_he1_obs: Optional[float] = None
    o2_over_o1_model: Optional[float] = None
    he2_over_he1_model: Optional[float] = None
    oxygen_fractions: Dict[str, float] = field(default_factory=dict)
    helium_fractions: Dict[str, float] = field(default_factory=dict)
    diagnostics: Dict[str, Any] = field(default_factory=dict)

    @property
    def teff(self) -> Optional[float]:
        """Alias for :attr:`teff_bb` for compatibility with generic callers."""
        return self.teff_bb


@dataclass
class TeffLogULineRatioSolution:
    """One-zone blackbody-PIE inverse solution from [O III]/Hbeta and He II/Hbeta.

    Returned by :func:`solve_teff_logu_from_o3_he2_lines`.  This solves the
    DM90-like emission-line inverse problem directly from nebular line ratios,
    using atomic emissivities plus the one-zone PIE O and He ion fractions.
    It is intentionally separate from the O/He ionic-fraction diagnostics.
    """

    teff_bb: Optional[float] = None
    logu: Optional[float] = None
    u: Optional[float] = None
    success: bool = False
    message: str = ""
    cost: Optional[float] = None
    residuals: Tuple[float, float] = (math.nan, math.nan)
    nfev: int = 0
    te: Optional[float] = None
    ne: Optional[float] = None
    n_h: Optional[float] = None
    sed: str = "blackbody"
    o_h: Optional[float] = None
    he_h: Optional[float] = None
    abundance_mode: str = "fixed"
    o2_required_abundance: Optional[float] = None
    he2_required_abundance: Optional[float] = None
    abundance_source: str = "fixed"
    o_h_was_auto: bool = False
    he_h_was_auto: bool = False
    auto_f_o2_target: Optional[float] = None
    auto_f_he2_target: Optional[float] = None
    oiii_hbeta_obs: Optional[float] = None
    heii4686_hbeta_obs: Optional[float] = None
    oiii_hbeta_model: Optional[float] = None
    heii4686_hbeta_model: Optional[float] = None
    f_o2_model: Optional[float] = None
    f_he2_model: Optional[float] = None
    f_o2_required: Optional[float] = None
    f_he2_required: Optional[float] = None
    o_h_min_required: Optional[float] = None
    he_h_min_required: Optional[float] = None
    oiii_hbeta_max_if_all_o2: Optional[float] = None
    heii4686_hbeta_max_if_all_he2: Optional[float] = None
    line_ratio_feasible_from_abundances: bool = True
    infeasibility_reasons: Tuple[str, ...] = ()
    eps_hbeta: Optional[float] = None
    eps_oiii_5007: Optional[float] = None
    eps_heii_4686: Optional[float] = None
    oxygen_fractions: Dict[str, float] = field(default_factory=dict)
    helium_fractions: Dict[str, float] = field(default_factory=dict)
    diagnostics: Dict[str, Any] = field(default_factory=dict)

    @property
    def teff(self) -> Optional[float]:
        """Alias for :attr:`teff_bb` for compatibility with generic callers."""
        return self.teff_bb


@dataclass
class TeffLogUTwoZoneDiagnostic:
    """Two-zone blackbody-PIE diagnostic for O/He ionic fractions.

    Returned by :func:`solve_teff_logu_twozone_from_o_he`.  Unlike the
    one-zone inverse solver, the two-zone O/He problem is underconstrained by
    adjacent O and He ions alone.  This object therefore reports a family of
    valid two-zone solutions across the sampled effective-temperature interval,
    plus one representative member for convenient inspection.
    """

    available: bool = False
    success: bool = False
    message: str = ""
    teff_bb: Optional[float] = None
    teff_min: Optional[float] = None
    teff_max: Optional[float] = None
    logu_low: Optional[float] = None
    logu_high: Optional[float] = None
    logu_eff_linear_u: Optional[float] = None
    logu_eff_weighted_log: Optional[float] = None
    weight_high: Optional[float] = None
    weight_low: Optional[float] = None
    selection_method: str = ""
    selection_score: Optional[float] = None
    teff_bb_softest: Optional[float] = None
    teff_bb_regularized: Optional[float] = None
    teff_bb_nearest_guess: Optional[float] = None
    n_teff: int = 0
    n_teff_valid: int = 0
    n_valid_total: int = 0
    residuals: Tuple[float, float] = (math.nan, math.nan)
    te: Optional[float] = None
    ne: Optional[float] = None
    n_h: Optional[float] = None
    sed: str = "blackbody"
    f_o2_obs: Optional[float] = None
    f_he2_obs: Optional[float] = None
    f_o2_model: Optional[float] = None
    f_he2_model: Optional[float] = None
    o2_over_o1_obs: Optional[float] = None
    he2_over_he1_obs: Optional[float] = None
    o2_over_o1_model: Optional[float] = None
    he2_over_he1_model: Optional[float] = None
    oxygen_fractions: Dict[str, float] = field(default_factory=dict)
    helium_fractions: Dict[str, float] = field(default_factory=dict)
    representative: Dict[str, Any] = field(default_factory=dict)
    family: List[Dict[str, Any]] = field(default_factory=list)
    diagnostics: Dict[str, Any] = field(default_factory=dict)

    @property
    def teff(self) -> Optional[float]:
        """Alias for :attr:`teff_bb` for compatibility with generic callers."""
        return self.teff_bb


@dataclass
class ValidityInfo:
    """Validity-domain information for one element.

    ``eligible`` is ``True`` when the raw two-zone PIE ICF is inside the adopted
    validity window in ``R_O=O++/O+`` and ``R_He=He++/He+``.  If ``eligible`` is
    ``False``, :func:`calc_icfs` reports the configured fallback ICF and records
    the reason here.
    """

    eligible: bool
    reason: Optional[str] = None
    mode: str = "solver"


@dataclass
class PieIcfPublicResult:
    """Return object from :func:`calc_icfs`.

    Attributes
    ----------
    icf:
        Final ICFs keyed by element symbol.  Values are :class:`IcfValue`
        objects for both deterministic and Monte Carlo calculations.
    two_zone:
        Representative low/high-zone solution.
    validity:
        Element-level validity flags and fallback reasons.
    diagnostics:
        Optional implementation diagnostics, timing details, and raw solver
        metadata.  Normal abundance calculations should use :attr:`icf`, not
        raw diagnostic entries.
    ion_fractions:
        Optional low-zone, high-zone, and mixed ion fractions.  Populated only
        when ``return_ion_fractions=True``.
    samples:
        Optional Monte Carlo samples.  Populated only when requested.
    timing:
        Runtime summary for Monte Carlo calculations.
    """

    icf: Dict[str, IcfValue]
    two_zone: TwoZoneSolution
    validity: Dict[str, ValidityInfo]
    diagnostics: Dict[str, Any] = field(default_factory=dict)
    ion_fractions: Optional[Dict[str, Dict[str, Dict[str, float]]]] = None
    samples: Optional[Sequence[Mapping[str, Any]]] = None
    timing: Optional[Dict[str, Any]] = None


_ROMAN_TO_INT = {
    "I": 1,
    "II": 2,
    "III": 3,
    "IV": 4,
    "V": 5,
    "VI": 6,
    "VII": 7,
    "VIII": 8,
    "IX": 9,
    "X": 10,
    "XI": 11,
    "XII": 12,
    "XIII": 13,
    "XIV": 14,
    "XV": 15,
    "XVI": 16,
    "XVII": 17,
    "XVIII": 18,
    "XIX": 19,
    "XX": 20,
}


def _canonical_element(sym: str) -> str:
    sym = str(sym).strip()
    if not sym:
        raise ValueError("empty element symbol")
    if len(sym) == 1:
        return sym.upper()
    return sym[0].upper() + sym[1:].lower()


def _parse_ion_or_element(ion_or_element: Any = None, *, element: Any = None, ion: Any = None) -> Tuple[str, Optional[int]]:
    """Return (element_symbol, charge) where charge is None for all stages."""
    if ion is not None:
        text = str(ion).replace("_", " ").replace("-", " ").strip()
    elif ion_or_element is not None:
        text = str(ion_or_element).replace("_", " ").replace("-", " ").strip()
    elif element is not None:
        return _canonical_element(str(element)), None
    else:
        raise ValueError("provide ion_or_element, element, or ion")

    parts = text.split()
    if len(parts) == 1:
        raw = parts[0]
        # Examples: OIII, o3, O
        letters = "".join(ch for ch in raw if ch.isalpha())
        digits = "".join(ch for ch in raw if ch.isdigit())
        if digits and letters:
            elem = _canonical_element(letters)
            # Spectroscopic stage = charge + 1
            return elem, int(digits) - 1
        # OIII style: split trailing roman numerals if possible.
        for roman in sorted(_ROMAN_TO_INT, key=len, reverse=True):
            if raw.upper().endswith(roman) and len(raw) > len(roman):
                elem = _canonical_element(raw[:-len(roman)])
                return elem, _ROMAN_TO_INT[roman] - 1
        return _canonical_element(raw), None

    elem = _canonical_element(parts[0])
    stage = parts[1].upper()
    if stage in _ROMAN_TO_INT:
        return elem, _ROMAN_TO_INT[stage] - 1
    if stage.isdigit():
        return elem, int(stage) - 1
    raise ValueError(f"could not parse ion stage from {text!r}")


def _fallback_icf(element: str, ro: float) -> float:
    if element == "N":
        return 1.0 + float(ro)
    return 1.0


def _parse_ro_limits(ro_limits: str | Mapping[str, Tuple[float, float]]) -> Dict[str, Tuple[float, float]]:
    if ro_limits == "default" or ro_limits is None:
        return dict(DEFAULT_RO_LIMITS)
    if isinstance(ro_limits, Mapping):
        return {str(k): (float(v[0]), float(v[1])) for k, v in ro_limits.items()}
    out: Dict[str, Tuple[float, float]] = {}
    for item in str(ro_limits).split(","):
        if not item.strip():
            continue
        key, val = item.split("=", 1)
        lo, hi = val.split(":", 1)
        out[_canonical_element(key)] = (float(lo), float(hi))
    return out


def _apply_validity(
    icfs: Mapping[str, float],
    *,
    ro: float,
    rhe: Optional[float],
    validity_mode: str,
    ro_limits: str | Mapping[str, Tuple[float, float]],
    rhe_limits: Tuple[float, float],
) -> Tuple[Dict[str, float], Dict[str, ValidityInfo]]:
    final: Dict[str, float] = {}
    validity: Dict[str, ValidityInfo] = {}
    limits = _parse_ro_limits(ro_limits)
    validity_mode = (validity_mode or "classical").lower()
    for elem, val in icfs.items():
        elem = _canonical_element(elem)
        eligible = True
        reasons = []
        if elem in limits:
            lo, hi = limits[elem]
            if not (float(ro) >= lo and float(ro) <= hi):
                eligible = False
                reasons.append(f"R_O_outside_{lo:g}_{hi:g}")
        # Keep low-He objects under the auto-relaxed branch; only high R_He is
        # treated as a hard instability guard here.
        if rhe is not None and math.isfinite(float(rhe)):
            _rlo, rhi = rhe_limits
            if float(rhe) > float(rhi):
                eligible = False
                reasons.append(f"R_He_above_{rhi:g}")
        if eligible or validity_mode == "off":
            final[elem] = float(val)
            validity[elem] = ValidityInfo(True, None, "solver")
        else:
            final[elem] = _fallback_icf(elem, ro)
            validity[elem] = ValidityInfo(False, ";".join(reasons), validity_mode)
    return final, validity


def _make_icf_values(icfs: Mapping[str, float]) -> Dict[str, IcfValue]:
    return {str(k): IcfValue(value=float(v)) for k, v in icfs.items()}


def _make_mc_icf_values(summary_elements: Mapping[str, Mapping[str, Any]]) -> Dict[str, IcfValue]:
    out: Dict[str, IcfValue] = {}
    for elem, s in summary_elements.items():
        out[str(elem)] = IcfValue(
            median=float(s.get("median")),
            lower=float(s.get("ci_low")),
            upper=float(s.get("ci_high")),
            ci=None,
            n=int(s.get("n", 0)),
        )
    return out


def _two_zone_from_dict(tz: Optional[Mapping[str, Any]]) -> TwoZoneSolution:
    if not tz:
        return TwoZoneSolution()
    rep = tz.get("representative") if isinstance(tz.get("representative"), Mapping) else tz
    return TwoZoneSolution(
        logu_low=float(rep.get("logu_low")) if rep.get("logu_low") is not None else None,
        logu_high=float(rep.get("logu_high")) if rep.get("logu_high") is not None else None,
        weight_high=float(rep.get("weight_high")) if rep.get("weight_high") is not None else None,
        weight_low=float(rep.get("weight_low")) if rep.get("weight_low") is not None else None,
        n_valid=int(tz.get("n_valid", tz.get("valid_family_members", 0)) or 0),
        mode=str(tz.get("mode", "solve_o_he_family")),
    )


def _solver_kwargs(
    *,
    atomic_data_root: str | Path,
    elements: Sequence[str],
    solver: str,
    pie_cpp_lib: Optional[str | Path],
    hheo_grid_size: int,
    two_zone_nhigh: int,
    logu_high_min: float,
    logu_high_max: float,
    adaptive_logu_high_ranges: object = "default",
    adaptive_nhigh: Optional[int] = None,
    charge_exchange: bool,
    h_neutral_fraction: float,
    h_ionized_fraction: float,
    he_neutral_fraction: float,
    cl_recomb_mode: str,
    cl_chianti_root: Optional[str | Path],
    badnell_data_root: Optional[str | Path],
    cl_photo_mode: str,
    cl_photo_root: Optional[str | Path],
    mc_reuse_rate_grid_cache: bool = True,
) -> Dict[str, Any]:
    rate_data = load_atomic_rate_data(
        atomic_data_root,
        cl_photo_mode=cl_photo_mode,
        cl_photo_root=cl_photo_root,
        cl_chianti_mode="ionrec" if cl_recomb_mode in {"chianti", "badnell_plus_chianti"} else "off",
        cl_chianti_root=cl_chianti_root,
        cl_recomb_mode=cl_recomb_mode,
        badnell_data_root=badnell_data_root,
    )
    backend = "cpp" if str(solver).lower() == "cpp" else "python"
    return dict(
        rate_data=rate_data,
        atomic_data_root=atomic_data_root,
        elements=[e for e in elements if e != "O"],
        two_zone_mode="solve_o_he_family",
        compute_auxiliary=False,
        pie_backend=backend,
        family_backend=backend,
        pie_cpp_lib=pie_cpp_lib,
        hheo_grid_size=int(hheo_grid_size),
        two_zone_nhigh=int(two_zone_nhigh),
        two_zone_logu_high_min=float(logu_high_min),
        two_zone_logu_high_max=float(logu_high_max),
        adaptive_logu_high_ranges=adaptive_logu_high_ranges,
        adaptive_nhigh=adaptive_nhigh,
        include_charge_exchange=bool(charge_exchange),
        h_neutral_fraction=float(h_neutral_fraction),
        h_ionized_fraction=float(h_ionized_fraction),
        he_neutral=float(he_neutral_fraction),
        heplusplus_mode="auto_relaxed",
        heplusplus_zero_threshold=0.02040816326530612,
        heplusplus_relaxed_threshold=0.15,
        mc_reuse_rate_grid_cache=bool(mc_reuse_rate_grid_cache),
    )


def _draw(rng: random.Random, value: Optional[float], err: Optional[float], distribution: str) -> Optional[float]:
    if value is None:
        return None
    if err is None or float(err) == 0.0:
        return float(value)
    if distribution == "normal":
        for _ in range(100):
            x = rng.gauss(float(value), float(err))
            if x > 0:
                return x
        return max(float(value), 1.0e-300)
    if distribution == "uniform":
        lo = max(float(value) - float(err), 1.0e-300)
        hi = max(float(value) + float(err), lo)
        return rng.uniform(lo, hi)
    raise ValueError("sample_distribution must be 'normal' or 'uniform'")


def _parse_adaptive_logu_high_ranges(
    spec: object,
    primary: Tuple[float, float],
) -> List[Tuple[float, float, str]]:
    """Return primary plus optional fallback high-zone logU ranges.

    The public PIE API first tries the historical primary range
    ``logU_high_min:logU_high_max``.  Some high-excitation objects, such as
    M 3-30 in the Danehkar et al. (2021) catalog, have valid O/He two-zone
    solutions only above that primary range.  The older standalone catalog
    runner therefore used adaptive fallbacks ``-5:-1`` and ``-6:0``.  This
    helper brings that behavior into the package API without changing results
    for objects that already solve in the primary range.

    ``spec`` may be:

    - ``"default"``/``"auto"``/``True``: primary, then ``-5:-1``, then
      ``-6:0``;
    - ``"none"``/``False``/``None``: primary only;
    - a comma string like ``"-4:-2,-5:-1,-6:0"``;
    - a sequence of ``(min, max)`` or ``(min, max, label)`` tuples.
    """
    primary_min, primary_max = float(primary[0]), float(primary[1])
    ranges: List[Tuple[float, float, str]] = [(primary_min, primary_max, "primary")]

    if spec is None or spec is False:
        return ranges
    if spec is True:
        text = "default"
    else:
        text = str(spec).strip().lower() if isinstance(spec, str) else ""

    candidates: List[Tuple[float, float, str]] = []
    if isinstance(spec, str):
        if text in {"", "none", "off", "false", "0", "primary"}:
            return ranges
        if text in {"default", "auto", "on", "true", "1"}:
            candidates = [(-5.0, -1.0, "wide1"), (-6.0, 0.0, "wide2")]
        else:
            for i, item in enumerate(str(spec).split(","), start=1):
                item = item.strip()
                if not item:
                    continue
                if ":" not in item:
                    raise ValueError(f"Invalid adaptive logU range {item!r}; use min:max, e.g. -5:-1")
                a, b = item.split(":", 1)
                candidates.append((float(a), float(b), f"adaptive{i}"))
    elif isinstance(spec, Sequence):
        for i, item in enumerate(spec, start=1):
            if not isinstance(item, Sequence) or len(item) < 2:
                raise ValueError("adaptive_logu_high_ranges sequence entries must be (min, max[, label])")
            label = str(item[2]) if len(item) >= 3 else f"adaptive{i}"
            candidates.append((float(item[0]), float(item[1]), label))
    else:
        return ranges

    seen = {(round(primary_min, 12), round(primary_max, 12))}
    for a, b, label in candidates:
        a = float(a); b = float(b)
        if a >= b:
            raise ValueError(f"Invalid adaptive logU range {a}:{b}; min must be < max")
        key = (round(a, 12), round(b, 12))
        if key not in seen:
            ranges.append((a, b, str(label)))
            seen.add(key)
    return ranges


def _adaptive_nhigh_for_range(
    logu_min: float,
    logu_max: float,
    *,
    primary_min: float,
    primary_max: float,
    primary_nhigh: int,
    adaptive_nhigh: Optional[int] = None,
    is_primary: bool = False,
) -> int:
    """Choose a scan count that preserves the primary grid spacing."""
    if is_primary:
        return int(primary_nhigh)
    if adaptive_nhigh is not None:
        return int(adaptive_nhigh)
    primary_width = max(float(primary_max) - float(primary_min), 1.0e-12)
    primary_step = primary_width / max(int(primary_nhigh) - 1, 1)
    return max(3, int(round((float(logu_max) - float(logu_min)) / primary_step)) + 1)


def _adaptive_attempt_summary(tz: Mapping[str, object], label: str, lo: float, hi: float, nhigh: int, runtime_s: float) -> Dict[str, object]:
    return {
        "label": str(label),
        "logu_high_min": float(lo),
        "logu_high_max": float(hi),
        "n_high": int(nhigh),
        "available": bool(tz.get("available", False)) if isinstance(tz, Mapping) else False,
        "n_valid": tz.get("n_valid") if isinstance(tz, Mapping) else None,
        "reason": tz.get("reason") if isinstance(tz, Mapping) else None,
        "runtime_s": float(runtime_s),
    }


def _run_solution_resample_mc(
    *,
    teff: float,
    te: float,
    ne: float,
    o_plus: float,
    o_plusplus: float,
    he_plus: float,
    he_plusplus: float,
    teff_err: float,
    te_err: float,
    ne_err: float,
    o_plus_err: Optional[float],
    o_plusplus_err: Optional[float],
    he_plus_err: Optional[float],
    he_plusplus_err: Optional[float],
    solver_kwargs: Mapping[str, Any],
    elements: Sequence[str],
    nsample: int,
    calib_nsample: int,
    ci: float,
    seed: int,
    sample_distribution: str,
    mc_mode: str,
) -> Dict[str, Any]:
    rng = random.Random(seed)
    rows = []
    failures = []
    elems_out = list(dict.fromkeys(["O"] + [e for e in elements if e != "O"]))
    t0 = time.perf_counter()
    n_calib = int(calib_nsample if mc_mode == "solution_resample" else nsample)
    for i in range(n_calib):
        try:
            d_teff = _draw(rng, teff, teff_err, sample_distribution)
            d_te = _draw(rng, te, te_err, sample_distribution)
            d_ne = _draw(rng, ne, ne_err, sample_distribution)
            d_op = _draw(rng, o_plus, o_plus_err, sample_distribution)
            d_opp = _draw(rng, o_plusplus, o_plusplus_err, sample_distribution)
            d_hep = _draw(rng, he_plus, he_plus_err, sample_distribution)
            d_hepp = _draw(rng, he_plusplus, he_plusplus_err, sample_distribution)
            ro = d_opp / d_op
            rhe = d_hepp / d_hep if d_hep and d_hep > 0 else 0.0
            tz = _mc_ohe_family_only_solve(
                teff=float(d_teff), te=float(d_te), ne=float(d_ne),
                o_ratio=float(ro), he_plus=float(d_hep), he_plusplus=float(d_hepp),
                he_ratio=float(rhe), solver_kwargs=solver_kwargs,
            )
            icfs = _extract_family_icfs_from_tz(tz)
            row = {
                "sample": i,
                "teff": d_teff,
                "te": d_te,
                "ne": d_ne,
                "o_plus": d_op,
                "o_plusplus": d_opp,
                "o_ratio": ro,
                "he_plus": d_hep,
                "he_plusplus": d_hepp,
                "he_ratio": rhe,
                "logu_low": _extract_family_scalar_from_tz(tz, "logu_low"),
                "logu_high": _extract_family_scalar_from_tz(tz, "logu_high"),
                "weight_high": _extract_family_scalar_from_tz(tz, "weight_high"),
                "n_valid": tz.get("n_valid"),
            }
            missing = [elem for elem in elems_out if elem not in icfs or not math.isfinite(float(icfs[elem]))]
            if missing:
                reason = tz.get("reason") if isinstance(tz, Mapping) else None
                raise RuntimeError(
                    "no finite two-zone ICFs for elements " + ",".join(missing)
                    + (f"; solver reason: {reason}" if reason else "")
                )
            for elem in elems_out:
                # Keep the public/summary column name consistent with the CLI MC writers.
                # Older temporary rows used ICF_<elem>, but _summarize_mc_rows expects
                # lower-case icf_<elem>.  Store both for backward-compatible diagnostics.
                row[f"icf_{elem}"] = float(icfs[elem])
                row[f"ICF_{elem}"] = float(icfs[elem])
            rows.append(row)
        except Exception as exc:  # robust MC path
            failures.append({"sample": i, "error": str(exc)})
    calib_runtime = time.perf_counter() - t0
    if mc_mode == "direct":
        final_rows = rows
        resample_runtime = 0.0
    else:
        rng2 = random.Random(seed + 7919)
        t1 = time.perf_counter()
        final_rows = []
        if rows:
            for i in range(int(nsample)):
                src = dict(rng2.choice(rows))
                src["sample"] = i
                src["calibration_sample"] = src.get("sample")
                final_rows.append(src)
        resample_runtime = time.perf_counter() - t1
    summary = _summarize_mc_rows(final_rows, elems_out, ci=ci)
    summary.update({
        "mc_mode": mc_mode,
        "sample_distribution": sample_distribution,
        "n_calibration_requested": int(n_calib),
        "n_calibration_ok": len(rows),
        "n_calibration_failed": len(failures),
        "calibration_runtime_s": calib_runtime,
        "resample_runtime_s": resample_runtime,
        "runtime_s": calib_runtime + resample_runtime,
    })
    return {"summary": summary, "samples": final_rows, "failures": failures, "calibration": rows}




def _select_auto_teff_from_hybrid(hybrid_teff: Any) -> Tuple[float, str]:
    """Choose a finite positive Teff from a hybrid diagnostic result.

    ``calc_teff_hybrid`` can return useful split-line or initial flux-proxy
    temperature diagnostics even when its final status is a failed/incomplete
    two-zone solution.  Automatic Teff selection for ``calc_icfs(teff=None)``
    should therefore use the best finite diagnostic temperature instead of
    requiring ``hybrid_teff.teff`` to be finite.
    """

    def _finite_positive(value: Any) -> Optional[float]:
        try:
            x = float(value)
        except Exception:
            return None
        if math.isfinite(x) and x > 0.0:
            return x
        return None

    candidates: list[tuple[str, Any]] = [
        ("teff", getattr(hybrid_teff, "teff", math.nan)),
        ("teff_bb", getattr(hybrid_teff, "teff_bb", math.nan)),
        ("teff_initial", getattr(hybrid_teff, "teff_initial", math.nan)),
    ]
    line_result = getattr(hybrid_teff, "line_result", None)
    if line_result is not None:
        candidates.extend([
            ("line_result.teff_bb", getattr(line_result, "teff_bb", math.nan)),
            ("line_result.teff", getattr(line_result, "teff", math.nan)),
        ])

    for name, value in candidates:
        x = _finite_positive(value)
        if x is not None:
            return x, name

    split = _hybrid_geometric_mean((
        getattr(hybrid_teff, "teff_o3", math.nan),
        getattr(hybrid_teff, "teff_heii", math.nan),
    ))
    x = _finite_positive(split)
    if x is not None:
        return x, "split_teff_o3_heii"

    twozone_split = _hybrid_geometric_mean((
        getattr(hybrid_teff, "teff_o3_low", math.nan),
        getattr(hybrid_teff, "teff_heii_high", math.nan),
    ))
    x = _finite_positive(twozone_split)
    if x is not None:
        return x, "twozone_split_teff_o3_low_heii_high"

    for name in ("teff_o3", "teff_heii", "teff_o3_low", "teff_heii_high"):
        x = _finite_positive(getattr(hybrid_teff, name, math.nan))
        if x is not None:
            return x, name

    return math.nan, "none"

def _normalize_auto_teff_mode(mode: str) -> str:
    """Normalize automatic Teff mode names used by calc_icfs(teff=None)."""
    key = str(mode or "emission_proxy").strip().lower().replace("-", "_")
    aliases = {
        "emission_proxy": "emission_proxy",
        "line_proxy": "emission_proxy",
        "line_ratio_proxy": "emission_proxy",
        "abundance_proxy": "emission_proxy",
        "abundance_line_proxy": "emission_proxy",
        "emis": "emission_proxy",
        "emission": "emission_proxy",
        "twozone_ionic": "twozone_ionic",
        "two_zone_ionic": "twozone_ionic",
        "ionic_twozone": "twozone_ionic",
        "ionic_two_zone": "twozone_ionic",
        "ionic_ratio": "twozone_ionic",
        "ionic_ratios": "twozone_ionic",
        "ohe_twozone": "twozone_ionic",
        "ohe_two_zone": "twozone_ionic",
    }
    if key not in aliases:
        raise ValueError(
            "auto_teff_mode must be 'emission_proxy' or 'twozone_ionic' "
            f"(got {mode!r})"
        )
    return aliases[key]


def calc_icfs(
    *,
    teff: Optional[float] = None,
    te: Optional[float] = None,
    ne: Optional[float] = None,
    auto_teff_mode: str = "emission_proxy",
    o_plus: float,
    o_plusplus: float,
    he_plus: Optional[float] = None,
    he_plusplus: Optional[float] = None,
    teff_err: Optional[float] = None,
    te_err: Optional[float] = None,
    ne_err: Optional[float] = None,
    o_plus_err: Optional[float] = None,
    o_plusplus_err: Optional[float] = None,
    he_plus_err: Optional[float] = None,
    he_plusplus_err: Optional[float] = None,
    atomic_data_root: Optional[str | Path] = None,
    elements: Sequence[str] = DEFAULT_ELEMENTS,
    error_method: Optional[str] = None,
    nsample: int = 5000,
    calib_nsample: int = 200,
    ci: float = 68.0,
    seed: int = 12345,
    sample_distribution: str = "normal",
    mc_mode: str = "solution_resample",
    solver: str = "cpp",
    pie_cpp_lib: Optional[str | Path] = None,
    hheo_grid_size: int = 1001,
    two_zone_nhigh: int = 17,
    logu_high_min: float = -4.0,
    logu_high_max: float = -2.0,
    adaptive_logu_high_ranges: object = "default",
    adaptive_nhigh: Optional[int] = None,
    charge_exchange: bool = False,
    h_neutral_fraction: float = 0.0,
    h_ionized_fraction: float = 1.0,
    he_neutral_fraction: float = 0.0,
    validity_mode: str = "classical",
    ro_limits: str | Mapping[str, Tuple[float, float]] = "default",
    rhe_limits: Tuple[float, float] = (0.02040816326530612, 19.0),
    return_ion_fractions: bool = False,
    return_samples: bool = False,
    return_diagnostics: bool = True,
    mc_reuse_rate_grid_cache: bool = True,
    cl_recomb_mode: str = "current",
    cl_chianti_root: Optional[str | Path] = None,
    badnell_data_root: Optional[str | Path] = None,
    cl_photo_mode: str = "verner",
    cl_photo_root: Optional[str | Path] = None,
) -> PieIcfPublicResult:
    """Compute PIE ionization correction factors from O and He constraints.

    This is the main public API for abundance work.  It uses the observed
    ``O+/H+``, ``O++/H+``, ``He+/H+``, and ``He++/H+`` abundances to solve a
    two-zone photoionization-equilibrium model and then returns final
    validity-filtered ICFs for the requested elements.

    Parameters
    ----------
    teff, te, ne:
        Central-star effective temperature, electron temperature, and electron
        density.  The current radiation field is a blackbody parameterized by
        ``teff``.  If ``teff`` is omitted, it is estimated once with :func:`calc_teff_hybrid`
        before the two-zone ICF solve.  The automatic estimate is controlled by
        ``auto_teff_mode``.  The default ``"emission_proxy"`` predicts
        [O III]5007/Hbeta and, when available, He II4686/Hbeta from ``O++/H+``
        and ``He++/H+`` at the supplied ``te`` and ``ne``.  The alternative
        ``"twozone_ionic"`` passes the full O+/O++/He+/He++ ionic set to
        :func:`calc_teff_hybrid`, allowing its two-zone ionic-logU fallback to
        select Teff from the O++/O+ and He++/He+ constraints.  In both modes,
        the full O+/O++/He+/He++ constraints are then used for the PIE ICF
        solve.  If ``te`` is omitted, a typical nebular value of ``10000 K`` is
        used.  ``ne`` is still required because the PIE and emissivity
        calculations need the density scale; no hidden default density is
        assumed.
    o_plus, o_plusplus:
        Observed ionic abundances ``O+/H+`` and ``O++/H+``.
    he_plus, he_plusplus:
        Observed ionic abundances ``He+/H+`` and ``He++/H+``.  ``he_plusplus``
        may be omitted or set to zero for low-excitation nebulae.
    *_err:
        Optional one-sigma uncertainties used when ``error_method="mc"``.
        With ``sample_distribution="normal"``, the values are Gaussian sigma
        values.  With ``sample_distribution="uniform"``, they are interpreted
        as half-widths of flat ranges.
    atomic_data_root:
        Root directory containing the atomic rate-fit data.  The expected
        project layout includes collisional ionization, recombination,
        dielectronic recombination, and Verner photoionization tables.
    elements:
        Elements for which ICFs are returned.  The default is
        ``("O", "N", "Ne", "S", "Cl", "Ar")``.
    error_method:
        ``None`` for a deterministic calculation or ``"mc"`` for Monte Carlo
        uncertainty propagation.
    mc_mode:
        Monte Carlo propagation mode.  ``"solution_resample"`` first solves a
        calibration set of two-zone solutions and then bootstraps those solved
        solutions for fast uncertainty propagation.  ``"direct"`` reruns the
        full two-zone solve for every sample.
    logu_high_min, logu_high_max, adaptive_logu_high_ranges:
        High-zone ionization-parameter scan controls.  The primary scan uses
        ``logu_high_min`` to ``logu_high_max``.  By default, adaptive fallback
        scans also try ``-5:-1`` and ``-6:0`` only if the primary scan finds no
        valid O/He family.  This preserves the historical PB 6 solution while
        recovering high-excitation catalog objects such as M 3-30.  Set
        ``adaptive_logu_high_ranges="none"`` to force the primary range only.
    nsample, calib_nsample, ci, seed:
        Number of final MC samples, number of calibration samples for
        ``solution_resample``, central confidence interval percentage, and
        random seed.
    solver:
        ``"cpp"`` to use the optional compiled backend when available, or
        ``"python"`` for the pure-Python reference path.
    return_ion_fractions:
        If ``True``, include low-zone, high-zone, and mixed two-zone ion
        fractions in the returned object.  The default is ``False`` because many
        abundance workflows need only ICFs.

    Returns
    -------
    PieIcfPublicResult
        Result object containing final ICFs, the representative two-zone
        solution, validity flags, optional ion fractions, and optional MC
        timing/sample information.

    Notes
    -----
    The reported values are final, validity-filtered ICFs.  For very low or
    very high ionization cases outside the adopted ``R_O``/``R_He`` validity
    domain, the returned ICF is the configured fallback value rather than the
    raw unstable PIE solver value.
    """
    if he_plus is None:
        raise ValueError("he_plus is required for calc_icfs")
    if he_plusplus is None:
        he_plusplus = 0.0
    if te is None:
        te = 10000.0
    if ne is None:
        raise ValueError("ne is required for calc_icfs; no default density is assumed")
    auto_teff_diagnostics: Dict[str, Any] = {}
    auto_teff_mode_norm = _normalize_auto_teff_mode(auto_teff_mode)
    if teff is None:
        # Estimate Teff with one of two explicit modes.
        #
        # emission_proxy (default): predict [O III]5007/Hbeta and, when
        # available, He II4686/Hbeta from O++/H+, He++/H+, Te, and ne.  Do not
        # pass O+ or He+ into calc_teff_hybrid, so it cannot promote the
        # two-zone ionic-logU fallback.  This matches the all-object hybrid
        # benchmark.
        #
        # twozone_ionic: pass the full O+/O++/He+/He++ set to calc_teff_hybrid,
        # allowing it to use O++/O+ and He++/He+ constraints if the emission
        # proxy is incomplete.
        hybrid_kwargs = dict(
            te=float(te),
            ne=float(ne),
            o_plusplus=float(o_plusplus),
            he_plusplus=float(he_plusplus) if he_plusplus is not None else None,
            solver=solver if str(solver).lower() in {"python", "cpp", "auto"} else "auto",
            atomic_data_root=atomic_data_root,
            pie_cpp_lib=pie_cpp_lib,
        )
        if auto_teff_mode_norm == "twozone_ionic":
            hybrid_kwargs.update(
                o_plus=float(o_plus),
                he_plus=float(he_plus) if he_plus is not None else None,
            )
        hybrid_teff = calc_teff_hybrid(**hybrid_kwargs)
        teff_candidate, teff_candidate_source = _select_auto_teff_from_hybrid(hybrid_teff)
        if not (math.isfinite(float(teff_candidate)) and float(teff_candidate) > 0.0):
            raise ValueError(
                "teff was not provided and calc_teff_hybrid could not derive a finite positive Teff "
                f"(status={getattr(hybrid_teff, 'status', '')!r})"
            )
        teff = float(teff_candidate)
        auto_teff_diagnostics = {
            "teff_auto_estimated": True,
            "teff_source": "calc_teff_hybrid",
            "auto_teff_mode": auto_teff_mode_norm,
            "teff_candidate_source": teff_candidate_source,
            "teff": float(teff),
            "status": str(getattr(hybrid_teff, "status", "")),
            "success": bool(getattr(hybrid_teff, "success", False)),
            "logu": float(getattr(hybrid_teff, "logu", math.nan)),
            "logu_low": float(getattr(hybrid_teff, "logu_low", math.nan)),
            "logu_high": float(getattr(hybrid_teff, "logu_high", math.nan)),
            "weight_high": float(getattr(hybrid_teff, "weight_high", math.nan)),
            "teff_o3": float(getattr(hybrid_teff, "teff_o3", math.nan)),
            "teff_heii": float(getattr(hybrid_teff, "teff_heii", math.nan)),
            "teff_initial": float(getattr(hybrid_teff, "teff_initial", math.nan)),
        }
    elements = tuple(_canonical_element(e) for e in elements)
    ro = float(o_plusplus) / float(o_plus)
    rhe = float(he_plusplus) / float(he_plus) if he_plus and he_plus > 0 else 0.0

    kwargs = _solver_kwargs(
        atomic_data_root=atomic_data_root,
        elements=elements,
        solver=solver,
        pie_cpp_lib=pie_cpp_lib,
        hheo_grid_size=hheo_grid_size,
        two_zone_nhigh=two_zone_nhigh,
        logu_high_min=logu_high_min,
        logu_high_max=logu_high_max,
        adaptive_logu_high_ranges=adaptive_logu_high_ranges,
        adaptive_nhigh=adaptive_nhigh,
        charge_exchange=charge_exchange,
        h_neutral_fraction=h_neutral_fraction,
        h_ionized_fraction=h_ionized_fraction,
        he_neutral_fraction=he_neutral_fraction,
        cl_recomb_mode=cl_recomb_mode,
        cl_chianti_root=cl_chianti_root,
        badnell_data_root=badnell_data_root,
        cl_photo_mode=cl_photo_mode,
        cl_photo_root=cl_photo_root,
        mc_reuse_rate_grid_cache=bool(mc_reuse_rate_grid_cache),
    )

    if error_method is None:
        ranges = _parse_adaptive_logu_high_ranges(adaptive_logu_high_ranges, (logu_high_min, logu_high_max))
        attempts: List[Dict[str, object]] = []
        res = None
        tz: Dict[str, object] = {}
        for irange, (lo, hi, label) in enumerate(ranges):
            nhigh = _adaptive_nhigh_for_range(
                lo, hi, primary_min=logu_high_min, primary_max=logu_high_max,
                primary_nhigh=two_zone_nhigh, adaptive_nhigh=adaptive_nhigh,
                is_primary=(irange == 0),
            )
            t0 = time.perf_counter()
            res_try = pie_icf_from_oxygen(
                teff=float(teff), te=float(te), ne=float(ne),
                o_plus=float(o_plus), o_plusplus=float(o_plusplus),
                he_plus=float(he_plus), he_plusplus=float(he_plusplus),
                atomic_data_root=atomic_data_root,
                elements=[e for e in elements if e != "O"],
                two_zone_mode="solve_o_he_family",
                compute_auxiliary=False,
                pie_backend=kwargs["pie_backend"],
                family_backend=kwargs["family_backend"],
                pie_cpp_lib=pie_cpp_lib,
                hheo_grid_size=hheo_grid_size,
                two_zone_nhigh=nhigh,
                two_zone_logu_high_min=lo,
                two_zone_logu_high_max=hi,
                include_charge_exchange=charge_exchange,
                h_neutral_fraction=h_neutral_fraction,
                h_ionized_fraction=h_ionized_fraction,
                he_neutral=he_neutral_fraction,
                cl_recomb_mode=cl_recomb_mode,
                cl_chianti_root=cl_chianti_root,
                badnell_data_root=badnell_data_root,
                cl_photo_mode=cl_photo_mode,
                cl_photo_root=cl_photo_root,
            )
            tz_try = res_try.two_zone_model or {}
            attempts.append(_adaptive_attempt_summary(tz_try, label, lo, hi, nhigh, time.perf_counter() - t0))
            res = res_try
            tz = dict(tz_try)
            if tz_try.get("available", False):
                tz["adaptive_attempts"] = attempts
                tz["adaptive_range_label"] = label
                tz["adaptive_logu_high_min"] = float(lo)
                tz["adaptive_logu_high_max"] = float(hi)
                tz["adaptive_nhigh"] = int(nhigh)
                break
        if res is not None and isinstance(res.two_zone_model, dict):
            res.two_zone_model.update(tz)
        raw_icfs = _extract_family_icfs_from_tz(tz)
        final_icfs, validity = _apply_validity(raw_icfs, ro=ro, rhe=rhe, validity_mode=validity_mode, ro_limits=ro_limits, rhe_limits=rhe_limits)
        diagnostics = {"raw_icf": raw_icfs, "solver_result": result_to_dict(res)} if return_diagnostics else {}
        if return_diagnostics and auto_teff_diagnostics:
            diagnostics["auto_teff"] = auto_teff_diagnostics
        ion_fracs = None
        if return_ion_fractions and tz:
            ion_fracs = {
                "low_zone": tz.get("low_zone_fractions", {}),
                "high_zone": tz.get("high_zone_fractions", {}),
                "mixed": tz.get("mixed_fractions", tz.get("fractions", {})),
            }
        return PieIcfPublicResult(
            icf=_make_icf_values(final_icfs),
            two_zone=_two_zone_from_dict(tz),
            validity=validity,
            diagnostics=diagnostics,
            ion_fractions=ion_fracs,
        )

    if str(error_method).lower() != "mc":
        raise ValueError("error_method must be None or 'mc'")
    if mc_mode == "family_resample":
        mc_mode = "solution_resample"
    if mc_mode not in {"direct", "solution_resample"}:
        raise ValueError("mc_mode must be 'direct' or 'solution_resample'")
    if sample_distribution not in {"normal", "uniform"}:
        raise ValueError("sample_distribution must be 'normal' or 'uniform'")

    mc = _run_solution_resample_mc(
        teff=float(teff), te=float(te), ne=float(ne),
        o_plus=float(o_plus), o_plusplus=float(o_plusplus),
        he_plus=float(he_plus), he_plusplus=float(he_plusplus),
        teff_err=float(teff_err or 0.0), te_err=float(te_err or 0.0), ne_err=float(ne_err or 0.0),
        o_plus_err=o_plus_err, o_plusplus_err=o_plusplus_err,
        he_plus_err=he_plus_err, he_plusplus_err=he_plusplus_err,
        solver_kwargs=kwargs,
        elements=elements,
        nsample=int(nsample), calib_nsample=int(calib_nsample), ci=float(ci), seed=int(seed),
        sample_distribution=sample_distribution, mc_mode=mc_mode,
    )
    # Apply validity to MC summaries by element.  If invalid, replace the full
    # MC value by the deterministic classical fallback for this object.
    icf_values: Dict[str, IcfValue] = {}
    validity: Dict[str, ValidityInfo] = {}
    for elem, s in (mc["summary"].get("elements") or {}).items():
        med = float(s.get("median"))
        final, valinfo = _apply_validity({elem: med}, ro=ro, rhe=rhe, validity_mode=validity_mode, ro_limits=ro_limits, rhe_limits=rhe_limits)
        vi = valinfo[elem]
        validity[elem] = vi
        if vi.eligible:
            icf_values[elem] = IcfValue(median=med, lower=float(s.get("ci_low")), upper=float(s.get("ci_high")), ci=float(ci), n=int(s.get("n", 0)))
        else:
            fb = final[elem]
            icf_values[elem] = IcfValue(median=fb, lower=fb, upper=fb, ci=float(ci), n=int(s.get("n", 0)))

    # Representative two-zone from first accepted calibration row.
    tz = TwoZoneSolution()
    cal = mc.get("calibration") or []
    if cal:
        first = cal[0]
        tz = TwoZoneSolution(
            logu_low=float(first.get("logu_low")) if first.get("logu_low") is not None else None,
            logu_high=float(first.get("logu_high")) if first.get("logu_high") is not None else None,
            weight_high=float(first.get("weight_high")) if first.get("weight_high") is not None else None,
            weight_low=None,
            n_valid=int(first.get("n_valid") or 0),
            mode="solve_o_he_family",
        )
    diagnostics = mc if return_diagnostics else {}
    if return_diagnostics and auto_teff_diagnostics:
        diagnostics["auto_teff"] = auto_teff_diagnostics
    return PieIcfPublicResult(
        icf=icf_values,
        two_zone=tz,
        validity=validity,
        diagnostics=diagnostics,
        samples=mc.get("samples") if return_samples else None,
        timing={k: v for k, v in mc.get("summary", {}).items() if "runtime" in k or "time" in k},
    )



def _clip_to_bounds(x: Sequence[float], bounds: Tuple[Sequence[float], Sequence[float]]) -> List[float]:
    lo, hi = bounds
    return [min(max(float(v), float(a)), float(b)) for v, a, b in zip(x, lo, hi)]


def _safe_fraction_logit10(f: float, eps: float = 1.0e-12) -> float:
    """Return log10[f/(1-f)] with small endpoint clipping."""
    ff = min(max(float(f), eps), 1.0 - eps)
    return math.log10(ff / (1.0 - ff))


def _finite_objective_from_residual(r: Sequence[float]) -> float:
    total = 0.0
    for val in r:
        if not math.isfinite(float(val)):
            return 1.0e100
        total += float(val) * float(val)
    return total


def _pattern_search_two_var(
    residual_func: Callable[[Sequence[float]], Sequence[float]],
    starts: Sequence[Sequence[float]],
    bounds: Tuple[Sequence[float], Sequence[float]],
    *,
    initial_steps: Tuple[float, float] = (0.08, 0.25),
    min_steps: Tuple[float, float] = (2.0e-4, 2.0e-4),
    max_nfev: int = 300,
) -> Tuple[List[float], Tuple[float, float], float, int, str]:
    """Small dependency-free bounded pattern search for two variables.

    This is only a fallback when SciPy is not available.  It is intentionally
    conservative and works in log10(Teff), log10(U), where the problem is smooth
    enough for coordinate steps to converge to a useful local minimum.
    """
    nfev = 0
    best_x: Optional[List[float]] = None
    best_r: Tuple[float, float] = (math.inf, math.inf)
    best_cost = math.inf

    for start in starts:
        x = _clip_to_bounds(start, bounds)
        r0 = tuple(float(v) for v in residual_func(x))
        nfev += 1
        cost = _finite_objective_from_residual(r0)
        steps = [float(initial_steps[0]), float(initial_steps[1])]

        improved = True
        while nfev < max_nfev and (steps[0] > min_steps[0] or steps[1] > min_steps[1]):
            improved = False
            for j in (0, 1):
                for sign in (1.0, -1.0):
                    xt = list(x)
                    xt[j] += sign * steps[j]
                    xt = _clip_to_bounds(xt, bounds)
                    rt = tuple(float(v) for v in residual_func(xt))
                    nfev += 1
                    ct = _finite_objective_from_residual(rt)
                    if ct < cost:
                        x, r0, cost = xt, rt, ct
                        improved = True
                    if nfev >= max_nfev:
                        break
                if nfev >= max_nfev:
                    break
            if not improved:
                steps[0] *= 0.5
                steps[1] *= 0.5
        if cost < best_cost:
            best_x, best_r, best_cost = list(x), tuple(float(v) for v in r0), float(cost)

    if best_x is None:
        best_x = _clip_to_bounds(starts[0], bounds)
        best_r = tuple(float(v) for v in residual_func(best_x))
        best_cost = _finite_objective_from_residual(best_r)
        nfev += 1
    return best_x, best_r, best_cost, nfev, "pattern_search"


def _solve_bounded_two_var(
    residual_func: Callable[[Sequence[float]], Sequence[float]],
    starts: Sequence[Sequence[float]],
    bounds: Tuple[Sequence[float], Sequence[float]],
    *,
    max_nfev: int = 250,
) -> Tuple[List[float], Tuple[float, float], float, int, str, bool, str]:
    """Solve a bounded two-variable least-squares problem.

    Uses :func:`scipy.optimize.least_squares` when SciPy is installed and falls
    back to a small bounded pattern search otherwise.  The helper is kept local
    to this module so the public package does not need a hard SciPy dependency.
    """
    best_x: Optional[List[float]] = None
    best_r: Tuple[float, float] = (math.inf, math.inf)
    best_cost = math.inf
    best_nfev = 0
    method = "pattern_search"
    messages: List[str] = []

    try:
        from scipy.optimize import least_squares  # type: ignore
    except Exception as exc:  # pragma: no cover - exercised only without SciPy
        x, r, cost, nfev, method = _pattern_search_two_var(
            residual_func, starts, bounds, max_nfev=max_nfev
        )
        return x, r, cost, nfev, method, cost < 1.0e-4, f"SciPy unavailable; used fallback pattern search ({exc})"

    lo, hi = bounds
    for start in starts:
        x0 = _clip_to_bounds(start, bounds)
        try:
            sol = least_squares(
                lambda xx: list(residual_func(xx)),
                x0,
                bounds=(list(lo), list(hi)),
                xtol=1.0e-7,
                ftol=1.0e-7,
                gtol=1.0e-7,
                max_nfev=max(20, int(max_nfev // max(1, len(starts)))),
            )
            r = tuple(float(v) for v in residual_func(sol.x))
            cost = _finite_objective_from_residual(r)
            nfev = int(getattr(sol, "nfev", 0)) + 1
            messages.append(str(getattr(sol, "message", "")))
            if cost < best_cost:
                best_x = [float(sol.x[0]), float(sol.x[1])]
                best_r = r
                best_cost = float(cost)
                best_nfev = nfev
                method = "scipy.least_squares"
        except Exception as exc:
            messages.append(f"least_squares start {x0} failed: {exc}")

    if best_x is None:
        x, r, cost, nfev, method = _pattern_search_two_var(
            residual_func, starts, bounds, max_nfev=max_nfev
        )
        return x, r, cost, nfev, method, cost < 1.0e-4, "SciPy attempts failed; used fallback pattern search"

    return best_x, best_r, best_cost, best_nfev, method, best_cost < 1.0e-4, "; ".join(m for m in messages if m)



def _resolve_o3_he2_line_ratios(
    *,
    hbeta: Optional[float],
    oiii_5007: Optional[float],
    heii_4686: Optional[float],
    oiii_hbeta: Optional[float],
    heii4686_hbeta: Optional[float],
) -> Tuple[float, float]:
    """Normalize either absolute Hbeta-scale fluxes or direct ratios.

    ``He II`` is optional for the flux-proxy PIE estimator.  When no He II
    flux or ratio is supplied, the returned He II/Hbeta ratio is zero and the
    downstream proxy runs in its OIII-only branch.
    """
    if oiii_hbeta is None:
        if hbeta is None or oiii_5007 is None:
            raise ValueError("supply either oiii_hbeta or both hbeta and oiii_5007")
        if float(hbeta) <= 0.0:
            raise ValueError("hbeta must be positive")
        oiii_hbeta = float(oiii_5007) / float(hbeta)
    if heii4686_hbeta is None:
        if heii_4686 is None:
            heii4686_hbeta = 0.0
        else:
            if hbeta is None:
                raise ValueError("supply hbeta with heii_4686, or supply heii4686_hbeta directly")
            if float(hbeta) <= 0.0:
                raise ValueError("hbeta must be positive")
            heii4686_hbeta = float(heii_4686) / float(hbeta)
    ro = float(oiii_hbeta)
    rhe = float(heii4686_hbeta)
    if ro <= 0.0 or not math.isfinite(ro):
        raise ValueError("observed [O III]/Hbeta ratio must be finite and positive")
    if rhe < 0.0 or not math.isfinite(rhe):
        raise ValueError("observed He II/Hbeta ratio must be finite and non-negative")
    return ro, rhe


def _resolve_o3_he2_emissivities(
    *,
    te: float,
    ne: float,
    eps_hbeta: Optional[float] = None,
    eps_oiii_5007: Optional[float] = None,
    eps_heii_4686: Optional[float] = None,
    chianti_root: Optional[str | Path] = None,
    pop_solver: Optional[str] = None,
    oiii_level_num: int = 5,
) -> Tuple[float, float, float, Dict[str, Any]]:
    """Return emissivity coefficients for Hbeta, [O III] 5007, and He II 4686.

    The optional emissivity arguments are useful for tests, sensitivity studies,
    or callers that have already computed emissivities.  If an emissivity is not
    supplied, the routine calls the package recombination and CHIANTI CEL
    helpers using the current configured data roots.
    """
    info: Dict[str, Any] = {}
    if eps_hbeta is None:
        from . import rc as _rc
        eps_hbeta = float(_rc.calc_emiss_h_beta(float(te), float(ne)))
        info["eps_hbeta_source"] = "rc.calc_emiss_h_beta"
    else:
        eps_hbeta = float(eps_hbeta)
        info["eps_hbeta_source"] = "user"
    if eps_heii_4686 is None:
        from . import rc as _rc
        eps_heii_4686 = float(_rc.calc_emiss_he_ii_rl(float(te), float(ne), wavelength=4686.0))
        info["eps_heii_4686_source"] = "rc.calc_emiss_he_ii_rl"
    else:
        eps_heii_4686 = float(eps_heii_4686)
        info["eps_heii_4686_source"] = "user"
    if eps_oiii_5007 is None:
        from . import emissivity as _emissivity
        eps_oiii_5007 = float(_emissivity.calc_emissivity(
            "o_iii",
            temperature=float(te),
            density=float(ne),
            wave=5007.0,
            root=str(chianti_root) if chianti_root is not None else None,
            pop_solver=pop_solver,
            level_num=int(oiii_level_num),
        ))
        info["eps_oiii_5007_source"] = "emissivity.calc_emissivity('o_iii', wave=5007)"
    else:
        eps_oiii_5007 = float(eps_oiii_5007)
        info["eps_oiii_5007_source"] = "user"
    if eps_hbeta <= 0.0 or eps_oiii_5007 <= 0.0 or eps_heii_4686 <= 0.0:
        raise ValueError("line emissivity coefficients must be positive")
    return eps_hbeta, eps_oiii_5007, eps_heii_4686, info


@dataclass
class PieLineRatiosFromIonsResult:
    """Line ratios predicted from ionic abundances and emissivities.

    The returned ratios are relative to Hbeta and are useful as an internal
    bridge between ionic-abundance constraints and the flux-proxy Teff
    estimator.  ``oiii_5007`` and ``heii_4686`` are on the caller's Hbeta
    normalization, usually Hbeta=100.  ``he_plusplus`` may be omitted; in that
    case the He II ratio is reported as zero and the Teff proxy can run in its
    OIII-only branch.
    """

    oiii_5007_hbeta: float = math.nan
    heii4686_hbeta: float = math.nan
    oiii_5007: float = math.nan
    heii_4686: float = math.nan
    hbeta: float = 100.0
    eps_hbeta: float = math.nan
    eps_oiii_5007: float = math.nan
    eps_heii_4686: float = math.nan
    o_plusplus: float = math.nan
    he_plusplus: float = math.nan
    te: float = math.nan
    ne: float = math.nan
    diagnostics: Dict[str, Any] = field(default_factory=dict)


def calc_line_ratios_from_ions(
    *,
    te: float,
    ne: float,
    o_plusplus: float,
    he_plusplus: Optional[float] = None,
    hbeta: float = 100.0,
    chianti_root: Optional[str | Path] = None,
    pop_solver: Optional[str] = None,
    eps_hbeta: Optional[float] = None,
    eps_oiii_5007: Optional[float] = None,
    eps_heii_4686: Optional[float] = None,
    oiii_level_num: int = 5,
) -> PieLineRatiosFromIonsResult:
    """Predict [O III]5007/Hbeta and He II4686/Hbeta from ionic abundances.

    Parameters are ionic abundances relative to H+, i.e. ``o_plusplus`` is
    O++/H+ and ``he_plusplus`` is He++/H+ when available.  The calculation uses
    the standard emissivity relation

    ``I(line)/I(Hbeta) = ion/H+ * eps(line) / eps(Hbeta)``.

    If ``he_plusplus`` is omitted, only the [O III] 5007/Hbeta ratio is
    predicted; the He II ratio is returned as zero.
    """
    eps_hb, eps_o3, eps_he2, info = _resolve_o3_he2_emissivities(
        te=float(te),
        ne=float(ne),
        eps_hbeta=eps_hbeta,
        eps_oiii_5007=eps_oiii_5007,
        eps_heii_4686=eps_heii_4686,
        chianti_root=chianti_root,
        pop_solver=pop_solver,
        oiii_level_num=int(oiii_level_num),
    )
    ro = float(o_plusplus) * float(eps_o3) / float(eps_hb)
    he2_value = None if he_plusplus is None else float(he_plusplus)
    rhe = 0.0 if he2_value is None else he2_value * float(eps_he2) / float(eps_hb)
    return PieLineRatiosFromIonsResult(
        oiii_5007_hbeta=float(ro),
        heii4686_hbeta=float(rhe),
        oiii_5007=float(hbeta) * float(ro),
        heii_4686=float(hbeta) * float(rhe),
        hbeta=float(hbeta),
        eps_hbeta=float(eps_hb),
        eps_oiii_5007=float(eps_o3),
        eps_heii_4686=float(eps_he2),
        o_plusplus=float(o_plusplus),
        he_plusplus=float(he2_value) if he2_value is not None else math.nan,
        te=float(te),
        ne=float(ne),
        diagnostics={"emissivity_info": info},
    )


def solve_teff_logu_from_o3_he2_lines(
    *,
    te: float,
    ne: float,
    hbeta: Optional[float] = None,
    oiii_5007: Optional[float] = None,
    heii_4686: Optional[float] = None,
    oiii_hbeta: Optional[float] = None,
    heii4686_hbeta: Optional[float] = None,
    o_h: Optional[float] = 4.9e-4,
    he_h: Optional[float] = 0.10,
    o_plus: Optional[float] = None,
    o_plusplus: Optional[float] = None,
    he_plus: Optional[float] = None,
    he_plusplus: Optional[float] = None,
    abundance_mode: str = "fixed",
    auto_f_o2_target: float = 0.60,
    auto_f_he2_target: float = 0.50,
    sed: str = "blackbody",
    teff_guess: float = 200000.0,
    logu_guess: float = -2.5,
    teff_bounds: Tuple[float, float] = (30000.0, 600000.0),
    logu_bounds: Tuple[float, float] = (-6.0, 0.0),
    n_h: Optional[float] = None,
    atomic_data_root: Optional[str | Path] = None,
    chianti_root: Optional[str | Path] = None,
    pop_solver: Optional[str] = None,
    eps_hbeta: Optional[float] = None,
    eps_oiii_5007: Optional[float] = None,
    eps_heii_4686: Optional[float] = None,
    solver: str = "auto",
    pie_cpp_lib: Optional[str | Path] = None,
    charge_exchange: bool = False,
    h_neutral_fraction: float = 0.0,
    h_ionized_fraction: float = 1.0,
    he_neutral_fraction: float = 0.0,
    missing_rr_mode: str = "nearest_lower",
    max_nfev: int = 300,
    n_energy: int = 900,
    tol: float = 1.0e-3,
) -> TeffLogULineRatioSolution:
    """Solve one-zone PIE ``Teff`` and ``logU`` from [O III]/Hbeta and He II/Hbeta.

    This is the direct DM90-like emission-line inverse problem.  It is separate
    from :func:`solve_teff_logu_from_o_he` and
    :func:`solve_teff_logu_twozone_from_o_he`, which use O/He ionic abundances
    and therefore answer a different diagnostic question.

    The modeled ratios are

    ``[O III] 5007 / Hbeta = (O/H) * f(O++) * eps_5007 / eps_Hbeta``

    and

    ``He II 4686 / Hbeta = (He/H) * f(He++) * eps_4686 / eps_Hbeta``.

    The ionic fractions are computed by the same one-zone blackbody PIE
    machinery as :func:`calc_ion_fractions`; line emissivities come from the
    package recombination/CEL helpers unless explicitly supplied by the caller.

    If ``abundance_mode="ionic_icf"``, the routine uses supplied ionic
    abundances to derive ``He/H = He+ + He++`` and the classical oxygen ICF
    ``O/H = (O+ + O++) * (He/He+)**(2/3)`` before solving the line-ratio
    inverse problem.  The legacy ``abundance_mode="auto"`` mode is retained as
    a diagnostic target-fraction normalization, but it should not be used as a
    physical abundance benchmark.

    The returned temperature is a blackbody-equivalent PIE temperature, not the
    empirical DM90 polynomial temperature itself.
    """
    if sed != "blackbody":
        raise NotImplementedError("solve_teff_logu_from_o3_he2_lines currently supports only sed='blackbody'")
    if te <= 0.0 or ne <= 0.0:
        raise ValueError("te and ne must be positive")
    abundance_mode_norm = str(abundance_mode or "fixed").lower()
    if abundance_mode_norm not in ("fixed", "auto", "target_fraction", "ionic_icf"):
        raise ValueError("abundance_mode must be 'fixed', 'ionic_icf', or diagnostic 'auto'/'target_fraction'")
    if abundance_mode_norm == "target_fraction":
        abundance_mode_norm = "auto"
    if auto_f_o2_target <= 0.0 or auto_f_o2_target > 1.0:
        raise ValueError("auto_f_o2_target must be in (0, 1]")
    if auto_f_he2_target <= 0.0 or auto_f_he2_target > 1.0:
        raise ValueError("auto_f_he2_target must be in (0, 1]")
    abundance_source = str(abundance_mode_norm)
    if abundance_mode_norm == "ionic_icf":
        required_names = {
            "o_plus": o_plus,
            "o_plusplus": o_plusplus,
            "he_plus": he_plus,
            "he_plusplus": he_plusplus,
        }
        for _name, _val in required_names.items():
            if _val is None or not math.isfinite(float(_val)) or float(_val) < 0.0:
                raise ValueError(f"{_name} must be a finite non-negative value in ionic_icf abundance mode")
        if float(he_plus) <= 0.0:
            raise ValueError("he_plus must be positive in ionic_icf abundance mode")
        he_h = float(he_plus) + float(he_plusplus)
        if he_h <= 0.0:
            raise ValueError("He+ + He++ must be positive in ionic_icf abundance mode")
        o_h = (float(o_plus) + float(o_plusplus)) * (he_h / float(he_plus)) ** (2.0 / 3.0)
        abundance_source = "ionic_sum_he_classical_o_icf"
    if abundance_mode_norm == "fixed" and (o_h is None or he_h is None):
        abundance_mode_norm = "auto"
        abundance_source = "target_fraction_auto"
    if abundance_mode_norm == "fixed" and (float(o_h) <= 0.0 or float(he_h) <= 0.0):
        raise ValueError("o_h and he_h must be positive in fixed abundance mode")
    if teff_bounds[0] <= 0.0 or teff_bounds[1] <= teff_bounds[0]:
        raise ValueError("teff_bounds must be positive and increasing")
    if logu_bounds[1] <= logu_bounds[0]:
        raise ValueError("logu_bounds must be increasing")

    obs_oiii_hb, obs_heii_hb = _resolve_o3_he2_line_ratios(
        hbeta=hbeta,
        oiii_5007=oiii_5007,
        heii_4686=heii_4686,
        oiii_hbeta=oiii_hbeta,
        heii4686_hbeta=heii4686_hbeta,
    )
    eps_hb, eps_o3, eps_he2, emiss_info = _resolve_o3_he2_emissivities(
        te=float(te),
        ne=float(ne),
        eps_hbeta=eps_hbeta,
        eps_oiii_5007=eps_oiii_5007,
        eps_heii_4686=eps_heii_4686,
        chianti_root=chianti_root,
        pop_solver=pop_solver,
    )
    # Required ionic abundances if the observed line ratios are interpreted
    # with the package public abundance/emissivity APIs.  For [O III] we prefer
    # diagnostics.calc_abundance(), which is the public CEL/Hbeta abundance
    # interface used elsewhere in chianti-tools.  If the caller supplied custom
    # emissivity overrides, or if the public call is unavailable, we fall back
    # to the equivalent emissivity-ratio expression.  For He II we use the
    # resolved Hbeta and He II recombination emissivities.
    try:
        if eps_hbeta is None and eps_oiii_5007 is None:
            from . import diagnostics as _diagnostics
            o_h_min_required = float(_diagnostics.calc_abundance(
                "o_iii",
                temperature=float(te),
                density=float(ne),
                line_flux=float(obs_oiii_hb) * 100.0,
                hbeta_flux=100.0,
                wave="5007",
                level_num=5,
                root=str(chianti_root) if chianti_root is not None else None,
                pop_solver=pop_solver,
            ))
            emiss_info["o2_required_abundance_source"] = "diagnostics.calc_abundance('o_iii', wave='5007')"
        else:
            raise RuntimeError("custom emissivity overrides supplied")
    except Exception as _exc:
        o_h_min_required = obs_oiii_hb * eps_hb / eps_o3
        emiss_info["o2_required_abundance_source"] = "emissivity_ratio_fallback"
        emiss_info["o2_required_abundance_fallback_reason"] = str(_exc)
    he_h_min_required = obs_heii_hb * eps_hb / eps_he2
    emiss_info["he2_required_abundance_source"] = "rc.calc_emiss_he_ii_rl / Hbeta emissivity"
    o_h_was_auto = bool(abundance_mode_norm == "auto" and o_h is None)
    he_h_was_auto = bool(abundance_mode_norm == "auto" and he_h is None)
    if abundance_mode_norm == "auto":
        abundance_source = "target_fraction_auto"
        if o_h is None:
            o_h = o_h_min_required / float(auto_f_o2_target)
        if he_h is None:
            he_h = he_h_min_required / float(auto_f_he2_target)
    if float(o_h) <= 0.0 or float(he_h) <= 0.0:
        raise ValueError("resolved o_h and he_h must be positive")

    # Required ionic fractions if the observed line ratios are to be matched
    # exactly for the adopted or auto-inferred abundances and emissivities.
    # Values above unity are an immediate abundance/emissivity feasibility
    # warning: even putting all of the element into the emitting ion would not
    # produce the observed line/Hbeta ratio.
    oiii_hbeta_max_if_all_o2 = float(o_h) * eps_o3 / eps_hb
    heii4686_hbeta_max_if_all_he2 = float(he_h) * eps_he2 / eps_hb
    f_o2_required = obs_oiii_hb / oiii_hbeta_max_if_all_o2
    f_he2_required = obs_heii_hb / heii4686_hbeta_max_if_all_he2
    infeasibility_reasons: List[str] = []
    if f_o2_required > 1.0:
        infeasibility_reasons.append(
            "[O III]/Hbeta requires f(O++) > 1 for the adopted O/H; increase o_h, change emissivities, or use a different model"
        )
    if f_he2_required > 1.0:
        infeasibility_reasons.append(
            "He II/Hbeta requires f(He++) > 1 for the adopted He/H; increase he_h, change emissivities, or use a different model"
        )
    line_ratio_feasible_from_abundances = not infeasibility_reasons

    nh = float(n_h) if n_h is not None else float(ne)
    if nh <= 0.0:
        raise ValueError("n_h must be positive")

    rate_data = load_atomic_rate_data(atomic_data_root)
    requested_solver = str(solver or "auto").lower()
    if requested_solver not in {"python", "cpp", "auto"}:
        raise ValueError("solver must be 'python', 'cpp', or 'auto'")
    if requested_solver == "auto":
        effective_solver = "cpp" if find_ctpie_library(pie_cpp_lib) is not None else "python"
    else:
        effective_solver = requested_solver
    model_cache: Dict[Tuple[float, float], Tuple[float, float, float, float, Dict[str, float], Dict[str, float], HHeOPIEBackend]] = {}
    teff_cache: Dict[float, HHeOPIEBackend] = {}
    eval_count = 0

    logteff_bounds = (math.log10(float(teff_bounds[0])), math.log10(float(teff_bounds[1])))
    logu_lo, logu_hi = float(logu_bounds[0]), float(logu_bounds[1])

    def backend_for_logteff(logteff: float) -> HHeOPIEBackend:
        qlogt = round(float(logteff), 8)
        be = teff_cache.get(qlogt)
        if be is not None:
            return be
        be = HHeOPIEBackend(
            teff=10.0 ** float(logteff),
            te=float(te),
            ne=float(ne),
            n_h=nh,
            rate_data=rate_data,
            n_energy=int(n_energy),
            missing_rr_mode=missing_rr_mode,
            include_charge_exchange=bool(charge_exchange),
            h_neutral_fraction=float(h_neutral_fraction),
            h_ionized_fraction=float(h_ionized_fraction),
            he_neutral=float(he_neutral_fraction),
            he_plus=0.10,
            backend=effective_solver,
            cpp_lib=pie_cpp_lib,
        )
        teff_cache[qlogt] = be
        return be

    def model_at(logteff: float, logu: float) -> Tuple[float, float, float, float, Dict[str, float], Dict[str, float], HHeOPIEBackend]:
        nonlocal eval_count
        key = (round(float(logteff), 8), round(float(logu), 8))
        cached = model_cache.get(key)
        if cached is not None:
            return cached
        eval_count += 1
        be = backend_for_logteff(float(logteff))
        fr = be.fractions_for(float(logu), ("O", "He"))
        labels_o = fr["O"]
        labels_he = fr["He"]
        f_o2 = float(labels_o.get("O III", 0.0))
        f_he2 = float(labels_he.get("He III", 0.0))
        r_o = float(o_h) * f_o2 * eps_o3 / eps_hb
        r_he = float(he_h) * f_he2 * eps_he2 / eps_hb
        out = (r_o, r_he, f_o2, f_he2, labels_o, labels_he, be)
        model_cache[key] = out
        return out

    target = (math.log10(obs_oiii_hb), math.log10(obs_heii_hb))

    def residual_vec(x: Sequence[float]) -> Tuple[float, float]:
        try:
            r_o, r_he, *_ = model_at(float(x[0]), float(x[1]))
            if r_o <= 0.0 or r_he <= 0.0:
                return (100.0, 100.0)
            return (math.log10(r_o) - target[0], math.log10(r_he) - target[1])
        except Exception:
            return (100.0, 100.0)

    lg = min(max(math.log10(float(teff_guess)), logteff_bounds[0]), logteff_bounds[1])
    ug = min(max(float(logu_guess), logu_lo), logu_hi)
    starts = [
        (lg, ug),
        (logteff_bounds[0], ug),
        (logteff_bounds[1], ug),
        (0.5 * (logteff_bounds[0] + logteff_bounds[1]), ug),
        (lg, logu_lo),
        (lg, logu_hi),
        (logteff_bounds[1], logu_hi),
        (logteff_bounds[1], logu_lo),
    ]
    best_x, best_r, best_cost, solver_nfev, method_name, _, solver_message = _solve_bounded_two_var(
        residual_vec,
        starts,
        ([logteff_bounds[0], logu_lo], [logteff_bounds[1], logu_hi]),
        max_nfev=max_nfev,
    )
    best_logteff = float(best_x[0])
    best_logu = float(best_x[1])
    r_o_model, r_he_model, f_o2_model, f_he2_model, labels_o, labels_he, _be = model_at(best_logteff, best_logu)
    max_abs_resid = max(abs(float(best_r[0])), abs(float(best_r[1])))
    success = bool(max_abs_resid <= float(tol))
    teff_best = 10.0 ** best_logteff
    u_best = 10.0 ** best_logu
    method = "bounded_two_var_line_ratio_least_squares"
    if success:
        message = f"{method}: converged"
    elif infeasibility_reasons:
        message = (
            f"{method}: no physical one-zone line-ratio solution for the adopted abundances; "
            + "; ".join(infeasibility_reasons)
            + f"; best residual {max_abs_resid:.3g} exceeds tol={tol:g}"
        )
    else:
        message = f"{method}: no exact one-zone line-ratio solution; best residual {max_abs_resid:.3g} exceeds tol={tol:g}"
    if solver_message:
        message = f"{message}; {solver_message}"
    if (not success) and infeasibility_reasons:
        message = f"{message}; reported Teff/logU set to NaN because the optimizer minimum is a boundary compromise, not a physical solution"

    # If the adopted abundances make the observed line ratios physically
    # infeasible, the least-squares minimum is usually a boundary compromise
    # rather than a meaningful Teff/logU diagnostic.  Keep the optimizer
    # location in diagnostics, but report the main Teff/logU as NaN so callers
    # do not mistake a boundary value (often logU ~= 0) for a solution.
    report_solution_values = bool(success or line_ratio_feasible_from_abundances)
    report_teff = float(teff_best) if report_solution_values else math.nan
    report_logu = float(best_logu) if report_solution_values else math.nan
    report_u = float(u_best) if report_solution_values else math.nan

    return TeffLogULineRatioSolution(
        teff_bb=float(report_teff),
        logu=float(report_logu),
        u=float(report_u),
        success=success,
        message=message,
        cost=float(best_cost),
        residuals=(float(best_r[0]), float(best_r[1])),
        nfev=max(int(eval_count), int(solver_nfev), sum(getattr(be, "eval_count", 0) for be in teff_cache.values())),
        te=float(te),
        ne=float(ne),
        n_h=nh,
        sed=sed,
        o_h=float(o_h),
        he_h=float(he_h),
        abundance_mode=str(abundance_mode_norm),
        o2_required_abundance=float(o_h_min_required),
        he2_required_abundance=float(he_h_min_required),
        abundance_source=str(abundance_source),
        o_h_was_auto=bool(o_h_was_auto),
        he_h_was_auto=bool(he_h_was_auto),
        auto_f_o2_target=float(auto_f_o2_target),
        auto_f_he2_target=float(auto_f_he2_target),
        oiii_hbeta_obs=float(obs_oiii_hb),
        heii4686_hbeta_obs=float(obs_heii_hb),
        oiii_hbeta_model=float(r_o_model),
        heii4686_hbeta_model=float(r_he_model),
        f_o2_model=float(f_o2_model),
        f_he2_model=float(f_he2_model),
        f_o2_required=float(f_o2_required),
        f_he2_required=float(f_he2_required),
        o_h_min_required=float(o_h_min_required),
        he_h_min_required=float(he_h_min_required),
        oiii_hbeta_max_if_all_o2=float(oiii_hbeta_max_if_all_o2),
        heii4686_hbeta_max_if_all_he2=float(heii4686_hbeta_max_if_all_he2),
        line_ratio_feasible_from_abundances=bool(line_ratio_feasible_from_abundances),
        infeasibility_reasons=tuple(infeasibility_reasons),
        eps_hbeta=float(eps_hb),
        eps_oiii_5007=float(eps_o3),
        eps_heii_4686=float(eps_he2),
        oxygen_fractions=labels_o,
        helium_fractions=labels_he,
        diagnostics={
            "method": method,
            "optimizer_method": str(method_name),
            "optimizer_message": str(solver_message),
            "max_abs_residual": float(max_abs_resid),
            "residual_space": "log10(line_ratio)",
            "solver_argument": str(requested_solver),
            "solver_effective": str(effective_solver),
            "best_teff_bb_raw": float(teff_best),
            "best_logu_raw": float(best_logu),
            "best_u_raw": float(u_best),
            "reported_solution_values": bool(report_solution_values),
            "n_cached_models": len(model_cache),
            "n_teff_cached": len(teff_cache),
            "n_energy": int(n_energy),
            "teff_bounds": tuple(float(v) for v in teff_bounds),
            "logu_bounds": tuple(float(v) for v in logu_bounds),
            "emissivity_info": emiss_info,
            "dm90_like": True,
            "ionic_fraction_required_warning": bool(f_o2_required > 1.0 or f_he2_required > 1.0),
            "abundance_mode": str(abundance_mode_norm),
            "abundance_source": str(abundance_source),
            "o_h_was_auto": bool(o_h_was_auto),
            "he_h_was_auto": bool(he_h_was_auto),
            "auto_f_o2_target": float(auto_f_o2_target),
            "auto_f_he2_target": float(auto_f_he2_target),
            "line_ratio_feasible_from_abundances": bool(line_ratio_feasible_from_abundances),
            "infeasibility_reasons": tuple(infeasibility_reasons),
            "o_h_min_required": float(o_h_min_required),
            "he_h_min_required": float(he_h_min_required),
            "oiii_hbeta_max_if_all_o2": float(oiii_hbeta_max_if_all_o2),
            "heii4686_hbeta_max_if_all_he2": float(heii4686_hbeta_max_if_all_he2),
        },
    )

def solve_teff_logu_from_o_he(
    *,
    te: float,
    ne: float,
    o_plus: float,
    o_plusplus: float,
    he_plus: float,
    he_plusplus: float,
    sed: str = "blackbody",
    teff_guess: float = 100000.0,
    logu_guess: float = -2.5,
    teff_bounds: Tuple[float, float] = (30000.0, 600000.0),
    logu_bounds: Tuple[float, float] = (-6.0, 0.0),
    n_h: Optional[float] = None,
    atomic_data_root: Optional[str | Path] = None,
    solver: str = "auto",
    pie_cpp_lib: Optional[str | Path] = None,
    charge_exchange: bool = False,
    h_neutral_fraction: float = 0.0,
    h_ionized_fraction: float = 1.0,
    he_neutral_fraction: float = 0.0,
    missing_rr_mode: str = "nearest_lower",
    max_nfev: int = 250,
    n_energy: int = 900,
    tol: float = 1.0e-3,
) -> TeffLogUSolution:
    """Solve one-zone blackbody-equivalent ``Teff`` and ``logU`` from O/He ions.

    The observed constraints are the adjacent-stage ionic fractions

    ``O++/(O+ + O++)`` and ``He++/(He+ + He++)``.

    The model is compared using the same adjacent-stage fractions, not the
    full elemental fractions ``O++/O`` or ``He++/He``.  This keeps the inverse
    problem tied directly to the ionic abundances supplied by the caller.

    For each trial ``Teff`` and ``logU``, the routine evaluates the same
    one-zone PIE balance used by :func:`calc_ion_fractions`, then minimizes the
    residuals in logit ionic-fraction space.  This avoids building a grid while
    still solving for the ionization parameter instead of hiding it in a fixed
    assumption.

    Parameters
    ----------
    te, ne:
        Electron temperature [K] and electron density [cm^-3].
    o_plus, o_plusplus, he_plus, he_plusplus:
        Ionic abundances or proportional ionic populations.  Only ratios within
        each element are used, so the units cancel.
    sed:
        Ionizing SED family.  The current implementation supports only
        ``"blackbody"``.
    teff_guess, logu_guess:
        Initial guess for the nonlinear inverse solver.
    teff_bounds, logu_bounds:
        Bounds for the bounded least-squares solve.  The default upper bound is 600,000 K so PB 6-like Dopita--Meatheringham emission-line temperatures are not artificially excluded.
    n_h:
        Hydrogen density used in the definition of ``U``.  Defaults to ``ne``.
    atomic_data_root:
        Root directory containing the bundled/Verner-style PIE atomic rate data.
    solver:
        Reserved for API symmetry.  The current inverse solver uses the Python
        one-zone PIE evaluator; optional compiled acceleration can be added
        later without changing the public call signature.
    charge_exchange:
        Include optional charge-transfer terms in the one-zone PIE balance.
    max_nfev:
        Approximate maximum number of trial effective temperatures used by the
        nested inverse solver.
    n_energy:
        Number of logarithmic photon-energy samples used for the blackbody
        photoionization integrations at each trial ``Teff``.  The default is
        lower than the full production ICF solver because this inverse problem
        repeatedly evaluates nearby trial temperatures.
    tol:
        Success threshold on the maximum absolute residual in dex-like logit
        space.  The returned best solution is still useful diagnostically when
        ``success`` is false.

    Returns
    -------
    TeffLogUSolution
        Public result object with ``teff_bb``, ``logu``, observed/model
        adjacent-stage ionic fractions, residuals, and diagnostic metadata.

    Notes
    -----
    The returned temperature is a one-zone, blackbody-equivalent temperature;
    it is not a model-independent stellar-atmosphere temperature.  Real SED
    shapes, density structure, radiation transfer, and aperture weighting can
    shift the inferred value.
    """
    if sed != "blackbody":
        raise NotImplementedError("solve_teff_logu_from_o_he currently supports only sed='blackbody'")
    if te <= 0.0 or ne <= 0.0:
        raise ValueError("te and ne must be positive")
    vals = {
        "o_plus": o_plus,
        "o_plusplus": o_plusplus,
        "he_plus": he_plus,
        "he_plusplus": he_plusplus,
        "teff_guess": teff_guess,
    }
    for name, value in vals.items():
        if float(value) < 0.0 or not math.isfinite(float(value)):
            raise ValueError(f"{name} must be finite and non-negative")
    o_total = float(o_plus) + float(o_plusplus)
    he_total = float(he_plus) + float(he_plusplus)
    if o_total <= 0.0 or he_total <= 0.0:
        raise ValueError("O+ + O++ and He+ + He++ must both be positive")
    f_o2_obs = float(o_plusplus) / o_total
    f_he2_obs = float(he_plusplus) / he_total
    if not (0.0 < f_o2_obs < 1.0) or not (0.0 < f_he2_obs < 1.0):
        raise ValueError("one-zone Teff/logU inversion requires non-zero adjacent O and He stages")
    if teff_bounds[0] <= 0.0 or teff_bounds[1] <= teff_bounds[0]:
        raise ValueError("teff_bounds must be positive and increasing")
    if logu_bounds[1] <= logu_bounds[0]:
        raise ValueError("logu_bounds must be increasing")

    nh = float(n_h) if n_h is not None else float(ne)
    if nh <= 0.0:
        raise ValueError("n_h must be positive")

    rate_data = load_atomic_rate_data(atomic_data_root)
    target = (_safe_fraction_logit10(f_o2_obs), _safe_fraction_logit10(f_he2_obs))
    model_cache: Dict[Tuple[float, float], Tuple[float, float, Dict[str, float], Dict[str, float], HHeOPIEBackend]] = {}
    teff_cache: Dict[float, HHeOPIEBackend] = {}
    eval_count = 0

    logteff_bounds = (math.log10(float(teff_bounds[0])), math.log10(float(teff_bounds[1])))
    logu_lo, logu_hi = float(logu_bounds[0]), float(logu_bounds[1])

    def backend_for_logteff(logteff: float) -> HHeOPIEBackend:
        qlogt = round(float(logteff), 8)
        be = teff_cache.get(qlogt)
        if be is not None:
            return be
        be = HHeOPIEBackend(
            teff=10.0 ** float(logteff),
            te=float(te),
            ne=float(ne),
            n_h=nh,
            rate_data=rate_data,
            n_energy=int(n_energy),
            missing_rr_mode=missing_rr_mode,
            include_charge_exchange=bool(charge_exchange),
            h_neutral_fraction=float(h_neutral_fraction),
            h_ionized_fraction=float(h_ionized_fraction),
            he_neutral=float(he_neutral_fraction),
            he_plus=0.0,
            backend=str(solver or "python"),
            precompute_elements=("He", "O"),
        )
        teff_cache[qlogt] = be
        return be

    def model_at(logteff: float, logu: float) -> Tuple[float, float, Dict[str, float], Dict[str, float], HHeOPIEBackend]:
        nonlocal eval_count
        key = (round(float(logteff), 8), round(float(logu), 8))
        cached = model_cache.get(key)
        if cached is not None:
            return cached
        be = backend_for_logteff(float(logteff))
        fr = be.fractions_for(float(logu), ("O", "He"))
        labels_o = fr["O"]
        labels_he = fr["He"]
        o2 = float(labels_o.get("O III", 0.0))
        o1 = float(labels_o.get("O II", 0.0))
        he2 = float(labels_he.get("He III", 0.0))
        he1 = float(labels_he.get("He II", 0.0))
        f_o_adj = o2 / (o1 + o2) if (o1 + o2) > 0.0 else 0.0
        f_he_adj = he2 / (he1 + he2) if (he1 + he2) > 0.0 else 0.0
        out = (float(f_o_adj), float(f_he_adj), labels_o, labels_he, be)
        model_cache[key] = out
        eval_count += 1
        return out

    def residual_at(logteff: float, logu: float) -> Tuple[float, float]:
        try:
            f_o2, f_he2, _, _, _ = model_at(logteff, logu)
            return (_safe_fraction_logit10(f_o2) - target[0], _safe_fraction_logit10(f_he2) - target[1])
        except Exception:
            return (1.0e50, 1.0e50)

    def residual_vec(x: Sequence[float]) -> Tuple[float, float]:
        """Residual for the direct two-unknown inverse problem."""
        if len(x) != 2:
            return (1.0e50, 1.0e50)
        logteff = min(max(float(x[0]), logteff_bounds[0]), logteff_bounds[1])
        logu = min(max(float(x[1]), logu_lo), logu_hi)
        return residual_at(logteff, logu)

    # Direct bounded two-variable solve.  This is the actual inverse problem:
    # fit Teff and logU simultaneously against the O and He adjacent-stage
    # fractions.  Earlier versions nested the solve by forcing He to match at
    # every Teff; that was useful diagnostically, but it could return a poorer
    # bounded least-squares solution when no exact one-zone solution exists.
    logteff_guess = min(max(math.log10(float(teff_guess)), logteff_bounds[0]), logteff_bounds[1])
    logu_guess_c = min(max(float(logu_guess), logu_lo), logu_hi)
    starts: List[Sequence[float]] = [
        (logteff_guess, logu_guess_c),
        (0.5 * (logteff_bounds[0] + logteff_bounds[1]), logu_guess_c),
        (logteff_guess, 0.5 * (logu_lo + logu_hi)),
        (logteff_bounds[0], logu_lo),
        (logteff_bounds[0], logu_hi),
        (logteff_bounds[1], logu_lo),
        (logteff_bounds[1], logu_hi),
        (0.5 * (logteff_bounds[0] + logteff_bounds[1]), logu_lo),
        (0.5 * (logteff_bounds[0] + logteff_bounds[1]), logu_hi),
    ]
    best_x, best_r, best_cost, solver_nfev, method, _, solver_message = _solve_bounded_two_var(
        residual_vec,
        starts,
        ([logteff_bounds[0], logu_lo], [logteff_bounds[1], logu_hi]),
        max_nfev=max_nfev,
    )
    best_logteff = float(best_x[0])
    best_logu = float(best_x[1])
    f_o2_model, f_he2_model, labels_o, labels_he, be_best = model_at(best_logteff, best_logu)
    max_abs_resid = max(abs(float(best_r[0])), abs(float(best_r[1])))
    success = bool(max_abs_resid <= float(tol))
    logu_best = float(best_logu)
    teff_best = 10.0 ** float(best_logteff)
    u_best = 10.0 ** logu_best
    method = "bounded_two_var_least_squares"
    if success:
        message = f"{method}: converged"
    else:
        message = f"{method}: no exact one-zone solution; best residual {max_abs_resid:.3g} exceeds tol={tol:g}"
    if solver_message:
        message = f"{message}; {solver_message}"

    def ratio(num: float, den: float) -> Optional[float]:
        return float(num) / float(den) if float(den) > 0.0 else None

    return TeffLogUSolution(
        teff_bb=float(teff_best),
        logu=logu_best,
        u=float(u_best),
        success=success,
        message=message,
        cost=float(best_cost),
        residuals=(float(best_r[0]), float(best_r[1])),
        nfev=max(int(eval_count), int(solver_nfev), sum(getattr(be, "eval_count", 0) for be in teff_cache.values())),
        te=float(te),
        ne=float(ne),
        n_h=nh,
        sed=sed,
        f_o2_obs=float(f_o2_obs),
        f_he2_obs=float(f_he2_obs),
        f_o2_model=float(f_o2_model),
        f_he2_model=float(f_he2_model),
        o2_over_o1_obs=ratio(o_plusplus, o_plus),
        he2_over_he1_obs=ratio(he_plusplus, he_plus),
        o2_over_o1_model=ratio(labels_o.get("O III", 0.0), labels_o.get("O II", 0.0)),
        he2_over_he1_model=ratio(labels_he.get("He III", 0.0), labels_he.get("He II", 0.0)),
        oxygen_fractions=labels_o,
        helium_fractions=labels_he,
        diagnostics={
            "method": method,
            "optimizer_method": str(method),
            "optimizer_message": str(solver_message),
            "max_abs_residual": float(max_abs_resid),
            "residual_space": "log10[f/(1-f)]",
            "solver_argument": str(solver),
            "n_cached_models": len(model_cache),
            "n_teff_cached": len(teff_cache),
            "n_energy": int(n_energy),
            "teff_bounds": tuple(float(v) for v in teff_bounds),
            "logu_bounds": tuple(float(v) for v in logu_bounds),
        },
    )


def solve_teff_logu_twozone_from_o_he(
    *,
    te: float,
    ne: float,
    o_plus: float,
    o_plusplus: float,
    he_plus: float,
    he_plusplus: float,
    sed: str = "blackbody",
    teff_guess: float = 100000.0,
    teff_bounds: Tuple[float, float] = (30000.0, 600000.0),
    n_teff: int = 13,
    logu_bounds: Tuple[float, float] = (-6.0, 0.0),
    logu_high_min: float = -4.0,
    logu_high_max: float = -2.0,
    n_high: int = 17,
    n_h: Optional[float] = None,
    atomic_data_root: Optional[str | Path] = None,
    solver: str = "auto",
    pie_cpp_lib: Optional[str | Path] = None,
    charge_exchange: bool = False,
    h_neutral_fraction: float = 0.0,
    h_ionized_fraction: float = 1.0,
    he_neutral_fraction: float = 0.0,
    missing_rr_mode: str = "nearest_lower",
    n_energy: int = 900,
    hheo_grid_size: int = 501,
    heplusplus_mode: str = "exact",
    tol: float = 1.0e-3,
    representative: str = "softest",
    regularize_logu_separation: float = 1.0,
    regularize_weight_balance: float = 1.0,
) -> TeffLogUTwoZoneDiagnostic:
    """Diagnose two-zone blackbody PIE solutions from adjacent O/He ions.

    The observed constraints are the same adjacent-stage ratios used by the
    one-zone inverse solver, ``O++/O+`` and ``He++/He+``.  For each sampled
    blackbody effective temperature, this routine calls the existing O/He
    two-zone family solver: ``logU_high`` is scanned, and ``logU_low`` plus the
    high-zone mixing weight are solved so that the mixed two-zone model matches
    both observed adjacent-stage ratios.

    Because the two-zone problem has more degrees of freedom than the two O/He
    constraints, this function is intentionally a diagnostic rather than a
    unique inverse solver.  It reports all sampled effective temperatures that
    admit at least one valid two-zone family member.  The representative solution
    is selected by ``representative``: ``"softest"``/``"minimum_teff"`` returns
    the lowest-temperature valid member, ``"regularized"`` returns the valid
    member with the smallest two-zone complexity penalty, and ``"nearest_guess"``
    preserves the v0.3.43 behavior of selecting the valid sampled Teff closest
    to ``teff_guess``.

    Parameters are intentionally parallel to :func:`solve_teff_logu_from_o_he`.
    The returned ``logu_eff_linear_u`` is a convenient single-number summary
    computed as ``log10((1-w)*10**logU_low + w*10**logU_high)``; it is not a
    physical replacement for the low/high zone ionization parameters.
    """
    if sed != "blackbody":
        raise NotImplementedError("solve_teff_logu_twozone_from_o_he currently supports only sed='blackbody'")
    if te <= 0.0 or ne <= 0.0:
        raise ValueError("te and ne must be positive")
    vals = {
        "o_plus": o_plus,
        "o_plusplus": o_plusplus,
        "he_plus": he_plus,
        "he_plusplus": he_plusplus,
        "teff_guess": teff_guess,
    }
    for name, value in vals.items():
        if float(value) < 0.0 or not math.isfinite(float(value)):
            raise ValueError(f"{name} must be finite and non-negative")
    if float(o_plus) <= 0.0 or float(he_plus) <= 0.0:
        raise ValueError("two-zone O/He diagnostic requires positive O+ and He+ for adjacent ratios")
    if float(o_plusplus) <= 0.0 or float(he_plusplus) <= 0.0:
        raise ValueError("two-zone O/He diagnostic requires positive O++ and He++ for exact adjacent-ratio matching")
    if teff_bounds[0] <= 0.0 or teff_bounds[1] <= teff_bounds[0]:
        raise ValueError("teff_bounds must be positive and increasing")
    if logu_bounds[1] <= logu_bounds[0]:
        raise ValueError("logu_bounds must be increasing")
    if logu_high_max < logu_high_min:
        logu_high_min, logu_high_max = logu_high_max, logu_high_min

    nh = float(n_h) if n_h is not None else float(ne)
    if nh <= 0.0:
        raise ValueError("n_h must be positive")

    o_total = float(o_plus) + float(o_plusplus)
    he_total = float(he_plus) + float(he_plusplus)
    f_o2_obs = float(o_plusplus) / o_total
    f_he2_obs = float(he_plusplus) / he_total
    o_ratio_obs = float(o_plusplus) / float(o_plus)
    he_ratio_obs = float(he_plusplus) / float(he_plus)

    rate_data = load_atomic_rate_data(atomic_data_root)
    n_teff_i = max(1, int(n_teff))
    logt_lo = math.log10(float(teff_bounds[0]))
    logt_hi = math.log10(float(teff_bounds[1]))
    if n_teff_i == 1:
        logt_guess = min(max(math.log10(float(teff_guess)), logt_lo), logt_hi)
        logt_values = [logt_guess]
    else:
        base = [logt_lo + (logt_hi - logt_lo) * i / float(n_teff_i - 1) for i in range(n_teff_i)]
        logt_guess = min(max(math.log10(float(teff_guess)), logt_lo), logt_hi)
        logt_values = sorted(set(round(v, 10) for v in (base + [logt_guess])))

    teff_records: List[Dict[str, Any]] = []
    failures: List[Dict[str, Any]] = []
    for logt in logt_values:
        teff_trial = 10.0 ** float(logt)
        try:
            fam = compute_two_zone_solve_o_he_family(
                elements=("O", "He"),
                observed_charges={"O": (1, 2), "He": (1, 2)},
                observed_o_ratio=o_ratio_obs,
                observed_he_ratio=he_ratio_obs,
                teff=float(teff_trial),
                ne=float(ne),
                te=float(te),
                n_h=nh,
                rate_data=rate_data,
                logu_bounds=logu_bounds,
                logu_high_min=float(logu_high_min),
                logu_high_max=float(logu_high_max),
                n_high=int(n_high),
                sed=sed,
                n_energy=int(n_energy),
                missing_rr_mode=missing_rr_mode,
                include_charge_exchange=bool(charge_exchange),
                h_neutral_fraction=float(h_neutral_fraction),
                h_ionized_fraction=float(h_ionized_fraction),
                he_neutral=float(he_neutral_fraction),
                he_plus=0.10,
                he_plusplus=0.0,
                electron_per_h=1.0,
                min_observed_fraction=1.0e-3,
                pie_backend=str(solver or "python"),
                pie_cpp_lib=None,
                hheo_grid_size=int(hheo_grid_size),
                heplusplus_mode=str(heplusplus_mode or "exact"),
                family_backend="python",
                reuse_backend_cache=False,
            )
        except Exception as exc:
            failures.append({"teff": float(teff_trial), "reason": str(exc)})
            continue
        if not fam.get("available"):
            failures.append({
                "teff": float(teff_trial),
                "reason": str(fam.get("reason", "no valid family")),
                "failures": fam.get("failures", [])[:5] if isinstance(fam.get("failures"), list) else [],
            })
            continue
        rep = dict(fam.get("representative") or {})
        rec = {
            "teff_bb": float(teff_trial),
            "logteff": float(logt),
            "n_valid": int(fam.get("n_valid", 0)),
            "logu_low": float(fam.get("logu_low")),
            "logu_high": float(fam.get("logu_high")),
            "weight_high": float(fam.get("weight_high")),
            "weight_low": float(fam.get("weight_low")),
            "representative": rep,
            "family": fam.get("family", []),
            "ranges": fam.get("ranges", {}),
            "timing": fam.get("timing", {}),
        }
        w = rec["weight_high"]
        u_low = 10.0 ** rec["logu_low"]
        u_high = 10.0 ** rec["logu_high"]
        rec["logu_eff_linear_u"] = math.log10((1.0 - w) * u_low + w * u_high)
        rec["logu_eff_weighted_log"] = (1.0 - w) * rec["logu_low"] + w * rec["logu_high"]
        teff_records.append(rec)

    if not teff_records:
        return TeffLogUTwoZoneDiagnostic(
            available=False,
            success=False,
            message="no sampled Teff admitted a valid exact two-zone O/He solution",
            n_teff=len(logt_values),
            n_teff_valid=0,
            n_valid_total=0,
            te=float(te),
            ne=float(ne),
            n_h=nh,
            sed=sed,
            f_o2_obs=float(f_o2_obs),
            f_he2_obs=float(f_he2_obs),
            o2_over_o1_obs=float(o_ratio_obs),
            he2_over_he1_obs=float(he_ratio_obs),
            diagnostics={
                "method": "twozone_teff_family_diagnostic",
                "teff_bounds": tuple(float(v) for v in teff_bounds),
                "sampled_teff": [float(10.0 ** v) for v in logt_values],
                "logu_bounds": tuple(float(v) for v in logu_bounds),
                "logu_high_min": float(logu_high_min),
                "logu_high_max": float(logu_high_max),
                "n_high": int(n_high),
                "failures": failures[:20],
            },
        )

    # Candidate representatives.  The full two-zone problem is underconstrained
    # by adjacent O/He ions alone, so v0.3.44 exposes several solver-derived
    # choices instead of pretending that the family has a unique Teff.
    def _mixed_fractions_from_member(member: Mapping[str, Any]) -> Tuple[Mapping[str, float], Mapping[str, float], float, float, float, float]:
        mixed_local = member.get("fractions") if isinstance(member.get("fractions"), Mapping) else {}
        o_mix_local = mixed_local.get("O", {}) if isinstance(mixed_local, Mapping) else {}
        he_mix_local = mixed_local.get("He", {}) if isinstance(mixed_local, Mapping) else {}
        o1_local = _fraction_for_charge(o_mix_local, "O", 1) if isinstance(o_mix_local, Mapping) else 0.0
        o2_local = _fraction_for_charge(o_mix_local, "O", 2) if isinstance(o_mix_local, Mapping) else 0.0
        he1_local = _fraction_for_charge(he_mix_local, "He", 1) if isinstance(he_mix_local, Mapping) else 0.0
        he2_local = _fraction_for_charge(he_mix_local, "He", 2) if isinstance(he_mix_local, Mapping) else 0.0
        return o_mix_local, he_mix_local, o1_local, o2_local, he1_local, he2_local

    logu_span = max(float(logu_bounds[1]) - float(logu_bounds[0]), 1.0e-12)
    candidate_records: List[Dict[str, Any]] = []
    for rec_parent in teff_records:
        members = rec_parent.get("family", [])
        if not isinstance(members, list) or not members:
            members = [rec_parent.get("representative", {})]
        for member0 in members:
            if not isinstance(member0, Mapping):
                continue
            member = dict(member0)
            try:
                logu_low_c = float(member.get("logu_low", rec_parent.get("logu_low")))
                logu_high_c = float(member.get("logu_high", rec_parent.get("logu_high")))
                weight_high_c = float(member.get("weight_high", rec_parent.get("weight_high")))
            except Exception:
                continue
            o_mix_c, he_mix_c, o1_c, o2_c, he1_c, he2_c = _mixed_fractions_from_member(member)
            f_o2_c = o2_c / (o1_c + o2_c) if (o1_c + o2_c) > 0.0 else math.nan
            f_he2_c = he2_c / (he1_c + he2_c) if (he1_c + he2_c) > 0.0 else math.nan
            r_o_c = _safe_fraction_logit10(f_o2_c) - _safe_fraction_logit10(f_o2_obs) if math.isfinite(f_o2_c) else math.nan
            r_he_c = _safe_fraction_logit10(f_he2_c) - _safe_fraction_logit10(f_he2_obs) if math.isfinite(f_he2_c) else math.nan
            ion_chi_c = r_o_c * r_o_c + r_he_c * r_he_c if math.isfinite(r_o_c) and math.isfinite(r_he_c) else math.inf
            sep_c = max(0.0, logu_high_c - logu_low_c)
            sep_pen_c = (sep_c / logu_span) ** 2
            w_pen_c = ((weight_high_c - 0.5) / 0.5) ** 2
            reg_score_c = ion_chi_c + float(regularize_logu_separation) * sep_pen_c + float(regularize_weight_balance) * w_pen_c
            u_low_c = 10.0 ** logu_low_c
            u_high_c = 10.0 ** logu_high_c
            candidate_records.append({
                "teff_bb": float(rec_parent["teff_bb"]),
                "logteff": float(rec_parent["logteff"]),
                "logu_low": logu_low_c,
                "logu_high": logu_high_c,
                "weight_high": weight_high_c,
                "weight_low": 1.0 - weight_high_c,
                "logu_eff_linear_u": math.log10((1.0 - weight_high_c) * u_low_c + weight_high_c * u_high_c),
                "logu_eff_weighted_log": (1.0 - weight_high_c) * logu_low_c + weight_high_c * logu_high_c,
                "f_o2_model": float(f_o2_c),
                "f_he2_model": float(f_he2_c),
                "residuals": (float(r_o_c), float(r_he_c)),
                "ion_chi2": float(ion_chi_c),
                "regularized_score": float(reg_score_c),
                "logu_separation": float(sep_c),
                "logu_separation_penalty": float(sep_pen_c),
                "weight_balance_penalty": float(w_pen_c),
                "representative": member,
                "parent": rec_parent,
            })

    if not candidate_records:
        # Should not happen if teff_records is non-empty, but keep a clear error
        # path for malformed/legacy family dictionaries.
        return TeffLogUTwoZoneDiagnostic(
            available=False,
            success=False,
            message="valid Teff records were found, but no representative candidates could be constructed",
            n_teff=len(logt_values),
            n_teff_valid=len(teff_records),
            n_valid_total=sum(int(r.get("n_valid", 0)) for r in teff_records),
            te=float(te),
            ne=float(ne),
            n_h=nh,
            sed=sed,
            f_o2_obs=float(f_o2_obs),
            f_he2_obs=float(f_he2_obs),
            o2_over_o1_obs=float(o_ratio_obs),
            he2_over_he1_obs=float(he_ratio_obs),
            diagnostics={"method": "twozone_teff_family_diagnostic", "failures": failures[:20]},
        )

    finite_candidates = [c for c in candidate_records if math.isfinite(float(c.get("regularized_score", math.inf)))] or candidate_records
    exact_candidates = [c for c in finite_candidates if max(abs(float(c["residuals"][0])), abs(float(c["residuals"][1]))) <= float(tol)] or finite_candidates
    logt_guess = min(max(math.log10(float(teff_guess)), logt_lo), logt_hi)
    softest_rec = min(exact_candidates, key=lambda c: (float(c["teff_bb"]), float(c.get("regularized_score", math.inf))))
    regularized_rec = min(exact_candidates, key=lambda c: (float(c.get("regularized_score", math.inf)), abs(float(c["logteff"]) - logt_guess)))
    nearest_rec = min(exact_candidates, key=lambda c: (abs(float(c["logteff"]) - logt_guess), float(c.get("regularized_score", math.inf))))

    rep_mode = str(representative or "softest").strip().lower().replace("-", "_")
    if rep_mode in ("softest", "minimum_teff", "min_teff", "lower_bound"):
        selected_rec = softest_rec
        selection_method = "softest_valid_twozone_teff"
    elif rep_mode in ("regularized", "minimum_complexity", "min_complexity"):
        selected_rec = regularized_rec
        selection_method = "regularized_minimum_complexity"
    elif rep_mode in ("nearest_guess", "guess", "v0343"):
        selected_rec = nearest_rec
        selection_method = "nearest_teff_guess"
    else:
        raise ValueError("representative must be 'softest', 'regularized', or 'nearest_guess'")

    rep_rec = selected_rec
    rep = dict(rep_rec.get("representative") or {})
    o_mix, he_mix, o1, o2, he1, he2 = _mixed_fractions_from_member(rep)
    f_o2_model = float(rep_rec["f_o2_model"])
    f_he2_model = float(rep_rec["f_he2_model"])
    r_o, r_he = float(rep_rec["residuals"][0]), float(rep_rec["residuals"][1])
    max_abs_resid = max(abs(r_o), abs(r_he)) if math.isfinite(r_o) and math.isfinite(r_he) else math.inf
    teff_valid = [float(r["teff_bb"]) for r in teff_records]
    n_valid_total = sum(int(r.get("n_valid", 0)) for r in teff_records)
    success = bool(max_abs_resid <= float(tol))
    msg = (
        "two-zone diagnostic found valid O/He family members; Teff is selected by "
        f"{selection_method}, but remains model/selection dependent "
        f"({len(teff_records)} valid sampled Teff values)"
    )

    return TeffLogUTwoZoneDiagnostic(
        available=True,
        success=success,
        message=msg,
        teff_bb=float(rep_rec["teff_bb"]),
        teff_min=float(min(teff_valid)),
        teff_max=float(max(teff_valid)),
        logu_low=float(rep_rec["logu_low"]),
        logu_high=float(rep_rec["logu_high"]),
        logu_eff_linear_u=float(rep_rec["logu_eff_linear_u"]),
        logu_eff_weighted_log=float(rep_rec["logu_eff_weighted_log"]),
        weight_high=float(rep_rec["weight_high"]),
        weight_low=float(rep_rec["weight_low"]),
        selection_method=selection_method,
        selection_score=float(rep_rec.get("regularized_score", math.nan)),
        teff_bb_softest=float(softest_rec["teff_bb"]),
        teff_bb_regularized=float(regularized_rec["teff_bb"]),
        teff_bb_nearest_guess=float(nearest_rec["teff_bb"]),
        n_teff=len(logt_values),
        n_teff_valid=len(teff_records),
        n_valid_total=int(n_valid_total),
        residuals=(float(r_o), float(r_he)),
        te=float(te),
        ne=float(ne),
        n_h=nh,
        sed=sed,
        f_o2_obs=float(f_o2_obs),
        f_he2_obs=float(f_he2_obs),
        f_o2_model=float(f_o2_model),
        f_he2_model=float(f_he2_model),
        o2_over_o1_obs=float(o_ratio_obs),
        he2_over_he1_obs=float(he_ratio_obs),
        o2_over_o1_model=float(o2 / o1) if o1 > 0.0 else None,
        he2_over_he1_model=float(he2 / he1) if he1 > 0.0 else None,
        oxygen_fractions={str(k): float(v) for k, v in dict(o_mix).items()} if isinstance(o_mix, Mapping) else {},
        helium_fractions={str(k): float(v) for k, v in dict(he_mix).items()} if isinstance(he_mix, Mapping) else {},
        representative={
            **{k: v for k, v in rep_rec.items() if k not in ("parent",)},
            "selection_method": selection_method,
        },
        family=teff_records,
        diagnostics={
            "method": "twozone_teff_family_diagnostic",
            "underdetermined": True,
            "selection_method": selection_method,
            "selection_score": float(rep_rec.get("regularized_score", math.nan)),
            "representative_argument": str(representative),
            "teff_bb_softest": float(softest_rec["teff_bb"]),
            "teff_bb_regularized": float(regularized_rec["teff_bb"]),
            "teff_bb_nearest_guess": float(nearest_rec["teff_bb"]),
            "regularize_logu_separation": float(regularize_logu_separation),
            "regularize_weight_balance": float(regularize_weight_balance),
            "residual_space": "log10[f/(1-f)]",
            "max_abs_residual": float(max_abs_resid),
            "teff_bounds": tuple(float(v) for v in teff_bounds),
            "teff_valid": teff_valid,
            "sampled_teff": [float(10.0 ** v) for v in logt_values],
            "logu_bounds": tuple(float(v) for v in logu_bounds),
            "logu_high_min": float(logu_high_min),
            "logu_high_max": float(logu_high_max),
            "n_high": int(n_high),
            "n_energy": int(n_energy),
            "hheo_grid_size": int(hheo_grid_size),
            "failures": failures[:20],
        },
    )


def calc_ion_fractions(
    ion_or_element: Any = None,
    *,
    element: Any = None,
    ion: Any = None,
    te: float,
    ne: float,
    logu: Optional[float] = None,
    u: Optional[float] = None,
    teff: Optional[float] = None,
    sed: str = "blackbody",
    sed_file: Optional[str | Path] = None,
    luminosity: Optional[float] = None,
    q_h: Optional[float] = None,
    radius: Optional[float] = None,
    n_h: Optional[float] = None,
    atomic_data_root: Optional[str | Path] = None,
    solver: str = "cpp",
    pie_cpp_lib: Optional[str | Path] = None,
    charge_exchange: bool = False,
    h_neutral_fraction: float = 0.0,
    h_ionized_fraction: float = 1.0,
    he_neutral_fraction: float = 0.0,
    missing_rr_mode: str = "nearest_lower",
) -> Any:
    """Compute one-zone photoionization-equilibrium ion fractions.

    This lower-level public API evaluates the PIE ion-fraction balance for a
    single element or a single ion at one ionization parameter.  It is separate
    from :func:`calc_icfs`, which solves a two-zone model constrained by
    observed O and He ionic abundances.

    Parameters
    ----------
    ion_or_element:
        Element or ion label.  Examples are ``"O"``, ``"O III"``, ``"o iii"``, ``"o_iii"``,
        ``"O-III"``, ``"OIII"``, ``"o3"``, or ``("O", 3)``.  If an element is supplied, all ion stages
        are returned.  If a specific ion is supplied, only that fraction is
        returned.
    te, ne:
        Electron temperature and electron density.
    logu, u:
        Ionization parameter.  Supply either ``logu`` or ``u`` directly, or
        provide ``q_h`` plus ``radius`` and density so that the code can compute
        ``U = Q(H)/(4*pi*r^2*n_H*c)``.
    teff:
        Effective temperature of the blackbody radiation field.  Required by
        the current implementation.
    sed, sed_file, luminosity:
        Reserved for future SED support.  The current implementation supports
        ``sed="blackbody"`` with ``teff``.
    q_h, radius, n_h:
        Physical radiation-field inputs used to compute ``U`` when ``logu`` or
        ``u`` is not supplied.
    atomic_data_root:
        Root directory containing the PIE atomic rate data.
    solver:
        ``"cpp"`` to use the optional compiled adjacent-chain backend when
        available, or ``"python"`` for the reference path.
    charge_exchange:
        Include optional charge-transfer terms.  This is off by default for
        ionized nebulae.

    Returns
    -------
    dict or float
        If an element is requested, returns a dictionary keyed by ion label
        (for example ``"O II"`` and ``"O III"``).  If a specific ion is
        requested, returns a scalar fraction.

    Raises
    ------
    ValueError
        If neither ``logu``/``u`` nor enough radiation-field inputs are
        supplied.
    NotImplementedError
        If a non-blackbody SED is requested before SED-file support is added.
    """
    elem, charge = _parse_ion_or_element(ion_or_element, element=element, ion=ion)
    if elem not in ATOMIC_NUMBERS:
        raise ValueError(f"unsupported element {elem!r}")
    if teff is None:
        raise ValueError("teff is required for the current blackbody PIE implementation")
    if sed != "blackbody" or sed_file is not None or luminosity is not None:
        raise NotImplementedError("The current calc_ion_fractions implementation supports sed='blackbody' with teff. sed_file/luminosity support can be added later.")
    if u is None:
        if logu is not None:
            u = 10.0 ** float(logu)
        elif q_h is not None and radius is not None:
            nh = float(n_h) if n_h is not None else float(ne)
            u = float(q_h) / (4.0 * math.pi * float(radius) ** 2 * nh * C_CGS)
        else:
            raise ValueError("PIE ion fractions require logu/u, or q_h + radius (+ n_h).")
    nh = float(n_h) if n_h is not None else float(ne)
    rate_data = load_atomic_rate_data(atomic_data_root)
    Z = ATOMIC_NUMBERS[elem]
    fN = solve_pie_ion_fractions_for_element(
        Z=Z, te=float(te), ne=float(ne), teff=float(teff), u_eff=float(u), n_h=nh,
        rate_data=rate_data, sed="blackbody", missing_rr_mode=missing_rr_mode,
        include_charge_exchange=bool(charge_exchange),
        n_h0=nh * float(h_neutral_fraction),
        n_hp=nh * float(h_ionized_fraction),
        n_he0=nh * float(he_neutral_fraction),
        n_hep=0.0,
    )
    labels = fractions_to_labels(elem, Z, fN)
    if charge is not None:
        label = ion_label(elem, charge)
        return labels.get(label, 0.0)
    return labels




def eval_ohe_teff_grid_cpp(
    teff_grid: Sequence[float],
    *,
    te: float,
    ne: float,
    logu: float,
    atomic_data_root: Optional[str | Path] = None,
    pie_cpp_lib: Optional[str | Path] = None,
    n_h: Optional[float] = None,
    missing_rr_mode: str = "nearest_lower",
) -> Tuple[List[float], List[float]]:
    """Evaluate O++ and He++ PIE fractions over a Teff grid with C++.

    This is the Teff-grid counterpart to the fast ICF backend.  Python still
    reads atomic data and computes the blackbody photoionization rate arrays for
    each requested ``Teff`` value, but the adjacent ion-chain normalization for
    the full O/He grid is performed in one C++ call.  The returned arrays are
    ``f(O++)`` and ``f(He++)`` for the supplied fixed ``logu``.

    The function is optional: callers should catch ``Exception`` and fall back
    to the pure-Python grid evaluator when ``libctpie.so`` is unavailable or too
    old to export ``ctpie_eval_ohe_teff_grid_many``.
    """
    teffs = [float(t) for t in teff_grid]
    n = len(teffs)
    if n == 0:
        return [], []
    if not math.isfinite(float(logu)):
        raise ValueError("logu must be finite")
    nh = float(n_h) if n_h is not None else float(ne)
    if nh <= 0.0 or float(te) <= 0.0 or float(ne) <= 0.0:
        raise ValueError("te, ne, and n_h must be positive")

    cpp_path = find_ctpie_library(pie_cpp_lib)
    if cpp_path is None:
        raise FileNotFoundError("libctpie.so was not found")
    lib = ctypes.CDLL(str(cpp_path))
    if not hasattr(lib, "ctpie_eval_ohe_teff_grid_many"):
        raise RuntimeError("libctpie does not export ctpie_eval_ohe_teff_grid_many")

    rate_data = load_atomic_rate_data(atomic_data_root)
    z_o = ATOMIC_NUMBERS["O"]
    z_he = ATOMIC_NUMBERS["He"]
    idx_o2 = z_o - 2  # O++ has six bound electrons for Z=8.
    idx_he2 = 0       # He++ is fully stripped.

    egrid_o = make_energy_grid(rate_data, [z_o])
    egrid_he = make_energy_grid(rate_data, [z_he])

    def fixed_arrays(Z: int) -> Tuple[List[float], List[float]]:
        ion_base = [0.0] * (Z + 1)
        rec_total = [0.0] * (Z + 1)
        for N in range(1, Z + 1):
            C_N = col_rate(float(te), rate_data.col.get((Z, N)))
            alpha_N = total_recombination_rate(Z, N, float(te), rate_data, missing_rr_mode=missing_rr_mode)
            ion_base[N] = float(ne) * C_N
            rec_total[N] = float(ne) * alpha_N
        return ion_base, rec_total

    ion_o, rec_o = fixed_arrays(z_o)
    ion_he, rec_he = fixed_arrays(z_he)

    gamma_o_flat: List[float] = []
    gamma_he_flat: List[float] = []
    for t in teffs:
        gamma_o_flat.extend(photoionization_rates_for_u(z_o, t, 1.0, nh, rate_data, energy_grid=egrid_o))
        gamma_he_flat.extend(photoionization_rates_for_u(z_he, t, 1.0, nh, rate_data, energy_grid=egrid_he))

    fn = lib.ctpie_eval_ohe_teff_grid_many
    fn.argtypes = [
        ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    fn.restype = ctypes.c_int

    arr_o = ctypes.c_double * ((z_o + 1) * n)
    arr_he = ctypes.c_double * ((z_he + 1) * n)
    arr_oz = ctypes.c_double * (z_o + 1)
    arr_hez = ctypes.c_double * (z_he + 1)
    arr_n = ctypes.c_double * n
    gamma_o_arr = arr_o(*gamma_o_flat)
    gamma_he_arr = arr_he(*gamma_he_flat)
    ion_o_arr = arr_oz(*ion_o)
    rec_o_arr = arr_oz(*rec_o)
    ion_he_arr = arr_hez(*ion_he)
    rec_he_arr = arr_hez(*rec_he)
    out_o = arr_n(*([0.0] * n))
    out_he = arr_n(*([0.0] * n))
    ierr = fn(
        ctypes.c_int(n), ctypes.c_double(10.0 ** float(logu)),
        ctypes.c_int(z_o), ctypes.c_int(idx_o2),
        gamma_o_arr, ion_o_arr, rec_o_arr,
        ctypes.c_int(z_he), ctypes.c_int(idx_he2),
        gamma_he_arr, ion_he_arr, rec_he_arr,
        out_o, out_he,
    )
    if ierr != 0:
        raise RuntimeError(f"ctpie_eval_ohe_teff_grid_many failed with code {ierr}")
    return [float(out_o[i]) for i in range(n)], [float(out_he[i]) for i in range(n)]

def eval_teff_logu_proxy_many_cpp(
    f_o2: Sequence[float],
    f_he2: Sequence[float],
    *,
    scale_o3: float,
    scale_he2: float,
    pie_cpp_lib: Optional[str | Path] = None,
) -> Tuple[List[float], List[float]]:
    """Apply flux-proxy scales with the optional ``ct_pie_backend`` library.

    This helper is intentionally small: Python still computes the PIE ion
    fractions and controls the Teff/logU solver, while the optional C++ backend
    performs the batched proxy-model arithmetic when available.  It is used by
    benchmark/proxy solvers through ``solver='cpp'`` or ``solver='auto'`` and is
    safe to ignore when ``libctpie.so`` is not built.
    """
    if len(f_o2) != len(f_he2):
        raise ValueError("f_o2 and f_he2 must have the same length")
    n = len(f_o2)
    if n == 0:
        return [], []
    cpp_path = find_ctpie_library(pie_cpp_lib)
    if cpp_path is None:
        raise FileNotFoundError("libctpie.so was not found")
    lib = ctypes.CDLL(str(cpp_path))
    if not hasattr(lib, "ctpie_eval_teff_logu_proxy_many"):
        raise RuntimeError("libctpie does not export ctpie_eval_teff_logu_proxy_many")
    fn = lib.ctpie_eval_teff_logu_proxy_many
    fn.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    fn.restype = ctypes.c_int
    arr_t = ctypes.c_double * n
    o_arr = arr_t(*[float(x) for x in f_o2])
    h_arr = arr_t(*[float(x) for x in f_he2])
    out_o = arr_t(*([0.0] * n))
    out_h = arr_t(*([0.0] * n))
    ierr = fn(
        ctypes.c_int(n),
        o_arr,
        h_arr,
        ctypes.c_double(float(scale_o3)),
        ctypes.c_double(float(scale_he2)),
        out_o,
        out_h,
    )
    if ierr != 0:
        raise RuntimeError(f"ctpie_eval_teff_logu_proxy_many failed with code {ierr}")
    return [float(out_o[i]) for i in range(n)], [float(out_h[i]) for i in range(n)]



@dataclass
class PieTeffFluxProxyResult:
    """Result from the flux-ratio PIE Teff proxy estimator.

    ``teff``/``logu`` are the joint one-zone flux-proxy diagnostic.  ``teff_o3``
    and ``teff_heii`` are split-line one-zone diagnostics at the same ``logu``.
    The estimator uses observed [O III]5007/Hbeta and He II4686/Hbeta flux
    ratios only; it does not require ionic abundances.
    """

    teff: float = math.nan
    logu: float = math.nan
    teff_o3: float = math.nan
    teff_heii: float = math.nan
    oiii_hbeta_obs: float = math.nan
    heii4686_hbeta_obs: float = math.nan
    scale_o3: float = math.nan
    scale_he2: float = math.nan
    f_o2_required: float = math.nan
    f_he2_required: float = math.nan
    f_o2_model: float = math.nan
    f_he2_model: float = math.nan
    residuals: Tuple[float, float] = (math.nan, math.nan)
    proxy_feasible: bool = True
    proxy_infeasibility_reasons: Tuple[str, ...] = ()
    oiii_model: float = math.nan
    heii_model: float = math.nan
    success: bool = False
    status: str = ""
    solver_requested: str = "auto"
    solver_effective: str = "python"
    cpp_fallback: bool = False
    # Optional metadata kept for compatibility with the older
    # abundance-dependent line-ratio result.  The flux-proxy estimator does not
    # use these abundances, but examples may print them when the caller supplied
    # O/H and He/H for context.
    o_h: float = math.nan
    he_h: float = math.nan
    o_plus: float = math.nan
    o_plusplus: float = math.nan
    he_plus: float = math.nan
    he_plusplus: float = math.nan
    abundance_mode: str = "flux_proxy"
    abundance_source: str = "not_used_flux_proxy"

    @property
    def teff_bb(self) -> float:
        """Blackbody-equivalent Teff alias for compatibility with older Teff results."""
        return float(self.teff)

    @property
    def message(self) -> str:
        """Human-readable status alias for compatibility with older Teff results."""
        return str(self.status)

    @property
    def oiii_hbeta_model(self) -> float:
        """[O III]5007/Hbeta model-ratio alias for benchmark compatibility."""
        return float(self.oiii_model)

    @property
    def heii_hbeta_model(self) -> float:
        """He II4686/Hbeta model-ratio alias."""
        return float(self.heii_model)

    @property
    def heii4686_hbeta_model(self) -> float:
        """He II4686/Hbeta model-ratio alias matching older line-ratio results."""
        return float(self.heii_model)

    @property
    def line_ratio_feasible_from_abundances(self) -> bool:
        """Compatibility alias.

        Flux-proxy mode does not use abundances, but an exact one-zone proxy
        match is impossible if the observed line ratio requires a proxy ion
        fraction larger than unity.  Return that proxy feasibility flag rather
        than always returning ``True``.
        """
        return bool(self.proxy_feasible)

    @property
    def infeasibility_reasons(self) -> Tuple[str, ...]:
        """Compatibility alias exposing proxy infeasibility reasons."""
        return tuple(self.proxy_infeasibility_reasons)

    @property
    def o_h_min_required(self) -> float:
        """Not applicable to the abundance-free flux-proxy estimator."""
        return math.nan

    @property
    def he_h_min_required(self) -> float:
        """Not applicable to the abundance-free flux-proxy estimator."""
        return math.nan


@dataclass
class PieTeffHybridResult:
    """Hybrid Teff/logU diagnostic using ionic abundances and flux-proxy Teff.

    The hybrid diagnostic first predicts [O III]5007/Hbeta and He II4686/Hbeta
    from O++/H+ and He++/H+ and runs the one-zone flux-proxy emission-line
    estimator.  If that one-zone estimate is unsuccessful, it uses O+/O++ and
    He+/He++ through the same two-zone O/He machinery used by ``calc_icfs`` at
    a representative split-line Teff, then re-estimates OIII and HeII Teff
    constraints at ``logU_low`` and ``logU_high``.
    """

    teff: float = math.nan
    teff_bb: float = math.nan
    teff_initial: float = math.nan
    teff_o3: float = math.nan
    teff_heii: float = math.nan
    teff_o3_low: float = math.nan
    teff_heii_high: float = math.nan
    logu: float = math.nan
    logu_low: float = math.nan
    logu_high: float = math.nan
    logu_eff: float = math.nan
    weight_high: float = math.nan
    oiii_5007_hbeta: float = math.nan
    heii4686_hbeta: float = math.nan
    f_o2_obs: float = math.nan
    f_he2_obs: float = math.nan
    success: bool = False
    status: str = ""
    line_result: Optional[PieTeffFluxProxyResult] = None
    line_ratios_from_ions: Optional[PieLineRatiosFromIonsResult] = None
    diagnostics: Dict[str, Any] = field(default_factory=dict)

    @property
    def message(self) -> str:
        return str(self.status)


def _flux_proxy_logu_value(
    *,
    oiii_hbeta: float,
    heii_hbeta: float = 0.0,
    heii_detection_limit: float = 0.02,
    flux_logu_a: float = -3.6393,
    flux_logu_b: float = 0.21334,
    flux_logu_heii_c: float = 0.0,
) -> float:
    if oiii_hbeta <= 0.0 or not math.isfinite(float(oiii_hbeta)):
        return math.nan
    logu = float(flux_logu_a) + float(flux_logu_b) * math.log10(float(oiii_hbeta))
    if heii_hbeta >= float(heii_detection_limit):
        logu += float(flux_logu_heii_c) * math.log10(1.0 + float(heii_hbeta))
    return float(logu)


def eval_ohe_teff_grid_python(
    teff_grid: Sequence[float],
    *,
    te: float,
    ne: float,
    logu: float,
    atomic_data_root: Optional[str | Path] = None,
    solver: str = "python",
    pie_cpp_lib: Optional[str | Path] = None,
) -> Tuple[List[float], List[float]]:
    """Evaluate O++ and He++ PIE fractions over a Teff grid in Python."""
    out_o: List[float] = []
    out_he: List[float] = []
    call_solver = "cpp" if str(solver).lower() == "cpp" else "python"
    for teff in teff_grid:
        try:
            out_o.append(float(calc_ion_fractions(
                "O III", te=float(te), ne=float(ne), logu=float(logu), teff=float(teff),
                atomic_data_root=atomic_data_root, solver=call_solver, pie_cpp_lib=pie_cpp_lib,
            )))
        except Exception:
            out_o.append(math.nan)
        try:
            out_he.append(float(calc_ion_fractions(
                "He III", te=float(te), ne=float(ne), logu=float(logu), teff=float(teff),
                atomic_data_root=atomic_data_root, solver=call_solver, pie_cpp_lib=pie_cpp_lib,
            )))
        except Exception:
            out_he.append(math.nan)
    return out_o, out_he


def eval_ohe_teff_grid(
    teff_grid: Sequence[float],
    *,
    te: float,
    ne: float,
    logu: float,
    atomic_data_root: Optional[str | Path] = None,
    solver: str = "auto",
    pie_cpp_lib: Optional[str | Path] = None,
) -> Tuple[List[float], List[float], str, bool]:
    """Evaluate O++/He++ fractions over a Teff grid using Python or C++.

    Returns ``(f_o2, f_he2, solver_effective, cpp_fallback)``.
    """
    requested = str(solver or "auto").lower()
    if requested not in {"python", "cpp", "auto"}:
        requested = "auto"
    if requested in {"cpp", "auto"}:
        try:
            fo, fhe = eval_ohe_teff_grid_cpp(
                teff_grid, te=te, ne=ne, logu=logu,
                atomic_data_root=atomic_data_root, pie_cpp_lib=pie_cpp_lib,
            )
            return fo, fhe, "cpp", False
        except Exception:
            if requested == "cpp":
                raise
    fo, fhe = eval_ohe_teff_grid_python(
        teff_grid, te=te, ne=ne, logu=logu,
        atomic_data_root=atomic_data_root, solver="python", pie_cpp_lib=pie_cpp_lib,
    )
    return fo, fhe, "python", requested in {"cpp", "auto"}


def _ct_proxy_interpolate_crossing(x0: float, y0: float, x1: float, y1: float) -> float:
    if not (math.isfinite(y0) and math.isfinite(y1)) or y0 == y1:
        return 0.5 * (x0 + x1)
    frac = -y0 / (y1 - y0)
    return float(x0 + max(0.0, min(1.0, frac)) * (x1 - x0))


def _ct_proxy_parabolic_min(x0: float, y0: float, x1: float, y1: float, x2: float, y2: float) -> float:
    denom = (x0 - x1) * (x0 - x2) * (x1 - x2)
    if denom == 0.0 or not all(math.isfinite(v) for v in (x0, y0, x1, y1, x2, y2)):
        return x1
    a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / denom
    b = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / denom
    if a <= 0.0 or not math.isfinite(a) or not math.isfinite(b):
        return x1
    xm = -b / (2.0 * a)
    return float(min(max(xm, min(x0, x2)), max(x0, x2)))


def _ct_proxy_grid(
    *,
    te: float,
    ne: float,
    logu: float,
    teff_bounds: Tuple[float, float],
    grid_size: int,
    atomic_data_root: Optional[str | Path],
    solver: str,
    pie_cpp_lib: Optional[str | Path],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, str, bool]:
    n = max(12, int(grid_size))
    lo, hi = math.log10(float(teff_bounds[0])), math.log10(float(teff_bounds[1]))
    logt = np.linspace(lo, hi, n)
    teff_grid = np.power(10.0, logt)
    fo, fhe, eff, fb = eval_ohe_teff_grid(
        teff_grid, te=te, ne=ne, logu=logu,
        atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib,
    )
    return logt, np.asarray(fo, dtype=float), np.asarray(fhe, dtype=float), eff, fb


def solve_teff_o3_flux_proxy(
    *,
    oiii_hbeta: float,
    te: float,
    ne: float,
    logu: float,
    scale_o3: float = 13.292,
    teff_bounds: Tuple[float, float] = (30000.0, 300000.0),
    grid_size: int = 40,
    atomic_data_root: Optional[str | Path] = None,
    solver: str = "auto",
    pie_cpp_lib: Optional[str | Path] = None,
) -> Tuple[float, float, bool, str, bool]:
    """Return ``Teff_O3`` from [O III]/Hbeta alone at fixed logU."""
    if oiii_hbeta <= 0.0 or scale_o3 <= 0.0 or not math.isfinite(float(logu)):
        return math.nan, math.nan, False, "python", False
    logt, fo, _fhe, eff, fb = _ct_proxy_grid(
        te=te, ne=ne, logu=logu, teff_bounds=teff_bounds, grid_size=grid_size,
        atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib,
    )
    ro = float(scale_o3) * fo
    with np.errstate(invalid="ignore", divide="ignore"):
        g = np.log10(ro) - math.log10(float(oiii_hbeta))
    valid = np.flatnonzero(np.isfinite(g))
    if len(valid) == 0:
        return math.nan, math.nan, False, eff, fb
    root = None
    for i0, i1 in zip(valid[:-1], valid[1:]):
        g0 = float(g[i0]); g1 = float(g[i1])
        if g0 == 0.0 or g0 * g1 <= 0.0:
            root = _ct_proxy_interpolate_crossing(float(logt[i0]), g0, float(logt[i1]), g1)
            break
    if root is None:
        i = int(valid[np.nanargmin(np.abs(g[valid]))])
        root = float(logt[i])
    teff = float(10.0 ** root)
    model = float(np.interp(root, logt, ro)) if len(logt) > 1 else math.nan
    ok = math.isfinite(model) and model > 0.0 and abs(math.log10(model) - math.log10(float(oiii_hbeta))) <= 0.05
    return teff, model, bool(ok), eff, fb


def solve_teff_heii_flux_proxy(
    *,
    heii_hbeta: float,
    te: float,
    ne: float,
    logu: float,
    scale_he2: float = 0.96269,
    teff_bounds: Tuple[float, float] = (30000.0, 300000.0),
    grid_size: int = 40,
    atomic_data_root: Optional[str | Path] = None,
    solver: str = "auto",
    pie_cpp_lib: Optional[str | Path] = None,
) -> Tuple[float, float, bool, str, bool]:
    """Return ``Teff_HeII`` from He II/Hbeta alone at fixed logU."""
    if heii_hbeta <= 0.0 or scale_he2 <= 0.0 or not math.isfinite(float(logu)):
        return math.nan, math.nan, False, "python", False
    logt, _fo, fhe, eff, fb = _ct_proxy_grid(
        te=te, ne=ne, logu=logu, teff_bounds=teff_bounds, grid_size=grid_size,
        atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib,
    )
    rhe = float(scale_he2) * fhe
    with np.errstate(invalid="ignore", divide="ignore"):
        g = np.log10(rhe) - math.log10(float(heii_hbeta))
    valid = np.flatnonzero(np.isfinite(g))
    if len(valid) == 0:
        return math.nan, math.nan, False, eff, fb
    root = None
    for i0, i1 in zip(valid[:-1], valid[1:]):
        g0 = float(g[i0]); g1 = float(g[i1])
        if g0 == 0.0 or g0 * g1 <= 0.0:
            root = _ct_proxy_interpolate_crossing(float(logt[i0]), g0, float(logt[i1]), g1)
            break
    if root is None:
        i = int(valid[np.nanargmin(np.abs(g[valid]))])
        root = float(logt[i])
    teff = float(10.0 ** root)
    model = float(np.interp(root, logt, rhe)) if len(logt) > 1 else math.nan
    ok = math.isfinite(model) and model > 0.0 and abs(math.log10(model) - math.log10(float(heii_hbeta))) <= 0.05
    return teff, model, bool(ok), eff, fb


def solve_teff_logu_flux_proxy(
    *,
    oiii_hbeta: float,
    heii_hbeta: float = 0.0,
    te: float = 10000.0,
    ne: float = 1000.0,
    scale_o3: float = 13.292,
    scale_he2: float = 0.96269,
    heii_detection_limit: float = 0.02,
    flux_logu_a: float = -3.6393,
    flux_logu_b: float = 0.21334,
    flux_logu_heii_c: float = 0.0,
    teff_bounds: Tuple[float, float] = (30000.0, 300000.0),
    grid_size: int = 40,
    teff_max: float = 300000.0,
    split_diagnostics: bool = True,
    strong_heii_limit: float = 0.5,
    low_oiii_strong_heii_limit: float = 8.0,
    early_split_shortcut: bool = True,
    early_split_dex: float = 0.5,
    atomic_data_root: Optional[str | Path] = None,
    solver: str = "auto",
    pie_cpp_lib: Optional[str | Path] = None,
) -> PieTeffFluxProxyResult:
    """Solve the flux-ratio PIE proxy Teff/logU diagnostic for one object."""
    heii_fit = float(heii_hbeta) if float(heii_hbeta) >= float(heii_detection_limit) else 0.0
    logu = _flux_proxy_logu_value(
        oiii_hbeta=float(oiii_hbeta), heii_hbeta=heii_fit,
        heii_detection_limit=heii_detection_limit,
        flux_logu_a=flux_logu_a, flux_logu_b=flux_logu_b,
        flux_logu_heii_c=flux_logu_heii_c,
    )
    f_o2_req = (float(oiii_hbeta) / float(scale_o3)) if float(scale_o3) > 0.0 else math.nan
    f_he2_req = (float(heii_hbeta) / float(scale_he2)) if float(scale_he2) > 0.0 else math.nan
    proxy_reasons: List[str] = []
    if math.isfinite(f_o2_req) and f_o2_req > 1.0:
        proxy_reasons.append("[O III]/Hbeta requires proxy f(O++) > 1 for the adopted OIII scale")
    if float(heii_hbeta) >= float(heii_detection_limit) and math.isfinite(f_he2_req) and f_he2_req > 1.0:
        proxy_reasons.append("He II/Hbeta requires proxy f(He++) > 1 for the adopted HeII scale")
    res = PieTeffFluxProxyResult(
        logu=logu,
        oiii_hbeta_obs=float(oiii_hbeta),
        heii4686_hbeta_obs=float(heii_hbeta),
        scale_o3=float(scale_o3),
        scale_he2=float(scale_he2),
        f_o2_required=f_o2_req,
        f_he2_required=f_he2_req,
        proxy_feasible=(len(proxy_reasons) == 0),
        proxy_infeasibility_reasons=tuple(proxy_reasons),
        solver_requested=str(solver or "auto"),
    )
    if not math.isfinite(logu):
        res.status = "pie_proxy_invalid_logu"
        return res

    teff_o3, ro_o3, o3_ok, eff, fb = solve_teff_o3_flux_proxy(
        oiii_hbeta=float(oiii_hbeta), te=te, ne=ne, logu=logu, scale_o3=scale_o3,
        teff_bounds=(float(teff_bounds[0]), float(teff_max)), grid_size=grid_size,
        atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib,
    )
    res.solver_effective = eff
    res.cpp_fallback = bool(fb)

    if heii_fit <= 0.0:
        res.teff = teff_o3
        res.oiii_model = ro_o3
        res.f_o2_model = (float(ro_o3) / float(scale_o3)) if float(scale_o3) > 0.0 and math.isfinite(float(ro_o3)) else math.nan
        if math.isfinite(float(ro_o3)) and float(ro_o3) > 0.0 and float(oiii_hbeta) > 0.0:
            res.residuals = (math.log10(float(ro_o3)) - math.log10(float(oiii_hbeta)), math.nan)
        res.success = bool(o3_ok)
        res.status = "pie_proxy_weak_heii_as_o3_only" if heii_hbeta > 0.0 else "pie_proxy_o3_only"
        if not o3_ok:
            res.status += "_approx"
        return res

    teff_he, rhe_he, he_ok, eff2, fb2 = solve_teff_heii_flux_proxy(
        heii_hbeta=heii_fit, te=te, ne=ne, logu=logu, scale_he2=scale_he2,
        teff_bounds=(float(teff_bounds[0]), float(teff_max)), grid_size=grid_size,
        atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib,
    )
    res.teff_o3 = teff_o3
    res.teff_heii = teff_he
    if res.solver_effective != "cpp":
        res.solver_effective = eff2
    res.cpp_fallback = res.cpp_fallback or bool(fb2)

    if (
        bool(early_split_shortcut)
        and heii_fit >= float(strong_heii_limit)
        and float(oiii_hbeta) <= float(low_oiii_strong_heii_limit)
        and math.isfinite(teff_o3)
        and math.isfinite(teff_he)
        and teff_he >= 0.995 * float(teff_max)
        and abs(math.log10(teff_he) - math.log10(teff_o3)) >= float(early_split_dex)
    ):
        res.teff = math.nan
        res.oiii_model = ro_o3
        res.heii_model = rhe_he
        res.f_o2_model = (float(ro_o3) / float(scale_o3)) if float(scale_o3) > 0.0 and math.isfinite(float(ro_o3)) else math.nan
        res.f_he2_model = (float(rhe_he) / float(scale_he2)) if float(scale_he2) > 0.0 and math.isfinite(float(rhe_he)) else math.nan
        r_o = (math.log10(float(ro_o3)) - math.log10(float(oiii_hbeta))) if math.isfinite(float(ro_o3)) and float(ro_o3) > 0.0 and float(oiii_hbeta) > 0.0 else math.nan
        r_he = (math.log10(float(rhe_he)) - math.log10(heii_fit)) if math.isfinite(float(rhe_he)) and float(rhe_he) > 0.0 and heii_fit > 0.0 else math.nan
        res.residuals = (float(r_o), float(r_he))
        res.success = False
        res.status = "pie_proxy_heii_split_shortcut_no_common_teff_no_physical_solution_below_cap"
        return res

    logt, fo, fhe, eff3, fb3 = _ct_proxy_grid(
        te=te, ne=ne, logu=logu, teff_bounds=(float(teff_bounds[0]), float(teff_max)),
        grid_size=grid_size, atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib,
    )
    if res.solver_effective != "cpp":
        res.solver_effective = eff3
    res.cpp_fallback = res.cpp_fallback or bool(fb3)
    ro = float(scale_o3) * fo
    rhe = float(scale_he2) * fhe
    valid = np.isfinite(ro) & (ro > 0.0) & np.isfinite(rhe) & (rhe > 0.0)
    if not np.any(valid):
        res.status = "pie_proxy_heii_no_valid_grid"
        return res
    with np.errstate(invalid="ignore", divide="ignore"):
        score = np.full_like(logt, np.inf, dtype=float)
        score[valid] = (np.log10(ro[valid]) - math.log10(float(oiii_hbeta))) ** 2 + (np.log10(rhe[valid]) - math.log10(heii_fit)) ** 2
    i = int(np.nanargmin(score))
    x = float(logt[i])
    best = float(score[i])
    if 0 < i < len(logt)-1:
        xp = _ct_proxy_parabolic_min(float(logt[i-1]), float(score[i-1]), float(logt[i]), float(score[i]), float(logt[i+1]), float(score[i+1]))
        rop = float(np.interp(xp, logt, ro)); rhep = float(np.interp(xp, logt, rhe))
        if rop > 0.0 and rhep > 0.0:
            sp = (math.log10(rop) - math.log10(float(oiii_hbeta)))**2 + (math.log10(rhep) - math.log10(heii_fit))**2
            if math.isfinite(sp) and sp <= best:
                x, best = xp, sp
    teff = float(10.0 ** x)
    res.teff = teff
    res.oiii_model = float(np.interp(x, logt, ro))
    res.heii_model = float(np.interp(x, logt, rhe))
    res.f_o2_model = (float(res.oiii_model) / float(scale_o3)) if float(scale_o3) > 0.0 and math.isfinite(float(res.oiii_model)) else math.nan
    res.f_he2_model = (float(res.heii_model) / float(scale_he2)) if float(scale_he2) > 0.0 and math.isfinite(float(res.heii_model)) else math.nan
    r_o = (math.log10(float(res.oiii_model)) - math.log10(float(oiii_hbeta))) if math.isfinite(float(res.oiii_model)) and float(res.oiii_model) > 0.0 and float(oiii_hbeta) > 0.0 else math.nan
    r_he = (math.log10(float(res.heii_model)) - math.log10(heii_fit)) if math.isfinite(float(res.heii_model)) and float(res.heii_model) > 0.0 and heii_fit > 0.0 else math.nan
    res.residuals = (float(r_o), float(r_he))
    ok = math.isfinite(best) and best <= 2.5e-3
    capped = bool(teff >= 0.995 * float(teff_max) and not ok)
    if capped:
        res.teff = math.nan
        res.success = False
        res.status = "pie_proxy_heii_no_physical_solution_below_cap"
    else:
        res.success = bool(ok)
        res.status = "pie_proxy_heii" if ok else "pie_proxy_heii_approx"
    if split_diagnostics:
        if (o3_ok and he_ok and math.isfinite(teff_o3) and math.isfinite(teff_he)
                and abs(math.log10(teff_o3) - math.log10(teff_he)) > 0.15):
            res.status += "_split_tension"
        elif not (o3_ok and he_ok):
            res.status += "_split_incomplete"
    return res


def calc_teff_emis(
    *,
    te: float = 10000.0,
    ne: float = 1000.0,
    hbeta: Optional[float] = None,
    oiii_5007: Optional[float] = None,
    heii_4686: Optional[float] = None,
    oiii_hbeta: Optional[float] = None,
    heii4686_hbeta: Optional[float] = None,
    scale_o3: float = 13.292,
    scale_he2: float = 0.96269,
    heii_detection_limit: float = 0.02,
    flux_logu_a: float = -3.6393,
    flux_logu_b: float = 0.21334,
    flux_logu_heii_c: float = 0.0,
    teff_bounds: Tuple[float, float] = (30000.0, 300000.0),
    grid_size: int = 40,
    teff_max: float = 300000.0,
    split_diagnostics: bool = True,
    strong_heii_limit: float = 0.5,
    low_oiii_strong_heii_limit: float = 8.0,
    early_split_shortcut: bool = True,
    early_split_dex: float = 0.5,
    atomic_data_root: Optional[str | Path] = None,
    solver: str = "auto",
    pie_cpp_lib: Optional[str | Path] = None,
    method: str = "flux_proxy",
    **kwargs,
) -> PieTeffFluxProxyResult | TeffLogULineRatioSolution:
    """Emission-line Teff diagnostic from [O III]/Hbeta and He II/Hbeta.

    By default this uses the same calibrated flux-proxy PIE estimator as the
    ApJS benchmark: only the observed [O III]5007/Hbeta and He II4686/Hbeta
    ratios enter the Teff estimate.  Abundance keywords such as ``o_h`` and
    ``he_h`` are accepted for backward compatibility but are ignored in the
    default ``method="flux_proxy"`` mode.

    To run the older abundance-dependent physical line-ratio inverse problem,
    use ``method="abundance"`` or call
    :func:`solve_teff_logu_from_o3_he2_lines` directly.
    """
    m = str(method or "flux_proxy").lower().replace("-", "_")
    if m in {"abundance", "physical", "line_ratio_physical", "abundance_pie"}:
        return solve_teff_logu_from_o3_he2_lines(
            te=te, ne=ne, hbeta=hbeta, oiii_5007=oiii_5007, heii_4686=heii_4686,
            oiii_hbeta=oiii_hbeta, heii4686_hbeta=heii4686_hbeta,
            atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib,
            **kwargs,
        )
    if m not in {"flux", "flux_proxy", "proxy", "emis"}:
        raise ValueError("method must be 'flux_proxy' or 'abundance'")
    obs_oiii_hb, obs_heii_hb = _resolve_o3_he2_line_ratios(
        hbeta=hbeta,
        oiii_5007=oiii_5007,
        heii_4686=heii_4686,
        oiii_hbeta=oiii_hbeta,
        heii4686_hbeta=heii4686_hbeta,
    )
    res = solve_teff_logu_flux_proxy(
        oiii_hbeta=float(obs_oiii_hb),
        heii_hbeta=float(obs_heii_hb),
        te=float(te),
        ne=float(ne),
        scale_o3=float(scale_o3),
        scale_he2=float(scale_he2),
        heii_detection_limit=float(heii_detection_limit),
        flux_logu_a=float(flux_logu_a),
        flux_logu_b=float(flux_logu_b),
        flux_logu_heii_c=float(flux_logu_heii_c),
        teff_bounds=teff_bounds,
        grid_size=int(grid_size),
        teff_max=float(teff_max),
        split_diagnostics=bool(split_diagnostics),
        strong_heii_limit=float(strong_heii_limit),
        low_oiii_strong_heii_limit=float(low_oiii_strong_heii_limit),
        early_split_shortcut=bool(early_split_shortcut),
        early_split_dex=float(early_split_dex),
        atomic_data_root=atomic_data_root,
        solver=solver,
        pie_cpp_lib=pie_cpp_lib,
    )
    # Preserve user-supplied abundance/ionic context for examples and reports.
    # These values are metadata only in flux-proxy mode and do not enter the
    # Teff estimate.
    for _name in ("o_h", "he_h", "o_plus", "o_plusplus", "he_plus", "he_plusplus"):
        if _name in kwargs and kwargs[_name] is not None:
            try:
                setattr(res, _name, float(kwargs[_name]))
            except Exception:
                pass
    if any(_name in kwargs for _name in ("o_h", "he_h", "o_plus", "o_plusplus", "he_plus", "he_plusplus")):
        res.abundance_source = "user_metadata_not_used_flux_proxy"
    return res



def _hybrid_geometric_mean(values: Sequence[float]) -> float:
    vals = [float(v) for v in values if math.isfinite(float(v)) and float(v) > 0.0]
    if not vals:
        return math.nan
    return float(10.0 ** (sum(math.log10(v) for v in vals) / len(vals)))


def calc_teff_hybrid(
    *,
    te: float,
    ne: float,
    o_plus: Optional[float] = None,
    o_plusplus: Optional[float] = None,
    he_plus: Optional[float] = None,
    he_plusplus: Optional[float] = None,
    hbeta: float = 100.0,
    flux_source: str = "from_ions",
    oiii_5007: Optional[float] = None,
    heii_4686: Optional[float] = None,
    oiii_hbeta: Optional[float] = None,
    heii4686_hbeta: Optional[float] = None,
    scale_o3: float = 13.292,
    scale_he2: float = 0.96269,
    heii_detection_limit: float = 0.02,
    flux_logu_a: float = -3.6393,
    flux_logu_b: float = 0.21334,
    flux_logu_heii_c: float = 0.0,
    teff_bounds: Tuple[float, float] = (30000.0, 300000.0),
    grid_size: int = 40,
    teff_max: float = 300000.0,
    teff_representative: str = "geometric_mean",
    solver: str = "auto",
    atomic_data_root: Optional[str | Path] = None,
    pie_cpp_lib: Optional[str | Path] = None,
    chianti_root: Optional[str | Path] = None,
    pop_solver: Optional[str] = None,
    eps_hbeta: Optional[float] = None,
    eps_oiii_5007: Optional[float] = None,
    eps_heii_4686: Optional[float] = None,
    hheo_grid_size: int = 501,
    two_zone_nhigh: int = 17,
    logu_high_min: float = -4.0,
    logu_high_max: float = -2.0,
    adaptive_logu_high_ranges: object = "default",
) -> PieTeffHybridResult:
    """Hybrid Teff/logU diagnostic from ionic abundances.

    The default ``flux_source='from_ions'`` does not require observed line
    fluxes.  It predicts [O III]5007/Hbeta from supplied O++/H+ and, when
    available, He II4686/Hbeta from supplied He++/H+ using emissivities at
    ``te`` and ``ne``.  The predicted ratios are then passed to
    :func:`calc_teff_emis`.

    ``o_plusplus`` is required for ``flux_source='from_ions'``.  ``he_plusplus``
    is optional; when it is omitted the emission proxy runs in its OIII-only
    branch.  ``o_plus`` and ``he_plus`` are only required for the optional
    two-zone ionic fallback used after a failed one-zone emission estimate.

    If the one-zone flux-proxy estimate succeeds, its Teff/logU are returned.
    If it fails and O+/O++ plus He+/He++ are available, the routine uses the
    same two-zone O/He machinery used by :func:`calc_icfs`; the resulting
    ``logU_low`` and ``logU_high`` are used to compute constrained OIII-only
    and HeII-only Teff estimates.  If those ionic constraints are incomplete,
    the one-zone emission result is returned without attempting the two-zone
    fallback.
    """
    fs = str(flux_source or "from_ions").lower().replace("-", "_")
    ratios_obj: Optional[PieLineRatiosFromIonsResult] = None
    if o_plusplus is None and fs in {"from_ions", "ions", "auto"} and not (
        fs == "auto" and (oiii_hbeta is not None or (oiii_5007 is not None and hbeta is not None))
    ):
        raise ValueError("o_plusplus is required when calc_teff_hybrid predicts [O III]5007/Hbeta from ionic abundances")
    if fs in {"from_ions", "ions", "auto"} and not (
        fs == "auto" and (oiii_hbeta is not None or (oiii_5007 is not None and hbeta is not None))
    ):
        ratios_obj = calc_line_ratios_from_ions(
            te=float(te), ne=float(ne), o_plusplus=float(o_plusplus),
            he_plusplus=None if he_plusplus is None else float(he_plusplus),
            hbeta=float(hbeta), chianti_root=chianti_root, pop_solver=pop_solver,
            eps_hbeta=eps_hbeta, eps_oiii_5007=eps_oiii_5007, eps_heii_4686=eps_heii_4686,
        )
        oiii_hbeta_use = float(ratios_obj.oiii_5007_hbeta)
        heii_hbeta_use = float(ratios_obj.heii4686_hbeta)
    else:
        oiii_hbeta_use, heii_hbeta_use = _resolve_o3_he2_line_ratios(
            hbeta=float(hbeta) if hbeta is not None else None,
            oiii_5007=oiii_5007,
            heii_4686=heii_4686,
            oiii_hbeta=oiii_hbeta,
            heii4686_hbeta=heii4686_hbeta,
        )
    line_res = calc_teff_emis(
        te=float(te), ne=float(ne), hbeta=float(hbeta),
        oiii_hbeta=float(oiii_hbeta_use), heii4686_hbeta=float(heii_hbeta_use),
        scale_o3=float(scale_o3), scale_he2=float(scale_he2),
        heii_detection_limit=float(heii_detection_limit),
        flux_logu_a=float(flux_logu_a), flux_logu_b=float(flux_logu_b), flux_logu_heii_c=float(flux_logu_heii_c),
        teff_bounds=teff_bounds, grid_size=int(grid_size), teff_max=float(teff_max),
        atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib,
        o_plus=o_plus, o_plusplus=o_plusplus, he_plus=he_plus, he_plusplus=he_plusplus,
    )
    f_o2_obs = math.nan
    if o_plus is not None and o_plusplus is not None and (float(o_plus) + float(o_plusplus)) > 0.0:
        f_o2_obs = float(o_plusplus) / (float(o_plus) + float(o_plusplus))
    f_he2_obs = math.nan
    if he_plus is not None and he_plusplus is not None and (float(he_plus) + float(he_plusplus)) > 0.0:
        f_he2_obs = float(he_plusplus) / (float(he_plus) + float(he_plusplus))
    out = PieTeffHybridResult(
        teff=float(line_res.teff_bb) if math.isfinite(float(line_res.teff_bb)) else math.nan,
        teff_bb=float(line_res.teff_bb) if math.isfinite(float(line_res.teff_bb)) else math.nan,
        teff_initial=float(line_res.teff_bb) if math.isfinite(float(line_res.teff_bb)) else math.nan,
        teff_o3=float(getattr(line_res, "teff_o3", math.nan)),
        teff_heii=float(getattr(line_res, "teff_heii", math.nan)),
        logu=float(getattr(line_res, "logu", math.nan)),
        oiii_5007_hbeta=float(oiii_hbeta_use),
        heii4686_hbeta=float(heii_hbeta_use),
        f_o2_obs=f_o2_obs,
        f_he2_obs=f_he2_obs,
        success=bool(getattr(line_res, "success", False)),
        status="hybrid_emis_success" if bool(getattr(line_res, "success", False)) else "hybrid_emis_failed_using_ionic_logu_constraints",
        line_result=line_res,
        line_ratios_from_ions=ratios_obj,
        diagnostics={"flux_source": fs},
    )
    if out.success:
        return out

    have_twozone_constraints = all(v is not None for v in (o_plus, o_plusplus, he_plus, he_plusplus))
    if not have_twozone_constraints:
        missing = [
            name for name, value in (
                ("o_plus", o_plus),
                ("o_plusplus", o_plusplus),
                ("he_plus", he_plus),
                ("he_plusplus", he_plusplus),
            )
            if value is None
        ]
        out.status = "hybrid_emis_failed_missing_ionic_twozone_constraints"
        out.diagnostics["missing_twozone_inputs"] = missing
        out.diagnostics["line_status"] = getattr(line_res, "status", "")
        return out

    rep = str(teff_representative or "geometric_mean").lower().replace("-", "_")
    if rep in {"arithmetic", "arithmetic_mean", "mean"}:
        vals = [v for v in (out.teff_o3, out.teff_heii) if math.isfinite(float(v)) and float(v) > 0.0]
        teff_rep = float(sum(vals) / len(vals)) if vals else math.nan
    else:
        teff_rep = _hybrid_geometric_mean((out.teff_o3, out.teff_heii))
    if not math.isfinite(teff_rep):
        teff_rep = float(teff_bounds[0])
    out.teff_initial = float(teff_rep)
    try:
        icf_res = calc_icfs(
            teff=float(teff_rep), te=float(te), ne=float(ne),
            o_plus=float(o_plus), o_plusplus=float(o_plusplus),
            he_plus=float(he_plus), he_plusplus=float(he_plusplus),
            atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib,
            hheo_grid_size=int(hheo_grid_size), two_zone_nhigh=int(two_zone_nhigh),
            logu_high_min=float(logu_high_min), logu_high_max=float(logu_high_max),
            adaptive_logu_high_ranges=adaptive_logu_high_ranges,
            return_ion_fractions=False, return_diagnostics=True,
        )
        tz = icf_res.two_zone
        out.logu_low = float(tz.logu_low) if tz.logu_low is not None else math.nan
        out.logu_high = float(tz.logu_high) if tz.logu_high is not None else math.nan
        out.weight_high = float(tz.weight_high) if tz.weight_high is not None else math.nan
        if math.isfinite(out.logu_low) and math.isfinite(out.logu_high) and math.isfinite(out.weight_high):
            out.logu_eff = (1.0 - out.weight_high) * out.logu_low + out.weight_high * out.logu_high
        out.diagnostics["icf_two_zone"] = {
            "logu_low": out.logu_low,
            "logu_high": out.logu_high,
            "weight_high": out.weight_high,
            "n_valid": getattr(tz, "n_valid", None),
        }
    except Exception as exc:
        out.status = "hybrid_emis_failed_ionic_logu_failed"
        out.diagnostics["icf_error"] = str(exc)
        return out

    if math.isfinite(out.logu_low):
        out.teff_o3_low, o3_model_low, o3_ok_low, eff_o3, fb_o3 = solve_teff_o3_flux_proxy(
            oiii_hbeta=float(oiii_hbeta_use), te=float(te), ne=float(ne), logu=float(out.logu_low),
            scale_o3=float(scale_o3), teff_bounds=teff_bounds, grid_size=int(grid_size),
            atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib,
        )
        out.diagnostics["o3_low_model"] = o3_model_low
        out.diagnostics["o3_low_success"] = bool(o3_ok_low)
    if math.isfinite(out.logu_high):
        out.teff_heii_high, he_model_high, he_ok_high, eff_he, fb_he = solve_teff_heii_flux_proxy(
            heii_hbeta=float(heii_hbeta_use), te=float(te), ne=float(ne), logu=float(out.logu_high),
            scale_he2=float(scale_he2), teff_bounds=teff_bounds, grid_size=int(grid_size),
            atomic_data_root=atomic_data_root, solver=solver, pie_cpp_lib=pie_cpp_lib,
        )
        out.diagnostics["heii_high_model"] = he_model_high
        out.diagnostics["heii_high_success"] = bool(he_ok_high)
    # Only let the ionic two-zone fallback replace the final Teff when both
    # the low-zone OIII and high-zone HeII constraints are available.  If the
    # fallback is one-sided/incomplete, a value such as Teff_O3_low alone can be
    # misleading (e.g. Hb 4 shell).  In that case keep a split-line summary from
    # the initial one-zone OIII/HeII diagnostics instead of promoting the
    # incomplete fallback to the final hybrid Teff.
    twozone_teff = _hybrid_geometric_mean((out.teff_o3_low, out.teff_heii_high))
    twozone_complete = bool(
        math.isfinite(out.logu_low)
        and math.isfinite(out.logu_high)
        and math.isfinite(out.teff_o3_low)
        and math.isfinite(out.teff_heii_high)
    )
    split_teff = _hybrid_geometric_mean((out.teff_o3, out.teff_heii))
    if twozone_complete:
        out.teff = twozone_teff
        out.status = "hybrid_twozone_ionic_logu_constrained"
    else:
        out.teff = split_teff if math.isfinite(split_teff) else twozone_teff
        out.status = "hybrid_twozone_ionic_logu_incomplete_split_summary"
    out.teff_bb = out.teff
    out.logu = out.logu_eff if math.isfinite(out.logu_eff) else out.logu
    out.success = bool(twozone_complete and math.isfinite(out.teff) and math.isfinite(out.logu_low) and math.isfinite(out.logu_high))
    out.diagnostics["twozone_teff_complete"] = twozone_complete
    out.diagnostics["twozone_teff_candidate"] = twozone_teff
    out.diagnostics["split_teff_candidate"] = split_teff
    return out


def calc_teff_emis_abundance(*args, **kwargs):
    """Older abundance-dependent emission-line Teff/logU inverse diagnostic."""
    return solve_teff_logu_from_o3_he2_lines(*args, **kwargs)


def calc_teff_ions(*args, **kwargs):
    """Ionic-fraction Teff diagnostic formerly named ``solve_teff_logu_from_o_he``."""
    return solve_teff_logu_from_o_he(*args, **kwargs)


def calc_teff_twozone_ions(*args, **kwargs):
    """Two-zone ionic-fraction Teff diagnostic formerly named ``solve_teff_logu_twozone_from_o_he``."""
    return solve_teff_logu_twozone_from_o_he(*args, **kwargs)


def calc_teff(*args, method: str = "flux_proxy", **kwargs):
    """Unified Teff helper for PIE diagnostics."""
    m = str(method).lower().replace("-", "_")
    if m in {"flux", "flux_proxy", "proxy"}:
        return solve_teff_logu_flux_proxy(*args, **kwargs)
    if m in {"emis", "emission", "lines", "line_ratio"}:
        return calc_teff_emis(*args, **kwargs)
    if m in {"ions", "ionic", "ionic_fractions"}:
        return calc_teff_ions(*args, **kwargs)
    if m in {"hybrid", "ions_emis", "emis_ions"}:
        return calc_teff_hybrid(*args, **kwargs)
    if m in {"twozone_ions", "two_zone_ions", "twozone", "two_zone"}:
        return calc_teff_twozone_ions(*args, **kwargs)
    raise ValueError(f"unknown PIE Teff method {method!r}")


__all__ = [
    "calc_icfs",
    "calc_ion_fractions",
    "eval_ohe_teff_grid_cpp",
    "eval_ohe_teff_grid_python",
    "eval_ohe_teff_grid",
    "eval_teff_logu_proxy_many_cpp",
    "PieTeffFluxProxyResult",
    "solve_teff_logu_flux_proxy",
    "solve_teff_o3_flux_proxy",
    "solve_teff_heii_flux_proxy",
    "calc_teff",
    "calc_teff_emis",
    "calc_teff_emis_abundance",
    "calc_teff_hybrid",
    "calc_line_ratios_from_ions",
    "PieTeffHybridResult",
    "PieLineRatiosFromIonsResult",
    "calc_teff_ions",
    "calc_teff_twozone_ions",
    "solve_teff_logu_from_o_he",
    "solve_teff_logu_from_o3_he2_lines",
    "solve_teff_logu_twozone_from_o_he",
    "IcfValue",
    "TwoZoneSolution",
    "TeffLogUSolution",
    "TeffLogULineRatioSolution",
    "TeffLogUTwoZoneDiagnostic",
    "ValidityInfo",
    "PieIcfPublicResult",
]
