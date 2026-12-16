"""Private M12.8a comparison contract; no external solver invocation.

Canonical spectra are incident energy flux per eV (cgs), not J_nu or
photon flux. The SED class supplies the same piecewise interpolant used by RT.
Readers do not infer undocumented units, zone selection or element abundances.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from types import MappingProxyType
import hashlib
import json
import math
import re

import numpy as np

from .sed import C_CM_S, EV_ERG, RYD_EV, SED

BAND_EV = (RYD_EV, 1000 * RYD_EV)
SYMBOLS = tuple("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn".split())
# Proposed benchmark composition, not an inferred solar table or BHW composition.
TEN = {"H": 1., "He": .1, "C": 2.7e-4, "N": 6.8e-5, "O": 4.9e-4,
       "Ne": 8.5e-5, "Mg": 4.e-5, "Si": 3.2e-5, "S": 1.3e-5, "Fe": 3.2e-5}


def _positive(v, label, zero=False):
    try: v = float(v)
    except (TypeError,ValueError) as exc: raise ValueError(f"invalid {label}") from exc
    if not math.isfinite(v) or v < 0 or (v == 0 and not zero):
        raise ValueError(f"invalid {label}")
    return v


def abundance_vector(values):
    """All H..Zn, linear number relative to H; omitted explicitly disabled."""
    if not set(values) <= set(SYMBOLS) or values.get("H") != 1:
        raise ValueError("require known elements and H=1")
    return {s: _positive(values.get(s, 0.), s, zero=True) for s in SYMBOLS}


def cloudy_abundances(values):
    """Log10(n_Z/n_H); None means explicitly turn element off, never log(0)."""
    return {s: math.log10(a) if a else None for s, a in abundance_vector(values).items()}


def xstar_abundances(values, baseline):
    """Multipliers relative to a caller-verified XSTAR base table, not guessed solar."""
    a = abundance_vector(values)
    if set(baseline) != set(SYMBOLS):
        raise ValueError("require complete verified XSTAR baseline")
    b = abundance_vector(baseline)
    if any(a[s] and not b[s] for s in SYMBOLS):
        raise ValueError("enabled element absent from XSTAR base table")
    return {s: a[s]/b[s] if b[s] else 0. for s in SYMBOLS}


def _flux_sed(energy, flux, interpolation="loglog"):
    # SED integration treats numbers as luminosities; here they are fluxes
    # (per square centimetre). No geometrical factor is introduced.
    return SED(energy, flux, interpolation)


def moments(spectrum, n_H):
    """Incident U_common, U_H (all represented E>=1 Ryd), xi_1_1000 and fluxes."""
    n = _positive(n_H, "n_H")
    lo, hi = BAND_EV
    F = spectrum.ionizing_luminosity(lo, hi)
    phi = spectrum.photon_rate(lo, hi)
    phi_H = spectrum.photon_rate(lo)
    if min(F, phi) <= 0:
        raise ValueError("nonpositive common-band flux")
    U = phi/(n*C_CM_S)
    xi = 4*math.pi*F/n
    return dict(F_ion_erg_cm2_s=F, phi_common_cm2_s=phi, phi_H_cm2_s=phi_H,
                U_common=U, U_H=phi_H/(n*C_CM_S), xi_erg_cm_s=xi,
                mean_energy_erg=F/phi, F_total_erg_cm2_s=spectrum.bolometric_luminosity())


def normalize(shape, n_H, *, convention, value):
    """Normalize entire incident spectrum; never truncate non-ionizing tails.

    convention is U_common, U_H or xi_erg_cm_s, all linear (not logarithms).
    """
    m = moments(shape, n_H)
    if convention not in ("U_common", "U_H", "xi_erg_cm_s"):
        raise ValueError("explicit linear U or xi convention required")
    return shape.normalized("scale", _positive(value, convention)/m[convention])


def from_point_source(luminosity, radius_cm):
    """Radially streaming point source: F_E=L_E/(4 pi r^2)."""
    r = _positive(radius_cm, "radius")
    return luminosity.normalized("scale", 1/(4*math.pi*r*r))


def spectral_match(expected, actual, *, rtol=1e-3):
    """Compare complete represented support and interpolation, not moments alone.

    For identical interpolation, positive power-law or linear intervals are
    checked on the union of knots and at quarter/mid/three-quarter positions.
    This is a sampled gate, not a bound on arbitrary provider reconstruction.
    """
    if not 0 < rtol <= .01:
        raise ValueError("spectral gate must be positive and <=1%")
    a, b = expected.energy_eV, actual.energy_eV
    if (a[0], a[-1]) != (b[0], b[-1]) or expected.interpolation != actual.interpolation:
        raise ValueError("different represented support or interpolant")
    x = np.union1d(a, b)
    nodes = np.unique(np.r_[x, *(x[:-1]*(x[1:]/x[:-1])**f for f in (.25,.5,.75))])
    y, z = expected.evaluate(nodes), actual.evaluate(nodes)
    scale = np.maximum(y, z)
    err = np.divide(abs(y-z), scale, out=np.zeros_like(scale), where=scale>0)
    if np.max(err) > rtol:
        raise ValueError("incident spectral shape/amplitude mismatch")
    return float(np.max(err))


@dataclass(frozen=True)
class ReferenceCase:
    name: str
    n_H: float
    abundance: dict
    spectrum: SED
    mode: str
    temperature_K: float | None
    column_cm2: float
    # All initial reference models are atomic, dust-free, static, fixed density.
    def __post_init__(self):
        if not re.fullmatch(r"[a-z][a-z0-9_]*", self.name):
            raise ValueError("invalid case name")
        object.__setattr__(self, "n_H", _positive(self.n_H, "n_H"))
        object.__setattr__(self, "column_cm2", _positive(self.column_cm2, "column"))
        object.__setattr__(self, "abundance", MappingProxyType(abundance_vector(self.abundance)))
        if self.mode == "fixed_T":
            object.__setattr__(self, "temperature_K", _positive(self.temperature_K, "temperature"))
        elif self.mode != "thermal_equilibrium" or self.temperature_K is not None:
            raise ValueError("thermal root must not be prescribed as fixed temperature")
        moments(self.spectrum, self.n_H)

    def descriptor(self):
        return dict(name=self.name, n_H_cm3=self.n_H, abundance=dict(self.abundance),
                    mode=self.mode, temperature_K=self.temperature_K, column_H_cm2=self.column_cm2,
                    geometry="illuminated_face_fixed_density", dust=False, molecules=False,
                    extra_background=False, energy_eV=self.spectrum.energy_eV.tolist(),
                    incident_F_E_erg_cm2_s_eV=self.spectrum.luminosity_erg_s_eV.tolist(),
                    interpolation=self.spectrum.interpolation, common_band_eV=list(BAND_EV),
                    **moments(self.spectrum, self.n_H))

    @property
    def identity(self):
        d=self.descriptor()
        for k in moments(self.spectrum,self.n_H):d.pop(k)
        return hashlib.sha256(json.dumps(d,sort_keys=True,
                                            separators=(",",":"),allow_nan=False).encode()).hexdigest()

    @classmethod
    def from_descriptor(cls,d):
        """Rehydrate stored canonical input samples, never regenerate provider SED."""
        if d["common_band_eV"]!=list(BAND_EV):
            raise ValueError("unsupported common band")
        for k,v in dict(geometry="illuminated_face_fixed_density",dust=False,
                        molecules=False,extra_background=False).items():
            if k not in d or d[k]!=v:raise ValueError("unsupported reference physics")
        s=_flux_sed(d["energy_eV"],d["incident_F_E_erg_cm2_s_eV"],d["interpolation"])
        c=cls(d["name"],d["n_H_cm3"],d["abundance"],s,d["mode"],d["temperature_K"],d["column_H_cm2"])
        for k,v in moments(s,c.n_H).items():
            if not math.isclose(d[k],v,rel_tol=1e-12):raise ValueError("stored moment mismatch")
        return c


def planned_cases():
    """Preregister diagnostic cases, not published physical results."""
    lo, hi = BAND_EV
    bb = SED.blackbody(5e4, emin_eV=lo, emax_eV=hi, n=1024)
    pl = SED.powerlaw(lo, hi, -1.)
    hard = SED.powerlaw(lo, 1e5, -.8)
    cases = []
    for name, abund, shape, n, conv, val, t in (
        ("h_bb_low", {"H":1.}, bb, 100., "U_common", 1e-3, 1e4),
        ("hhe_bb_high", {"H":1.,"He":.1}, bb, 100., "U_common", .1, 2e4),
        ("ten_pl_low", TEN, pl, 100., "U_common", 1e-3, 1e4),
        ("ten_pl_high", TEN, pl, 1e4, "U_common", .1, 1e5),
        ("ten_hard_xi", TEN, hard, 1e4, "xi_erg_cm_s", 1000., 1e6),
        ("ten_thermal", TEN, pl, 100., "U_common", .01, None),
    ):
        cases.append(ReferenceCase(name,n,abund,normalize(shape,n,convention=conv,value=val),
                                   "fixed_T" if t is not None else "thermal_equilibrium",t,1e10))
    return tuple(cases)


def match_case(case, actual_spectrum, actual_n_H, actual_abundance, *, mode,
               temperature_K, column_cm2, rtol=1e-3):
    """Gate independently measured/provider-exported inputs; not a solver parity gate."""
    if not 0 < rtol <= .01:
        raise ValueError("input tolerance")
    def close(x,y):
        return math.isclose(float(x),float(y),rel_tol=rtol,abs_tol=0.)
    if not close(case.n_H,actual_n_H) or not close(case.column_cm2,column_cm2):
        raise ValueError("density or column mismatch")
    if mode != case.mode or (mode=="fixed_T" and not close(case.temperature_K,temperature_K)):
        raise ValueError("temperature mode/input mismatch")
    if mode=="thermal_equilibrium" and temperature_K is not None:
        raise ValueError("thermal mode has prescribed T")
    mapped=abundance_vector(actual_abundance)
    if any(not close(a, mapped[s]) for s,a in case.abundance.items()):
        raise ValueError("abundance mismatch")
    err = spectral_match(case.spectrum,actual_spectrum,rtol=rtol)
    a,b=moments(case.spectrum,case.n_H),moments(actual_spectrum,actual_n_H)
    if any(not close(a[k],b[k]) for k in a):
        raise ValueError("radiation normalization mismatch")
    return dict(max_sampled_spectral_relative_error=err, expected=a, actual=b)


def _digest(path):
    with Path(path).open("rb") as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(1024*1024),b""):h.update(block)
    return h.hexdigest()


def _inside(root, name):
    p=Path(name)
    if p.is_absolute() or ".." in p.parts or not p.parts:
        raise ValueError("unsafe artifact path")
    r=Path(root).resolve(); q=(r/p).resolve()
    if not q.is_relative_to(r) or not q.is_file():
        raise ValueError("missing/unsafe artifact")
    return q


def verify_provenance(root, record, *, case, provider):
    """Check artefact bytes against run manifest. Metadata is not proof of a run.

    Atomic files are explicit file inventory, including version-specific data
    selections. All roles must be supplied by operator; no built-in version guesses.
    """
    if provider not in ("cloudy","xstar","chianti-tools") or record.get("provider")!=provider:
        raise ValueError("provider mismatch")
    if record.get("case_sha256")!=case.identity or record.get("status")!="converged":
        raise ValueError("case/run status mismatch")
    for k in ("version","atomic_version","command","physics_audit","zone_audit"):
        if not isinstance(record.get(k),str) or not record[k].strip():
            raise ValueError(f"missing provenance {k}")
    required={"executable","input","incident_spectrum","log","atomic_inventory","output","input_audit"}
    roles=record.get("artifacts",{})
    if not required<=set(roles):
        raise ValueError("missing provenance artifact role")
    def check(entry):
        path=_inside(root,entry["path"])
        if _digest(path)!=entry["sha256"]:
            raise ValueError("artifact identity mismatch")
        return path
    paths={k:check(v) for k,v in roles.items()}
    inventory=json.loads(paths["atomic_inventory"].read_text())
    if not isinstance(inventory,dict) or not inventory:
        raise ValueError("empty atomic inventory")
    for path,h in inventory.items():
        check(dict(path=path,sha256=h))
    return paths


@dataclass(frozen=True)
class Zone:
    n_H: float
    n_e: float
    temperature_K: float
    heating: float
    cooling: float
    fractions: dict
    notes: tuple=()
    def __post_init__(self):
        for k in ("n_H","temperature_K","n_e","heating","cooling"):
            object.__setattr__(self,k,_positive(getattr(self,k),k,zero=k not in ("n_H","temperature_K")))
        out={}
        for s, f in self.fractions.items():
            if s not in SYMBOLS: raise ValueError("invalid element")
            v=np.array(f,float,copy=True)
            if v.shape!=(SYMBOLS.index(s)+2,) or not np.isfinite(v).all() or np.any(v<0) or np.any(v>1+5e-5) or abs(v.sum()-1)>5e-5:
                raise ValueError("invalid/incomplete charge sequence")
            v.setflags(write=False);out[s]=v
        if not out: raise ValueError("empty ionic populations")
        object.__setattr__(self,"fractions",MappingProxyType(out))


def _cloudy_table(path, header, *, row, rows):
    """Strict version-specific tab-separated saved-file layout, supplied explicitly.

    Header is a literal recorded column list, including leading # on first field
    if present. Multiple numeric iteration blocks are not automatically merged.
    """
    lines=[l for l in Path(path).read_text().splitlines() if l.strip()]
    if not lines or lines[0].split("\t")!=header or len(set(header))!=len(header):
        raise ValueError("Cloudy header/layout mismatch")
    if not isinstance(row,int) or not 0<=row<rows or len(lines)!=rows+1:
        raise ValueError("Cloudy row/iteration count mismatch")
    data=np.array([[float(x) for x in line.split("\t")] for line in lines[1:]],float)
    if data.shape!=(rows,len(header)) or not np.isfinite(data).all():
        raise ValueError("invalid Cloudy numeric table")
    return dict(zip(header,data[row]))


def read_cloudy(overview, ions, *, overview_layout, ion_layouts, abundance, row, rows, power_tables=None):
    """Read explicit Cloudy save tables. No guessed columns or units.

    overview_layout: header and columns for depth_cm,n_H,n_e,temperature_K,
    heating,cooling (all linear cgs; use mapped export if split save tables).
    ion_layouts: each element header, depth_cm column, ordered charge columns,
    quantity='fraction' or 'density_cm3' (total ionic density, not level pop).
    """
    abund=abundance_vector(abundance)
    enabled={s for s,a in abund.items() if a}
    if set(ions)!=enabled or set(ion_layouts)!=enabled:
        raise ValueError("Cloudy missing/enabled element mismatch")
    d=_cloudy_table(overview,overview_layout["header"],row=row,rows=rows)
    cols=overview_layout["columns"]
    keys=("depth_cm","n_H","n_e","temperature_K","heating","cooling")
    wanted=set(keys) if power_tables is None else set(keys)-{"heating","cooling"}
    if set(cols)!=wanted or len(set(cols.values()))!=len(wanted):
        raise ValueError("Cloudy overview mapping incomplete")
    v={k:d[cols[k]] for k in wanted}; fractions={}
    if power_tables is not None:
        if set(power_tables)!={"heating","cooling"}:raise ValueError("both power tables required")
        for k,(path,layout) in power_tables.items():
            data=_cloudy_table(path,layout["header"],row=row,rows=rows)
            if not math.isclose(data[layout["depth_cm"]],v["depth_cm"],rel_tol=1e-8,abs_tol=1e-20):
                raise ValueError("Cloudy power zone alignment mismatch")
            v[k]=data[layout["value"]]
    for s in sorted(enabled,key=SYMBOLS.index):
        l=ion_layouts[s]; d=_cloudy_table(ions[s],l["header"],row=row,rows=rows)
        if not math.isclose(d[l["depth_cm"]],v["depth_cm"],rel_tol=1e-8,abs_tol=1e-20):
            raise ValueError("Cloudy zone alignment mismatch")
        if len(l["charge_columns"])!=SYMBOLS.index(s)+2 or len(set(l["charge_columns"]))!=len(l["charge_columns"]) or l["depth_cm"] in l["charge_columns"]:
            raise ValueError("Cloudy charge mapping incomplete")
        f=np.array([d[k] for k in l["charge_columns"]])
        if l["quantity"]=="density_cm3":f=f/(v["n_H"]*abund[s])
        elif l["quantity"]!="fraction":raise ValueError("Cloudy quantity unknown")
        fractions[s]=f
    return Zone(*(v[k] for k in keys[1:]),fractions)


def _roman(n):
    ans=""
    for v,c in ((10,"x"),(9,"ix"),(5,"v"),(4,"iv"),(1,"i")):
        q,n=divmod(n,v);ans+=c*q
    return ans


def xstar_zone(abundances, heating, cooling, *, abundance, density_convention):
    """Normalize documented XSTAR ABUNDANCES/HEATING/COOLING row mappings.

    n_p and x_e are accepted only under explicitly audited n_H and n_e/n_H
    conventions. Missing bound columns are censored (<1e-10); bare stage
    comes from closure, not a measured column. Never renormalize bound stages.
    """
    if density_convention!="n_p=n_H;x_e=n_e/n_H":
        raise ValueError("XSTAR density convention must be independently audited")
    a={k.lower():v for k,v in abundances.items()}
    n=a["n_p"]; fractions={}; notes=[]
    for s,val in abundance_vector(abundance).items():
        if not val:continue
        Z=SYMBOLS.index(s)+1; f=[];missing=0
        for q in range(Z):
            key=f"{s.lower()}_{_roman(q+1)}"
            if key not in a:missing+=1
            f.append(_positive(a.get(key,0.),key,zero=True))
        bare=1-sum(f)
        if bare < -5e-5:raise ValueError("XSTAR bound stage closure exceeds rounding allowance")
        f.append(max(0.,bare))
        fractions[s]=f
        notes.append(f"{s}: bare by closure; {missing} missing bound stages assumed below 1e-10 each; ASCII rounding allowance 5e-5")
    return Zone(n,n*a["x_e"],a["temperature"]*1e4,
                heating["total"],cooling["total"],fractions,tuple(notes))


def read_xstar(path, *, abundance, row, rows, density_convention):
    """Read xout_abund1.fits by named HDUs, never ordinal fallback.

    Requires optional astropy. Caller explicitly selects audited spatial row
    and expected row count (one converged iteration).
    """
    from astropy.io import fits
    if not isinstance(row,int) or not 0<=row<rows:raise ValueError("invalid XSTAR row")
    with fits.open(path,memmap=False) as hdus:
        def table(name):
            matches=[h for h in hdus if h.name.upper()==name]
            if len(matches)!=1 or len(matches[0].data)!=rows:
                raise ValueError("XSTAR HDU/zone count mismatch")
            h=matches[0]; names=[k.lower() for k in h.columns.names]
            if len(set(names))!=len(names):raise ValueError("duplicate XSTAR columns")
            d=dict(zip(names,(float(h.data[row][k]) for k in h.columns.names)))
            return d
        a,h,c=table("ABUNDANCES"),table("HEATING"),table("COOLING")
        for t in (h,c):
            if "radius" in t and ("radius" not in a or not math.isclose(t["radius"],a["radius"],rel_tol=5e-5)):
                raise ValueError("XSTAR zone radius mismatch")
        return xstar_zone(a,h,c,abundance=abundance,density_convention=density_convention)


def compare_zones(a,b,*,fraction_floor=1e-6):
    """Diagnostic discrepancies only; do not equate unlike atomic physics."""
    if set(a.fractions)!=set(b.fractions) or not math.isclose(a.n_H,b.n_H,rel_tol=1e-3) or not 0<fraction_floor<1:
        raise ValueError("comparison coverage mismatch")
    ions={}
    for s in a.fractions:
        x,y=a.fractions[s],b.fractions[s]; mask=(x>=fraction_floor)&(y>=fraction_floor)
        ions[s]=dict(total_variation=float(np.abs(x-y).sum()/2),
                     max_absolute=float(np.max(abs(x-y))),
                     max_log10_ratio=float(np.max(abs(np.log10(x[mask]/y[mask])))) if mask.any() else None,
                     log_stages_compared=int(mask.sum()),stages=len(x))
    scalars={}
    for k in ("n_e","temperature_K","heating","cooling"):
        x,y=getattr(a,k),getattr(b,k); scalars[k]=dict(model=x,reference=y,
            symmetric_relative=abs(x-y)/max(x,y) if max(x,y)>0 else 0.)
    return dict(ions=ions,scalars=scalars,
                net_heating=[a.heating-a.cooling,b.heating-b.cooling],reference_notes=list(b.notes))


def read_incident_flux(path, *, interpolation):
    """Canonical two-column TSV, no units guessed and no renormalization."""
    with Path(path).open() as f:
        if f.readline().rstrip("\n\r")!="energy_eV\tF_E_erg_cm2_s_eV":
            raise ValueError("incident spectrum unit header mismatch")
        a=np.loadtxt(f,delimiter="\t",ndmin=2)
    if a.shape[1]!=2:raise ValueError("incident spectrum column count")
    return _flux_sed(a[:,0],a[:,1],interpolation)


def verified_inputs(root, record, *, case, provider):
    """Validate provider-reported input audit and actual incident spectrum.

    The provider operator supplies raw logs and an independently extracted
    audit; this routine cannot authenticate truthful extraction or convergence.
    Those are review gates in M12.8b/c, not established by hashing.
    """
    paths=verify_provenance(root,record,case=case,provider=provider)
    a=json.loads(paths["input_audit"].read_text())
    for k,v in dict(geometry="illuminated_face_fixed_density",dust=False,
                    molecules=False,extra_background=False).items():
        if a.get(k)!=v or k not in a:raise ValueError("physics/input mismatch "+k)
    # Require diagnostic evidence of negligible attenuation, not a column alone.
    tau=_positive(a["max_absorption_optical_depth"],"max optical depth",zero=True)
    if tau>1e-2:raise ValueError("not an optically thin reference")
    s=read_incident_flux(paths["incident_spectrum"],interpolation=a["interpolation"])
    matched=match_case(case,s,a["n_H_cm3"],a["abundance"],mode=a["mode"],
                       temperature_K=a["temperature_K"],column_cm2=a["column_H_cm2"])
    return paths,matched


def zone_diagnostics(case,zone):
    """Require coverage and density; expose charge/thermal residuals separately."""
    enabled={s for s,a in case.abundance.items() if a}
    if set(zone.fractions)!=enabled or not math.isclose(zone.n_H,case.n_H,rel_tol=1e-3):
        raise ValueError("zone coverage/density mismatch")
    if case.mode=="fixed_T" and not math.isclose(zone.temperature_K,case.temperature_K,rel_tol=1e-3):
        raise ValueError("fixed temperature output mismatch")
    ne=zone.n_H*sum(case.abundance[s]*float(np.dot(np.arange(len(f)),f))
                    for s,f in zone.fractions.items())
    scale=max(zone.heating,zone.cooling)
    return dict(charge_derived_n_e=ne,reported_n_e=zone.n_e,
                charge_residual_per_H=(zone.n_e-ne)/zone.n_H,
                thermal_residual=(zone.heating-zone.cooling)/scale if scale else None)


def read_verified_reference(root, record, *, case, provider):
    """Hash provenance and gate matched inputs before reading a provider zone.

    Reader configuration is part of the hashed input_audit document. Cloudy
    extra saved files are referenced by manifest role, never by unbound path.
    """
    paths,matched=verified_inputs(root,record,case=case,provider=provider)
    a=json.loads(paths["input_audit"].read_text()); spec=a["reader"]
    row,rows=spec["row"],spec["rows"]
    # A one-zone reference must explicitly identify its face row, not mean values.
    if row!=0:raise ValueError("one-zone protocol requires illuminated face row")
    if provider=="cloudy":
        ions={s:paths[role] for s,role in spec["ion_roles"].items()}
        powers=None
        if "power_tables" in spec:
            powers={k:(paths[v["role"]],v["layout"]) for k,v in spec["power_tables"].items()}
        z=read_cloudy(paths["output"],ions,overview_layout=spec["overview_layout"],
                      ion_layouts=spec["ion_layouts"],abundance=case.abundance,
                      row=row,rows=rows,power_tables=powers)
    elif provider=="xstar":
        z=read_xstar(paths["output"],abundance=case.abundance,row=row,rows=rows,
                     density_convention=spec["density_convention"])
    else:raise ValueError("no external reference reader for provider")
    return z,dict(input_match=matched,zone=zone_diagnostics(case,z))
