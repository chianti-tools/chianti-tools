"""M12.8g: stationary isotropic, unattenuated centre illumination of prepared cells.

Store one common absolute SED and O(chunk) geometry factors, not an Ncell x
Nenergy field. A source-excluded cell has undefined (NaN) flux, not darkness.
No optical-depth, Doppler, light-time, rate or ionization qualification here.
"""
from dataclasses import dataclass
import hashlib
import json
import math
import numpy as np
from .sed import SED, RYD_EV, C_CM_S, EV_ERG
from .energy import EnergyGrid
from .bhw_prepare import require, json_sha, iter_prepared_cells
from ..synth.readers._common import PC

SCHEMA = "chianti-tools-bhw-illumination-v1"
SOURCE_EXCLUSION = 8
BAND = (RYD_EV, 1000*RYD_EV)


@dataclass(frozen=True)
class CentralAGN:
    sed: SED
    position_pc: tuple
    inner_radius_pc: float
    label: str
    normalization_band_eV: tuple = BAND

    def __post_init__(self):
        require(isinstance(self.sed, SED), "explicit absolute SED required")
        p = np.asarray(self.position_pc, float)
        require(p.shape == (3,) and np.isfinite(p).all(), "finite source position required")
        r = float(self.inner_radius_pc)
        require(math.isfinite(r) and r > 0, "explicit positive inner radius required")
        lo, hi = map(float, self.normalization_band_eV)
        require((lo, hi) == BAND, "common band must be 1--1000 Ryd")
        require(self.sed.energy_eV[0] <= lo < hi <= self.sed.energy_eV[-1],
                "source does not span common band")
        require(isinstance(self.label, str) and self.label.strip(), "explicit source label required")
        require(self.sed.ionizing_luminosity(lo, hi) > 0 and self.sed.photon_rate(lo, hi) > 0,
                "positive ionizing moments required")
        require(np.isfinite(p*PC).all() and math.isfinite(r*PC), "invalid CGS source geometry")
        object.__setattr__(self, "position_pc", tuple(map(float,p)))
        object.__setattr__(self, "inner_radius_pc", r)
        object.__setattr__(self, "normalization_band_eV", (lo,hi))

    def moments(self):
        lo, hi = self.normalization_band_eV
        L = self.sed.ionizing_luminosity(lo, hi)
        Q = self.sed.photon_rate(lo, hi)
        return dict(L_band_erg_s=L, Q_band_s=Q, mean_band_energy_eV=L/(Q*EV_ERG),
                    L_full_support_erg_s=self.sed.bolometric_luminosity(),
                    Q_full_support_s=self.sed.photon_rate(),
                    Q_above_1ryd_full_support_s=self.sed.photon_rate(lo),
                    L_above_1000ryd_erg_s=self.sed.ionizing_luminosity(hi))

    def descriptor(self):
        return dict(label=self.label, position_pc=list(self.position_pc),
                    inner_radius_pc=self.inner_radius_pc, exclusion="closed sphere intersects native cell AABB",
                    normalization_band_eV=list(self.normalization_band_eV),
                    energy_eV=self.sed.energy_eV.tolist(),
                    luminosity_erg_s_eV=self.sed.luminosity_erg_s_eV.tolist(),
                    interpolation=self.sed.interpolation, sed_provenance=self.sed.provenance,
                    moments=self.moments(), model="stationary isotropic point source; unattenuated; centre sampled",
                    physical_equivalence=False)

    @classmethod
    def from_descriptor(cls, d):
        obj=cls(SED(d["energy_eV"],d["luminosity_erg_s_eV"],d["interpolation"],d["sed_provenance"]),
                tuple(d["position_pc"]),d["inner_radius_pc"],d["label"],tuple(d["normalization_band_eV"]))
        require(obj.descriptor()==d,"source descriptor inconsistent")
        return obj

    def grouped(self, ngroups):
        # Preserve *all* represented support including high-energy tail.
        grid=EnergyGrid.logarithmic(float(self.sed.energy_eV[0]),float(self.sed.energy_eV[-1]),
                                    ngroups,thresholds_eV=self.normalization_band_eV)
        g=grid.bin(self.sed)
        m=self.moments()
        require(math.isclose(math.fsum(g.luminosity_erg_s),m["L_full_support_erg_s"],rel_tol=2e-11)
                and math.isclose(math.fsum(g.photon_rate_s),m["Q_full_support_s"],rel_tol=2e-11),
                "source group energy/photon closure")
        return g


@dataclass
class IlluminatedChunk:
    prepared: object
    flags: np.ndarray
    radius_cm: np.ndarray
    nearest_cm: np.ndarray
    farthest_cm: np.ndarray
    geometric_dilution_cm2_inv: np.ndarray
    F_band_erg_cm2_s: np.ndarray
    phi_band_cm2_s: np.ndarray
    U_band: np.ndarray
    xi_band_erg_cm_s: np.ndarray

    @property
    def source_defined(self):
        return (self.flags & SOURCE_EXCLUSION)==0

    @property
    def provisional_candidate(self):
        return self.flags==0


def illuminate(prepared, source, *, moments=None):
    c=prepared.cells
    d=np.abs(np.asarray(c.members["source_center_cm"],float)-np.array(source.position_pc)*PC)
    half=np.asarray(c.members["source_width_cm"],float)/2
    require(np.isfinite(d).all() and np.isfinite(half).all() and np.all(half>0),"invalid native geometry")
    norm=lambda a: np.hypot(np.hypot(a[:,0],a[:,1]),a[:,2])
    r,near,far=norm(d),norm(np.maximum(d-half,0)),norm(d+half)
    require(np.isfinite(r).all() and np.isfinite(near).all() and np.isfinite(far).all(),"invalid source distance")
    # Tangency is conservatively excluded. Scale tolerance only guards rounding at boundary.
    valid=near>source.inner_radius_pc*PC*(1+8*np.finfo(float).eps)
    flags=prepared.flags.copy()
    require(not np.any(flags & SOURCE_EXCLUSION),"unexpected preparation flag")
    flags[~valid]|=SOURCE_EXCLUSION
    scale=np.full(len(r),np.nan)
    scale[valid]=(1/r[valid])**2/(4*np.pi)
    n=prepared.hydrogen_density_adopted
    require(np.isfinite(n).all() and np.all(n>0),"invalid adopted n_H")
    m=source.moments() if moments is None else moments
    F=m["L_band_erg_s"]*scale
    phi=m["Q_band_s"]*scale
    U=phi/(n*C_CM_S)
    xi=4*np.pi*F/n
    for a in (scale,F,phi,U,xi):
        require(np.isfinite(a[valid]).all() and np.all(a[valid]>0) and np.isnan(a[~valid]).all(),
                "invalid or underflowed point source field")
    return IlluminatedChunk(prepared,flags,r,near,far,scale,F,phi,U,xi)


FIELDS=("radius_cm","nearest_cm","farthest_cm","geometric_dilution_cm2_inv",
        "F_band_erg_cm2_s","phi_band_cm2_s","U_band","xi_band_erg_cm_s")


def record(p):
    h=hashlib.sha256()
    # Excluded values canonicalized as 0 only in digest; separate flags bind validity.
    for k in FIELDS:
        a=getattr(p,k)
        h.update(k.encode()+b"\0"+np.ascontiguousarray(np.where(np.isnan(a),0,a),dtype="<f8").tobytes())
    h.update(np.ascontiguousarray(p.flags,dtype="u1").tobytes())
    c=p.prepared.cells
    mass=c.mass_density*c.cell_volume
    bins={}
    for flag in np.unique(p.flags):
        mask=p.flags==flag
        bins[str(int(flag))]=dict(cells=int(mask.sum()),mass_g=float(mass[mask].sum()),
                                 volume_cm3=float(c.cell_volume[mask].sum()))
    return dict(start=p.prepared.start,stop=p.prepared.start+len(p.flags),field_sha256=h.hexdigest(),bins=bins)


def catalog_digest(catalog):
    """Hash the original qualification JSON serialization."""
    return hashlib.sha256((json.dumps(catalog,indent=2,allow_nan=False)+"\n").encode()).hexdigest()


def build_illumination(chunks, prepared_catalog, source, *, prepared_catalog_sha256):
    """Consume accepted aligned chunks; no global topology replay."""
    from itertools import zip_longest
    require(catalog_digest(prepared_catalog)==prepared_catalog_sha256,"prepared catalog identity")
    records=[]; ranges={"source_defined":{},"provisional_candidate":{}}
    m=source.moments()
    max_identity=0.; max_extent=0.
    for p,old in zip_longest(chunks,prepared_catalog["records"]):
        require(p is not None and old is not None,"illumination chunk count mismatch")
        require(p.start==old["start"] and p.start+len(p.flags)==old["stop"],"illumination row alignment")
        q=illuminate(p,source,moments=m); rec=record(q); records.append(rec)
        # Recover exact F mask partition from combined flags, check counts and budgets.
        for k,b in old["bins"].items():
            vals=[v for f,v in rec["bins"].items() if (int(f)&~SOURCE_EXCLUSION)==int(k)]
            require(sum(v["cells"] for v in vals)==b["cells"] and
                    all(math.isclose(math.fsum(v[x] for v in vals),b[x],rel_tol=1e-12)
                        for x in ("mass_g","volume_cm3")),"preparation partition changed")
        require(sum(x["cells"] for x in rec["bins"].values())==old["stop"]-old["start"],"row count changed")
        for key,mask in (("source_defined",q.source_defined),("provisional_candidate",q.provisional_candidate)):
            if not np.any(mask):continue
            for field in FIELDS:
                a=getattr(q,field)[mask]; low,high=float(a.min()),float(a.max())
                prior=ranges[key].get(field,[low,high]);ranges[key][field]=[min(low,prior[0]),max(high,prior[1])]
        k=q.source_defined
        if k.any():
            inv=q.xi_band_erg_cm_s[k]/(q.U_band[k]*4*np.pi*C_CM_S*m["mean_band_energy_eV"]*EV_ERG)
            max_identity=max(max_identity,float(np.max(np.abs(inv-1))))
            max_extent=max(max_extent,float(np.max((q.farthest_cm[k]-q.nearest_cm[k])/q.radius_cm[k])))
    require(records and ranges["source_defined"] and max_identity<=2e-12,"invalid U/xi consistency")
    bins={}
    for k in sorted({k for rec in records for k in rec["bins"]}):
        vals=[rec["bins"][k] for rec in records if k in rec["bins"]]
        bins[k]=dict(cells=sum(x["cells"] for x in vals),mass_g=math.fsum(x["mass_g"] for x in vals),
                     volume_cm3=math.fsum(x["volume_cm3"] for x in vals))
    g=prepared_catalog["geometry"]
    require(sum(x["cells"] for x in bins.values())==g["cells"] and
            all(math.isclose(math.fsum(x[k] for x in bins.values()),g[k],rel_tol=1e-10)
                for k in ("mass_g","volume_cm3")),"illumination mask closure")
    return dict(schema=SCHEMA,prepared_catalog_sha256=prepared_catalog_sha256,
                snapshot_sha256=prepared_catalog["snapshot_sha256"],source=source.descriptor(),
                source_sha256=json_sha(source.descriptor()),flag_bins=bins,ranges=ranges,records=records,
                U_xi_relative_residual=max_identity,max_radial_extent_over_center_radius=max_extent,
                flags={**prepared_catalog["flags"],"8":"source inner sphere intersects native cell"},
                opacity_qualified=False,physical_equivalence=False)


def iter_illuminated_cells(snapshot,prepared_catalog,illumination_catalog):
    """Replay only illumination; never return altered geometry or hidden floors."""
    from itertools import zip_longest
    require(illumination_catalog["schema"]==SCHEMA and
            illumination_catalog["snapshot_sha256"]==prepared_catalog["snapshot_sha256"],
            "illumination snapshot mismatch")
    require(catalog_digest(prepared_catalog)==illumination_catalog["prepared_catalog_sha256"],
            "prepared catalog identity")
    source=CentralAGN.from_descriptor(illumination_catalog["source"])
    require(json_sha(source.descriptor())==illumination_catalog["source_sha256"],"illumination source mismatch")
    m=source.moments()
    for p,rec in zip_longest(iter_prepared_cells(snapshot,prepared_catalog),illumination_catalog["records"]):
        require(p is not None and rec is not None,"illumination replay count")
        q=illuminate(p,source,moments=m)
        require(record(q)==rec,"illumination replay identity")
        yield q
