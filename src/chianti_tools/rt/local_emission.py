"""M12.12.1: intrinsic source terms from an immutable supplied local PIE state.

No ionization solve, transfer, scattering, heating balance or hydrodynamic update.
Line/continuum contributions are angle-integrated CGS. Unsupported coefficients
are explicitly tagged; known partial sums must not be interpreted as totals.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .state import PlasmaState
from .sed import HC_EV_A, EV_ERG
from .bhw_atomic_recovery import COEFFICIENT_PATHS

FF_TMAX_K = 1e8  # conservative nonrelativistic branch; no hot substitution
FF_STATUS = ("unavailable", "supported_band", "partial_or_missing_table_support")
RTOL = 2e-10

def require(ok, message):
    if not ok:
        raise ValueError(message)

def _positive(a, shape, name, *, zero=False):
    a = np.asarray(a, float)
    require(a.shape == shape and np.all(np.isfinite(a)) and
            np.all(a >= 0 if zero else a > 0), name)
    return a

def _close(a,b,name,rtol=RTOL):
    require(np.allclose(a,b,rtol=rtol,atol=0),name)


@dataclass(frozen=True)
class LocalState:
    """Validate input shard, using explicit hydro mass convention per H nucleus."""
    ids: np.ndarray
    plasma: PlasmaState
    volume_cm3: np.ndarray
    electron_density_cm3: np.ndarray
    mass_per_hydrogen_g: float
    hydro_mass_g: np.ndarray | None = None

    def __post_init__(self):
        p=self.plasma
        n=len(p.temperature_K)
        ids=np.asarray(self.ids)
        require(ids.shape==(n,) and ids.dtype.kind in "iu" and
                np.all(ids>=0) and len(np.unique(ids))==n,"unique integer local IDs")
        vol=_positive(self.volume_cm3,(n,),"positive geometry volume")
        ne=_positive(self.electron_density_cm3,(n,),"electron density",zero=True)
        require(np.isfinite(self.mass_per_hydrogen_g) and self.mass_per_hydrogen_g>0,
                "explicit mass convention")
        nh=p.hydrogen_density_cm3
        weights=np.repeat(p.abundance_per_H,np.diff(p.layout.offsets))
        density=nh[:,None]*weights*p.fractions
        require(np.all(np.isfinite(density)),"finite ionic number density")
        charge=np.zeros((n,max(p.layout.atomic_numbers)+1))
        for j,(z,lo,hi) in enumerate(zip(p.layout.atomic_numbers,p.layout.offsets[:-1],p.layout.offsets[1:])):
            _close(density[:,lo:hi].sum(1),nh*p.abundance_per_H[j],"local element nuclei closure")
            charge[:,:z+1]+=density[:,lo:hi]
        _close(charge@np.arange(charge.shape[1]),ne,"local charge neutrality")
        mass=nh*vol*self.mass_per_hydrogen_g
        require(np.all(np.isfinite(mass)),"finite mass")
        if self.hydro_mass_g is not None:
            _close(_positive(self.hydro_mass_g,(n,),"independent hydro mass",zero=True),
                   mass,"hydro mass",rtol=3e-6)
        for k,v in (("ids",ids),("volume_cm3",vol),("electron_density_cm3",ne),
                    ("ion_density_cm3",density),("charge_density_cm3",charge),("mass_g",mass)):
            own=np.array(v,copy=True);own.setflags(write=False);object.__setattr__(self,k,own)


def line_ledger(state, names, wavelength_A, power, code):
    """One exclusive coefficient path per cell/line; zero masked value is not coverage."""
    names=tuple(names);n=len(state.ids);l=len(names)
    require(l==33 and len(set(names))==l and all(isinstance(k,str) and k for k in names),
            "exactly 33 unique selected line identities")
    wave=_positive(wavelength_A,(l,),"line wavelengths")
    power=_positive(power,(n,l),"line power",zero=True)
    code=np.asarray(code)
    require(code.shape==power.shape and code.dtype.kind in "iu" and
            np.all((code>=0)&(code<len(COEFFICIENT_PATHS))) and not np.any(power[code==0]),
            "line coefficient support")
    energy=HC_EV_A*EV_ERG/wave
    photons=power/energy
    _close(photons*energy,power,"line photon/energy closure",rtol=2e-12)
    by_path=np.stack([(power*(code==k)).sum(0) for k in range(len(COEFFICIENT_PATHS))],axis=1)
    by_volume=np.stack([(state.volume_cm3[:,None]*(code==k)).sum(0) for k in range(len(COEFFICIENT_PATHS))],axis=1)
    _close(by_path.sum(1),power.sum(0),"line energy path closure",rtol=2e-12)
    _close(by_volume.sum(1),np.full(l,state.volume_cm3.sum()),"exclusive volume closure",rtol=2e-12)
    return dict(line_names=np.asarray(names),wavelength_A=wave,line_power_erg_s=power,
                line_emissivity_erg_cm3_s=power/state.volume_cm3[:,None],
                line_photons_s=photons,line_code=code.astype(np.uint8),power_by_path=by_path,
                volume_by_path=by_volume,coefficient_paths=np.asarray(COEFFICIENT_PATHS))


def evaluate_lines(state, model, recovery, names, wavelength_A):
    """Reuse the existing full-33 line providers, without replacing local populations."""
    p=state.plasma; t,nh,f,ne,vol=p.temperature_K,p.hydrogen_density_cm3,p.fractions,state.electron_density_cm3,state.volume_cm3
    require(tuple(model.names)==tuple(names),"provider line identities")
    d=model.evaluate(t,nh,ne,f,vol,hot=False)
    b=_positive(d["power"],(len(t),33),"baseline line power",zero=True)
    known=np.asarray(d["known"])
    require(known.dtype.kind=="b" and known.shape==b.shape and not np.any(b[~known]),"baseline support")
    recovered,ok,code=recovery.evaluate(t,nh,ne,f,vol,known)
    recovered=_positive(recovered,b.shape,"recovered line power",zero=True)
    ok=np.asarray(ok);code=np.asarray(code)
    require(ok.shape==known.shape and ok.dtype.kind=="b" and not np.any(known&ok) and
            not np.any(recovered[~ok]) and np.array_equal(code>0,known|ok) and
            np.array_equal(code==1,known),"exclusive recovery/no double count")
    # Independent channel audit for hydrogenic lines. The finite RR extension
    # may replace a missing RR term, never add to an already supported RR term.
    rr=_positive(d["hydrogenic_power"],(len(t),6,2),"hydrogenic channel power",zero=True)
    high=_positive(d["high_rr_power"],(len(t),6),"high RR channel power",zero=True)
    rs=np.asarray(d["hydrogenic_status"]);hs=np.asarray(d["high_rr_status"])
    require(rs.shape==rr.shape and hs.shape==high.shape and
            not np.any((rs[:,:,0]>0)&(hs>0)) and not np.any(rr[rs==0]) and not np.any(high[hs==0]),
            "hydrogenic RR exclusivity")
    _close(rr.sum(-1)+high,b[:,9:15],"hydrogenic baseline channel closure",rtol=2e-12)
    x=line_ledger(state,names,wavelength_A,b+recovered,code)
    x.update(baseline_line_power=b,recovery_line_power=recovered,hydrogenic_power=rr,
             high_rr_power=high,hydrogenic_status=rs,high_rr_status=hs,
             legacy_status=np.asarray(d["legacy_status"]),xray_status=np.asarray(d["xray_status"]))
    return x


def continuum_ledger(state, provider, lines):
    """Separate nonrelativistic e-ion FF band integrals from discrete line sums.

    Existing Gaunt support code 4 is a known partial contribution (possibly
    zero), not a complete band. Above the conservative temperature cap no
    free-free model is substituted. Other continuum mechanisms not included.
    """
    bands=tuple(provider.bands); edges=np.asarray([(a,b) for _,a,b in bands],float)
    require(len(bands)>0 and len({x[0] for x in bands})==len(bands) and
            np.all(np.isfinite(edges)) and np.all(edges[:,0]>0) and
            np.all(edges[:,1]>edges[:,0]) and np.all(edges[1:,0]>=edges[:-1,1]),
            "ordered disjoint continuum energy bands")
    t=state.plasma.temperature_K; n=len(t); sel=t<=FF_TMAX_K
    ff=np.zeros((n,len(bands)));status=np.zeros(ff.shape,np.uint8)
    if sel.any():
        j,s=provider.evaluate(t[sel],state.electron_density_cm3[sel],state.charge_density_cm3[sel])
        j=_positive(j,(int(sel.sum()),len(bands)),"free-free emissivity",zero=True)
        s=np.asarray(s);require(s.shape==j.shape and np.all(np.isin(s,[1,4])),"free-free support")
        ff[sel]=j*state.volume_cm3[sel,None]
        status[sel]=np.where(s==1,1,2)
    energies=HC_EV_A/lines["wavelength_A"]
    membership=(energies[:,None]>=edges[:,0])&(energies[:,None]<edges[:,1])
    require(np.all(membership.sum(1)<=1),"line assigned at most once")
    lp=lines["line_power_erg_s"];lb=lp@membership.astype(float)
    outside=lp[:,~membership.any(1)].sum(1)
    _close(lb.sum(1)+outside,lp.sum(1),"line band partition",rtol=2e-12)
    combined=lb+ff
    _close(combined.sum(1)+outside,lp.sum(1)+ff.sum(1),"known emitted energy ledger",rtol=2e-12)
    require(np.all(np.isfinite(combined)),"finite luminosity")
    return dict(band_names=np.asarray([b[0] for b in bands]),band_edges_eV=edges,
                free_free_power_erg_s=ff,free_free_emissivity_erg_cm3_s=ff/state.volume_cm3[:,None],
                free_free_code=status,free_free_paths=np.asarray(FF_STATUS),
                line_band_power_erg_s=lb,line_outside_bands_erg_s=outside,
                known_combined_band_power_erg_s=combined,
                known_total_power_erg_s=lp.sum(1)+ff.sum(1))
