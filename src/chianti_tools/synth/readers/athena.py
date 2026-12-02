"""Athena++ ATHDF and AthenaPK PHDF readers adapted from the supplied yt scripts."""
import numpy as np
from ._common import CodeUnits, physical_cells

def _load(filename, units):
    try:
        import yt
    except ImportError as exc:
        raise ImportError("Athena++/AthenaPK readers require optional dependency yt") from exc
    return yt.load(str(filename), units_override={
        "length_unit": (units.length_cm, "cm"),
        "time_unit": (units.time_s, "s"),
        "mass_unit": (units.mass_g, "g"),
    })

def _read(filename, *, units, mu, kind, scalars):
    ds=_load(filename,units)
    geometry=getattr(ds.geometry,"value",ds.geometry)
    if str(geometry).lower() != "cartesian":
        raise ValueError(f"Only Cartesian geometry is supported, got {geometry}")
    ad=ds.all_data()
    native=list(ds.field_list)
    # The supplied scripts use native fields (not yt-derived gas aliases).
    def field(names):
        for name in names:
            matches=[f for f in native if f[-1].lower()==name.lower()]
            if len(matches)==1:
                return np.asarray(ad[matches[0]],dtype=float)
            if len(matches)>1:
                raise ValueError(f"Ambiguous native field {name}: {matches}")
        raise KeyError(f"Required native field {names}; available: {native}")
    pos=tuple(np.asarray(ad[("index",a)].to_value("code_length"),dtype=float) for a in "xyz")
    widths=tuple(np.asarray(ad[("index","d"+a)].to_value("code_length"),dtype=float) for a in "xyz")
    if kind=="athenapp":
        rho=field(["rho"])
        p=field(["press"])
        vel=tuple(field([f"vel{i}"]) for i in (1,2,3))
    else:
        rho=field(["prim_density","prim.density"])
        p=field(["prim_pressure","prim.pressure"])
        vel=tuple(field([f"prim_velocity_{i}",f"prim.velocity_{i}",f"prim.velocity_{a}"]) for i,a in enumerate("xyz",1))
    # Primitive fields in these supplied outputs are in native code units.
    return physical_cells(pos,widths,vel,rho,p,units=units,mu=mu,
                          time=float(ds.current_time.to_value("Myr")),source=str(filename),
                          passive_scalars={name:field([native_name]) for name,native_name in (scalars or {}).items()})

def read_athenapp(filename, *, units=CodeUnits(), mu=0.61, scalars=None):
    """Read Cartesian ATHDF primitive output through yt's AMR-aware cell selection."""
    return _read(filename,units=units,mu=mu,kind="athenapp",scalars=scalars)

def read_athenapk(filename, *, units=CodeUnits(), mu=0.61, scalars=None):
    """Read Cartesian PHDF primitive output through yt's AMR-aware cell selection."""
    return _read(filename,units=units,mu=mu,kind="athenapk",scalars=scalars)
