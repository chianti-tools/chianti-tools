"""Conservative axis-aligned projections of uniform Cartesian emission cells."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .emission import LineEmission
from .readers._common import PC

_ARCSEC_PER_RAD = 180.0*3600.0/np.pi

def _cell_power(line):
    if not isinstance(line, LineEmission):
        raise TypeError("Expected a LineEmission")
    e=np.asarray(line.emissivity,dtype=float)
    v=np.asarray(line.plasma.cells.cell_volume,dtype=float)
    if e.ndim!=1 or not e.size or e.shape!=v.shape:
        raise ValueError("Expected nonempty aligned emissivity and cell volumes")
    if np.any(~np.isfinite(e)) or np.any(e<0) or np.any(~np.isfinite(v)) or np.any(v<=0):
        raise ValueError("Emissivity must be finite/nonnegative and volumes finite/positive")
    power=e*v
    selection=line.plasma.selection
    if selection is not None:
        if selection.cells is not line.plasma.cells or selection.weights.shape!=e.shape:
            raise ValueError("Selection does not match line geometry")
        power=power*selection.weights
    if np.any(~np.isfinite(power)):
        raise ValueError("Nonfinite cell luminosity")
    return power

def luminosity(line):
    """Total intrinsic line luminosity, sum(epsilon*dV), in erg s^-1.

    The cell volumes must represent nonoverlapping emitting cells. No
    distance, attenuation, or 4*pi factor is applied.
    """
    total=float(np.sum(_cell_power(line),dtype=np.float64))
    if not np.isfinite(total):
        raise ValueError("Nonfinite total luminosity")
    return total

@dataclass
class EmissionMap:
    """Intrinsic and isotropic projected line products on a physical grid.

    Arrays have shape (vertical, horizontal); edges are in cm, ordered
    increasingly along the named physical axes. No angular WCS is implied.
    """
    ion: str
    wavelength: float
    los_axis: str
    horizontal_axis: str
    vertical_axis: str
    horizontal_edges_cm: np.ndarray
    vertical_edges_cm: np.ndarray
    pixel_area_cm2: float
    luminosity_map: np.ndarray
    column_emissivity: np.ndarray
    surface_brightness: np.ndarray

    @property
    def total_luminosity(self):
        """Sum of pixel luminosities, erg s^-1."""
        return float(np.sum(self.luminosity_map,dtype=np.float64))

    @property
    def surface_brightness_arcsec2(self):
        """Isotropic surface brightness, erg cm^-2 s^-1 arcsec^-2."""
        return self.surface_brightness/_ARCSEC_PER_RAD**2

    @property
    def horizontal_edges_pc(self):
        return self.horizontal_edges_cm/PC

    @property
    def vertical_edges_pc(self):
        return self.vertical_edges_cm/PC

    def flux(self, distance_pc):
        """Total observed flux for isotropic unobscured emission, erg cm^-2 s^-1.

        Euclidean far-field approximation (distance much larger than source).
        """
        distance_pc=float(distance_pc)
        if not np.isfinite(distance_pc) or distance_pc<=0:
            raise ValueError("distance_pc must be finite and positive")
        return self.total_luminosity/(4*np.pi*(distance_pc*PC)**2)

def _uniform_axis(position,width,n):
    p=np.asarray(position,dtype=float)
    w=np.asarray(width,dtype=float)
    if p.shape!=(n,) or w.shape!=(n,) or np.any(~np.isfinite(p)) or np.any(~np.isfinite(w)) or np.any(w<=0):
        raise ValueError("Invalid aligned cell positions or widths")
    delta=float(w[0])
    if not np.allclose(w,delta,rtol=1e-8,atol=0):
        raise ValueError("Projection currently requires uniform Cartesian cell widths")
    minimum=float(np.min(p))
    index=(p-minimum)/delta
    rounded=np.rint(index)
    if np.any(~np.isfinite(index)) or np.any(rounded<0) or np.any(rounded>=n):
        raise ValueError("Invalid Cartesian grid indices")
    if not np.allclose(index,rounded,rtol=0,atol=1e-6):
        raise ValueError("Positions do not form a uniform Cartesian lattice")
    ind=rounded.astype(np.intp)
    count=int(ind.max())+1
    edges=minimum+(np.arange(count+1,dtype=float)-.5)*delta
    return ind,count,edges,delta

def project(line, *, axis="z"):
    """Project all emitting cells along x, y or z, conserving line luminosity.

    Requires a complete, nonoverlapping uniform Cartesian grid; the cell
    ordering may be arbitrary. Axes may have different spacings. Unsupported
    AMR, missing cells, duplicates and off-lattice geometry are rejected.

    Output units:

    - ``luminosity_map``: erg s^-1 per pixel.
    - ``column_emissivity``: erg cm^-2 s^-1 (all-solid-angle power per area).
    - ``surface_brightness``: erg cm^-2 s^-1 sr^-1 (isotropic intensity).

    No rotation, interpolation, PSF, dust or absorption is applied.
    """
    if axis not in ("x","y","z"):
        raise ValueError("axis must be 'x', 'y' or 'z'")
    power=_cell_power(line)
    cells=line.plasma.cells
    n=power.size
    if len(cells.position_cm)!=3 or len(cells.width_cm)!=3:
        raise ValueError("Expected three Cartesian position and width arrays")
    info=[_uniform_axis(p,w,n) for p,w in zip(cells.position_cm,cells.width_cm)]
    ix,iy,iz=[a[0] for a in info]
    nx,ny,nz=[a[1] for a in info]
    if nx*ny*nz!=n:
        raise ValueError("Incomplete or nonuniform Cartesian grid")
    keys=ix+nx*(iy+ny*iz)
    if np.any(np.bincount(keys,minlength=n)!=1):
        raise ValueError("Duplicate or missing Cartesian cells")
    volume=float(np.prod([a[3] for a in info]))
    if not np.allclose(cells.cell_volume,volume,rtol=1e-8,atol=0):
        raise ValueError("Cell volume is inconsistent with Cartesian widths")
    horizontal,vertical=[i for i in range(3) if "xyz"[i]!=axis]
    h,nh,he,dh=info[horizontal]
    v,nv,ve,dv=info[vertical]
    pixel_area=dh*dv
    image=np.bincount(h+nh*v,weights=power,minlength=nh*nv).reshape(nv,nh)
    column=image/pixel_area
    if not np.all(np.isfinite(column)) or not np.all(np.isfinite(image)):
        raise ValueError("Nonfinite projected emission")
    return EmissionMap(line.ion,line.matched_wavelength,axis,"xyz"[horizontal],
                       "xyz"[vertical],he,ve,pixel_area,image,column,column/(4*np.pi))
