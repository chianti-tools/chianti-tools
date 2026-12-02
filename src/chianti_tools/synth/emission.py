"""Optically thin collisional emission from aligned CIE plasma cells."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .. import cie, emissivity, io
from .model import PlasmaState

@dataclass
class LineEmission:
    """Volume emissivity (integrated over solid angle) in erg cm^-3 s^-1.

    Arrays have the original flat cell order. No projection or velocity
    broadening is performed by this module. Region-selected plasma retains
    intrinsic emissivity on the full parent grid; downstream integration
    applies the selection fractions once.
    """
    plasma: PlasmaState
    ion: str
    requested_wavelength: float
    matched_wavelength: float
    lower_level: int
    upper_level: int
    nlevels: int
    emissivity: np.ndarray
    method: str
    grid_shape: tuple
    active_cells: int
    atomic_root: str
    pop_solver: str | None
    unit: str = "erg cm^-3 s^-1"

def _axis(x, step):
    lo,hi=float(np.min(x)),float(np.max(x))
    if lo==hi:
        return np.array([lo])
    return np.linspace(lo,hi,int(np.ceil((hi-lo)/step))+1)

def _bracket(grid, v):
    if grid.size==1:
        i=np.zeros(v.shape,dtype=np.intp)
        return i,i,np.zeros(v.shape)
    lo=np.clip(np.searchsorted(grid,v,side="right")-1,0,grid.size-2)
    hi=lo+1
    w=np.clip((v-grid[lo])/(grid[hi]-grid[lo]),0.,1.)
    return lo,hi,w

def _interpolate(x,y,grid,xt,yt):
    """Bilinear in log T/log ne; log coefficient if all corners positive."""
    i,j,a=_bracket(x,xt)
    k,l,b=_bracket(y,yt)
    corners=np.stack((grid[i,k],grid[j,k],grid[i,l],grid[j,l]))
    weights=np.stack(((1-a)*(1-b),a*(1-b),(1-a)*b,a*b))
    out=np.sum(weights*corners,axis=0)
    good=np.all(corners>0,axis=0)
    if np.any(good):
        out[good]=np.exp(np.sum(weights[:,good]*np.log(corners[:,good]),axis=0))
    return out

class CIEModel:
    """Synthesize individual optically thin CELs from a CIE PlasmaState.

    Atomic populations are solved by chianti_tools.emissivity; the default
    grid method interpolates only the per-electron/ion coefficient, never
    the cell's density or ion fraction. No implicit abundance, 4*pi division,
    recombination cascade, absorption, or continuum is included.
    """
    def __init__(self, plasma, *, root=None, pop_solver=None):
        if not isinstance(plasma,PlasmaState) or plasma.ionization!="cie":
            raise ValueError("CIEModel requires plasma_state(..., ionization='cie')")
        self.plasma=plasma
        self.root=io._require_root(root)
        self.pop_solver=pop_solver

    def line_emissivity(self, ion, wavelength, *, nlevels=None,
                        max_delta=1.0, method="grid", logt_step=.0125,
                        logne_step=.125, max_grid_points=20000,
                        chunk_size=262144):
        """Return a LineEmission for one transition, wavelength in Angstrom.

        method='direct' solves every emitting cell (intended for small
        reference samples). method='grid' uses a log T/log ne grid spanning
        all emitting cells. The grid spacing is a resolution setting, not
        an automatic error guarantee; refine and compare against direct
        calculations for a new line. Zero density or zero ion fraction
        cells are exactly zero. Strict wavelength tolerance prevents
        accidental matches to distant lines. nlevels optionally limits
        atomic levels; convergence with level count is a separate test.
        """
        z,stage,element=cie.ion_to_z_stage(ion)
        name=f"{element}_{stage}"
        wavelength=float(wavelength)
        if not np.isfinite(wavelength) or wavelength<=0 or not np.isfinite(max_delta) or max_delta<0:
            raise ValueError("Wavelength must be positive; max_delta must be finite and nonnegative")
        if method not in ("grid","direct"):
            raise ValueError("method must be 'grid' or 'direct'")
        if any(not np.isfinite(v) or v<=0 for v in (logt_step,logne_step)):
            raise ValueError("Grid steps must be finite and positive")
        for v in (max_grid_points,chunk_size):
            if not isinstance(v,(int,np.integer)) or v<=0:
                raise ValueError("Grid and chunk limits must be positive integers")
        if nlevels is not None and (not isinstance(nlevels,(int,np.integer)) or nlevels<2):
            raise ValueError("nlevels must be an integer >= 2")
        # Use exactly the same atomic-data and solver conventions as the
        # accepted scalar emissivity implementation.
        elj,omij,aij=emissivity._load_ion_data_for_emissivity(name,nlevels=nlevels,root=self.root)
        actual=min(len(elj["level"]),np.asarray(aij["aij"]).shape[0])
        if nlevels is not None:
            actual=min(actual,nlevels)
        if actual<2:
            raise ValueError("Ion has fewer than two available atomic levels")
        match=emissivity.match_wavelengths_in_aij(wavelength,aij,nlevels=actual,max_delta=max_delta)[0]
        pair=[match["lower_level"],match["upper_level"]]
        if not 1<=pair[0]<pair[1]<=actual:
            raise ValueError("Invalid matched transition")
        def coefficient(t,n):
            value=emissivity.calc_emissivity(name,temperature=float(t),density=float(n),
                                            atomic_levels=pair,elj_data=elj,omij_data=omij,
                                            aij_data=aij,nlevels=actual,pop_solver=self.pop_solver)
            if not np.isfinite(value) or value<0:
                raise ValueError(f"Invalid atomic coefficient at T={t:g}, ne={n:g}: {value}")
            return value
        t=np.asarray(self.plasma.temperature,dtype=float)
        ne=np.asarray(self.plasma.electron_density,dtype=float)
        nion=np.asarray(self.plasma.ion_density(name),dtype=float)
        if t.ndim!=1 or t.shape!=ne.shape or t.shape!=nion.shape:
            raise ValueError("Plasma arrays must be aligned vectors")
        if np.any(~np.isfinite(t)) or np.any(t<=0) or any(np.any(~np.isfinite(v)) or np.any(v<0) for v in (ne,nion)):
            raise ValueError("Invalid plasma temperature or density")
        active=np.flatnonzero((ne>0)&(nion>0))
        output=np.zeros(t.shape,dtype=float)
        shape=(0,0)
        if active.size and method=="direct":
            for i in active:
                output[i]=ne[i]*nion[i]*coefficient(t[i],ne[i])
        elif active.size:
            xt=np.log10(t[active])
            yt=np.log10(ne[active])
            # Guard before allocating the grid axes as well as the grid.
            counts=[int(np.ceil((float(v.max())-float(v.min()))/step))+1
                    for v,step in ((xt,logt_step),(yt,logne_step))]
            if counts[0]*counts[1]>max_grid_points:
                raise ValueError(f"Emissivity grid needs {counts[0]*counts[1]} points; increase steps or max_grid_points")
            x,y=_axis(xt,logt_step),_axis(yt,logne_step)
            shape=(x.size,y.size)
            grid=np.array([[coefficient(10**a,10**b) for b in y] for a in x])
            for start in range(0,active.size,chunk_size):
                sl=slice(start,start+chunk_size)
                idx=active[sl]
                coeff=_interpolate(x,y,grid,xt[sl],yt[sl])
                output[idx]=ne[idx]*nion[idx]*coeff
        if np.any(~np.isfinite(output)) or np.any(output<0):
            raise ValueError("Nonfinite or negative volume emissivity")
        return LineEmission(self.plasma,name,wavelength,match["matched_wavelength"],*pair,
                            actual,output,method,shape,int(active.size),str(self.root),self.pop_solver)

def cie_model(plasma, *, root=None, pop_solver=None):
    """Construct an optically thin CIE emission model."""
    return CIEModel(plasma,root=root,pop_solver=pop_solver)
