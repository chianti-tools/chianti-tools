"""M12.7a: manufactured/supplied-coefficient hydrogen-only stationary radial PIE.

Fixed supplied temperature, no thermal balance, no diffuse photons, no
secondary ionization. One H I primary absorption makes one H II. This is
a development numerical reference, not a calibrated atomic-data provider.
"""
from dataclasses import dataclass
import operator
import numpy as np
from .radial_transport import SphericalShellGrid, _finite_array
from .radial_native import transport_moments_native, NativeRadialResult
from .energy import GroupedSED, EnergyGrid

@dataclass(frozen=True)
class HydrogenRadialResult:
    """Vacuum fractions/residuals are NaN; vacuum electrons and opacity are zero."""
    temperature_K: np.ndarray
    hydrogen_density_cm3: np.ndarray
    valid_plasma: np.ndarray
    fractions: np.ndarray  # HI,HII
    electron_density_cm3: np.ndarray
    opacity_cm1: np.ndarray
    photoionization_s: np.ndarray
    relative_balance_residual: np.ndarray
    iterations: np.ndarray
    radiation: NativeRadialResult

def _residual(y, x, gamma, c, a):
    # Divide before summing to avoid intermediate overflow. c,a are nH*C,nH*alpha.
    scale=max(gamma,c,a)
    if scale==0: return 0.
    p=y*(gamma/scale); coll=x*y*(c/scale); rec=x*x*(a/scale)
    # For extreme underflow don't invent equilibrium.
    if gamma>0 and y>0 and p==0: raise ValueError("unrepresentable photo balance")
    if c>0 and x>0 and y>0 and coll==0: raise ValueError("unrepresentable collisional balance")
    if a>0 and x>0 and rec==0: raise ValueError("unrepresentable recombination balance")
    denom=max(p+coll,rec)
    return (p+coll-rec)/denom if denom>0 else 0.

def solve_hydrogen_radial(shells, source, temperature_K, hydrogen_density_cm3,
                          sigma_hi_cm2, collisional_cm3_s, recombination_cm3_s,
                          *, threshold_eV, tolerance=1e-10, max_iterations=1024,
                          threads=1, max_output_bytes=512*1024**2, library=None):
    """Couple shell-averaged direct radiation to stationary H fractions causally.

    All rates/cross sections supplied explicitly; no interpolation, no data
    extrapolation. Positive alpha required in plasma. Vacuum uses zero
    coefficients in the transport, undefined fractions, zero electrons.
    Dark plasma uses nondegenerate positive-electron CIE branch (or neutral
    limit). Solve each illuminated shell before advancing, using the smaller
    ionic fraction as the root coordinate to preserve tiny fractions.
    Raises on nonconvergence or unrepresentable balance, no partial result.
    Native final re-march certifies both independent moments and residuals.
    """
    if not isinstance(shells,SphericalShellGrid) or not isinstance(source,GroupedSED):
        raise TypeError("expected SphericalShellGrid and GroupedSED")
    grid=SphericalShellGrid(shells.faces_cm)
    source=GroupedSED(EnergyGrid(source.grid.edges_eV),source.luminosity_erg_s,source.photon_rate_s)
    n=grid.nshells; ng=source.photon_rate_s.size
    t,nh,sigma,C,A=(_finite_array(v,1,k) for v,k in [
        (temperature_K,"temperature"),(hydrogen_density_cm3,"hydrogen density"),
        (sigma_hi_cm2,"HI cross section"),(collisional_cm3_s,"collisional coefficient"),
        (recombination_cm3_s,"recombination coefficient")])
    if any(v.shape!=(n,) for v in (t,nh,C,A)) or sigma.shape!=(ng,):
        raise ValueError("shell/group dimensions mismatch")
    if np.any(t<=0) or any(np.any(v<0) for v in (nh,sigma,C,A)) or np.any((nh>0)&(A<=0)):
        raise ValueError("invalid supplied temperature, density or rates")
    if isinstance(threshold_eV,(bool,np.bool_)) or not np.isfinite(threshold_eV) or threshold_eV<=0:
        raise ValueError("positive finite threshold required")
    edges=source.grid.edges_eV
    if np.any((edges[:-1]<threshold_eV)&(edges[1:]>threshold_eV)):
        raise ValueError("threshold must align with energy group edges")
    if np.any((edges[:-1]<threshold_eV)&(sigma!=0)):
        raise ValueError("nonzero cross section below threshold")
    if isinstance(tolerance,(bool,np.bool_)) or not np.isfinite(tolerance) or not 1e-13<=tolerance<=1e-6:
        raise ValueError("invalid balance tolerance")
    def integer(v,lo,hi,name):
        if isinstance(v,(bool,np.bool_)): raise ValueError(name)
        try: v=operator.index(v)
        except TypeError as ex: raise ValueError(name) from ex
        if not lo<=v<=hi: raise ValueError(name)
        return v
    nit=integer(max_iterations,1,2048,"invalid max_iterations")
    threads=integer(threads,1,1024,"invalid threads")
    cap=integer(max_output_bytes,0,2**63-1,"invalid max_output_bytes")
    native_bytes=8*(6*ng+2*n+n*ng+2*((n+1)*ng+2*n*ng))
    if native_bytes>cap: raise ValueError("native radial outputs exceed max_output_bytes")
    with np.errstate(over="ignore",under="ignore",invalid="ignore"):
        c=nh*C; a=nh*A
        maxk=nh[:,None]*sigma
        maxtau=maxk*grid.widths_cm[:,None]
    if not all(np.isfinite(v).all() for v in (c,a,maxk,maxtau)):
        raise ValueError("unrepresentable supplied rate or optical depth")
    if np.any((nh>0)&(A>0)&(a==0)) or np.any((nh>0)&(C>0)&(c==0)):
        raise ValueError("underflow in supplied rate")
    if np.any((nh[:,None]>0)&(sigma>0)&((maxk==0)|(maxtau==0))):
        raise ValueError("underflow in supplied opacity")
    f=np.full((n,2),np.nan); ne=np.zeros(n); k=np.zeros((n,ng))
    steps=np.zeros(n,dtype=np.int64); q=source.photon_rate_s.copy(); L=source.luminosity_erg_s.copy()
    def gamma_at(i,y,incident):
        tau=maxtau[i]*y
        phi=np.divide(-np.expm1(-tau),tau,out=np.ones_like(tau),where=tau>0)
        with np.errstate(over="ignore",under="ignore",invalid="ignore"):
            flux=(incident*phi)*(grid.widths_cm[i]/grid.volumes_cm3[i])
            rate=np.sum(sigma*flux)
        if not np.isfinite(rate) or rate<0:raise ValueError("unrepresentable mean photo rate")
        if np.any((incident>0)&(sigma>0)) and rate==0:
            raise ValueError("unrepresentable nonzero photo rate")
        return float(rate)
    for i in range(n):
        if nh[i]>0:
            g0=gamma_at(i,0.,q)
            if g0==0:
                # Stable independent fractions, not subtraction of a rounded 1.
                scale=max(c[i],a[i]); cs=c[i]/scale; aa=a[i]/scale
                x=cs/(cs+aa); y=aa/(cs+aa)
            else:
                def evaluate(y,x):return _residual(y,x,gamma_at(i,y,q),c[i],a[i])
                mid=evaluate(.5,.5)
                if abs(mid)<=tolerance*.1: y=x=.5;steps[i]=1
                else:
                    neutral_small=mid>0
                    lo,hi=0.,.5
                    for j in range(1,nit+1):
                        m=lo+(hi-lo)*.5
                        y,x=(m,1-m) if neutral_small else (1-m,m)
                        r=evaluate(y,x)
                        if abs(r)<=tolerance*.1:
                            steps[i]=j;break
                        if (r>0)==neutral_small: hi=m
                        else: lo=m
                    else:raise ValueError(f"coupled H balance did not converge at shell {i}")
            if y<=0 or (c[i]>0 and x<=0) or (g0>0 and x<=0):
                raise ValueError("unrepresentable converged fractions")
            f[i]=[y,x];ne[i]=nh[i]*x;k[i]=maxk[i]*y
            if x>0 and ne[i]==0:raise ValueError("underflow in electron density")
            if np.any((maxk[i]>0)&(y>0)&(k[i]==0)):
                raise ValueError("underflow in converged opacity")
        # Causal advance using accepted native kernel. No feedback from outer shells.
        one=SphericalShellGrid(grid.faces_cm[i:i+2])
        tr=transport_moments_native(one,k[i:i+1],q,L,threads=threads,full=False,library=library)
        q=tr.photon.escaped; L=tr.energy.escaped
    rad=transport_moments_native(grid,k,source.photon_rate_s,source.luminosity_erg_s,
                                 threads=threads,full=True,max_output_bytes=cap,library=library)
    gamma=rad.photon.mean_flux@sigma
    if not np.isfinite(gamma).all():raise ValueError("nonrepresentable final photo rate")
    residual=np.full(n,np.nan); valid=nh>0
    for i in np.flatnonzero(valid):
        residual[i]=_residual(*f[i],gamma[i],c[i],a[i])
        if abs(residual[i])>tolerance:
            raise ValueError(f"final coupled H balance residual at shell {i}")
    if any(np.max(np.abs(m.closure))>1e-12 for m in (rad.photon,rad.energy)):
        raise ValueError("direct moment closure failure")
    # Independent local absorption vs neutral population and final mean flux.
    with np.errstate(over="ignore",under="ignore",invalid="ignore"):
        predicted=((nh[valid]*f[valid,0])*gamma[valid])*grid.volumes_cm3[valid]
        actual=rad.photon.absorbed[valid].sum(axis=1)
        scale=np.maximum(predicted,actual)
        err=np.divide(np.abs(predicted-actual),scale,out=np.zeros_like(scale),where=scale>0)
    if not np.isfinite(predicted).all() or not np.isfinite(actual).all() or not np.isfinite(err).all() or np.any(err>1e-10):
        raise ValueError("shell primary absorption identity failure")
    for arr in (valid,f,ne,k,gamma,residual,steps):arr.setflags(write=False)
    return HydrogenRadialResult(t,nh,valid,f,ne,k,gamma,residual,steps,rad)
