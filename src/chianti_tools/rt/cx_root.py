"""Opt-in reduced nonlinear solver for CX networks with H/He partners.

Solves at most four nonlinear variables per cell: H and He adjacent log
ratios plus log electron density. Metals are eliminated with exact cut-flux
balance for fixed light-element densities. This is a slow, explicit stiff
reference/fallback, not the native production kernel.
"""
import numpy as np
from scipy.optimize import least_squares
from .state import PlasmaState
from .equilibrium import EquilibriumResult, solve_equilibrium


def _log_fractions(up, down, jumps):
    """Log-domain recurrence for arbitrary upward jumps, adjacent downward."""
    with np.errstate(divide='ignore'):
        lu=np.log(up);ld=np.log(down)
        jj=[(q,u,np.log(rate)) for q,u,rate in jumps if rate>0]
    f=np.zeros(len(up))
    for q in range(len(up)-1):
        terms=[f[q]+lu[q]]+[f[i]+v for i,u,v in jj if i<=q<u]
        f[q+1]=np.logaddexp.reduce(terms)-ld[q+1]
    return f-np.logaddexp.reduce(f)


def reduced_cx_equilibrium(layout, temperature_K, hydrogen_density_cm3, abundance_per_H,
                            c, alpha, photo, jumps, jump_rates, cx_keys, cx_rates, *,
                            threads=1, library=None, tolerance=1e-9):
    """Solve H/He-partner CX through a reduced nonlinear log-ratio system.

    Supports distinct-element CX only when at least one partner is H or He.
    All H/He stages and n_e must be positive in the initial no-CX solution;
    exact neutral/disconnected light-element limits are not covered. Metals
    may have zero fractions. No floor or artificial ionization is added.
    Recomputed stationarity is checked by the caller's independent residual.
    """
    if not all(min(zr,zi)<=2 for zr,qr,zi,qi in cx_keys):
        raise ValueError('reduced CX solver requires a H/He partner in every reaction')
    init=solve_equilibrium(layout,temperature_K,hydrogen_density_cm3,abundance_per_H,c,alpha,
        photoionization_s=photo,upward_jumps=jumps,jump_rates_s=jump_rates if jumps else None,
        threads=threads,library=library,tolerance=min(1e-11,tolerance*.1))
    a=np.asarray(abundance_per_H,float);nh=np.asarray(hydrogen_density_cm3,float)
    t=np.asarray(temperature_K,float);c=np.asarray(c,float);alpha=np.asarray(alpha,float);photo=np.asarray(photo,float)
    ns=layout.nstages;offsets=layout.offsets;zlist=layout.atomic_numbers
    light=2 if 2 in zlist else 1
    nlight=offsets[light];owner=np.repeat(np.arange(len(zlist)),np.diff(offsets));ab=a[owner]
    charge=np.concatenate([np.arange(z+1) for z in zlist]);charge_ab=charge*ab
    pair=[(layout.stage_index(zr,qr),layout.stage_index(zi,qi)) for zr,qr,zi,qi in cx_keys]
    jj=[[] for z in zlist]
    for k,(z,q,u) in enumerate(jumps): jj[zlist.index(z)].append((q,u,k))
    fout=np.empty_like(init.state.fractions);neout=np.empty(len(nh));iterations=np.empty(len(nh),np.int32)
    for row in range(len(nh)):
        if init.electron_density_cm3[row]<=0 or np.any(init.state.fractions[row,:nlight]<=0):
            raise ValueError(f'reduced CX log-root requires positive light stages in cell {row}')
        y0=np.r_[np.concatenate([np.diff(np.log(init.state.fractions[row,offsets[e]:offsets[e+1]])) for e in range(light)]),np.log(init.electron_density_cm3[row])]
        # Bounds exclude overflow, not small physical rates. Fractions are
        # normalized from log variables; no abundance/density floor is used.
        upper_ne=np.log(nh[row]*np.dot(a,zlist))+1e-10
        lower=np.r_[np.full(len(y0)-1,-740.),-740.]
        upper=np.r_[np.full(len(y0)-1,740.),min(700.,upper_ne)]
        if np.any(y0<lower) or np.any(y0>upper): raise ValueError('reduced CX initial log state outside representable domain')
        def build(y):
            ne=np.exp(y[-1]);f=np.zeros(ns);pos=0
            for e in range(light):
                z=zlist[e];w=np.r_[0.,np.cumsum(y[pos:pos+z])];f[offsets[e]:offsets[e+1]]=np.exp(w-np.logaddexp.reduce(w));pos+=z
            n=nh[row]*ab*f
            up=ne*c[row]+photo[row];down=ne*alpha[row]
            # Metal rates only depend on light-element partner densities.
            for k,(r,i) in enumerate(pair):
                if r>=nlight:down[r]+=cx_rates[row,k]*n[i]
                if i>=nlight:up[i]+=cx_rates[row,k]*n[r]
            for e in range(light,len(zlist)):
                lo,hi=offsets[e:e+2];j=[(q,u,jump_rates[row,k]) for q,u,k in jj[e]]
                f[lo:hi]=np.exp(_log_fractions(up[lo:hi],down[lo:hi],j))
            n=nh[row]*ab*f
            # Now recompute both light-element rates, with the actual metal
            # partner densities and any H-He exchange in this trial state.
            for k,(r,i) in enumerate(pair):
                if r<nlight:down[r]+=cx_rates[row,k]*n[i]
                if i<nlight:up[i]+=cx_rates[row,k]*n[r]
            pred=[]
            for e in range(light):
                lo,hi=offsets[e:e+2];j=[(q,u,jump_rates[row,k]) for q,u,k in jj[e]]
                pred.extend(np.diff(_log_fractions(up[lo:hi],down[lo:hi],j)))
            charge_density=nh[row]*np.dot(f,charge_ab)
            return f,ne,np.r_[np.asarray(pred)-y[:-1],np.log(charge_density)-y[-1]]
        def residual(y):return build(y)[2]
        sol=least_squares(residual,y0,bounds=(lower,upper),xtol=1e-13,ftol=1e-13,gtol=1e-13,max_nfev=300)
        f,ne,res=build(sol.x)
        if not np.isfinite(res).all() or np.max(abs(res))>min(tolerance*.1,1e-10):
            raise ValueError(f'reduced CX root failed at cell {row} (log residual {np.max(abs(res)):.6g})')
        fout[row]=f;neout[row]=ne;iterations[row]=sol.nfev
    charge=nh*(fout@charge_ab)
    err=np.abs(charge-neout)/np.maximum(charge,neout)
    for ar in (neout,err,iterations):ar.setflags(write=False)
    state=PlasmaState(layout,t,nh,a,fout)
    return EquilibriumResult(state,neout,err,iterations,'reduced_HHe_CX_log_root',None)
