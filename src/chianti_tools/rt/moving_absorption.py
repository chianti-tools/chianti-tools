"""M12.10.5 direct moving-gas Voigt + bound-free spectral transfer.

Existing nonrelativistic Doppler and Voigt kernels; exact source bin moments.
No resonant re-emission, scattering redistribution, thermal update or PIE.
All spectra are directed/incident-equivalent, not angular luminosity sums.
"""
from pathlib import Path
import numpy as np
from .amr_spectral import (AbsorptionTransition,DopplerLine,FixedIonicState,HC_EV_A,C_CM_S,
                           MAX_DOPPLER_FRACTION,_march)
from .amr_scattering import VoigtLine
from .amr_rays import RayPath
from .radial_opacity import PreparedIonicOpacity
from .state import PlasmaState
from .energy import EnergyGrid
from .sed import SED
from .bhw_frequency_refinement import source_check

K_B=1.380649e-16
AMU=1.66053906660e-24
# Explicit approximate atomic masses in u, adequate for thermal broadening.
PRIORITY_MASS={1:1.00784,2:4.002602,6:12.011,7:14.007,8:15.999,10:20.1797,
               12:24.305,14:28.085,16:32.06,26:55.845}

def thermal_width(temperature_K,mass_u,turbulent_b_cm_s=0.):
    """Gaussian 1/e Doppler b; turbulent input is b, not 1D RMS."""
    T=np.asarray(temperature_K,float);v=np.asarray(turbulent_b_cm_s,float)
    if not np.isfinite(mass_u) or mass_u<=0 or not np.isfinite(T).all() or np.any(T<=0) or not np.isfinite(v).all() or np.any(v<0):
        raise ValueError('positive temperature/mass and nonnegative turbulent b required')
    b=np.sqrt(2*K_B*T/(mass_u*AMU)+v*v)
    if not np.isfinite(b).all() or np.any(b<=0):raise ValueError('invalid thermal width')
    return b

def accepted_transition(root,Z,q,lower,upper):
    """Pinned CHIANTI oscillator strength and natural radiative width."""
    from ..io import read_aij_raw
    from .electron_rates import _SYMBOLS
    t=AbsorptionTransition.from_accepted_chianti(root,Z,q,lower,upper)
    atom=_SYMBOLS[Z];f=Path(root)/atom/f'{atom}_{q+1}'/f'{atom}_{q+1}.wgfa'
    # from_accepted_chianti has validated this exact file hash.
    rows=read_aij_raw(f)
    gamma=sum(x.a_value for x in rows if x.upper in (lower,upper) and x.a_value>0)
    if not np.isfinite(gamma) or gamma<=0:raise ValueError('no supported radiative damping')
    return t,float(gamma),'sum of all pinned WGFA downward radiative rates from both levels'

def select_ground_transition(root,Z,q,wavelength_A,tolerance_A):
    """Strongest positive-gf ground transition in explicit window, not a blend."""
    from ..io import read_aij_raw
    from .electron_rates import _SYMBOLS
    if not np.isfinite(wavelength_A) or wavelength_A<=0 or not np.isfinite(tolerance_A) or tolerance_A<=0:raise ValueError('line window')
    atom=_SYMBOLS[Z];f=Path(root)/atom/f'{atom}_{q+1}'/f'{atom}_{q+1}.wgfa'
    a=[v for v in read_aij_raw(f) if v.lower==1 and v.gf>0 and 0<v.wavelength<2000 and abs(v.wavelength-wavelength_A)<=tolerance_A]
    if not a:raise ValueError('no eligible positive ground oscillator-strength transition')
    v=max(a,key=lambda x:x.gf)
    return accepted_transition(root,Z,q,v.lower,v.upper)

def population_line(state,transition,damping_s,damping_provenance,velocity_cm_s,lower_fraction,upper_fraction,
                    *,turbulent_b_cm_s=0.,mass_u=None,supported=None):
    """Caller-provided fractions of a given ion; no excited population inference.

    Unrepresentable velocities or Doppler widths become explicit unsupported
    leaves. They are not clipped or replaced by transparent material.
    """
    if not isinstance(state,FixedIonicState) or not isinstance(transition,AbsorptionTransition) or transition.Z is None:
        raise ValueError('fixed state and identified transition required')
    s=state.plasma;n=state.mesh.nleaf
    lo=np.broadcast_to(np.asarray(lower_fraction,float),(n,));up=np.broadcast_to(np.asarray(upper_fraction,float),(n,))
    vel=np.asarray(velocity_cm_s,float)
    if vel.shape!=(n,3):raise ValueError('xyz bulk velocities required')
    ok=state.supported.copy()
    if supported is not None:
        mask=np.asarray(supported)
        if mask.shape!=(n,) or mask.dtype.kind!='b':raise ValueError('population support mask')
        ok&=mask
    if not np.isfinite(lo[ok]).all() or not np.isfinite(up[ok]).all() or np.any((lo[ok]<0)|(up[ok]<0)|(lo[ok]+up[ok]>1+1e-12)):
        raise ValueError('invalid supported level fraction')
    if mass_u is None:mass_u=PRIORITY_MASS[transition.Z]
    b=thermal_width(s.temperature_K,mass_u,turbulent_b_cm_s)
    b=np.broadcast_to(b,(n,))
    ok&=np.isfinite(vel).all(1)&(np.linalg.norm(vel,axis=1)<=MAX_DOPPLER_FRACTION*C_CM_S)&(b<=MAX_DOPPLER_FRACTION*C_CM_S)
    idx=s.layout.stage_index(transition.Z,transition.q);ab=s.abundance_per_H[s.layout.atomic_numbers.index(transition.Z)]
    ni=s.hydrogen_density_cm3*ab*s.fractions[:,idx]
    dl=DopplerLine(state.mesh,transition,ni*lo,ni*up,b,vel,state.mesh.ids,ok)
    # direct extinction only; the albedo tag is never used as heating/scattering.
    return VoigtLine(dl, damping_s,1.,damping_provenance)

def ground_state_line(state,transition,damping_s,provenance,velocity_cm_s,*,turbulent_b_cm_s=0.):
    if transition.lower!=1:raise ValueError('ground approximation requires lower level 1')
    return population_line(state,transition,damping_s,provenance+'; explicit all-ion ground-level approximation',
                           velocity_cm_s,1.,0.,turbulent_b_cm_s=turbulent_b_cm_s)

def refined_grid(path,base,lines,*,samples_per_width=8,max_edges=50000):
    """Union of base, resolved moving cores and logarithmic Lorentz wings.
    The explicit input band determines finite-window equivalent widths.
    """
    if not isinstance(base,EnergyGrid) or not isinstance(path,RayPath) or not isinstance(samples_per_width,(int,np.integer)) or not 4<=samples_per_width<=64:
        raise ValueError('require path, grid and 4..64 samples per width')
    g=base
    for v in lines:
        if not isinstance(v,VoigtLine):raise TypeError('VoigtLine required')
        g=v.line.refine_grid(path,g,samples_per_width=int(samples_per_width),span=8,max_edges=max_edges)
        ok,c,b,n=v.line._profile(path)
        # Lorentz wings can matter outside the Gaussian core. Insert
        # log-spaced wing nodes for every supported contributing segment.
        nodes=[]
        if v.damping_s>0:
            for i in np.flatnonzero(ok&(n>0)):
                xmax=max(abs(base.edges_eV[0]-c[i]),abs(base.edges_eV[-1]-c[i]))/b[i]
                if xmax<=8:continue
                m=min(4096,max(2,int(np.ceil(samples_per_width*np.log(xmax/8)))+1))
                x=np.geomspace(8,xmax,m)*b[i]
                for y in (c[i]-x,c[i]+x):
                    nodes.extend(y[(y>base.edges_eV[0])&(y<base.edges_eV[-1])])
                if len(nodes)+len(g.edges_eV)>max_edges:raise ValueError('Voigt wing refinement edge budget exceeded')
        g=g.with_thresholds(nodes)
    if len(g.edges_eV)>max_edges:raise ValueError('spectral edge budget')
    return g

def _subset(s,r):
    return PlasmaState(s.layout,s.temperature_K[r],s.hydrogen_density_cm3[r],s.abundance_per_H,s.fractions[r],s.temperature_origin)

def path_coefficients(path,state,prep,lines,*,backend="reference",library=None,threads=1):
    """Path-local BF and BB opacity with independent completeness flags."""
    if not isinstance(path,RayPath) or not isinstance(state,FixedIonicState) or path.mesh is not state.mesh or prep.layout!=state.plasma.layout:
        raise ValueError('path/state/opacity identity')
    r=path.rows;g=len(prep.grid.edges_eV)-1
    if len(r)*g>4_000_000:raise ValueError('path spectral workspace budget exceeded')
    ok=state.supported[r];bf=np.zeros((len(r),g));bb=np.zeros_like(bf);bo=ok.copy();seen=set()
    if backend not in ('reference','native'):raise ValueError('opacity backend')
    if ok.any():bf[ok]=prep.opacity(_subset(state.plasma,r[ok]),backend='native' if backend=='native' else 'numpy',threads=threads if backend=='native' else 1)
    for v in lines:
        l=v.line;t=l.transition
        key=(t.Z,t.q,t.lower,t.upper,t.wavelength_A)
        if key in seen:raise ValueError('duplicate transition')
        seen.add(key)
        k,supported=v.opacity(path,prep.grid,backend=backend,library=library,threads=threads)
        both=supported&ok
        if t.Z is not None:
            s=state.plasma;ni=s.hydrogen_density_cm3[r]*s.abundance_per_H[s.layout.atomic_numbers.index(t.Z)]*s.fractions[r,s.layout.stage_index(t.Z,t.q)]
            if np.any((l.lower_cm3[r][both]+l.upper_cm3[r][both])>ni[both]*(1+1e-10)):raise ValueError('line levels exceed ionic population')
        bo&=both
        bb[both]+=k[both]
    return bf,bb,ok,bo

def formal_path(tau,incident,emitted=None):
    """Path-local formal I solution for explicitly supplied j ds.
    Emission is integrated per segment/group, in the same units as incident.
    Returned removed beam is not net gas heating for resonance extinction.
    """
    t=np.asarray(tau,float);i=np.asarray(incident,float)
    if t.ndim!=2 or i.shape!=(t.shape[1],) or not np.isfinite(t).all() or not np.isfinite(i).all() or np.any(t<0) or np.any(i<0):raise ValueError('invalid formal path')
    if emitted is None:
        f,loss,cl=_march(t,i,np.ones(len(i),bool))
        return f[-1],loss.sum(0),cl
    j=np.asarray(emitted,float)
    if j.shape!=t.shape or not np.isfinite(j).all() or np.any(j<0):raise ValueError('emitted segment intensity')
    cur=i.copy();removed=np.zeros_like(i)
    for a,e in zip(t,j):
        loss=-np.expm1(-a);phi=np.divide(loss,a,out=np.ones_like(a),where=a>0)
        transmitted=cur*np.exp(-a)
        thick=(a>700)&(cur>0);transmitted[thick]=np.exp(np.log(cur[thick])-a[thick])
        z=a<1e-3;om=1-phi;w=a[z];om[z]=w*(.5+w*(-1/6+w*(1/24-w/120)))
        removed+=cur*loss+e*om;cur=transmitted+e*phi
    supply=i+j.sum(0);closure=np.divide(cur+removed-supply,supply,out=np.zeros_like(i),where=supply>0)
    if not np.isfinite(cur).all() or not np.isfinite(removed).all() or np.any(abs(closure)>2e-12):raise ValueError('formal conservation')
    return cur,removed,closure

def direct_voigt_spectrum(path,state,atomic,sed,grid,lines,*,library=None,transfer_backend="reference",threads=1):
    """Grouped direct continuum and combined beam (j=0).
    EW integrates 1-exp(-tau_bb), valid against the BF-only continuum.
    For unsupported path material the combined profile/EW is explicitly NaN.
    """
    if transfer_backend not in ('reference','native'):raise ValueError('transfer backend')
    if transfer_backend=='native':
        from .amr_fused import formal_path_native
        march=lambda t,i:formal_path_native(t,i,library=library,threads=threads)
    else:march=formal_path
    if not isinstance(sed,SED):raise TypeError('SED required')
    prep=PreparedIonicOpacity(atomic,state.plasma.layout,grid,model='subshell',align_thresholds=True,library=library)
    src=prep.grid.bin(sed);source_check(src,sed)
    bf,bb,ok,bo=path_coefficients(path,state,prep,lines,backend=transfer_backend,library=library,threads=threads)
    ds=path.length_cm[:,None];bt=bf*ds;lt=bb*ds
    if not np.isfinite(bt).all() or not np.isfinite(lt).all():raise ValueError('nonfinite optical depth')
    edges=prep.grid.edges_eV;de=np.diff(edges);dw=HC_EV_A*(1/edges[:-1]-1/edges[1:])
    complete=bool(ok.all() and bo.all());cont_ok=bool(ok.all())
    result=dict(energy_edges_eV=edges,complete=complete,continuum_complete=cont_ok,
        missing_continuum_length_cm=float(path.length_cm[~ok].sum()),missing_line_length_cm=float(path.length_cm[~bo].sum()),
        known_bf_tau=bt.sum(0),known_bb_tau=lt.sum(0))
    n=len(de)
    for name,inc in [('photon',src.photon_rate_s),('energy',src.luminosity_erg_s)]:
        result['incident_'+name]=inc
        result['continuum_'+name]=march(bt,inc)[0] if cont_ok else np.full(n,np.nan)
        trans,removed,closure=march(bt+lt,inc) if complete else (np.full(n,np.nan),)*3
        result.update({'transmitted_'+name:trans,'removed_'+name:removed,name+'_closure':closure})
    ratio=np.exp(-lt.sum(0)) if complete else np.full(n,np.nan)
    result['continuum_relative_transmission']=ratio
    deficit=-np.expm1(-lt.sum(0)) if complete else np.full(n,np.nan)
    result['ew_eV']=float(deficit@de);result['ew_A']=float(deficit@dw)
    return result
