"""M12.5i.4: prescribed plasma states from the audited spherical benchmark.

No ionization solve, temperature clipping, radiation field inference or source
step energy reconstruction. CIE uses archived UOV populations; NEI uses the
primitive passive scalars in the original bound-electron order.
"""
from dataclasses import dataclass
from types import MappingProxyType
import numpy as np
from .state import IonLayout, PlasmaState
from .superwind_audit import (read_pair, read_input, reconstruct_eos,
    normalize_fractions, shell_volumes, sha256, read_superwind_abundance,
    Z_PRIORITY, SYMBOLS, V_UNIT, FLOOR_RTOL)
from .cold_cooling import COLD_NODES


def _ro(a):
    a = np.array(a, copy=True)
    a.setflags(write=False)
    return a


@dataclass(frozen=True)
class SuperwindState:
    """Immutable arrays; velocities in km/s, faces in pc, other fields in CGS.

    Full-sphere and input-wedge integrals are different geometric conventions.
    Diagnostics are stored instantaneous requests, not applied energies.
    """
    plasma_state: PlasmaState
    time_Myr: float
    cycles: int
    ionization_mode: str
    fraction_origin: str
    radius_pc: np.ndarray
    inner_pc: np.ndarray
    outer_pc: np.ndarray
    volume_cm3: np.ndarray
    wedge_volume_cm3: np.ndarray
    solid_angle_input_sr: float
    solid_angle_hdf5_sr: float
    density_g_cm3: np.ndarray
    pressure_erg_cm3: np.ndarray
    velocity_km_s: np.ndarray
    mu: np.ndarray
    ne_historical_cm3: np.ndarray
    ne_ionic_cm3: np.ndarray
    abundance_30: np.ndarray
    gamma: float
    masks: object
    diagnostics: object
    provenance: object

    def select(self, mask):
        """Return a PlasmaState subset without modifying temperature or fractions."""
        m = np.asarray(mask)
        s = self.plasma_state
        if m.dtype != bool or m.shape != s.temperature_K.shape or not m.any():
            raise ValueError('require nonempty Boolean cell selection')
        return PlasmaState(s.layout, s.temperature_K[m], s.hydrogen_density_cm3[m],
                           s.abundance_per_H, s.fractions[m], 'hydro')

    def integrals(self, *, wedge=False):
        """Instantaneous mass and ideal-gas thermal/kinetic energy, not conservation over time."""
        v = self.wedge_volume_cm3 if wedge else self.volume_cm3
        rho = self.density_g_cm3
        return dict(volume_cm3=float(v.sum()), mass_g=float(v @ rho),
                    thermal_energy_erg=float(v @ (self.pressure_erg_cm3/(self.gamma-1))),
                    kinetic_energy_erg=float(v @ (.5*rho*np.sum((self.velocity_km_s*1e5)**2,axis=1))))


def reconstruct_superwind_state(snapshot, config, abundance, *, provenance=None):
    """Convert an already paired snapshot. Only audited uniform 1D convention supported."""
    p,u=snapshot['prim'],snapshot['uov']; mesh=config['mesh']; sw=config['problem/ssc_superwind']; ni=config['nei']; c=config['cooling']
    mode=config['ionization']['ion_fraction_mode']; nei=mode=='nei'
    if mode not in ('cie','nei') or sw['geometry']!='spherical' or sw['injection_mode']!='boundary' or config['atomic_tables']['abund_base']!='ism' or float(c['metallicity'])!=1:
        raise ValueError('unsupported benchmark configuration')
    if nei and any(ni[k]!='true' for k in ('use_multispecies_eos','use_multispecies_eos_in_source_terms','use_multispecies_eos_in_hydro_temperature')):
        raise ValueError('unsupported NEI EOS')
    lo,hi,r=(np.asarray(snapshot[k],float) for k in ('lo','hi','r'))
    if lo.ndim!=1 or not len(lo) or hi.shape!=lo.shape or r.shape!=lo.shape or not np.isfinite(r).all() or not np.array_equal(lo[1:],hi[:-1]) or np.any((r<=lo)|(r>=hi)):
        raise ValueError('invalid radial partition')
    if len(r)!=int(mesh['nx1']) or int(mesh['nx2'])!=1 or int(mesh['nx3'])!=1 or not np.allclose([lo[0],hi[-1]],[float(mesh['x1min']),float(mesh['x1max'])],rtol=1e-7,atol=0):
        raise ValueError('input radial geometry mismatch')
    theta0,theta1,phi0,phi1=(float(mesh[k]) for k in ('x2min','x2max','x3min','x3max'))
    if not 0<=theta0<theta1<=np.pi or not 0<phi1-phi0<=2*np.pi: raise ValueError('invalid input angular bounds')
    omega=(np.cos(theta0)-np.cos(theta1))*(phi1-phi0)
    v=shell_volumes(lo,hi); vw=shell_volumes(lo,hi,omega)
    a=np.asarray(abundance,float)
    uov=normalize_fractions(np.stack([u[f'f_{s}{q}'+('p' if q else '')] for z,s in zip(Z_PRIORITY,SYMBOLS) for q in range(z+1)],axis=1))
    f=uov
    if nei:
        blocks=[]; i=1
        for z in Z_PRIORITY:
            blocks.append(np.stack([p[f'r{j}'] for j in range(i+z,i-1,-1)],axis=1)); i+=z+1
        f=normalize_fractions(np.concatenate(blocks,axis=1))
        if np.max(abs(f-uov))>3e-6: raise ValueError('primitive/UOV fraction mismatch')
    e=reconstruct_eos(p['rho'],p['press'],f,a,nei=nei,x_h=float(c['x_H']),mu_fixed=float(sw['mu']),mu_e=float(c.get('GnatFerland2012_mu_e',1.16)),mu_floor=float(ni['mu_floor']),mu_ceiling=float(ni['mu_ceiling']))
    t=e['temperature_K']; state=PlasmaState(IonLayout(Z_PRIORITY),t,e['nH'],a[np.array(Z_PRIORITY)-1],e['fractions'])
    if len(t)!=len(r): raise ValueError('plasma/geometry size mismatch')
    for key,expected in [('mu_local',e['mu']),('ne_local',e['ne'])]:
        if not np.allclose(u[key],expected,rtol=3e-6,atol=np.finfo(np.float32).tiny): raise ValueError('stored EOS mismatch: '+key)
    gamma=float(config['hydro']['gamma'])
    if not np.isfinite(gamma) or gamma<=1: raise ValueError('invalid adiabatic index')
    floor=max(1e4,float(c.get('Tfloor',0))); warm=(t>=1e4)&(t<=1e8); cold=(t>=100)&(t<1e4)
    masks=dict(warm=warm,cold_range=cold,outside=~(warm|cold),cold_exact_node=np.isin(t,COLD_NODES)&cold,
               floor_ambiguous=abs(t/floor-1)<=FLOOR_RTOL,below_or_at_floor=t<=floor,
               stored_cooling_active=u['cooling_rate']>0)
    diag={k:_ro(x) for k,x in u.items() if not k.startswith('f_')}
    for k in ('cooling_rate','cooling_lambda','photoheating_rate','net_heating_rate'): 
        if k not in diag: raise ValueError('missing diagnostic '+k)
    if config['radiation_transfer']['enabled']=='true' and not all(k in diag for k in ('rt_heat_scale','rt_luminosity_scale','tau_1ryd','rt_ionizing_flux')): raise ValueError('missing RT diagnostics')
    vel=np.stack([p[k] for k in ('vel1','vel2','vel3')],axis=1)*V_UNIT/1e5
    if not np.isfinite(vel).all() or vel.shape!=(len(r),3): raise ValueError('invalid velocity')
    return SuperwindState(state,float(snapshot['time']),int(snapshot['cycles']),mode,'primitive_passive_scalars' if nei else 'archived_uov_cie',
        *map(_ro,(r,lo,hi,v,vw)),float(omega),float(snapshot['solid_angle_hdf5']),
        *map(_ro,(e['rho_cgs'],e['pressure_cgs'],vel,e['mu'],e['ne'],e['ne_ionic'],a)),gamma,
        MappingProxyType({k:_ro(x) for k,x in masks.items()}),MappingProxyType(diag),MappingProxyType(dict(provenance or {})))


def read_superwind_state(prim_file,uov_file,input_file,abundance_file):
    """Read the audited May 20 superwind format; no generic Athena++ EOS inference.

    Provenance records hashes, not a claim of source identity. The qualifier
    checks them against the accepted M12.5i.3 manifest.
    """
    paths=dict(prim=prim_file,uov=uov_file,input=input_file,abundance=abundance_file)
    return reconstruct_superwind_state(read_pair(prim_file,uov_file),read_input(input_file),
        read_superwind_abundance(abundance_file,'ism'),provenance={k:sha256(v) for k,v in paths.items()})
