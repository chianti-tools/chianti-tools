"""Explicit multiphase CIE support and bounded, auditable selection.

The legacy plasma_state/cie_model path is unchanged. This opt-in path uses
original cell thermodynamics for selection and geometry, and never evaluates
unsupported temperatures unless the caller explicitly requests approximation.
"""
from dataclasses import dataclass
import hashlib
import numpy as np
from .. import cie, io, emissivity
from .model import Composition, plasma_state, _log_grid, _normalized_stages
from .emission import cie_model
from .filters import PhysicalFilter, field_range
from .readers import HydroCells, BlackHoleWeatherCells
from .readers._common import PC

# Exclusive disposition codes; zero is not a physical zero emissivity.
STATUS = {0:'excluded', 1:'supported', 2:'below_support', 3:'above_support',
          4:'clipped_below', 5:'clipped_above'}
DEFAULT_PHASE_EDGES = (1e4, 1e5, 1e6, 1e8)
C_KMS = 299792.458


def _fields(c):
    if not isinstance(c, HydroCells):
        raise TypeError('Expected HydroCells')
    v = np.asarray(c.cell_volume, dtype=float)
    arrays = [np.asarray(getattr(c,k), dtype=float) for k in ('temperature','mass_density','pressure')]
    xyz = [np.asarray(a,dtype=float) for a in c.position_cm]
    vel = [np.asarray(a,dtype=float) for a in c.velocity_cm_s]
    if v.ndim != 1 or len(xyz)!=3 or len(vel)!=3 or any(a.shape!=v.shape or not np.isfinite(a).all() for a in [v,*arrays,*xyz,*vel]):
        raise ValueError('Nonfinite or misaligned physical fields')
    if any(np.any(a<=0) for a in [v,*arrays]):
        raise ValueError('Nonpositive temperature, density, pressure or volume')
    mass=arrays[1]*v
    speed=np.hypot(np.hypot(vel[0],vel[1]),vel[2])/1e5
    if not np.isfinite(mass).all() or not np.isfinite(speed).all():
        raise ValueError('Nonfinite mass or speed')
    return arrays[0],mass,v,speed,xyz


def _edges(edges):
    a=np.asarray(edges,dtype=float)
    if a.ndim!=1 or not np.isfinite(a).all() or np.any(a<=0) or np.any(np.diff(a)<=0):
        raise ValueError('Phase edges must be finite, positive and strictly increasing')
    return a


def _limits(bounds):
    a=np.asarray(bounds,dtype=float)
    if a.shape!=(2,) or not np.isfinite(a).all() or a[0]<=0 or a[1]<a[0]:
        raise ValueError('Expected positive ordered temperature bounds')
    return tuple(float(x) for x in a)


def _tally(mask,mass,volume):
    return dict(cells=int(np.count_nonzero(mask)),mass_g=float(np.sum(mass[mask],dtype=float)),volume_cm3=float(np.sum(volume[mask],dtype=float)))


def phase_indices(temperature, edges=DEFAULT_PHASE_EDGES):
    """Half-open phases: (-inf,e0), [e0,e1), ..., [elast,inf)."""
    t=np.asarray(temperature,dtype=float)
    if not np.isfinite(t).all() or np.any(t<=0):
        raise ValueError('Invalid physical temperature')
    return np.searchsorted(_edges(edges),t,side='right')


def phase_filter(index, edges=DEFAULT_PHASE_EDGES):
    """Return a hydro predicate for one half-open temperature phase."""
    a=_edges(edges)
    if isinstance(index,(bool,np.bool_)) or not isinstance(index,(int,np.integer)) or not 0<=index<=len(a):
        raise ValueError('Invalid phase index')
    if not len(a):
        return field_range('temperature',lower=0.)
    if index==0:
        return ~field_range('temperature',lower=a[0])
    if index==len(a):
        return field_range('temperature',lower=a[-1])
    return field_range('temperature',lower=a[index-1]) & ~field_range('temperature',lower=a[index])


def _selection(c,xyz,predicate,sink_radius_pc,sink_center_pc,region):
    mask=np.ones(len(c.cell_volume),dtype=bool)
    if predicate is not None:
        if not isinstance(predicate,PhysicalFilter): raise TypeError('Expected hydro PhysicalFilter')
        mask &= predicate.evaluate(c)
    if region is not None:
        from .regions import select_region
        # Explicit whole-cell center selection, not fractional footprint.
        mask &= select_region(c,region,method='center').weights.astype(bool)
    if sink_radius_pc is not None:
        r=float(sink_radius_pc); center=np.asarray(sink_center_pc,dtype=float)
        if not np.isfinite(r) or r<0 or center.shape!=(3,) or not np.isfinite(center).all():
            raise ValueError('Invalid sink geometry')
        d=[x/PC-y for x,y in zip(xyz,center)]
        mask &= np.hypot(np.hypot(d[0],d[1]),d[2])>=r
    return mask


def audit_phases(chunks, *, edges=DEFAULT_PHASE_EDGES, temperature_bounds=None,
                 predicate=None, sink_radius_pc=None, sink_center_pc=(0,0,0),
                 region=None, rapid_fraction_c=.01, hot_temperature_K=1e9):
    """Streaming count/mass/volume audit of original hydro fields.

    Support and selection are separate partitions. Rapid and hot flags overlap
    and are diagnostics, not automatic exclusions. Invalid fields raise.
    """
    edges=_edges(edges)
    bounds=None if temperature_bounds is None else _limits(temperature_bounds)
    if not np.isfinite(rapid_fraction_c) or not 0<rapid_fraction_c<=1 or not np.isfinite(hot_temperature_K) or hot_temperature_K<=0:
        raise ValueError('Invalid rapid/hot diagnostic thresholds')
    groups=['total','selected','excluded','rapid','hot','selected_rapid','selected_hot']+[f'{prefix}phase_{i}' for prefix in ('','selected_') for i in range(len(edges)+1)]
    if bounds is not None: groups+=['below_support','supported','above_support','selected_supported','selected_below','selected_above','supported_rapid','supported_hot','selected_supported_rapid','selected_supported_hot']
    totals={k:dict(cells=0,mass_g=0.,volume_cm3=0.) for k in groups}
    extrema={}
    for c in ([chunks] if isinstance(chunks,HydroCells) else chunks):
        t,m,v,s,xyz=_fields(c)
        if not len(t): continue
        sel=_selection(c,xyz,predicate,sink_radius_pc,sink_center_pc,region)
        idx=phase_indices(t,edges)
        masks=dict(total=np.ones(t.shape,bool),selected=sel,excluded=~sel,rapid=s>=rapid_fraction_c*C_KMS,hot=t>=hot_temperature_K)
        masks.update(selected_rapid=sel&masks['rapid'],selected_hot=sel&masks['hot'])
        masks.update({f'phase_{i}':idx==i for i in range(len(edges)+1)})
        masks.update({f'selected_phase_{i}':sel&(idx==i) for i in range(len(edges)+1)})
        if bounds is not None:
            below=t<bounds[0]; above=t>bounds[1]; ok=~(below|above)
            masks.update(below_support=below,above_support=above,supported=ok,selected_supported=sel&ok,selected_below=sel&below,selected_above=sel&above,supported_rapid=ok&masks['rapid'],supported_hot=ok&masks['hot'],selected_supported_rapid=sel&ok&masks['rapid'],selected_supported_hot=sel&ok&masks['hot'])
        for k,mask in masks.items():
            for q,val in _tally(mask,m,v).items(): totals[k][q]+=val
        for k,a in [('temperature_K',t),('density_g_cm3',c.mass_density),('pressure_erg_cm3',c.pressure),('speed_kms',s)]:
            lo,hi=float(np.min(a)),float(np.max(a))
            old=extrema.get(k,(lo,hi)); extrema[k]=[min(lo,old[0]),max(hi,old[1])]
    if not totals['total']['cells']: raise ValueError('Empty audit stream')
    return dict(phase_edges_K=edges.tolist(),temperature_bounds_K=bounds,rapid_fraction_c=rapid_fraction_c,hot_temperature_K=hot_temperature_K,groups=totals,extrema=extrema,selection=dict(predicate=repr(predicate),region=repr(region),sink_radius_pc=sink_radius_pc,sink_center_pc=list(sink_center_pc),geometry='whole cell center'))


def _subset(c,mask,temperature):
    # Only atomic calculations use this temporary aligned state; the returned
    # selected emission is aligned with the original full leaf geometry.
    return HydroCells(tuple(a[mask] for a in c.position_cm),tuple(a[mask] for a in c.width_cm),
        tuple(a[mask] for a in c.velocity_cm_s),c.mass_density[mask],c.pressure[mask],
        temperature,c.cell_volume[mask],c.time_myr,c.source,c.mu)


@dataclass(frozen=True)
class SelectedEmission:
    """One line, aligned status and model temperatures; unknown power is NaN.

    Use contribution explicitly for selected/known-power deposition. Its zeros
    in excluded/unsupported cells are bookkeeping, not physical predictions.
    """
    cells: HydroCells
    emissivity: np.ndarray
    status: np.ndarray
    model_temperature: np.ndarray
    provenance: dict

    def __post_init__(self):
        e=np.asarray(self.emissivity,dtype=float)
        status=np.asarray(self.status)
        mt=np.asarray(self.model_temperature,dtype=float)
        if any(a.shape!=self.cells.cell_volume.shape for a in (e,status,mt)) or status.dtype.kind not in 'iu' or not np.isin(status,list(STATUS)).all():
            raise ValueError('Invalid aligned selected emission arrays')
        known=np.isin(status,[1,4,5]); t=np.asarray(self.cells.temperature)
        if not np.isfinite(e[known]).all() or np.any(e[known]<0) or not np.isnan(e[~known]).all():
            raise ValueError('Unknown power must be NaN and calculated power finite/nonnegative')
        if not np.isfinite(mt[known]).all() or np.any(mt[known]<=0) or not np.isnan(mt[~known]).all():
            raise ValueError('Invalid atomic model temperature')
        if not np.array_equal(mt[status==1],t[status==1]) or np.any(mt[status==4]<t[status==4]) or np.any(mt[status==5]>t[status==5]):
            raise ValueError('Inconsistent supported/clipped model temperatures')
        for key,a in [('emissivity',e),('status',status),('model_temperature',mt)]:
            a=a.view(); a.flags.writeable=False; object.__setattr__(self,key,a)

    @property
    def contribution(self):
        return np.where(np.isin(self.status,[1,4,5]),self.emissivity,0.)

    def summary(self):
        t,m,v,s,_=_fields(self.cells)
        out={name:_tally(self.status==code,m,v) for code,name in STATUS.items()}
        positive=self.contribution>0
        out['calculated_positive_cells']=int(np.count_nonzero(positive))
        for name,flag in [('rapid',s>=self.provenance.get('rapid_fraction_c',.01)*C_KMS),('hot',t>=self.provenance.get('hot_temperature_K',1e9))]:
            mask=positive&flag
            out['positive_'+name]=_tally(mask,m,v)
            out['positive_'+name+'_luminosity_erg_s']=float(np.sum(self.contribution[mask]*v[mask]))
        out['calculated_zero_cells']=int(np.count_nonzero(np.isin(self.status,[1,4,5]) & (self.emissivity==0)))
        out['calculated_luminosity_erg_s']=float(np.sum(self.contribution*v))
        return out


class MultiphaseCIE:
    """Opt-in selected CIE line evaluator, suitable for native leaf chunks.

    `bounds='raise'` rejects selected unsupported cells; 'mask' leaves their
    power unknown; 'clip' approximates both equilibrium and excitation at the
    nearest support boundary. Original cells and their temperatures are kept.
    The support is the intersection of the equilibrium table and actual
    collision interpolation temperature grid, optionally narrowed by the user.
    This is numerical support, not proof of physical CIE validity.
    """
    def __init__(self, composition, ion, wavelength, *, root=None, ioneq_path=None,
                 bounds='raise', temperature_bounds=None, predicate=None,
                 sink_radius_pc=None, sink_center_pc=(0,0,0), region=None,
                 composition_tolerance=.01, allow_composition_mismatch=False,
                 composition_metallicity_solar=None, rapid_fraction_c=.01, hot_temperature_K=1e9,
                 pop_solver=None, _atomic_context=None, **line_options):
        if not isinstance(composition,Composition): raise TypeError('Expected Composition')
        if bounds not in ('raise','mask','clip'): raise ValueError('Expected raise, mask or clip')
        if not np.isfinite(composition_tolerance) or composition_tolerance<0: raise ValueError('Invalid composition tolerance')
        if not np.isfinite(rapid_fraction_c) or not 0<rapid_fraction_c<=1 or not np.isfinite(hot_temperature_K) or hot_temperature_K<=0: raise ValueError('Invalid rapid/hot diagnostic thresholds')
        if composition_metallicity_solar is not None and (not np.isfinite(composition_metallicity_solar) or composition_metallicity_solar<0): raise ValueError('Invalid declared metallicity')
        # No new assumptions about CIE abundance ratios or collision coefficients.
        self.composition=composition; self.ion=ion; self.wavelength=float(wavelength)
        if not np.isfinite(self.wavelength) or self.wavelength<=0: raise ValueError('Expected finite positive wavelength')
        allowed={'nlevels','max_delta','method','logt_step','logne_step','max_grid_points','chunk_size'}
        if set(line_options)-allowed: raise ValueError('Unknown line options: '+str(set(line_options)-allowed))
        if line_options.get('method','grid') not in ('grid','direct'): raise ValueError('Unknown emissivity method')
        for k in ('max_grid_points','chunk_size','nlevels'):
            x=line_options.get(k)
            if x is not None and (not isinstance(x,(int,np.integer)) or isinstance(x,(bool,np.bool_)) or x<(2 if k=='nlevels' else 1)):
                raise ValueError('Invalid '+k)
        for k in ('logt_step','logne_step','max_delta'):
            if k in line_options and (not np.isfinite(line_options[k]) or (line_options[k]<0 if k=='max_delta' else line_options[k]<=0)):
                raise ValueError('Invalid '+k)
        self.composition_metallicity_solar=composition_metallicity_solar
        self.root=io._require_root(root); self.table=cie.read_ioneq(root=self.root,path=ioneq_path) if _atomic_context is None else _atomic_context.table
        self.bounds=bounds; self.predicate=predicate; self.region=region
        self.sink_radius_pc=sink_radius_pc; self.sink_center_pc=sink_center_pc
        self.composition_tolerance=composition_tolerance; self.allow_composition_mismatch=allow_composition_mismatch
        self.pop_solver=pop_solver; self.line_options={k:v.item() if isinstance(v,np.generic) else v for k,v in line_options.items()}
        z,stage,element=cie.ion_to_z_stage(ion); name=f'{element}_{stage}'
        elj,omij,aij=(emissivity._load_ion_data_for_emissivity(name,nlevels=line_options.get('nlevels'),root=self.root) if _atomic_context is None else _atomic_context.ion_data(name,line_options.get('nlevels')))
        grid=_log_grid(self.table); eq=(float(10**grid[0]),float(10**grid[-1]))
        # Fail early even if every input cell is later excluded.
        for atomic_number in set([z]+[k for k,a in composition.abundances.items() if a]):
            (_normalized_stages(self.table,atomic_number) if _atomic_context is None else _atomic_context.stages(atomic_number))
        collision=np.asarray(omij['temperature'],dtype=float)
        if collision.ndim!=1 or not collision.size or not np.isfinite(collision).all() or np.any(collision<=0) or np.any(np.diff(collision)<=0): raise ValueError('Invalid collision temperature grid')
        coll=(float(collision.min()),float(collision.max()))
        lo,hi=max(eq[0],coll[0]),min(eq[1],coll[1])
        if temperature_bounds is not None:
            a,b=_limits(temperature_bounds); lo=max(lo,a); hi=min(hi,b)
        self.temperature_bounds=_limits((lo,hi))
        actual=min(len(elj['level']),np.asarray(aij['aij']).shape[0])
        if line_options.get('nlevels') is not None: actual=min(actual,line_options['nlevels'])
        match=emissivity.match_wavelengths_in_aij(self.wavelength,aij,nlevels=actual,max_delta=line_options.get('max_delta',1.))[0]
        self.matched_wavelength=float(match['matched_wavelength'])
        if actual<2 or not 1<=match['lower_level']<match['upper_level']<=actual: raise ValueError('Invalid matched transition')
        collision_path,collision_format=io.find_collision_file(self.root,element,stage)
        self.provenance=dict(collision_file=str(collision_path.resolve()),collision_format=collision_format,collision_sha256=(hashlib.sha256(collision_path.read_bytes()).hexdigest() if _atomic_context is None else _atomic_context.digest(collision_path)),nlevels_used=actual,lower_level=match['lower_level'],upper_level=match['upper_level'],chianti_version=io._read_chianti_version(self.root),rapid_fraction_c=rapid_fraction_c,hot_temperature_K=hot_temperature_K,composition_metallicity_solar=composition_metallicity_solar,kind='selected CIE contribution; unsupported power unknown',ion=name,requested_wavelength_A=self.wavelength,matched_wavelength_A=self.matched_wavelength,root=str(self.root),ioneq_path=str(self.table.path),ioneq_sha256=(hashlib.sha256(self.table.path.read_bytes()).hexdigest() if _atomic_context is None else _atomic_context.digest(self.table.path)),equilibrium_bounds_K=eq,collision_interpolation_bounds_K=coll,temperature_bounds_K=self.temperature_bounds,bounds=bounds,abundances=dict(composition.abundances),abundance_source=composition.source,hydrogen_mass_fraction=composition.hydrogen_mass_fraction,pop_solver=pop_solver,line_options=self.line_options,predicate=repr(predicate),region=repr(region),sink_radius_pc=sink_radius_pc,sink_center_pc=list(sink_center_pc),geometry_selection='whole cell center',composition_tolerance=composition_tolerance,allow_composition_mismatch=allow_composition_mismatch)

    def provenance_for(self,c):
        """Check export composition assumptions and return explicit provenance."""
        if not isinstance(c,HydroCells): raise TypeError('Expected HydroCells')
        provenance=dict(self.provenance)
        if isinstance(c,BlackHoleWeatherCells):
            assumptions=c.metadata.get('assumptions',{})
            X=float(assumptions['hydrogen_mass_fraction'])
            delta=abs(X-self.composition.hydrogen_mass_fraction)
            if delta>self.composition_tolerance and not self.allow_composition_mismatch:
                raise ValueError(f'Export X_H={X:g} differs from chosen composition X_H={self.composition.hydrogen_mass_fraction:g}; explicitly allow mismatch')
            zref=assumptions.get('metallicity_solar')
            zdecl=self.composition_metallicity_solar
            zdelta=None if zref is None or zdecl is None else abs(float(zref)-zdecl)
            if zdelta is not None and zdelta>self.composition_tolerance and not self.allow_composition_mismatch:
                raise ValueError('Declared metallicity differs from export assumption; explicitly allow mismatch')
            provenance.update(export_hydrogen_mass_fraction=X,hydrogen_mass_fraction_difference=delta,export_metallicity_solar=zref,metallicity_difference=zdelta,metallicity_consistency='not checked; declared scale or export reference unavailable' if zdelta is None else ('match' if zdelta<=self.composition_tolerance else 'explicit mismatch'),exported_nH_used=False)
        return provenance

    def __call__(self,c):
        t,m,v,s,xyz=_fields(c)
        provenance=self.provenance_for(c)
        selected=_selection(c,xyz,self.predicate,self.sink_radius_pc,self.sink_center_pc,self.region)
        lo,hi=self.temperature_bounds
        below=selected&(t<lo); above=selected&(t>hi)
        supported=selected&~(below|above)
        if self.bounds=='raise' and np.any(below|above): raise ValueError('Selected temperatures outside CIE line support')
        status=np.zeros(t.shape,dtype=np.uint8); status[supported]=1
        status[below]=4 if self.bounds=='clip' else 2; status[above]=5 if self.bounds=='clip' else 3
        active=np.isin(status,[1,4,5]); model_t=np.full(t.shape,np.nan); out=np.full(t.shape,np.nan)
        if np.any(active):
            model_t[active]=np.clip(t[active],lo,hi)
            sub=_subset(c,active,model_t[active])
            p=plasma_state(sub,self.composition,root=self.root,ioneq_path=self.table.path,bounds='raise')
            line=cie_model(p,root=self.root,pop_solver=self.pop_solver).line_emissivity(self.ion,self.wavelength,**self.line_options)
            out[active]=line.emissivity
        return SelectedEmission(c,out,status,model_t,provenance)
