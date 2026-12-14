"""M12.6h: prescribed actual-profile direct RT post-processing.

No ion/thermal evolution, no diffuse field or historical RT reconstruction.
All source quantities use the full-sphere luminosity convention.
"""
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from .sed import SED, EV_ERG
from .state import PlasmaState, RadiationField
from copy import copy
from .energy import EnergyGrid
from .superwind_audit import PC
from .radial_transport import SphericalShellGrid, transport_photons
from .radial_native import transport_moments_native
from .radial_convergence import diagnostic_grid, group_bands, BAND_EDGES_EV
from .radial_opacity import PreparedIonicOpacity
from .radial_energy import PreparedRadialEnergy

SOURCE_MEMBER='atomic/pie_rates/fixed_pie_sed_slice.spectrum1'
TARGET=2e-12

def archived_sed(config, path):
    """Read exact archived fixed stellar spectrum; reject overrides/evolution."""
    c=config['sed']
    expected={'enabled':'true','sed_filename':'./'+SOURCE_MEMBER,'sed_format':'starburst','sed_component':'stellar','sed_time_evolution':'false'}
    if any(c.get(k)!=v for k,v in expected.items()) or 'sed_luminosity' in c:
        raise ValueError('unsupported archived SED configuration')
    if float(c['energy_min_ev'])!=1 or float(c['energy_max_ev'])!=1e5:
        raise ValueError('unsupported archived band')
    rt=config['radiation_transfer']
    if rt.get('use_global_sed','true')!='true':raise ValueError('block-local RT source not supported')
    return SED.from_starburst99(path,component='stellar')

def shell_grid(lo,hi):
    lo=np.asarray(lo,float);hi=np.asarray(hi,float)
    if lo.ndim!=1 or lo.shape!=hi.shape or not len(lo) or not np.array_equal(lo[1:],hi[:-1]):
        raise ValueError('noncontiguous archived shells')
    return SphericalShellGrid(np.r_[lo,hi[-1]]*PC)

def grid_for_source(sed,nominal):
    # Insert finite support edges to avoid crossing a hard spectral endpoint.
    return diagnostic_grid(nominal).with_thresholds([sed.energy_eV[0],sed.energy_eV[-1]])

def prepare_direct(atomic,layout,sed,model='subshell',nominal=480):
    p=PreparedIonicOpacity(atomic,layout,grid_for_source(sed,nominal),model=model,align_thresholds=True)
    return p,p.grid.bin(sed)

def prepare_deposition(atomic,layout,sed,mode,chianti=None,nominal=960):
    # Deposit only within the illuminated portion of the full diagnostic grid;
    # the omitted high-energy groups have exactly zero source moments.
    full=grid_for_source(sed,nominal)
    hi=min(float(sed.energy_eV[-1]),float(full.edges_eV[-1]))
    active=EnergyGrid(full.edges_eV[full.edges_eV<=hi])
    p=PreparedRadialEnergy(atomic,layout,active,mode=mode,model='subshell',chianti_root=chianti)
    return p,p.grid.bin(sed)

def normalized_error(a,b,scale):
    a,b=np.asarray(a),np.asarray(b);scale=np.asarray(scale)
    if a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('invalid parity arrays')
    return float(np.max(np.abs(a-b)/np.where(scale>0,scale,1.)))

def native_replay(prepared,source,grid,state,threads=1):
    """Native direct march and independent accepted NumPy reference on identical opacity."""
    k=prepared.opacity(state,threads=threads)
    q,l=source.photon_rate_s,source.luminosity_erg_s
    x=transport_moments_native(grid,k,q,l,threads=threads)
    errors={}
    for name,m,inc in [('Q',x.photon,q),('L',x.energy,l)]:
        r=transport_photons(grid,k,inc)
        errors[name+'_face']=normalized_error(m.face,r.face_photon_rate_s,inc)
        errors[name+'_absorbed']=normalized_error(m.absorbed,r.absorbed_photon_rate_s,inc)
        errors[name+'_closure']=float(np.max(np.abs(m.closure)))
        errors[name+'_reference_closure']=float(np.max(np.abs(r.group_relative_closure)))
        if np.any(m.face[1:]>m.face[:-1]) or np.any(m.absorbed<0) or np.any(m.face[:,inc==0]!=0):
            raise ValueError('nonphysical direct transport')
    if max(errors.values())>TARGET:raise ValueError('native/reference parity failure: '+str(errors))
    edges=source.grid.edges_eV
    bq=group_bands(x.photon.face,edges);bl=group_bands(x.energy.face,edges)
    aq=group_bands(x.photon.absorbed,edges);al=group_bands(x.energy.absorbed,edges)
    # H-ionizing threshold exactly aligned in diagnostic bands.
    def div(a,b):return float(a/b) if b>0 else None
    hq=bq[:,1:].sum(axis=1);hl=bl[:,1:].sum(axis=1)
    row=dict(groups=len(q),cells=grid.nshells,incident_Q=float(q.sum()),escaped_Q=float(x.photon.escaped.sum()),
             absorbed_Q=float(x.photon.absorbed.sum()),incident_L=float(l.sum()),escaped_L=float(x.energy.escaped.sum()),
             absorbed_L=float(x.energy.absorbed.sum()),ionizing_Q_incident=float(hq[0]),ionizing_Q_escaped=float(hq[-1]),
             ionizing_escape_fraction=div(hq[-1],hq[0]),ionizing_energy_escape_fraction=div(hl[-1],hl[0]),
             ionizing_mean_incident_eV=div(hl[0],hq[0]*EV_ERG),ionizing_mean_escaped_eV=div(hl[-1],hq[-1]*EV_ERG),
             errors=errors)
    arrays=dict(faces_cm=grid.faces_cm,energy_edges_eV=edges,band_edges_eV=np.array(BAND_EDGES_EV),
                incident_Q=q,incident_L=l,escaped_Q=x.photon.escaped,escaped_L=x.energy.escaped,
                band_face_Q=bq,band_face_L=bl,band_absorbed_Q=aq,band_absorbed_L=al,
                band_mean_flux_Q=group_bands(x.photon.mean_flux,edges),band_mean_flux_L=group_bands(x.energy.mean_flux,edges),
                volume_cm3=grid.volumes_cm3)
    return row,arrays

# In actual optically thick winds, per-ion rates can reach binary64
# subnormals even when the transported photon/energy moments are normal.
# Suppress only this numerically negligible tail from the *deposition*
# adapter, never from direct transport. Its energy stays unresolved.
DEPOSITION_FLUX_MIN=1e-200
def deposition_mask(pf,ef):
    return (pf<DEPOSITION_FLUX_MIN)|(ef<DEPOSITION_FLUX_MIN)

class _TailGuard:
    def __init__(self,bands):self.bands=bands
    def field(self,field):
        p=field.photon_intensity_cm2_s;e=field.energy_intensity_erg_cm2_s
        mask=deposition_mask(p,e)
        return RadiationField(field.energy_edges_eV,np.where(mask,0.,p),np.where(mask,0.,e))
    def rates(self,field):return self.bands.rates(self.field(field))
    def feedback(self,state,rates):return self.bands.feedback(state,rates)
    def ledger(self,state,field,rates,**kwargs):return self.bands.ledger(state,self.field(field),rates,**kwargs)

def deposition_replay(prepared,source,grid,state,threads=1):
    """Accepted ledger adapter on exact state; native direct moments checked independently."""
    k=prepared.opacity.opacity(state,threads=threads)
    x=transport_moments_native(grid,k,source.photon_rate_s,source.luminosity_erg_s,threads=threads)
    mask=deposition_mask(x.photon.mean_flux,x.energy.mean_flux)
    omitted=np.sum(np.where(mask,x.energy.absorbed,0.),axis=1)
    omitted_total=float(omitted.sum())
    if omitted_total>1e-100*float(source.luminosity_erg_s.sum()):
        raise ValueError('deposition tail is not negligible relative to incident energy')
    guarded=copy(prepared);guarded.bands=_TailGuard(prepared.bands)
    r=guarded.evaluate(grid,state,source,threads=threads,batch_cells=128)
    err=dict(Q_face=normalized_error(x.photon.face,r.primary.radial.photons.face_photon_rate_s,source.photon_rate_s),
             L_face=normalized_error(x.energy.face,r.face_energy_erg_s,source.luminosity_erg_s),
             Q_closure=float(np.max(np.abs(r.primary.global_group_relative_closure))),
             L_closure=float(np.max(np.abs(r.global_energy_relative_closure))),
             shell_energy_closure=float(np.max(np.abs(r.shell_energy_relative_closure))))
    if max(err.values())>1e-10:raise ValueError('deposition ledger parity failure '+str(err))
    arrays=dict(energy_edges_eV=source.grid.edges_eV,faces_cm=grid.faces_cm,
                incident_Q=source.photon_rate_s,incident_L=source.luminosity_erg_s,escaped_Q=x.photon.escaped,escaped_L=x.energy.escaped,
                gamma_s=r.primary.gamma_s,primary_rate_cm3_s=r.primary.primary_rate_cm3_s,
                absorbed_species_erg_s=r.absorbed_species_erg_s,primary_kinetic_species_erg_s=r.primary_kinetic_species_erg_s,
                binding_species_erg_s=r.binding_species_erg_s,heat_erg_s=r.heat_erg_s,
                secondary_ionization_erg_s=r.secondary_ionization_erg_s,excitation_erg_s=r.excitation_erg_s,
                lya_erg_s=r.lya_erg_s,unresolved_electron_erg_s=r.unresolved_electron_erg_s,
                ionic_potential_erg_s=r.ionic_potential_erg_s,fluorescence_erg_s=r.fluorescence_erg_s,
                auger_kinetic_erg_s=r.auger_kinetic_erg_s,signed_relaxation_remainder_erg_s=r.signed_relaxation_remainder_erg_s,
                missing_auger_events_s=r.missing_auger_events_s,missing_fluorescence_events_s=r.missing_fluorescence_events_s,
                rejected_auger_events_s=r.rejected_auger_events_s,volume_cm3=grid.volumes_cm3,guarded_tail_absorbed_erg_s=omitted)
    row=dict(mode=prepared.mode,groups=len(source.photon_rate_s),errors=err,provenance=dict(r.provenance),
             guarded_tail_absorbed_L=omitted_total,guarded_nonzero_flux_groups=int(np.sum(mask&(x.photon.mean_flux>0))),absorbed_L=float(r.absorbed_species_erg_s.sum()),heat_L=float(r.heat_erg_s.sum()),
             secondary_L=float(r.secondary_ionization_erg_s.sum()),excitation_L=float(r.excitation_erg_s.sum()),
             unresolved_electron_L=float(r.unresolved_electron_erg_s.sum()),
             ionic_potential_L=float(r.ionic_potential_erg_s.sum()),fluorescence_L=float(r.fluorescence_erg_s.sum()),
             auger_kinetic_L=float(r.auger_kinetic_erg_s.sum()),signed_relaxation_remainder_L=float(r.signed_relaxation_remainder_erg_s.sum()))
    return row,arrays
