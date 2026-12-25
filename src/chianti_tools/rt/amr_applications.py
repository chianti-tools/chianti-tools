"""M12.9.6 bounded BHW and spherical superwind integration, fixed hydro T.

H/He/O branch-only comparison; no diffuse feedback, thermal update, new atomic
rates, or replacement of the accepted full-33-line reference.
"""
import json
import numpy as np
from .state import IonLayout, PlasmaState, RadiationField
from .amr_geometry import LeafMesh, LeafIndex
from .amr_spectral import FixedIonicState, HC_EV_A, C_CM_S
from .amr_pie import solve_amr_pie, audit_angular_escape
from .amr_rays import Ray, trace_ray
from .amr_transfer import CellField
from .amr_emergent import LineEmission, emergent_cube, velocity_products
from .amr_scattering import AdvancedOpacity, direct_beam_force, MEC2_EV, KB_EV_K
from .compton import SIGMA_T
from .energy import EnergyGrid
from .radial_energy import PreparedRadialEnergy
from .radial_branches import PreparedBranchRadial
from .radial_branches_f import solve_branch_radial_f
from .radial_native import transport_moments_native
from .radial_opacity import PreparedIonicOpacity
from .equilibrium import solve_equilibrium
from .legacy_rates import LegacyElectronRates
from .electron_rates import ElectronRateTable
from .bhw_coarsen import Domain
from .bhw_velocity_profiles import thermal_sigma, gaussian_bin

LAYOUT=IonLayout((1,2,8))
MODES=('CIE','thin_PIE','direct_PIE')
C_KMS=C_CM_S/1e5

def coarsen_chunks(chunks,left,right,origin,n,mass_per_H):
    """Conservative whole-native-leaf remap, no temperature or phase cuts."""
    if isinstance(n,bool) or not isinstance(n,int) or n<2 or n%2 or n>64:
        raise ValueError('even uniform side 2..64 required')
    mesh=LeafMesh.uniform(left,right,[n]*3,max_cells=64**3)
    d=Domain(left,right,origin,1.,mass_per_H,5/3)
    sums=np.zeros((mesh.nleaf,7)); count=np.zeros(mesh.nleaf,np.int64)
    native=np.zeros(7)
    for c in chunks:
        pos=np.column_stack(c.position_cm); width=np.column_stack(c.width_cm)
        ids=d.row_ids(pos,width,n)
        vol=np.asarray(c.cell_volume); mass=vol*c.mass_density
        vals=np.column_stack((vol,mass,mass*c.temperature,mass[:,None]*np.column_stack(c.velocity_cm_s),vol*c.pressure))
        if not np.isfinite(vals).all() or np.any(vals[:,[0,1,2]]<=0):
            raise ValueError('nonpositive or invalid hydro moments')
        if not np.allclose(vol,np.prod(width,axis=1),rtol=2e-8,atol=0):
            raise ValueError('native volume mismatch')
        native+=vals.sum(axis=0)
        for j in range(vals.shape[1]):sums[:,j]+=np.bincount(ids,weights=vals[:,j],minlength=mesh.nleaf)
        count+=np.bincount(ids,minlength=mesh.nleaf)
    if not np.allclose(sums[:,0],mesh.volume_cm3,rtol=2e-8,atol=0) or np.any(count==0):
        raise ValueError('target partition volume closure failed')
    if not np.allclose(sums[:,:3].sum(axis=0),native[:3],rtol=2e-8,atol=0):
        raise ValueError('extensive conservation failed')
    return mesh,dict(temperature_K=sums[:,2]/sums[:,1],hydrogen_density_cm3=sums[:,1]/sums[:,0]/mass_per_H,
        velocity_kms=sums[:,3:6]/sums[:,1,None]/1e5,pressure=sums[:,6]/sums[:,0],
        mass_g=sums[:,1],native_count=count,native_moments=native,coarse_moments=sums)

def rate_table(atomic,T,path=None,allow_legacy_outside=False,*,extended=False):
    T=np.asarray(T,float)
    if T.ndim!=1 or not T.size or not np.all(np.isfinite(T)&(T>0)):
        raise ValueError('positive finite hydrodynamic temperatures required')
    if sum((path is not None,allow_legacy_outside,extended))>1:
        raise ValueError('choose only one electron-rate policy')
    if extended:
        return extended_rate_table(atomic,T)
    if path is not None:
        with np.load(path,allow_pickle=False) as d:
            if IonLayout(tuple(d['atomic_numbers']))!=LAYOUT:raise ValueError('H/He/O table required')
            r=ElectronRateTable(LAYOUT,d['temperature_K'],d['collisional_cm3_s'],d['rr_cm3_s'],d['dr_cm3_s'],
                str(d['provenance']),d['total_recombination_cm3_s'] if 'total_recombination_cm3_s' in d else None)
        r.evaluate_balance(T)
        return r
    if not allow_legacy_outside and (T.min()<1e4 or T.max()>1e8):
        raise ValueError('legacy pilot outside 1e4..1e8 K; provide qualified --electron-table or explicitly allow unqualified legacy evaluation at original T')
    ts=np.unique(T)
    if len(ts)==1:ts=np.r_[ts,ts*1.00001]
    return LegacyElectronRates(atomic).prepare_table(LAYOUT,ts,missing_dr='historical_zero')

def extended_rate_table(atomic,T):
    """Explicit approximate D5e6e/f coefficient bridge for coupled PIE.

    Reuse exact legacy pilot within the accepted application interval. Cold
    legacy and the 1e8–1e9 K bridge are approximate; suppress LDR polynomials
    in hot rows. Above D5e6e's LIMIT use its endpoint coefficients, *not*
    endpoint ionic fractions or hydro temperatures. This is not qualified
    relativistic ionization/recombination. No rate support gap is hidden.
    """
    from .. import cie
    from . import high_temperature_data as data, high_temperature_policy as policy
    T=np.asarray(T,float)
    ts=np.unique(T)
    if len(ts)==1:ts=np.unique(np.r_[ts,ts[0]*1.00001])
    if ts[0]>=1e4 and ts[-1]<=1e8:
        # Exact legacy parity for the original scoped pilot.
        return LegacyElectronRates(atomic).prepare_table(LAYOUT,ts,missing_dr='historical_zero')
    d=data.load(atomic,confirm_private_approximate=True)
    model=d.model(LAYOUT,[1.,.082,.00049])
    if model.complete!=LAYOUT.atomic_numbers:raise ValueError('incomplete D5e6e H/He/O rate chain')
    c=np.zeros((len(ts),LAYOUT.nstages));rr=np.zeros_like(c);dr=np.zeros_like(c)
    lo=ts<=1e8;mid=(ts>1e8)&(ts<policy.SEAM);hi=ts>=policy.SEAM
    for z in LAYOUT.atomic_numbers:
        for q in range(z):
            n=z-q;i=LAYOUT.stage_index(z,q)
            col,rad,hdr,ratio=model.links[z,q]
            # Legacy fits on the original temperature; LDR only in the old
            # pilot/cold regime, never evaluated at GK temperatures.
            c[lo|mid,i]=[cie._col_rate(t,col) for t in ts[lo|mid]]
            rr[lo|mid,i+1]=[cie._rr_rate(t,rad) for t in ts[lo|mid]]
            dr[lo,i+1]=[cie._hdr_rate(t,hdr)+cie._ldr_rate(t,d.atomic.ldr.get((z,n))) if q+1<z else 0. for t in ts[lo]]
            dr[mid,i+1]=[cie._hdr_rate(t,hdr) if q+1<z else 0. for t in ts[mid]]
            if hi.any():
                a,_,b,e=policy.logs(np.minimum(ts[hi],policy.LIMIT),col,rad,hdr,ratio)
                c[hi,i]=np.exp(a);rr[hi,i+1]=np.exp(b);dr[hi,i+1]=np.exp(e)
    prov=json.dumps(dict(provider='M12.9.6 approximate D5e6e/f bridge',manifest_sha256=data.MANIFEST_SHA256,
        cold='legacy at original T',pilot='unchanged legacy',bridge='legacy DI/RR/HDR only at original T',
        hot='D5e6e analytical DI/RR/HDR',above_limit='endpoint rate coefficients only at 1e10 K',
        hydro_temperature_modified=False,relativistic_total_rates_qualified=False,complete_elements=list(model.complete)),sort_keys=True)
    return ElectronRateTable(LAYOUT,ts,c,rr,dr,prov)

def rate_temperature_regime(T,extended):
    """Per-cell policy codes (not a physical-validity mask)."""
    t=np.asarray(T,float)
    if not extended:return np.zeros(t.shape,np.uint8)
    return np.select([t<1e4,t<=1e8,t<1e9,t<=1e10],[1,0,2,3],default=4).astype(np.uint8)


def prepare(atomic,sed,groups,band,library):
    en=PreparedRadialEnergy(atomic,LAYOUT,EnergyGrid.logarithmic(*band,groups),mode='fs10',library=library)
    # Existing M12.9.3 explicitly approximate missing Auger branch convention.
    p=PreparedBranchRadial(atomic,en,allow_missing_auger_single=True)
    return p,p.grid.bin(sed)

def controls(T,nh,ab,rates,p,src,radius,library):
    c,a=rates.evaluate_balance(T)
    area=4*np.pi*np.asarray(radius)**2
    if np.any(area<=0):raise ValueError('source coincides with target center')
    rf=RadiationField(src.grid.edges_eV,src.photon_rate_s[None,:]/area[:,None],src.luminosity_erg_s[None,:]/area[:,None])
    adj,jump=p.branches.rates(rf,library=library)
    kw=dict(library=library)
    cie=solve_equilibrium(LAYOUT,T,nh,ab,c,a,photoionization_s=np.zeros_like(c),**kw)
    thin=solve_equilibrium(LAYOUT,T,nh,ab,c,a,photoionization_s=adj,upward_jumps=p.branches.upward_jumps,
                          jump_rates_s=jump if p.branches.upward_jumps else None,**kw)
    return cie,thin

def electron_scatter_partial(T,ne,edges,flux):
    """Supported Thomson-band diagnostic only; no diffuse or heating term."""
    ok=(np.asarray(T)[:,None]*KB_EV_K<=.01*MEC2_EV)&(edges[None,1:]<=.01*MEC2_EV)
    return np.sum(np.where(ok,flux,0),axis=1)*ne*SIGMA_T/C_CM_S,ok

def bhw_solve(mesh,T,nh,ab,rates,p,src,origin,library,comm=None):
    delta=mesh.centers_cm-origin;r=np.linalg.norm(delta,axis=1)
    cie,thin=controls(T,nh,ab,rates,p,src,r,library)
    result=solve_amr_pie(mesh,FixedIonicState(mesh,thin.state,mesh.ids),rates,p,src,origin,
                         enable_secondary=False,library=library,comm=comm,max_iterations=512)
    states=(cie.state,thin.state,result.fixed_state.plasma)
    ne=np.array([cie.electron_density_cm3,thin.electron_density_cm3,result.electron_density_cm3])
    flux=result.field.energy_intensity_erg_cm2_s
    k=p.energy.opacity.opacity(states[-1],backend='numpy')
    direct=np.sum(k*flux,axis=1)/C_CM_S
    scat,ok=electron_scatter_partial(T,ne[-1],src.grid.edges_eV,flux)
    direction=delta/r[:,None]
    angular=audit_angular_escape(mesh,result.fixed_state,p,src,origin,np.r_[np.eye(3),-np.eye(3)],np.full(6,1/6),comm=comm)
    # One representative +z pencil: independent first-interaction M12.9.5
    # calculation, normalized to unit-area incident spectral shape. Do not
    # confuse this pencil with geometric dilution or the angular luminosity.
    path=trace_ray(LeafIndex(mesh),Ray(origin,[0.,0.,1.],2*np.linalg.norm(mesh.domain_right_cm-mesh.domain_left_cm)))
    coeff=np.zeros((3,len(path.rows),len(src.grid.edges_eV)-1))
    coeff[0]=k[path.rows]
    coeff[1]=ne[-1,path.rows,None]*SIGMA_T
    support=np.ones_like(coeff,bool);support[1]=ok[path.rows]
    beam=direct_beam_force(AdvancedOpacity(path,src.grid,coeff,support,('Verner + supported Thomson, no resonance',)),
                          src.luminosity_erg_s/src.luminosity_erg_s.sum())
    beam_valid=beam['complete']
    beam_error=float(np.max(abs(beam['closure_erg_s_cm2'][beam_valid]),initial=0))
    arrays=dict(pencil_rows=path.rows,pencil_length_cm=path.length_cm,pencil_complete=beam_valid,
        pencil_incident_unit_flux_faces=beam['faces_erg_s_cm2'],pencil_unit_flux_force_density=beam['force_density_dyn_cm3'],
        fractions=np.array([s.fractions for s in states]),electron_density_cm3=ne,energy_flux=flux,
        photon_flux=result.field.photon_intensity_cm2_s,optical_depth=result.optical_depth,
        force_absorption_dyn_cm3=direct[:,None]*direction,force_thomson_supported_band_dyn_cm3=scat[:,None]*direction,
        thomson_supported=ok,reaction_residual=result.reaction_residual,
        escaped_energy_erg_s=angular.escaped_energy_erg_s,escaped_photon_s=angular.escaped_photon_s)
    report=dict(iterations=len(result.history),max_residual=float(result.reaction_residual.max()),
                angular_energy_closure=float(np.max(abs(angular.energy_closure))),rank_count=result.rank_count,
                rate_provenance=rates.provenance,input_sha256=result.input_sha256,pencil_unit_flux_closure=beam_error,pencil_supported_groups=int(beam_valid.sum()))
    return states,arrays,report

def radial_solve(grid,radius,T,nh,ab,rates,p,src,library,archived=None):
    cie,thin=controls(T,nh,ab,rates,p,src,radius,library)
    sol=solve_branch_radial_f(p,grid,src,T,nh,ab,rates,enable_secondary=False,library=library)
    states=(cie.state,thin.state,sol.state)+(() if archived is None else (archived,))
    ne=[]
    for s in states:
        charge=np.concatenate([np.arange(z+1) for z in LAYOUT.atomic_numbers])
        ne.append(nh*(s.fractions*charge*np.repeat(ab,np.diff(LAYOUT.offsets))).sum(axis=1))
    rays=[transport_moments_native(grid,p.energy.opacity.opacity(s,backend='numpy'),src.photon_rate_s,
                                   src.luminosity_erg_s,library=library) for s in states]
    faces=np.array([r.energy.face for r in rays]); q=np.array([r.photon.face for r in rays])
    k=p.energy.opacity.opacity(states[2],backend='numpy')
    flux=faces[2,:-1]*np.exp(-k*(radius-grid.faces_cm[:-1])[:,None])/(4*np.pi*radius[:,None]**2)
    force=rays[2].energy.absorbed.sum(axis=1)/grid.volumes_cm3/C_CM_S
    scat,ok=electron_scatter_partial(T,ne[2],src.grid.edges_eV,flux)
    closure=np.max(abs(faces[:,0].sum(axis=1)-faces[:,-1].sum(axis=1)-np.array([r.energy.absorbed.sum() for r in rays])))/src.luminosity_erg_s.sum()
    return states,dict(fractions=np.array([s.fractions for s in states]),electron_density_cm3=np.array(ne),
          energy_faces_erg_s=faces,photon_faces_s=q,energy_flux=flux,force_absorption_dyn_cm3=force,
          force_thomson_supported_band_dyn_cm3=scat,thomson_supported=ok,reaction_residual=sol.stationarity_residual),dict(
          max_residual=float(sol.stationarity_residual.max()),energy_closure=float(closure),rate_provenance=rates.provenance)

def line_provider(state,ne,chianti=None):
    """Existing accepted truncated O III excitation or explicit fixture."""
    t=state.temperature_K; ni=state.hydrogen_density_cm3*state.abundance_per_H[2]*state.fractions[:,LAYOUT.stage_index(8,2)]
    if chianti is None:return 'fixture_OIII',5007.,1e-21*ne*ni,np.ones(len(t),bool),'manufactured coefficient, NOT CHIANTI'
    from .bhw_pie_emission import CollisionalGroup, DEFAULT_LINES
    g=CollisionalGroup(chianti,[DEFAULT_LINES[0]]);power,status,_=g.evaluate(t,ne,ni)
    return 'OIII_5007',g.provenance[0]['matched_wavelength_A'],power[:,0],status[:,0]==1,str(g.provenance[0])

def line_grid(wave):
    return EnergyGrid(HC_EV_A/wave*(1-np.linspace(3000,-3000,121)/C_KMS))

def bhw_line(mesh,state,ne,vel,atomic,library,chianti):
    name,wave,power,ok,prov=line_provider(state,ne,chianti)
    sig=thermal_sigma(state.temperature_K,16.)
    ok=ok&(np.linalg.norm(vel,axis=1)<=.01*C_KMS)&(sig<=.01*C_KMS)
    grid=line_grid(wave)
    op=PreparedIonicOpacity(atomic,LAYOUT,grid,align_thresholds=False,library=library)
    k=op.opacity(state,backend='numpy')
    line=LineEmission(name,wave,CellField(mesh,power,ok),vel,sig,prov)
    edge=[np.linspace(mesh.domain_left_cm[i],mesh.domain_right_cm[i],int(mesh.root_shape[i])+1) for i in range(2)]
    cube=emergent_cube(LeafIndex(mesh),grid,*edge,axis=2,emissions=(line,),opacity=CellField(mesh,k))
    out={key:cube[key][1] for key in ('intrinsic_known','known_emergent','complete','intrinsic_tail_known','missing_emission_volume_cm3')}
    out.update(velocity_products(cube,name,wave))
    out.update(energy_edges_eV=grid.edges_eV,h_edges_cm=edge[0],v_edges_cm=edge[1],power=power,supported=ok)
    return out,dict(name=name,wavelength_A=wave,provenance=prov,known_volume_fraction=float(mesh.volume_cm3[ok].sum()/mesh.volume_cm3.sum()))

def spherical_line(grid,state,ne,velocity,atomic,library,chianti,order=16):
    """Annular quadrature over exact shell chords; midpoint projected velocity per segment."""
    name,wave,power,ok,prov=line_provider(state,ne,chianti)
    sig=thermal_sigma(state.temperature_K,16.)
    ok=ok&(abs(velocity)<=.01*C_KMS)&(sig<=.01*C_KMS)
    eg=line_grid(wave);e=eg.edges_eV;e0=HC_EV_A/wave
    op=PreparedIonicOpacity(atomic,LAYOUT,eg,align_thresholds=False,library=library)
    k=op.opacity(state,backend='numpy');r=grid.faces_cm; n=len(r)-1
    ann=np.unique(np.r_[0.,r*r]); x,w=np.polynomial.legendre.leggauss(order)
    intrinsic=np.zeros((len(ann)-1,len(e)-1)); emergent=np.zeros_like(intrinsic); complete=np.ones(len(ann)-1,bool)
    tail=np.zeros(len(ann)-1);miss=np.zeros(len(ann)-1);vol=np.zeros(n)
    for j,(a,b) in enumerate(zip(ann[:-1],ann[1:])):
        for u,area in zip((a+b)/2+(b-a)*x/2,np.pi*(b-a)*w/2):
            z=np.sqrt(np.maximum(r*r-u,0));ds=np.diff(z)
            rows=np.flatnonzero(ds>0); mid=(z[:-1]+z[1:])/2
            vol+=2*ds*area
            cur=np.zeros(len(e)-1)
            for i,sign in [(i,-1) for i in rows[::-1]]+[(i,1) for i in rows]:
                tau=k[i]*ds[i]; phi=np.divide(-np.expm1(-tau),tau,out=np.ones_like(tau),where=tau>0)
                cur*=np.exp(-tau)
                if not ok[i]:complete[j]=False;miss[j]+=ds[i]*area;continue
                mu=e0*(1+sign*velocity[i]*mid[i]/np.sqrt(u+mid[i]**2)/C_KMS)
                aedge=(e-mu)/(e0*sig[i]/C_KMS)
                q=gaussian_bin(aedge[:-1],aedge[1:]); emitted=power[i]*ds[i]/(4*np.pi)
                intrinsic[j]+=emitted*q*area;tail[j]+=emitted*(1-q.sum())*area
                cur+=emitted*q*phi
            emergent[j]+=cur*area
    err=float(np.max(abs(vol-grid.volumes_cm3)/grid.volumes_cm3))
    return dict(impact_edges_cm=np.sqrt(ann),energy_edges_eV=e,intrinsic_known=intrinsic,known_emergent=emergent,
         emergent=np.where(complete[:,None],emergent,np.nan),complete=complete,intrinsic_tail_known=tail,
         missing_emission_volume_cm3=miss,quadrature_volume_cm3=vol,power=power,supported=ok,
         velocity_edges_kms=(C_KMS*(1-e/e0))[::-1],profile=np.where(complete[:,None],emergent,np.nan).sum(axis=0)[::-1]),dict(
         name=name,wavelength_A=wave,provenance=prov,quadrature_order=order,max_shell_volume_error=err,
         known_volume_fraction=float(grid.volumes_cm3[ok].sum()/grid.volumes_cm3.sum()))
