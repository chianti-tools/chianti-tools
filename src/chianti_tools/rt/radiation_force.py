"""M12.13.5: static slab radiation momentum diagnostics, not hydro coupling.

All angular moments are group-integrated energy moments. Slab normal is the
ordered ray direction; azimuthal symmetry gives a full Cartesian tensor,
not a multidimensional angular solution. The accepted isotropic and
azimuth-averaged dipole sources have zero first angular moment. Force on
matter is extinction momentum minus emitted momentum; the latter vanishes
for these sources even for frequency conversion. No heating inference.
"""
import numpy as np
from .amr_rays import RayPath
from .amr_scattering import C_CM_S, TWOPI
from .amr_transfer import CellField
from .electron_scattering import electron_scattering_slab
from .resonant_scattering import resonant_scattering_slab, _int
from .frequency_redistribution import frequency_redistribution_slab, RedistributionKernel
from .sed import EV_ERG

CLOSURE_TOL = 5e-9
SCOPE = "static azimuth-symmetric plane-parallel force diagnostics; no hydro backreaction"
PROCESSES = ("true_absorption", "electron_scattering", "resonant_scattering",
             "prescribed_scattering", "intrinsic_emission_recoil", "reprocessed_emission_recoil")


def _controls(path, g, kwargs):
    if not isinstance(path, RayPath) or not len(path.rows):
        raise ValueError("nonempty RayPath required")
    if (not np.isfinite(path.length_cm).all() or np.any(path.length_cm <= 0)
            or len(np.unique(path.rows)) != len(path.rows)
            or path.vacuum_length_cm > 0):
        raise ValueError("contiguous positive unique slab layers required")
    opts = dict(kwargs)
    if opts.get("static_frame") is not True:
        raise ValueError("explicit static-frame declaration required")
    cap = _int(opts.get("max_bytes", 128*1024**2), 1, 2**63-1, "memory budget")
    o = _int(opts.get("order", 16), 2, 64, "angular order")
    if o % 2:
        raise ValueError("even angular order required")
    opts["order"] = o
    # Conservative estimate for extra moment tensors, per-process vectors,
    # contiguous energy-intensity conversion and temporary arrays. Not an RSS guarantee.
    extra = 8*(260*(len(path.rows)+1)*g + 6*o*(len(path.rows)+1)*g)
    if extra >= cap:
        raise ValueError("force diagnostic memory budget exceeded")
    opts["max_bytes"] = cap-extra
    return opts


def _field(path, g, field):
    if field is None:
        return np.zeros((len(path.rows),g))
    if (not isinstance(field, CellField) or field.mesh is not path.mesh
            or field.values.shape[1] != g or not field.supported[path.rows].all()):
        raise ValueError("incomplete force coefficient mesh/group support")
    return field.values[path.rows]


def _energies(grid, x):
    e = np.asarray(x, float)
    b = grid.edges_eV
    if (e.shape != (len(b)-1,) or not np.isfinite(e).all()
            or np.any(e <= 0) or np.any(e < b[:-1]) or np.any(e > b[1:])
            or np.any(np.diff(e) <= 0)):
        raise ValueError("ordered representative energies within groups required")
    return e


def _moments(I, mu, w, normal):
    # I is energy intensity; P_perp is either transverse diagonal in a
    # slab-aligned frame. Rotation via n n^T is exact for axial symmetry.
    u = (TWOPI/C_CM_S)*np.einsum("a,aig->ig",w,I)
    f = TWOPI*np.einsum("a,aig->ig",w*mu,I)
    unsigned = TWOPI*np.einsum("a,aig->ig",w*abs(mu),I)
    pn = (TWOPI/C_CM_S)*np.einsum("a,aig->ig",w*mu**2,I)
    pt = (TWOPI/(2*C_CM_S))*np.einsum("a,aig->ig",w*(1-mu**2),I)
    nn = np.outer(normal,normal)
    P = pn[...,None,None]*nn + pt[...,None,None]*(np.eye(3)-nn)
    return u,f,unsigned,pn,P


def _relative(err, scale):
    return np.divide(abs(err),scale,out=np.where(err==0,0.,np.inf),where=scale>0)


def _diagnose(path, grid, result, face, avg, opacity, model, representative=None):
    n,g = len(path.rows),len(grid.edges_eV)-1
    mu,w = result["mu"],result["weights"]
    if (face.shape != (len(mu),n+1,g) or avg.shape != (len(mu),n,g)
            or not np.isfinite(face).all() or not np.isfinite(avg).all()
            or np.any(face<0) or np.any(avg<0)
            or opacity.shape != (4,n,g) or not np.isfinite(opacity).all()
            or np.any(opacity<0)):
        raise ValueError("complete finite nonnegative force inputs required")
    normal = path.ray.direction
    uf,ff,_,pf,Pt = _moments(face,mu,w,normal)
    u,f,unsigned,p,Pl = _moments(avg,mu,w,normal)
    # Extinction momentum per volume and group. All emitted first moments
    # are exactly zero for the selected model, not inferred from energy loss.
    force_scalar = np.zeros((len(PROCESSES),n,g))
    force_scalar[:4] = opacity*(f[None]/C_CM_S)
    ds = path.length_cm
    column = force_scalar*ds[None,:,None]
    total = column.sum(axis=0)
    delta = pf[:-1]-pf[1:]
    local = delta-total
    glob = pf[0]-pf[-1]-total.sum(axis=0)
    # Positive incident+outgoing stress scale and sum of signed-process
    # magnitudes (no division by near-zero net force).
    local_rel = _relative(local,pf[:-1]+pf[1:]+abs(column).sum(axis=0))
    global_rel = _relative(glob,pf[0]+pf[-1]+abs(column).sum(axis=(0,1)))
    bolometric = float(np.sum(glob))
    boundary_rel = float(_relative(bolometric,np.sum(pf[0]+pf[-1])))
    # Independent tensor traction balance in Cartesian orientation.
    traction = Pt @ normal
    vector = column[...,None]*normal
    local_vector = traction[:-1]-traction[1:]-vector.sum(axis=0)
    vector_rel = _relative(np.hypot.reduce(local_vector,axis=-1),
                          pf[:-1]+pf[1:]+abs(column).sum(axis=0))
    global_vector = traction[0]-traction[-1]-vector.sum(axis=(0,1))
    global_vector_rel = _relative(np.hypot.reduce(global_vector,axis=-1),
                                 pf[0]+pf[-1]+abs(column).sum(axis=(0,1)))
    for a in (uf,ff,pf,Pt,u,f,unsigned,p,Pl,force_scalar,vector,global_vector,local_vector,
              local_rel,global_rel,boundary_rel,vector_rel,global_vector_rel):
        if not np.isfinite(a).all():
            raise ArithmeticError("nonrepresentable force moment or closure")
    if max(np.max(local_rel),np.max(global_rel),boundary_rel,np.max(vector_rel),
           np.max(global_vector_rel)) > CLOSURE_TOL:
        raise ArithmeticError("radiation momentum closure failed")
    out = dict(scope=SCOPE,model=model,hydro_backreaction=False,force_is_heating=False,
        force_target="material plus any prescribed momentum reservoir; no internal mechanical partition",
        emitted_first_angular_moment_zero=True,
        energy_grid_edges_eV=grid.edges_eV.copy(),
        representative_eV=None if representative is None else representative.copy(),
        path_rows=path.rows.copy(),path_leaf_ids=path.ids.copy(),path_length_cm=ds.copy(),
        slab_normal=normal.copy(),processes=PROCESSES,angular_order=len(mu),
        face_energy_density_erg_cm3=uf,layer_energy_density_erg_cm3=u,
        face_flux_erg_s_cm2=ff[...,None]*normal,layer_flux_erg_s_cm2=f[...,None]*normal,
        face_pressure_tensor_dyn_cm2=Pt,layer_pressure_tensor_dyn_cm2=Pl,
        face_normal_pressure_dyn_cm2=pf,layer_normal_pressure_dyn_cm2=p,
        force_density_dyn_cm3=force_scalar[...,None]*normal,
        layer_force_per_area_dyn_cm2=vector,integrated_process_force_dyn_cm2=vector.sum(axis=1),
        total_force_density_dyn_cm3=force_scalar.sum(axis=0)[...,None]*normal,
        total_integrated_force_dyn_cm2=vector.sum(axis=(0,1,2)),
        bolometric_process_force_dyn_cm2=vector.sum(axis=(1,2)),
        bolometric_layer_force_density_dyn_cm3=force_scalar.sum(axis=(0,2))[:,None]*normal,
        bolometric_face_pressure_tensor_dyn_cm2=Pt.sum(axis=1),
        bolometric_layer_pressure_tensor_dyn_cm2=Pl.sum(axis=1),
        bolometric_face_flux_erg_s_cm2=ff.sum(axis=1)[:,None]*normal,
        bolometric_layer_flux_erg_s_cm2=f.sum(axis=1)[:,None]*normal,
        boundary_traction_difference_dyn_cm2=traction[0]-traction[-1],
        local_momentum_closure_dyn_cm2=local_vector,global_momentum_closure_dyn_cm2=global_vector,
        relative_local_momentum_closure=local_rel,relative_global_momentum_closure=global_rel,
        relative_local_vector_closure=vector_rel,relative_global_vector_closure=global_vector_rel,
        relative_external_bolometric_momentum_closure=boundary_rel,
        total_normal_force_dyn_cm2=float(total.sum()),transport=result)
    if any(not np.isfinite(x).all() for x in out.values() if isinstance(x,np.ndarray)):
        raise ArithmeticError("nonrepresentable force diagnostic")
    return out


def electron_slab_force(path, grid, state, *, true_absorption=None, emission_power=None, **kwargs):
    """Physical scoped Thomson + true absorption; energy intensities.

    All groups must be supported for a complete bolometric force. Other
    validity guards and tolerances are inherited from the accepted solver.
    """
    g = len(grid.edges_eV)-1
    opts = _controls(path,g,kwargs)
    a = _field(path,g,true_absorption)
    _field(path,g,emission_power)
    r = electron_scattering_slab(path,grid,state,true_absorption=true_absorption,
                                 emission_power=emission_power,**opts)
    if not r["complete"].all():
        raise ValueError("incomplete force support")
    from .amr_scattering import SIGMA_T
    e = np.broadcast_to(r["electron_density_cm3"][:,None]*SIGMA_T,a.shape)
    k = np.stack((a,e,np.zeros_like(a),np.zeros_like(a)))
    return _diagnose(path,grid,r,r["face_intensity"],r["layer_average_intensity"],k,"elastic_thomson")


def resonance_slab_force(path, grid, line, *, representative_eV, **kwargs):
    """Isolated static line: destruction vs resonance scattering momentum.

    Explicit within-bin energy convention converts photon intensities;
    this is a finite-group momentum diagnostic, not physical CRD energy,
    recoil, or thermal qualification.
    """
    e = _energies(grid,representative_eV)
    opts = _controls(path,len(e),kwargs)
    r = resonant_scattering_slab(path,grid,line,**opts)
    k = r["extinction_cm1"]
    a = (1-line.scattering_albedo)*k
    s = line.scattering_albedo*k
    op = np.stack((a,np.zeros_like(k),s,np.zeros_like(k)))
    return _diagnose(path,grid,r,r["face_photon_intensity"]*(e*EV_ERG),
                     r["layer_average_photon_intensity"]*(e*EV_ERG),op,
                     "isolated_resonance_"+r["redistribution"],e)


def redistribution_slab_force(path, kernel, *, true_absorption=None, scattering=None,
                              intrinsic_emission=None, **kwargs):
    """Prescribed noncoherent group transfer: absorption vs scattering force.

    Retains the M12.13.4 energy ledger separately. The scattering force
    is not classified as electron/line physical force without a model.
    Isotropic reprocessing and intrinsic emission have zero net momentum.
    """
    if not isinstance(kernel, RedistributionKernel):
        raise TypeError("RedistributionKernel required")
    g = len(kernel.representative_eV)
    opts = _controls(path,g,kwargs)
    a = _field(path,g,true_absorption)
    s = _field(path,g,scattering)
    _field(path,g,intrinsic_emission)
    r = frequency_redistribution_slab(path,kernel,true_absorption=true_absorption,
                scattering=scattering,intrinsic_emission=intrinsic_emission,**opts)
    e = kernel.representative_eV
    k = np.stack((a,np.zeros_like(a),np.zeros_like(a),s))
    return _diagnose(path,kernel.grid,r,r["face_photon_intensity"]*(e*EV_ERG),
                     r["layer_average_photon_intensity"]*(e*EV_ERG),k,
                     "prescribed_noncoherent",e)
