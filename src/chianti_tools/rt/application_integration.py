"""M12.10.8 integration gates; no new atomic physics."""
import numpy as np

WORKSTATION_PAIR=('6300d0533972e7371f39627158269d2f62a2fc0184cad09689c6835cb4511cee',
                  '68e0a60f10b7575211a5ced59d45abb7b516803a321b9fd90cd9dea9d4a11fc0')
ARCHIVE_PAIR=('9cdebc0ed2d92058a602c68165351e9f389b9f8920f373f56ffd9aa3b466c501',
              'f36ed3a5b3596d0137e70a818a5b3eb6fcab3522f993da5a7343b3f256c112f0')
COMMON_INPUTS={'input':'fe5e83c3290eb29ee2ab534c14039b22912ee856ba6ceee9bd4e892586b25e7e',
               'abundance':'4c4b81a412c6da2d6e2c1f27c68e88ce5bad42e3b4daf6674570a09248555839',
               'sed':'ed9667f9b4c0b0179cbe1ea1fe3d719c0f2ba0f3d3d1c03fa8b8aebf4d750f60'}

def classify_superwind(provenance,selection):
    """Require an explicit matched pair, never silently substitute either file."""
    expected={'workstation':WORKSTATION_PAIR,'archive':ARCHIVE_PAIR}
    if selection not in expected:raise ValueError('select workstation or archive explicitly')
    if tuple(provenance.get(k) for k in ('prim','uov'))!=expected[selection]:
        raise ValueError('snapshot hashes do not match selected provenance; do not mix pairs')
    if any(provenance.get(k)!=v for k,v in COMMON_INPUTS.items()):
        raise ValueError('superwind configuration/abundance/SED identity mismatch')
    return selection

def radial_parity(grid,k,source,native):
    """Independent accepted RT1D NumPy sweep on identical state and opacity."""
    from .radial_transport import transport_photons
    result={}
    for label,inc,got in [('photon',source.photon_rate_s,native.photon),('energy',source.luminosity_erg_s,native.energy)]:
        ref=transport_photons(grid,k,inc)
        scale=np.where(inc>0,inc,1.)
        result[label+'_face']=float(np.max(abs(got.face-ref.face_photon_rate_s)/scale))
        result[label+'_absorbed']=float(np.max(abs(got.absorbed-ref.absorbed_photon_rate_s)/scale))
        result[label+'_closure']=float(np.max(abs(got.closure)))
        if np.any(got.face[1:]>got.face[:-1]) or np.any(got.absorbed<0):raise ValueError('nonphysical direct radial transport')
    if not all(np.isfinite(x) and x<=2e-12 for x in result.values()):raise ValueError('RT1D direct parity failure')
    return result

def relative_l1(a,b):
    """Difference normalized by reference L1; no arbitrary epsilon or NaN fill."""
    a,b=np.asarray(a,float),np.asarray(b,float)
    if a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError('incompatible finite comparison arrays')
    d=float(np.abs(a-b).sum());scale=float(np.abs(b).sum())
    return d/scale if scale else (0. if d==0 else None)

def native_center_tau(locator,mesh,origin,state,opacity,library,comm=None):
    """Recover only optical depths after a rates-only solve, no paired moment
    underflow in optically thick groups. Independent reference audit follows.
    """
    from .amr_native import build_ray_cache,SparseOpacity,iter_transport
    from .bhw_adaptive_shielding import ion_density
    rank=0 if comm is None else comm.rank;size=1 if comm is None else comm.size
    owned=np.arange(rank,mesh.nleaf,size)
    cache=build_ray_cache(locator,mesh.domain_left_cm,mesh.domain_right_cm,origin,mesh.centers_cm[owned],mesh.nleaf,library=library,threads=1)
    sparse=SparseOpacity.from_dense(opacity.sigma_cm2)
    tau=np.empty((len(owned),sparse.ngroup))
    for sl,_,depth in iter_transport(cache,ion_density(state),sparse,library=library,threads=1,batch_size=128):tau[sl]=depth
    pieces=[(owned,tau)] if comm is None else comm.allgather((owned,tau))
    result=np.empty((mesh.nleaf,sparse.ngroup))
    for i,t in pieces:result[i]=t
    if not np.isfinite(result).all() or np.any(result<0):raise ValueError('invalid native center depths')
    return result
