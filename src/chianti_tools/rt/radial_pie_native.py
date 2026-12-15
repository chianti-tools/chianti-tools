"""M12.7g optional fixed-hydro-T native FS10 primary branch coupling.

The prepared coefficients are immutable caller-owned arrays; no Python callback
inside the march. Full detailed Auger deposition and thermal root remain on
accepted reference paths; no automatic fallback.
"""
from dataclasses import dataclass
import ctypes as ct
import numpy as np
from .radial_native import _lib, _buf, _Buffer, _integer, transport_moments_native
from .radial_branches import PreparedBranchRadial
from .fs10 import FS10PrimaryKernels
from .sed import EV_ERG
from .radial_transport import SphericalShellGrid
from .energy import GroupedSED
from .electron_rates import ElectronRateTable
from .state import PlasmaState

def _native(library):
    lib=_lib(library)
    try:
        lib.ct_rt_pie_g_version.restype=ct.c_int
        if lib.ct_rt_pie_g_version()!=1:raise RuntimeError('unsupported native PIE ABI')
        lib.ct_rt_pie_g_solve.argtypes=[ct.c_int64]*6+[_Buffer]*3+[ct.c_uint64,ct.c_int32]
        lib.ct_rt_pie_g_solve.restype=ct.c_int
    except AttributeError as e:raise RuntimeError('build Makefile.pie rt-pie') from e
    return lib

@dataclass(frozen=True)
class NativePIEResult:
    fractions: np.ndarray
    ne: np.ndarray
    heat: np.ndarray
    stationarity: np.ndarray
    charge_error: np.ndarray
    opacity_count: np.ndarray
    density_count: np.ndarray
    opacity_log_bound: np.ndarray
    density_log_bound: np.ndarray
    charge_log_bound: np.ndarray
    outer_iterations: np.ndarray
    opacity: np.ndarray
    escaped_Q: np.ndarray
    escaped_L: np.ndarray
    output_bytes: int
    scratch_bound_bytes: int

class PreparedNativePIE:
    """Persistent endpoint kernels from the accepted prepared FS10 model.

    No cell/group/stage tensor. Explicit caps on model, scratch, packed
    cell inputs and outputs. Preparation has additional bounded per-subshell
    temporary work independent of number of cells.
    """
    def __init__(self,prepared,abundance_per_H,*,max_model_bytes=256*1024**2,library=None):
        if not isinstance(prepared,PreparedBranchRadial) or prepared.energy.mode!='fs10' or type(prepared.energy.bands) is not FS10PrimaryKernels:
            raise ValueError('native PIE supports primary FS10 only')
        bands=prepared.energy.bands; dep=bands.deposition
        if dep.ionized_outside!='clip':raise ValueError('native FS10 requires clip x policy')
        self.layout=prepared.layout;self.grid=prepared.grid;self.prepared=prepared
        self.library=_native(library)
        a=np.asarray(abundance_per_H,float)
        if a.shape!=(len(self.layout.atomic_numbers),) or not np.isfinite(a).all() or np.any(a<=0) or a[0]!=1:raise ValueError('invalid abundances')
        z=self.layout.atomic_numbers; ns=self.layout.nstages; ng=len(self.grid.edges_eV)-1
        jumps=prepared.branches.upward_jumps;nj=len(jumps);nx=len(dep.ionized_fraction);w=1+6*nx
        nel=len(z);size=2*nel+ng+1+2*ns*ng+2*nj+nj*ng+nx+2*ns*ng*w+1
        if size*8>_integer(max_model_bytes,'max_model_bytes',1,2**63-1):raise ValueError('native PIE model exceeds cap')
        buf=np.empty(size);pos=0
        def put(v):
            nonlocal pos
            v=np.asarray(v).ravel();buf[pos:pos+len(v)]=v;pos+=len(v)
        put(z);put(a);put(self.grid.edges_eV);put(prepared.energy.opacity.sigma_cm2);put(prepared.branches.adjacent_sigma_cm2)
        put([self.layout.stage_index(Z,q) for Z,q,u in jumps]);put([self.layout.stage_index(Z,u) for Z,q,u in jumps]);put(prepared.branches.jump_sigma_cm2);put(dep.ionized_fraction)
        block=ns*ng*w
        low=buf[pos:pos+block].reshape(ns,ng,w);high=buf[pos+block:pos+2*block].reshape(ns,ng,w)
        low.fill(0);high.fill(0);pos+=2*block;put([dep.reference_helium_per_H]);assert pos==size
        for stage,I,idx,sig in bands.shells:
            for start in range(0,len(idx),128):
                j=idx[start:start+128];s=sig[start:start+128]
                lo=np.maximum(bands.edges[j]-I,0);hi=np.maximum(bands.edges[j+1]-I,0);mid=(lo+hi)*.5
                for target,E in ((low,lo),(high,hi)):
                    target[stage,j,0]+=s*E*EV_ERG
                    target[stage,j,1:]+=s[:,None]*dep.node_energy(E,interval_energy_eV=mid).reshape(len(j),-1)*EV_ERG
        buf.setflags(write=False);self.model=buf;self.model_bytes=buf.nbytes
        self.a=a.copy();self.a.setflags(write=False)
        self.dims=(nel,ns,ng,nj,nx)
        self.scratch_bound_bytes=8*(ns*(w+20)+ng*12+nj*4+nel*4)+65536
    def solve(self,shells,source,temperature_K,hydrogen_density_cm3,rates,*,threads=1,max_scratch_bytes=64*1024**2,max_io_bytes=512*1024**2):
        if not isinstance(shells,SphericalShellGrid) or not isinstance(source,GroupedSED) or not isinstance(rates,ElectronRateTable) or rates.layout!=self.layout or not np.array_equal(source.grid.edges_eV,self.grid.edges_eV):raise ValueError('incompatible native PIE inputs')
        threads=_integer(threads,'threads',1,1024);cap=_integer(max_scratch_bytes,'max_scratch_bytes',1,2**63-1)
        if cap<self.scratch_bound_bytes:raise ValueError('native PIE scratch cap')
        nel,ns,ng,nj,nx=self.dims;n=shells.nshells;stride=ns+10+ng
        inp_size=n+1+n+2*n*ns+2*ng;out_size=n*stride+2*ng
        if 8*(inp_size+out_size)>_integer(max_io_bytes,'max_io_bytes',1,2**63-1):raise ValueError('native PIE I/O cap')
        T=np.asarray(temperature_K,float);nh=np.asarray(hydrogen_density_cm3,float)
        if T.shape!=(n,) or nh.shape!=(n,) or not np.isfinite(T).all() or not np.isfinite(nh).all() or np.any(T<=0) or np.any(nh<0):raise ValueError('invalid shell state')
        C,A=rates.evaluate_balance(T)
        inp=np.concatenate([shells.faces_cm,nh,C.ravel(),A.ravel(),source.photon_rate_s,source.luminosity_erg_s]);out=np.empty(out_size)
        rc=self.library.ct_rt_pie_g_solve(*self.dims,n,_buf(self.model),_buf(inp),_buf(out),cap,threads)
        if rc:raise ValueError(f'native PIE rejected (status {rc}; outputs invalid)')
        a=out[:n*stride].reshape(n,stride);out.setflags(write=False);a.setflags(write=False)
        if np.any(nh>0):
            # Validate normalizations through the accepted state constructor.
            PlasmaState(self.layout,T[nh>0],nh[nh>0],self.a,a[nh>0,:ns])
        return NativePIEResult(a[:,:ns],*(a[:,ns+k] for k in range(10)),a[:,ns+10:],out[n*stride:n*stride+ng],out[-ng:],out.nbytes,self.scratch_bound_bytes)

@dataclass(frozen=True)
class NativeThermalPIEResult:
    radial: NativePIEResult
    state: PlasmaState
    photo_heat: np.ndarray
    compton_heat: np.ndarray
    compton_cooling: np.ndarray
    cooling: np.ndarray
    residual: np.ndarray
    searches: tuple

def solve_native_thermal(prepared,shells,source,hydro_T,nh,rates,cooling_table,*,mode,temperature_bounds_K,allow_partial_cooling,compton_backend='none',root_policy='unique',scan_points=9,threads=1):
    """Native fixed-T PIE and prepared native cooling per trial; Python root
    orchestration uses accepted M12.7d search policy. Caller owns and verifies
    cooling table. No reduced-layout cooling or extrapolation.
    """
    from .cooling_table import WARM_LAYOUT
    from .cooling_total import PreparedModernCoolingTable
    from .radial_thermal import _search
    from .compton import ComptonRadiation,compton_rates
    from .state import RadiationField
    if not isinstance(prepared,PreparedNativePIE) or prepared.layout!=WARM_LAYOUT or not isinstance(cooling_table,PreparedModernCoolingTable) or allow_partial_cooling is not True:raise ValueError('require full warm layout and explicitly allowed partial native cooling')
    if mode not in ('hydro_T','equilibrium') or compton_backend not in ('none','thomson') or root_policy not in ('unique','lowest','highest','nearest_hydro'):raise ValueError('invalid thermal options')
    n=shells.nshells;T=np.asarray(hydro_T,float).copy();H=np.asarray(nh,float);bounds=tuple(map(float,temperature_bounds_K))
    if T.shape!=(n,) or H.shape!=(n,) or not np.isfinite(T).all() or not np.isfinite(H).all() or np.any(T<=0) or np.any(H<0) or len(bounds)!=2 or not rates.temperature_K[0]<=bounds[0]<bounds[1]<=rates.temperature_K[-1]:raise ValueError('invalid strict thermal domain')
    if mode=='hydro_T' and np.any((T<bounds[0])|(T>bounds[1])):raise ValueError('hydro T outside domain')
    scan_points=_integer(scan_points,'scan_points',3,1001)
    def trial(g,s,t,d):
        r=prepared.solve(g,s,t,d,rates,threads=threads)
        f=r.fractions.copy();vac=np.asarray(d)==0;f[vac]=0
        for i in prepared.layout.offsets[:-1]:f[vac,i]=1
        state=PlasmaState(prepared.layout,t,d,prepared.a,f,temperature_origin='external' if mode=='equilibrium' else 'hydro')
        co=cooling_table.evaluate(state,threads=threads)
        if not np.allclose(r.ne,co.electron_density_cm3,rtol=1e-8,atol=0):raise ValueError('native thermal charge mismatch')
        ch=cc=np.zeros(len(d))
        if compton_backend=='thomson':
            m=transport_moments_native(g,r.opacity,s.photon_rate_s,s.luminosity_erg_s,threads=threads,library=prepared.library)
            field=RadiationField(s.grid.edges_eV,m.photon.mean_flux,m.energy.mean_flux)
            c=compton_rates(state.temperature_K,r.ne,ComptonRadiation.from_field(field),backend='thomson');ch,cc=c.heating,c.cooling
        return r,state,ch,cc,co.total_cooling
    searches=[None]*n
    if mode=='equilibrium':
        s=source
        for i in range(n):
            if H[i]==0:continue
            g=SphericalShellGrid(shells.faces_cm[i:i+2])
            def power(t):
                r,_,ch,cc,co=trial(g,s,[t],H[i:i+1]);return r.heat[0]+ch[0],co[0]+cc[0]
            search=_search(power,bounds,scan_points,2.5e-7,64,root_policy,T[i]);T[i]=search.selected.temperature_K;searches[i]=search
            r,*_=trial(g,s,T[i:i+1],H[i:i+1]);s=GroupedSED(source.grid,r.escaped_L,r.escaped_Q)
    r,state,ch,cc,co=trial(shells,source,T,H)
    heat=r.heat+ch;loss=co+cc
    residual=np.divide(abs(heat-loss),heat+loss,out=np.full(n,np.nan),where=(H>0)&(heat+loss>0))
    if mode=='equilibrium' and np.any((H>0)&(~np.isfinite(residual)|(residual>1e-6))):raise ValueError('native thermal global remarch failed')
    return NativeThermalPIEResult(r,state,r.heat,ch,cc,co,residual,tuple(searches))
