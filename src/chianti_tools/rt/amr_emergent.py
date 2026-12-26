"""M12.9.4 observer-side grouped emission and absorption at fixed plasma state.

Energy integrated over each group (not a spectral density). Local emission is
isotropic; inputs are angle-integrated volume powers. No diffuse-feedback,
scattering, redistribution or atomic coefficient extrapolation is performed.
"""
from dataclasses import dataclass
import operator
import numpy as np
from scipy.special import ndtr
from .amr_geometry import LeafIndex
from .amr_rays import Ray, trace_ray
from .amr_transfer import CellField
from .amr_spectral import direct_spectrum, HC_EV_A, C_CM_S
from .energy import EnergyGrid, GroupedSED
from .sed import EV_ERG
from .bhw_velocity_profiles import gaussian_bin

C_KMS = C_CM_S / 1e5
FOURPI = 4*np.pi


def _edges(x):
    a=np.asarray(x,float)
    if a.ndim!=1 or len(a)<2 or not np.isfinite(a).all() or not (np.diff(a)>0).all():
        raise ValueError("finite increasing edges required")
    return a


def _vector(x,n,name):
    a=np.asarray(x,float)
    if a.shape!=(n,) or not np.isfinite(a).all() or (a<0).any():
        raise ValueError("invalid "+name)
    return a


@dataclass(frozen=True)
class GroupedEmission:
    """Power [erg s^-1 cm^-3 group^-1], a CellField in exact mesh row order."""
    name: str
    grid: EnergyGrid
    power: CellField
    provenance: str

    def __post_init__(self):
        if not self.name or not self.provenance or not isinstance(self.grid,EnergyGrid) or not isinstance(self.power,CellField):
            raise ValueError("named grouped emission with provenance required")
        if self.power.values.shape[1]!=len(self.grid.edges_eV)-1:
            raise ValueError("emission grid mismatch")

    def evaluate(self,path,grid):
        if path.mesh is not self.power.mesh or not np.array_equal(grid.edges_eV,self.grid.edges_eV):
            raise ValueError("emission mesh/grid mismatch")
        rows=path.rows
        return self.power.values[rows],self.power.supported[rows],np.zeros((len(rows),2))


@dataclass(frozen=True)
class LineEmission:
    """Finite Gaussian energy profile, including exact out-of-window tails.

    power is a single-channel integrated line power CellField. Velocity is
    xyz km/s, positive component toward observer implies blueshift.
    sigma_kms is a one-dimensional dispersion, not FWHM.
    """
    name: str
    wavelength_A: float
    power: CellField
    velocity_kms: np.ndarray
    sigma_kms: np.ndarray
    provenance: str

    def __post_init__(self):
        if not self.name or not self.provenance or not np.isfinite(self.wavelength_A) or self.wavelength_A<=0:
            raise ValueError("line wavelength, name and provenance required")
        if not isinstance(self.power,CellField) or self.power.values.shape[1]!=1:
            raise ValueError("single-channel line power required")
        n=self.power.mesh.nleaf
        v=np.array(self.velocity_kms,float,copy=True); s=np.array(self.sigma_kms,float,copy=True)
        ok=self.power.supported[:,0]
        if v.shape!=(n,3) or s.shape!=(n,) or not np.isfinite(v[ok]).all() or not np.isfinite(s[ok]).all() or (s[ok]<0).any():
            raise ValueError("line velocity/dispersion mismatch")
        if np.any(np.linalg.norm(v[ok],axis=1)>.01*C_KMS) or np.any(s[ok]>.01*C_KMS):
            raise ValueError("outside first-order nonrelativistic line scope")
        v[~ok]=0;s[~ok]=0
        v.flags.writeable=False;s.flags.writeable=False
        object.__setattr__(self,"velocity_kms",v);object.__setattr__(self,"sigma_kms",s)

    def evaluate(self,path,grid):
        if path.mesh is not self.power.mesh: raise ValueError("line mesh mismatch")
        r=path.rows; e=grid.edges_eV; e0=HC_EV_A/self.wavelength_A
        mu=e0*(1+(self.velocity_kms[r]@path.ray.direction)/C_KMS)
        sig=e0*self.sigma_kms[r]/C_KMS
        ok=self.power.supported[r,0]; p=np.where(ok,self.power.values[r,0],0.)
        ng=len(e)-1; z=np.zeros((len(r),ng)); tail=np.zeros((len(r),2))
        g=sig>0
        a=(e[None,:]-mu[g,None])/sig[g,None]
        z[g]=gaussian_bin(a[:,:-1],a[:,1:])
        tail[g,0]=ndtr(a[:,0]);tail[g,1]=ndtr(-a[:,-1])
        d=np.flatnonzero(~g);j=np.searchsorted(e,mu[d],side="right")-1
        j[mu[d]==e[-1]]=ng-1; inside=(j>=0)&(j<ng)
        z[d[inside],j[inside]]=1.
        tail[d,0]=mu[d]<e[0];tail[d,1]=mu[d]>e[-1]
        return z*p[:,None],np.broadcast_to(ok[:,None],z.shape),tail*p[:,None]


def _tau(path,grid,opacity,state,prepared,absorption_lines):
    n=len(grid.edges_eV)-1
    if opacity is not None:
        if state is not None or prepared is not None or absorption_lines:
            raise ValueError("choose supplied opacity OR qualified ionic opacity")
        if not isinstance(opacity,CellField) or opacity.mesh is not path.mesh or opacity.values.shape[1]!=n:
            raise ValueError("opacity mesh/grid mismatch")
        ok=opacity.supported[path.rows]
        t=np.where(ok,opacity.values[path.rows],0.)*path.length_cm[:,None]
        return t,ok
    if state is None or prepared is None:
        raise ValueError("explicit opacity or state + prepared opacity required")
    # Reuse the accepted M12.9.2 path-local opacity, ion bound and line-grid
    # resolution checks, without a change to the atomic backend.
    e=grid.edges_eV; mid=np.sqrt(e[:-1])*np.sqrt(e[1:])
    dummy=GroupedSED(grid,np.ones(n),1/(mid*EV_ERG))
    d=direct_spectrum(path,state,prepared,dummy,lines=absorption_lines)
    ok=np.isfinite(d.segment_optical_depth)
    return np.where(ok,d.segment_optical_depth,0.),ok


def _transmit(a,t):
    b=a*np.exp(-t)
    thick=(t>700)&(a>0)
    b[thick]=np.exp(np.log(a[thick])-t[thick])
    return b


def emergent_ray(path,grid,emissions=(),*,opacity=None,state=None,prepared=None,
                 absorption_lines=(),incident=None,foreground_tau=None,foreground_supported=None,
                 transfer_backend="reference",library=None,threads=1):
    """Grouped intensities [erg s^-1 cm^-2 sr^-1]; arrays (component, group).

    The first component is boundary background. The remainder are named
    emission components. Strict emergent is NaN when requested contributions
    are unsupported; known emergent is a nonnegative lower bound for pure
    absorption (not an imputation). Absorption budgets are directional only.
    """
    if not isinstance(grid,EnergyGrid): raise TypeError("EnergyGrid required")
    emissions=tuple(emissions); absorption_lines=tuple(absorption_lines)
    names=("background",)+tuple(x.name for x in emissions)
    if len(set(names))!=len(names): raise ValueError("duplicate emission name")
    n=len(grid.edges_eV)-1; shape=(len(names),n)
    inc=np.zeros(n) if incident is None else _vector(incident,n,"incident")
    f=np.zeros(n) if foreground_tau is None else np.asarray(foreground_tau,float)
    fok=np.ones(n,bool) if foreground_supported is None else np.asarray(foreground_supported)
    if f.shape!=(n,) or fok.dtype.kind!="b" or fok.shape!=(n,) or not np.isfinite(f[fok]).all() or (f[fok]<0).any():
        raise ValueError("invalid foreground")
    f=np.where(fok,f,0.)
    t,tok=_tau(path,grid,opacity,state,prepared,absorption_lines)
    if not np.isfinite(t).all() or (t<0).any(): raise ValueError("invalid optical depth")
    ds=path.length_cm
    emitted=np.zeros((len(ds),*shape)); eok=np.ones(emitted.shape,bool); tails=np.zeros((len(names),2))
    for j,comp in enumerate(emissions,1):
        power,ok,tail=comp.evaluate(path,grid)
        emitted[:,j]=np.where(ok,power,0.)*(ds[:,None]/FOURPI)
        eok[:,j]=ok
        tails[j]=np.sum(tail*(ds[:,None]/FOURPI),axis=0)
    if not np.isfinite(emitted).all() or not np.isfinite(tails).all(): raise ValueError("nonrepresentable emitted intensity")
    intrinsic=emitted.sum(axis=0); intrinsic[0]=inc
    if transfer_backend=='native':
        from .amr_fused import emergent_march_native
        cur,absorbed=emergent_march_native(t,tok,emitted,inc,library=library,threads=threads)
    elif transfer_backend=='reference':
        cur=np.zeros(shape);cur[0]=inc
        absorbed=np.zeros(shape)
        for k in range(len(ds)):
            tau=t[k]; loss=-np.expm1(-tau)
            phi=np.divide(loss,tau,out=np.ones(n),where=tau>0)
            small=tau<1e-3; z=tau[small]
            om=1-phi;om[small]=z*(.5+z*(-1/6+z*(1/24+z*(-1/120+z/720))))
            absorbed+=cur*loss+emitted[k]*om
            cur=np.where(tok[k],_transmit(cur,np.broadcast_to(tau,shape))+emitted[k]*phi,0.)
    else:raise ValueError('transfer backend')
    opacity_complete=tok.all(axis=0)
    intrinsic_complete=eok.all(axis=0)
    internal_complete=intrinsic_complete & opacity_complete
    complete=internal_complete & fok
    fg=cur*(-np.expm1(-f)); outgoing=np.where(fok,_transmit(cur,np.broadcast_to(f,shape)),0.)
    if not all(np.isfinite(a).all() for a in (intrinsic,cur,absorbed,fg,outgoing)): raise ValueError("nonrepresentable intensity")
    return dict(names=names, provenance=("specified boundary intensity",)+tuple(x.provenance for x in emissions), intrinsic_known=intrinsic,intrinsic_complete=intrinsic_complete,
                intrinsic=np.where(intrinsic_complete,intrinsic,np.nan), known_before_foreground=cur,
                known_emergent=outgoing,emergent=np.where(complete,outgoing,np.nan),complete=complete,
                internal_absorbed=np.where(internal_complete,absorbed,np.nan),
                foreground_absorbed=np.where(complete,fg,np.nan),
                closure=np.where(complete,intrinsic-outgoing-absorbed-fg,np.nan),
                missing_opacity_cm=(~tok*ds[:,None]).sum(axis=0),
                missing_emission_cm=(~eok*ds[:,None,None]).sum(axis=0),
                intrinsic_tail_known=tails,tail_complete=intrinsic_complete.all(axis=1),
                foreground_supported=fok,material_length_cm=path.material_length_cm)


def emergent_cube(index,grid,h_edges_cm,v_edges_cm,*,axis=2,sign=1,depth_cm=None,
                   emissions=(),max_subrays=100000,max_output_bytes=512*1024**2,geometry_backend="reference",**kwargs):
    """Exact piecewise-constant projected footprint integration for axial views.

    Output energy arrays (component, vertical, horizontal, group) are area
    integrated intensities [erg s^-1 sr^-1]. No spatial averaging of opacity.
    Ray cap is an explicit computational limit, not a temperature mask.
    """
    if not isinstance(index,LeafIndex) or axis not in (0,1,2) or sign not in (-1,1):
        raise ValueError("LeafIndex and axial view required")
    for cap in (max_subrays,max_output_bytes):
        if isinstance(cap,bool) or operator.index(cap)<=0: raise ValueError("positive integer limits required")
    emissions=tuple(emissions)
    m=index.mesh; h,v=_edges(h_edges_cm),_edges(v_edges_cm)
    sky=[i for i in range(3) if i!=axis]; a,b=sky
    depth=_edges([m.domain_left_cm[axis],m.domain_right_cm[axis]] if depth_cm is None else depth_cm)
    if len(depth)!=2: raise ValueError("two depth boundaries required")
    nc=len(emissions)+1; ng=len(grid.edges_eV)-1; ny=len(v)-1; nx=len(h)-1
    shape=(nc,ny,nx,ng)
    if nc*ny*nx*ng*8*16>max_output_bytes: raise ValueError("cube exceeds output memory budget")
    sums={k:np.zeros(shape) for k in ("intrinsic_known","known_before_foreground","known_emergent","internal_absorbed","foreground_absorbed","closure","missing_emission_volume_cm3")}
    complete=np.ones(shape,bool); ic=complete.copy()
    mv=np.zeros((ny,nx)); mo=np.zeros((ny,nx,ng)); tail=np.zeros((nc,ny,nx,2)); tc=np.ones((nc,ny,nx),bool)
    if geometry_backend=='native':
        from .amr_fused import NativeLeafIndex
        native_index=NativeLeafIndex(index,library=kwargs.get('library'),threads=kwargs.get('threads',1))
        trace=native_index.trace
    elif geometry_backend=='reference':trace=lambda ray:trace_ray(index,ray)
    else:raise ValueError('geometry backend')
    count=0; direction=np.eye(3)[axis]*sign
    for iy in range(ny):
        for ix in range(nx):
            lo=np.empty(3);hi=np.empty(3)
            lo[axis],hi[axis]=depth;lo[a],hi[a]=h[ix:ix+2];lo[b],hi[b]=v[iy:iy+2]
            rows=index.box_rows(lo,hi)
            edges=[]
            for k in (a,b):
                edges.append(np.unique(np.r_[lo[k],hi[k],np.clip(m.left_cm[rows,k],lo[k],hi[k]),np.clip(m.right_cm[rows,k],lo[k],hi[k])]))
            x,y=edges
            count+=(len(x)-1)*(len(y)-1)
            if count>max_subrays: raise ValueError("exact projected subray budget exceeded")
            for xl,xr in zip(x[:-1],x[1:]):
                for yl,yr in zip(y[:-1],y[1:]):
                    origin=lo.copy();origin[axis]=depth[0 if sign==1 else 1];origin[a]=xl+(xr-xl)/2;origin[b]=yl+(yr-yl)/2
                    area=(xr-xl)*(yr-yl)
                    path=trace(Ray(origin,direction,depth[1]-depth[0]))
                    r=emergent_ray(path,grid,emissions,**kwargs)
                    sl=(slice(None),iy,ix,slice(None))
                    for k in sums:
                        val=r["missing_emission_cm"] if k=="missing_emission_volume_cm3" else r[k]
                        # NaN budgets remain NaN if any subray is incomplete.
                        sums[k][sl]+=val*area
                    complete[sl]&=r["complete"];ic[sl]&=r["intrinsic_complete"]
                    mv[iy,ix]+=r["material_length_cm"]*area;mo[iy,ix]+=r["missing_opacity_cm"]*area
                    tail[:,iy,ix]+=r["intrinsic_tail_known"]*area;tc[:,iy,ix]&=r["tail_complete"]
    sums.update(names=("background",)+tuple(e.name for e in emissions),provenance=("specified boundary intensity",)+tuple(e.provenance for e in emissions),complete=complete,intrinsic_complete=ic,
                intrinsic=np.where(ic,sums["intrinsic_known"],np.nan),emergent=np.where(complete,sums["known_emergent"],np.nan),
                material_volume_cm3=mv,missing_opacity_volume_cm3=mo,intrinsic_tail_known=tail,tail_complete=tc,
                h_edges_cm=h,v_edges_cm=v,energy_edges_eV=grid.edges_eV,axis=axis,sign=sign,subrays=count)
    return sums


def velocity_products(cube,component,wavelength_A):
    """Isolated line: recession velocity, integrated profile/PV and bin-centre moments.

    Strict unknown groups propagate; no continuum subtraction or tail
    renormalization. Moment 0 is per-pixel directional integrated power.
    """
    if not np.isfinite(wavelength_A) or wavelength_A<=0: raise ValueError("invalid wavelength")
    i=cube["names"].index(component)
    e=cube["energy_edges_eV"]; v=(C_KMS*(1-e/(HC_EV_A/wavelength_A)))[::-1]
    z=cube["emergent"][i,...,::-1]; mid=(v[:-1]+v[1:])/2
    m0=z.sum(axis=-1); m1=np.divide((z*mid).sum(axis=-1),m0,out=np.full(m0.shape,np.nan),where=m0>0)
    m2=np.sqrt(np.divide((z*(mid-m1[...,None])**2).sum(axis=-1),m0,out=np.full(m0.shape,np.nan),where=m0>0))
    return dict(velocity_edges_kms=v,profile=z.sum(axis=(0,1)),pv_horizontal=z.sum(axis=0)/(np.diff(cube["h_edges_cm"])[:,None]*np.diff(v)),
                pv_vertical=z.sum(axis=1)/(np.diff(cube["v_edges_cm"])[:,None]*np.diff(v)),moment0=m0,moment1=m1,moment2=m2)


def equivalent_width_eV(grid,transmitted,continuum):
    """Net EW, positive for absorption, negative for emission. Explicit continuum."""
    n=len(grid.edges_eV)-1; t=np.asarray(transmitted,float); c=np.asarray(continuum,float)
    if t.shape!=(n,) or c.shape!=(n,): raise ValueError("EW shape mismatch")
    if not np.isfinite(t).all() or not np.isfinite(c).all() or (c<=0).any() or (t<0).any(): return float("nan")
    return float(np.sum((1-t/c)*np.diff(grid.edges_eV)))


def qualified_power_field(mesh,leaf_ids,power,status):
    """Bridge accepted BHW coefficient status: only 1 is complete.

    In particular free-free status 4 contains a known *partial* integral,
    not a complete group; this adapter conservatively excludes that group.
    Explicit row identity prevents applying a different snapshot's powers.
    """
    if not np.array_equal(np.asarray(leaf_ids),mesh.ids):
        raise ValueError("emissivity leaf IDs mismatch")
    a=np.asarray(power,float); s=np.asarray(status)
    if a.shape!=s.shape or s.dtype.kind not in "iu" or not np.isin(s,[0,1,2,3,4]).all():
        raise ValueError("invalid accepted emission status")
    return CellField(mesh,a,s==1)


def free_free_emission(mesh,grid,leaf_ids,provider,temperature_K,electron_density_cm3,charge_density_cm3):
    """Integrate existing FreeFreeBands on the exact requested group edges."""
    bands=np.asarray([(a,b) for _,a,b in provider.bands])
    if not np.array_equal(bands,np.column_stack((grid.edges_eV[:-1],grid.edges_eV[1:]))):
        raise ValueError("free-free bands must match exact energy grid")
    t=_vector(temperature_K,mesh.nleaf,"temperature"); ne=_vector(electron_density_cm3,mesh.nleaf,"density")
    q=np.asarray(charge_density_cm3,float)
    if (t<=0).any() or q.ndim!=2 or q.shape[0]!=mesh.nleaf or q.shape[1]<2 or not np.isfinite(q).all() or (q<0).any():
        raise ValueError("invalid free-free plasma")
    power,status=provider.evaluate(t,ne,q)
    return GroupedEmission("free_free",grid,qualified_power_field(mesh,leaf_ids,power,status),
                           "qualified FreeFreeBands Gaunt table SHA256="+provider.sha)


def observer_spectrum(cube,distance_cm=None):
    """Field-integrated directional spectrum; isotropic-equivalent L=4pi*dL/dOmega.

    Optional far-field flux = directional power / D^2. No cosmological,
    instrumental throughput or photon-count conversion.
    """
    intrinsic=cube["intrinsic"].sum(axis=(0,1,2))
    known=cube["known_emergent"].sum(axis=(0,1,2))
    out=cube["emergent"].sum(axis=(0,1,2))
    result=dict(intrinsic_erg_s_sr=intrinsic,known_emergent_erg_s_sr=known,
                emergent_erg_s_sr=out,complete=cube["complete"].all(axis=(0,1,2)),
                isotropic_equivalent_erg_s=FOURPI*out)
    if distance_cm is not None:
        d=float(distance_cm)
        if not np.isfinite(d) or not 0<d<np.sqrt(np.finfo(float).max) or d*d==0:
            raise ValueError("invalid distance")
        result["flux_erg_s_cm2"]=out/(d*d)
        result["flux_density_erg_s_cm2_eV"]=result["flux_erg_s_cm2"]/np.diff(cube["energy_edges_eV"])
    return result


def energy_response(grid,target_grid,known,complete,sigma_eV):
    """Idealized Gaussian energy redistribution of a grouped energy spectrum.

    Not a photon-count response or effective area. Preserve strict support,
    lower bounds and off-grid tails, using accepted observation bin matrix.
    """
    from .bhw_observations import gaussian_response
    n=len(grid.edges_eV)-1; a=_vector(known,n,"known spectrum"); ok=np.asarray(complete)
    if ok.shape!=(n,) or ok.dtype.kind!="b": raise ValueError("response support mismatch")
    m,t=gaussian_response(grid.edges_eV,target_grid.edges_eV,sigma_eV)
    out=m@a; tails=t@a
    good=~np.any((m>0)&~ok[None,:],axis=1); tg=~np.any((t>0)&~ok[None,:],axis=1)
    return dict(known=out,complete=good,emergent=np.where(good,out,np.nan),
                known_tails=tails,tail_complete=tg,tails=np.where(tg,tails,np.nan))
