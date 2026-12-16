"""Conservative whole-domain native-leaf coarsening; no PIE recalculation.

Uniform bins and adaptive terminal octants are disjoint Cartesian volumes.
Native G-eligible material is a separate subvolume, never diluted by excluded
gas or silently promoted from a native mask. No source-sphere intersection
may be used for a future coarse PIE solve.
"""
from dataclasses import dataclass
import math
from pathlib import Path
import numpy as np
from .bhw_prepare import require, digest
from ..synth.readers._common import PC

# Extensive quantities; velocities in cm/s. mT and PV are separately conserved.
# For fixed mu, gamma, mT is proportional to thermal energy; PV/(gamma-1)
# is the independently exported pressure-derived internal energy.
SUM_FIELDS=('volume_cm3','mass_g','mass_T_g_K','pressure_volume_erg',
            'momentum_x','momentum_y','momentum_z','mass_speed2_erg',
            'nH2_volume_cm3_inv','metallicity_mass_g','dilution_volume_cm')
RANGE_FIELDS=('T_K','nH_cm3','xi_erg_cm_s','dilution_cm2_inv')
V,M,MT,PV,PX,PY,PZ,V2,N2,ZM,DV=range(len(SUM_FIELDS))
SCHEMA='chianti-tools-bhw-coarsened-v1'
# Coarse output flags are distinct from original native flags, recorded separately.
NO_ELIGIBLE=1; SOURCE_INTERSECTION=2; HETEROGENEOUS=4; PARTIAL_FILL=8

def coords(ids,n):
    ids=np.asarray(ids,np.int64)
    return np.column_stack((ids//(n*n),(ids//n)%n,ids%n))

def flatten(x,n):
    return (x[:,0]*n+x[:,1])*n+x[:,2]

@dataclass(frozen=True)
class Domain:
    left: np.ndarray
    right: np.ndarray
    source: np.ndarray
    inner_radius: float
    mass_per_H: float
    gamma: float
    def __post_init__(self):
        for k in ('left','right','source'):
            a=np.asarray(getattr(self,k),float)
            require(a.shape==(3,) and np.isfinite(a).all(),'invalid domain')
            object.__setattr__(self,k,a)
        require(np.all(self.right>self.left) and self.inner_radius>0 and
                self.mass_per_H>0 and self.gamma>1,'invalid domain constants')
    def width(self,n):return (self.right-self.left)/n
    def center(self,ids,n):return self.left+(coords(ids,n)+.5)*self.width(n)
    def row_ids(self,center,width,n):
        """Map contained native volumes, never split or center-deposit across a boundary."""
        center=np.asarray(center);width=np.asarray(width)
        step=self.width(n)
        ij=np.floor((center-self.left)/step).astype(np.int64)
        require(np.all((ij>=0)&(ij<n)),'native center outside grid')
        near=self.left+ij*step
        # Absolute tolerance scales with box width; accepted input has roundoff.
        tol=1e-8*step + 64*np.finfo(float).eps*(self.right-self.left)
        require(np.all(center-width/2>=near-tol) and np.all(center+width/2<=near+step+tol),
                'native leaf crosses target bin; refinement would split a native cell')
        return flatten(ij,n)
    def intersection(self,ids,n):
        delta=np.abs(self.center(ids,n)-self.source)
        near=np.linalg.norm(np.maximum(delta-self.width(n)/2,0),axis=1)
        return near<=self.inner_radius*(1+8*np.finfo(float).eps)

class Bins:
    """Compact arrays indexed by sorted occupied Cartesian keys."""
    def __init__(self,n,ids):
        self.n=int(n);self.ids=np.asarray(ids,np.int64)
        require(self.ids.ndim==1 and len(self.ids)>0 and
                np.all(np.diff(self.ids)>0) and self.ids[0]>=0 and self.ids[-1]<n**3,
                'invalid bin keys')
        size=len(self.ids)
        self.all=np.zeros((size,len(SUM_FIELDS)));self.eligible=np.zeros_like(self.all)
        self.count=np.zeros(size,np.int64);self.eligible_count=np.zeros_like(self.count)
        self.min_level=np.full(size,32767,np.int16)
        self.native_or=np.zeros(size,np.uint8)
        self.low=np.full((size,len(RANGE_FIELDS)),np.inf);self.high=np.full_like(self.low,-np.inf)
    def find(self,ids):
        j=np.searchsorted(self.ids,ids)
        keep=(j<len(self.ids))&(self.ids[np.minimum(j,len(self.ids)-1)]==ids)
        return j[keep],keep
    def take(self,k):
        b=Bins(self.n,self.ids[k])
        for name in ('all','eligible','count','eligible_count','min_level','native_or','low','high'):
            setattr(b,name,getattr(self,name)[k].copy())
        return b
    def add_chunk(self,q,domain,parent=None):
        p=q.prepared;c=p.cells
        center=c.members['source_center_cm'];width=c.members['source_width_cm']
        if parent is not None:
            # Filter to chosen parents before checking child containment.
            parent_keys=domain.row_ids(center,width,parent.n) if parent.n<=128 else None
            if parent_keys is None:
                # Native rows coarser than this grid cannot belong to a chosen
                # parent. Locate them by centre only, then strictly check selected rows.
                parent_keys=flatten(np.floor((center-domain.left)/domain.width(parent.n)).astype(np.int64),parent.n)
            _,keep=parent.find(parent_keys)
            ix=np.flatnonzero(keep)
        else:ix=np.arange(len(center))
        if not len(ix):return
        keys=domain.row_ids(center[ix],width[ix],self.n)
        j,keep=self.find(keys)
        require(keep.all(),'selected row not assigned to child')
        vol=c.cell_volume[ix];mass=c.mass_density[ix]*vol
        T=c.temperature[ix];nh=p.hydrogen_density_adopted[ix];vel=c.members['velocity_km_s'][ix]*1e5
        flags=q.flags[ix];valid=flags==0
        # Independent mass and nH identity, not a density floor.
        require(np.allclose(nh,mass/vol/domain.mass_per_H,rtol=2e-12,atol=0),'adopted density identity')
        require(np.all(np.isfinite(vol)&(vol>0)) and np.all(np.isfinite(mass)&(mass>0)),'invalid volume/mass')
        d=q.geometric_dilution_cm2_inv[ix]
        data=np.column_stack((vol,mass,mass*T,c.pressure[ix]*vol,mass[:,None]*vel,
                        mass*np.sum(vel*vel,axis=1),nh*nh*vol,mass*c.metallicity_solar[ix],
                        np.where(valid,d,0)*vol))
        require(np.isfinite(data).all(),'invalid extensive moment')
        np.add.at(self.all,j,data);np.add.at(self.count,j,1)
        np.minimum.at(self.min_level,j,c.members['level'][ix])
        np.bitwise_or.at(self.native_or,j,flags)
        if np.any(valid):
            jj=j[valid];np.add.at(self.eligible,jj,data[valid]);np.add.at(self.eligible_count,jj,1)
            vals=np.column_stack((T[valid],nh[valid],q.xi_band_erg_cm_s[ix][valid],d[valid]))
            require(np.all(np.isfinite(vals)&(vals>0)),'invalid eligible ranges')
            np.minimum.at(self.low,jj,vals);np.maximum.at(self.high,jj,vals)
    def merge_into(self,target):
        require(self.n==2*target.n,'only two-to-one hierarchy')
        j,keep=target.find(flatten(coords(self.ids,self.n)//2,target.n))
        require(keep.all(),'child without parent')
        for k in ('all','eligible','count','eligible_count'):np.add.at(getattr(target,k),j,getattr(self,k))
        np.minimum.at(target.min_level,j,self.min_level);np.bitwise_or.at(target.native_or,j,self.native_or)
        np.minimum.at(target.low,j,self.low);np.maximum.at(target.high,j,self.high)
        return target
    def validate(self,domain):
        expected=float(np.prod(domain.width(self.n)))
        require(np.all(self.count>0) and np.allclose(self.all[:,V],expected,rtol=2e-8,atol=0),
                'bin geometric volume closure')
        require(np.all(self.eligible_count<=self.count) and
                np.all(self.eligible[:,V]<=self.all[:,V]*(1+2e-12)) and
                np.all(self.eligible[:,M]<=self.all[:,M]*(1+2e-12)),'eligible subset closure')
        nonempty=self.eligible_count>0
        require(np.array_equal(nonempty,self.eligible[:,V]>0) and np.array_equal(nonempty,self.eligible[:,M]>0),'eligible subset identity')
        require(np.all(np.isfinite(self.all)) and np.all(np.isfinite(self.eligible)),'nonfinite bin moments')
        require(np.all(self.low[nonempty]>0) and np.all(self.high[nonempty]>=self.low[nonempty]),'range identity')
    def diagnostics(self,domain,*,spread=2.,clump_limit=1.5,velocity_limit_km_s=100.):
        """Conservative pilot flags; variance criteria are heuristics, not convergence."""
        e=self.eligible;valid=self.eligible_count>0
        filling=np.divide(e[:,V],self.all[:,V])
        clump=np.divide(e[:,N2]*e[:,V],(e[:,M]/domain.mass_per_H)**2,
                        out=np.zeros(len(e)),where=valid)
        require(np.all(clump[valid]>=1-2e-10),'density squared moment closure')
        mean_v=np.divide(e[:,PX:PZ+1],e[:,M,None],out=np.zeros((len(e),3)),where=valid[:,None])
        mean_v2=np.divide(e[:,V2],e[:,M],out=np.zeros(len(e)),where=valid)
        variance=mean_v2-np.sum(mean_v**2,axis=1)
        require(np.all(variance>=-2e-10*mean_v2),'kinetic moment closure')
        dispersion=np.sqrt(np.maximum(variance,0))/1e5
        ratio=np.divide(self.high,self.low,out=np.ones_like(self.low),where=valid[:,None])
        boundary=domain.intersection(self.ids,self.n)
        partial=(self.eligible_count>0)&(self.eligible_count<self.count)
        heterogeneous=valid&((ratio.max(axis=1)>spread)|(clump>clump_limit)|(dispersion>velocity_limit_km_s))
        flags=np.zeros(len(e),np.uint8);flags[~valid]|=NO_ELIGIBLE;flags[boundary]|=SOURCE_INTERSECTION
        flags[heterogeneous]|=HETEROGENEOUS;flags[partial]|=PARTIAL_FILL
        return flags,filling,clump,dispersion,ratio
    def product(self,domain):
        flags,filling,clump,disp,ratio=self.diagnostics(domain)
        e=self.eligible;valid=self.eligible_count>0
        # The candidate subvolume may be disconnected. Only its moments are
        # modeled; its filling factor is retained for future emission weighting.
        T=np.divide(e[:,MT],e[:,M],out=np.full(len(e),np.nan),where=valid)
        nh=np.divide(e[:,M],e[:,V]*domain.mass_per_H,out=np.full(len(e),np.nan),where=valid)
        v=np.divide(e[:,PX:PZ+1],e[:,M,None],out=np.full((len(e),3),np.nan),where=valid[:,None])
        center=domain.center(self.ids,self.n);r=np.linalg.norm(center-domain.source,axis=1)
        usable=valid&((flags&SOURCE_INTERSECTION)==0)
        scale=np.divide(1.,4*np.pi*r*r,out=np.full(len(e),np.nan),where=usable)
        native_d=np.divide(e[:,DV],e[:,V],out=np.full(len(e),np.nan),where=valid)
        return dict(n=np.int64(self.n),ids=self.ids,center_cm=center,width_cm=domain.width(self.n),
                    total_moments=self.all,eligible_moments=e,native_count=self.count,
                    eligible_count=self.eligible_count,native_min_level=self.min_level,native_flag_or=self.native_or,
                    native_eligible_min=np.where(valid[:,None],self.low,np.nan),
                    native_eligible_max=np.where(valid[:,None],self.high,np.nan),
                    coarse_flags=flags,eligible_filling_fraction=filling,clumping_nH=clump,
                    velocity_dispersion_km_s=disp,temperature_K=T,nH_cm3=nh,velocity_cm_s=v,
                    center_dilution_cm2_inv=scale,native_volume_mean_dilution_cm2_inv=native_d,
                    eligible_for_coarse_trial=usable)
    def summary(self,domain):
        flags,_,clump,disp,ratio=self.diagnostics(domain)
        u=(self.eligible_count>0)&((flags&SOURCE_INTERSECTION)==0)
        return dict(n=self.n,bins=len(self.ids),native_cells=int(self.count.sum()),eligible_native_cells=int(self.eligible_count.sum()),
             all_moments=self.all.sum(axis=0).tolist(),eligible_moments=self.eligible.sum(axis=0).tolist(),
             coarse_trial_bins=int(u.sum()),coarse_trial_native_cells=int(self.eligible_count[u].sum()),
             coarse_trial_mass_g=float(self.eligible[u,M].sum()),coarse_trial_volume_cm3=float(self.eligible[u,V].sum()),
             source_excluded_eligible_mass_g=float(self.eligible[~u,M].sum()),
             source_excluded_eligible_native_cells=int(self.eligible_count[~u].sum()),
             heterogeneous_bins=int(np.count_nonzero(flags&HETEROGENEOUS)),partial_fill_bins=int(np.count_nonzero(flags&PARTIAL_FILL)),
             max_clumping=float(clump.max()),max_velocity_dispersion_km_s=float(disp.max()),
             max_native_spread=ratio.max(axis=0).tolist())
    def save(self,path,domain):
        target=Path(path);require(not target.exists(),'refuse overwrite bin product')
        tmp=target.with_suffix('.tmp')
        with tmp.open('xb') as f:np.savez(f,**self.product(domain))
        tmp.rename(target)
        return digest(target)

def dense(n):return Bins(n,np.arange(n**3,dtype=np.int64))

def children(parent):
    ij=coords(parent.ids,parent.n)
    offsets=np.array(list(np.ndindex(2,2,2)))
    return Bins(parent.n*2,np.sort(flatten((2*ij[:,None,:]+offsets).reshape(-1,3),parent.n*2)))

def verify_children(parent,child,domain):
    child.validate(domain)
    reduced=child.merge_into(Bins(parent.n,parent.ids))
    for name in ('count','eligible_count','min_level','native_or','low','high'):
        require(np.array_equal(getattr(parent,name),getattr(reduced,name)),'adaptive '+name+' closure')
    for name in ('all','eligible'):
        a,b=getattr(parent,name),getattr(reduced,name)
        scale=np.maximum(np.abs(a),np.abs(b))
        # Cancellation-sensitive momentum: bound by sum of |m v| <= sqrt(M * m v²).
        scale[:,PX:PZ+1]=np.sqrt(a[:,M]*a[:,V2])[:,None]
        require(np.all(np.abs(a-b)<=2e-10*scale),'adaptive moment closure')

def select_splits(b,domain,*,max_n,budget_remaining):
    flags,_,clump,disp,ratio=b.diagnostics(domain)
    # n=64 is one level below the 128 root. Never split coarser native leaves.
    level=int(math.log2(b.n//128)) if b.n>=128 else -1
    want=(b.eligible_count>0)&((flags&(SOURCE_INTERSECTION|HETEROGENEOUS|PARTIAL_FILL))!=0)
    possible=want&(b.count>1)&(b.min_level>=level+1)&(b.n<max_n)
    idx=np.flatnonzero(possible);nb=min(len(idx),max(0,budget_remaining//7))
    # Boundary refinement takes precedence, then most candidate mass; stable ID tie break.
    order=np.lexsort((b.ids[idx],-b.eligible[idx,M],-((flags[idx]&SOURCE_INTERSECTION)!=0).astype(int)))
    split=np.zeros(len(b.ids),bool);split[idx[order[:nb]]]=True
    return split,dict(requested=int(want.sum()),possible=int(possible.sum()),split=int(split.sum()),
                      unresolved=int((want&~split).sum()),budget_limited=int(len(idx)-nb))
