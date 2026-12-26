"""M12.9.3 fixed-temperature direct-source PIE on Cartesian leaf meshes.

Long characteristics to leaf centers; global Jacobi opacity/population
iteration. MPI distributes target rays and equilibrium batches, exchanging
packed fractions, not full spectral cubes per iteration. Geometry and
populations are replicated; no claim of global volume-photon conservation
or domain-decomposed production scaling. No diffuse field or thermal update.
"""
from dataclasses import dataclass
from typing import Optional
import hashlib
import json
import os
import operator
from pathlib import Path
import tempfile
import numpy as np
from .amr_geometry import LeafMesh, LeafIndex, _readonly
from .amr_rays import Ray, trace_ray
from .amr_spectral import FixedIonicState, direct_spectrum
from .energy import GroupedSED, EnergyGrid
from .state import PlasmaState, RadiationField
from .electron_rates import ElectronRateTable
from .equilibrium import solve_equilibrium
from .coupled import solve_coupled_equilibrium, reaction_residual
from .radial_opacity import PreparedIonicOpacity
from .radial_branches import PreparedBranchRadial
from .bhw_bound_free import PreparedBoundFreeBranches
from .charge_exchange import ChargeExchangeFits

SCHEMA = "M12.9.3-center-rays-v1"
_CX_SHA = "b239065f0d1d974471806fd0c2b22b9164df3b2aefd6bbbbe97e8ec3f18fd69b"

class PIEConvergenceError(RuntimeError):
    pass


class _Serial:
    rank=0
    size=1
    def allgather(self,x): return [x]
    def bcast(self,x,root=0): return x


def _collect(comm,fn):
    """All ranks reach error exchange even when a local ray/solver fails."""
    try:
        value=fn(); error=None
    except Exception as exc:
        value=None; error=f'{type(exc).__name__}: {exc}'
    errors=comm.allgather(error)
    if any(e is not None for e in errors):
        raise RuntimeError('collective PIE failure: '+ '; '.join(f'rank {i}: {e}' for i,e in enumerate(errors) if e))
    return value


def _hash_arrays(*items):
    h=hashlib.sha256()
    for item in items:
        if isinstance(item,np.ndarray):
            a=np.ascontiguousarray(item)
            h.update(str((a.dtype.str,a.shape)).encode());h.update(a.tobytes())
        else:
            h.update(json.dumps(item,sort_keys=True,separators=(',',':')).encode())
        h.update(b'\0')
    return h.hexdigest()


def _integer(x,name,minimum=1):
    if isinstance(x,(bool,np.bool_)): raise ValueError(name)
    n=operator.index(x)
    if n<minimum: raise ValueError(name)
    return n


@dataclass(frozen=True)
class PIEIteration:
    step: int
    max_fraction_change: float
    max_reaction_residual: float
    max_ray_photon_closure: float
    max_ray_energy_closure: float


@dataclass(frozen=True,eq=False)
class AMRPIEResult:
    fixed_state: FixedIonicState
    electron_density_cm3: np.ndarray
    field: Optional[RadiationField]
    optical_depth: Optional[np.ndarray]
    reaction_residual: np.ndarray
    history: tuple
    input_sha256: str
    rank_count: int
    rank_owned_cells: tuple
    total_ray_segments: int
    scope: str
    physics: dict


def _checkpoint(path,signature,f,history):
    path=Path(path)
    if not path.parent.is_dir(): raise ValueError('checkpoint parent must exist')
    fd,temp=tempfile.mkstemp(prefix=path.name+'.',suffix='.tmp',dir=path.parent)
    try:
        with os.fdopen(fd,'wb') as stream:
            hist=json.dumps([vars(x) for x in history],sort_keys=True)
            np.savez_compressed(stream,signature=np.array(signature),fractions=f,
                history=np.array(hist),payload_sha256=np.array(_hash_arrays(f,hist)))
            stream.flush();os.fsync(stream.fileno())
        os.replace(temp,path)
    finally:
        if os.path.exists(temp):os.unlink(temp)


def solve_amr_pie(mesh, initial, rates, prepared, source, origin_cm, *,
                  comm=None, tolerance=1e-7, damping=.6,max_iterations=256,
                  batch_size=128,threads=1,library=None, enable_secondary=False,
                  charge_exchange=None,cx_outside='raise',cx_invalid='raise',
                  assume_single_ionization=False,checkpoint=None,resume=False,
                  max_field_bytes=512*1024**2,max_ray_segments=5_000_000,
                  ray_backend='reference',ray_cache_dir=None,max_ray_cache_bytes=256*1024**2,
                  return_field=True,max_fused_workspace_bytes=256*1024**2):
    """Self-consistent fixed-state temperature with direct attenuated flux.

    PreparedBranchRadial reuses accepted subshell branching and FS10 optional
    feedback. PreparedIonicOpacity alone is allowed for H, or explicitly
    approximate adjacent-only multi-element ionization. Vacuum (nH=0) has
    zero opacity/electrons; its input placeholder fractions are retained.
    Unsupported material is rejected, never replaced with transparency.
    The final returned iterate is checked with its own recomputed field.
    MPI uses cyclic target ownership with replicated geometry/packed state.
    Checkpoint holds the next iterate, rank-independent; max_iterations is
    an absolute iteration budget. A failed finite iteration budget raises.
    Optional ray_backend='native_dyadic' uses a complete power-of-two cubical
    locator (side <=64), interior source, exact sparse opacity and rank-local
    reusable CSR rays. ray_cache_dir enables checksummed disk reuse. This
    retains the existing replicated final field budget; it is not a native
    domain-decomposed state solver.
    """
    fused_backend=ray_backend in ('native_fused','native_fused_bvh')
    comm=_Serial() if comm is None else comm
    def validate():
        if not isinstance(mesh,LeafMesh) or not isinstance(initial,FixedIonicState) or initial.mesh is not mesh:
            raise ValueError('mesh and aligned FixedIonicState required')
        if not isinstance(rates,ElectronRateTable) or not isinstance(source,GroupedSED):
            raise TypeError('ElectronRateTable and GroupedSED required')
        s=initial.plasma;layout=s.layout
        # Revalidate immutable scientific inputs at the API boundary.
        s=PlasmaState(layout,s.temperature_K,s.hydrogen_density_cm3,s.abundance_per_H,s.fractions,s.temperature_origin)
        if not np.all(initial.supported):raise ValueError('unsupported material: complete fixed input state required')
        if isinstance(prepared,(PreparedBranchRadial,PreparedBoundFreeBranches)):
            if isinstance(prepared,PreparedBoundFreeBranches) and (enable_secondary or charge_exchange is not None):
                raise ValueError("bound-free-only preparation excludes secondary and CX feedback")
            op=prepared.energy.opacity; branches=prepared.branches; bands=prepared.energy.bands
        elif isinstance(prepared,PreparedIonicOpacity):
            op=prepared;branches=bands=None
            if layout.atomic_numbers!=(1,) and assume_single_ionization is not True:
                raise ValueError('multi-element adjacent-only requires explicit approximation')
            if enable_secondary or charge_exchange is not None:
                raise ValueError('select accepted branch preparation for CX/secondary')
        else: raise TypeError('prepared opacity or prepared branch radial required')
        if op.layout!=layout or rates.layout!=layout or not np.array_equal(op.grid.edges_eV,source.grid.edges_eV):
            raise ValueError('layout or energy grid mismatch')
        if charge_exchange is not None and (not isinstance(charge_exchange,ChargeExchangeFits) or charge_exchange.sha256!=_CX_SHA):
            raise ValueError('accepted CHXDAT identity required')
        if not 1e-9<=tolerance<=1e-5 or not 0<damping<=1:
            raise ValueError('invalid convergence controls')
        for val,name in ((max_iterations,'max_iterations'),(batch_size,'batch_size'),(threads,'threads'),
                         (max_field_bytes,'max_field_bytes'),(max_ray_segments,'max_ray_segments')):
            _integer(val,name)
        if ray_backend not in ('reference','native_dyadic','native_fused','native_fused_bvh') or (ray_cache_dir is not None and ray_backend not in ('native_dyadic','native_fused')):
            raise ValueError('invalid ray backend/cache policy')
        _integer(max_ray_cache_bytes,'max_ray_cache_bytes')
        _integer(max_fused_workspace_bytes,'max_fused_workspace_bytes')
        if not isinstance(return_field,bool) or (not fused_backend and not return_field):raise ValueError('rates-only result requires fused backend')
        if fused_backend and (enable_secondary or charge_exchange is not None):raise ValueError('fused direct rates exclude secondary/CX feedback; select reference')
        if cx_outside not in ('raise','zero') or cx_invalid not in ('raise','zero'): raise ValueError('bad CX policy')
        o=np.asarray(origin_cm,float)
        if o.shape!=(3,) or not np.isfinite(o).all():raise ValueError('finite source xyz required')
        n=mesh.nleaf;g=len(source.photon_rate_s)
        if 8*n*((3*g if return_field else 0)+3*layout.nstages+4)>max_field_bytes:
            raise ValueError('replicated output/packed-state array budget exceeded')
        if np.any(np.all(mesh.centers_cm==o,axis=1)):
            raise ValueError('point source coincides with target center; explicit inner geometry required')
        if resume and checkpoint is None:raise ValueError('resume requires checkpoint')
        if checkpoint is not None and not resume and Path(checkpoint).exists():
            raise ValueError('fresh checkpoint path required (or resume)')
        sigma=op.sigma_cm2
        src=GroupedSED(EnergyGrid(source.grid.edges_eV),source.luminosity_erg_s,source.photon_rate_s)
        # Charge and opacity use the same packed layout and abundance.
        abundance=np.repeat(s.abundance_per_H,np.diff(layout.offsets))
        charge=np.concatenate([np.arange(z+1,dtype=float) for z in layout.atomic_numbers])*abundance
        physics=dict(opacity_model=op.model,atomic_sha256=dict(op.source_sha256),
            electron_rates=rates.provenance,temperature_origin=s.temperature_origin,
            auger_sha256=None if branches is None else branches.auger_sha256,
            missing_auger_single=[] if branches is None else [list(k) for k in branches.missing_shells],
            secondary=bool(enable_secondary),secondary_mode=(prepared.energy.mode if enable_secondary else None),
            secondary_provenance=(dict(prepared.energy.provenance) if enable_secondary else None),
            cx_sha256=None if charge_exchange is None else charge_exchange.sha256,
            cx_outside=cx_outside,cx_invalid=cx_invalid,
            adjacent_only=(branches is None),approximate_multi_element=bool(branches is None and layout.atomic_numbers!=(1,)))
        if ray_backend=='native_dyadic':
            # Backend-specific identity; rank count and threads intentionally
            # excluded. Existing reference checkpoint identities unchanged.
            physics['ray_backend']='M12.10.7-native-dyadic-v1'
        elif fused_backend:physics['ray_backend']='M12.10.7a-'+ray_backend+'-v1'
        signature=_hash_arrays(SCHEMA,mesh.geometry_sha256,s.temperature_K,s.hydrogen_density_cm3,s.abundance_per_H,
            s.fractions,layout.atomic_numbers,o,src.grid.edges_eV,src.photon_rate_s,src.luminosity_erg_s,sigma,
            rates.temperature_K,rates.collisional_cm3_s,rates.rr_cm3_s,rates.dr_cm3_s,
            rates.total_recombination_cm3_s,physics,float(tolerance),float(damping),
            None if branches is None else branches.adjacent_sigma_cm2,
            None if branches is None else branches.jump_sigma_cm2,
            None if branches is None else branches.upward_jumps)
        # Reject unsupported rate-domain temperatures before iteration.
        if fused_backend:
            active_t=s.temperature_K[s.hydrogen_density_cm3>0]
            if np.any(active_t<rates.temperature_K[0]) or np.any(active_t>rates.temperature_K[-1]):raise ValueError('temperature outside rate table')
        else:rates.evaluate_balance(s.temperature_K[s.hydrogen_density_cm3>0]) if np.any(s.hydrogen_density_cm3>0) else None
        return s,op,branches,bands,sigma,src,o,abundance,charge,physics,signature
    s,op,branches,bands,sigma,source,o,abundance,charge,physics,signature=_collect(comm,validate)
    if len(set(comm.allgather(signature)))!=1:raise ValueError('rank input identities differ')
    n=mesh.nleaf;g=len(source.photon_rate_s);layout=s.layout
    owned=np.arange(comm.rank,n,comm.size,dtype=np.int64)
    def make_paths():
        if ray_backend in ('native_dyadic','native_fused'):
            from .amr_native import locator_for_mesh,build_ray_cache
            loc=locator_for_mesh(mesh)
            points=mesh.centers_cm[owned]
            cache=build_ray_cache(loc,mesh.domain_left_cm,mesh.domain_right_cm,o,points,n,
                library=library,threads=threads,cache_dir=ray_cache_dir,max_cache_bytes=max_ray_cache_bytes,max_segments=max_ray_segments)
            area=4*np.pi*np.sum((points-o)**2,axis=1)
            if not np.all(np.isfinite(area)&(area>0)):raise ValueError('invalid source dilution')
            return cache,area,cache.segments
        if ray_backend=='native_fused_bvh':
            from .amr_fused import NativeLeafIndex
            from .amr_native import RayCache,_ro
            native=NativeLeafIndex(LeafIndex(mesh),library=library,threads=threads)
            # Bounded batches of general finite rays; keep local compact CSR.
            offsets=[0];rows=[];lengths=[];areas=[]
            for start in range(0,len(owned),batch_size):
                target=mesh.centers_cm[owned[start:start+batch_size]]-o
                radius=np.linalg.norm(target,axis=1)
                paths=native.trace_many([Ray(o,d,r) for d,r in zip(target,radius)],max_segments=max_ray_segments,max_bytes=max_ray_cache_bytes)
                areas.extend(4*np.pi*radius**2)
                for p in paths:
                    offsets.append(offsets[-1]+len(p.rows))
                    if offsets[-1]>max_ray_segments or 8*len(offsets)+12*offsets[-1]>max_ray_cache_bytes:raise ValueError('general ray CSR budget')
                    rows.append(p.rows.astype(np.int32));lengths.append(p.length_cm)
            rr=np.concatenate(rows) if rows else np.empty(0,np.int32)
            ds=np.concatenate(lengths) if lengths else np.empty(0)
            cache=RayCache('native-fused-bvh',n,_ro(np.array(offsets,np.int64)),_ro(rr),_ro(ds),0.)
            return cache,np.array(areas),cache.segments
        index=LeafIndex(mesh);paths=[];count=0;areas=[]
        for i in owned:
            d=mesh.centers_cm[i]-o;r=float(np.linalg.norm(d));area=4*np.pi*r*r
            if not np.isfinite(area) or area<=0:raise ValueError('invalid source dilution')
            p=trace_ray(index,Ray(o,d,r));count+=len(p.rows)
            if count>max_ray_segments:raise ValueError('local ray segment budget exceeded')
            paths.append(p);areas.append(area)
        return paths,np.array(areas),count
    paths,areas,count=_collect(comm,make_paths)
    rank_counts=tuple(comm.allgather(len(owned)));total_segments=sum(comm.allgather(count))
    if ray_backend=='native_dyadic':
        from .amr_native import SparseOpacity,iter_transport
        sparse=_collect(comm,lambda:SparseOpacity.from_dense(sigma))
    if fused_backend:
        from .amr_fused import FusedTransport,PreparedBalance,PreparedResidual
        jump_keys=() if branches is None else branches.upward_jumps
        branch_sigma=sigma if branches is None else np.concatenate((branches.adjacent_sigma_cm2,branches.jump_sigma_cm2))
        workspace=_collect(comm,lambda:FusedTransport(paths,sigma,branch_sigma,source,areas,library=library,threads=threads,batch_size=batch_size,max_bytes=max_fused_workspace_bytes))
        balance=_collect(comm,lambda:PreparedBalance(rates,library=library,threads=threads))
        residual_kernel=_collect(comm,lambda:PreparedResidual(layout,jump_keys,library=library,threads=threads))
    def load():
        if not resume:return s.fractions.copy(),[]
        with np.load(checkpoint,allow_pickle=False) as d:
            if str(d['signature'])!=signature:raise ValueError('checkpoint input identity mismatch')
            f=d['fractions'];raw_hist=str(d['history'])
            if str(d['payload_sha256'])!=_hash_arrays(f,raw_hist):raise ValueError('checkpoint payload checksum mismatch')
            hist=[PIEIteration(**v) for v in json.loads(raw_hist)]
        if [x.step for x in hist]!=list(range(1,len(hist)+1)):
            raise ValueError('checkpoint history invalid')
        f=PlasmaState(layout,s.temperature_K,s.hydrogen_density_cm3,s.abundance_per_H,f,s.temperature_origin).fractions.copy()
        return f,hist
    restored=_collect(comm,lambda: load() if comm.rank==0 else None)
    f,history=comm.bcast(restored,root=0)

    def fused_step(f):
        density=(s.hydrogen_density_cm3[:,None]*abundance)*f
        ne=s.hydrogen_density_cm3*np.sum(f*charge,axis=1)
        candidate=f[owned].copy();res=np.zeros(len(owned));qerr=lerr=0.
        for sl,rate,err,_ in workspace.iter_batches(density):
            qerr=max(qerr,float(err[:,0].max(initial=0)));lerr=max(lerr,float(err[:,1].max(initial=0)))
            loc=np.arange(sl.start,sl.stop);loc=loc[s.hydrogen_density_cm3[owned[loc]]>0]
            if not len(loc):continue
            rows=owned[loc];T=s.temperature_K[rows];nh=s.hydrogen_density_cm3[rows]
            c,a=balance.evaluate_balance(T)
            photo=rate[loc-sl.start,:layout.nstages];j=rate[loc-sl.start,layout.nstages:]
            eq=solve_equilibrium(layout,T,nh,s.abundance_per_H,c,a,photoionization_s=photo,
                upward_jumps=jump_keys,jump_rates_s=j if jump_keys else None,tolerance=1e-13,threads=threads,library=library)
            candidate[loc]=eq.state.fractions
            res[loc]=residual_kernel.evaluate(f[rows],ne[rows],c,a,photo,j)
        delta=float(np.max(np.abs(candidate-f[owned])/np.maximum(np.maximum(candidate,f[owned]),1e-14),initial=0.))
        return candidate,res,None,None,None,delta,float(np.max(res,initial=0.)),qerr,lerr

    def final_fused_spectra(f):
        # Deliberately recompute only on converged output. Iterations never
        # allocate rank-wide spectral arrays. Rates-only result skips this.
        out=FusedTransport(paths,sigma,branch_sigma,source,areas,library=library,threads=threads,batch_size=batch_size,
                           spectra=True,max_bytes=max_fused_workspace_bytes)
        density=(s.hydrogen_density_cm3[:,None]*abundance)*f
        tau,q,L=(np.empty((len(owned),g)) for _ in range(3))
        for sl,_,_,sp in out.iter_batches(density):tau[sl],q[sl],L[sl]=sp
        return q,L,tau

    def local_step(f):
        density=(s.hydrogen_density_cm3[:,None]*abundance)*f
        ne=s.hydrogen_density_cm3*np.sum(f*charge,axis=1)
        if not np.isfinite(density).all() or not np.isfinite(ne).all():raise ValueError('nonrepresentable ion density')
        tau=np.empty((len(owned),g))
        if ray_backend=='native_dyadic':
            for sl,_,depth in iter_transport(paths,density,sparse,threads=threads,library=library,batch_size=batch_size):
                tau[sl]=depth
        else:
            for j,p in enumerate(paths):
                column=p.length_cm@density[p.rows]
                tau[j]=column@sigma
        if not np.isfinite(tau).all() or np.any(tau<0):raise ValueError('invalid ray optical depth')
        # Both moments are attenuated consistently; log evaluation protects
        # representable escaping luminosity for very thick paths.
        def moment(incident):
            with np.errstate(under='ignore'):
                escaped=incident[None,:]*np.exp(-tau)
                thick=(tau>700)&(incident[None,:]>0)
                logs=np.log(incident,where=incident>0,out=np.zeros_like(incident))
                escaped[thick]=np.exp((logs[None,:]-tau)[thick])
                absorbed=incident[None,:]*(-np.expm1(-tau))
                scale=np.broadcast_to(incident,tau.shape)
                residual=np.divide(escaped,scale,out=np.zeros_like(tau),where=scale>0)+np.divide(absorbed,scale,out=np.zeros_like(tau),where=scale>0)-(scale>0)
                flux=escaped/areas[:,None]
            if not np.isfinite(flux).all():raise ValueError('invalid diluted flux')
            return flux,float(np.max(np.abs(residual),initial=0.))
        q,qerr=moment(source.photon_rate_s);L,lerr=moment(source.luminosity_erg_s)
        if max(qerr,lerr)>2e-12:raise ValueError('per-ray moment closure failed')
        candidate=f[owned].copy();res=np.zeros(len(owned))
        active=np.flatnonzero(s.hydrogen_density_cm3[owned]>0)
        # Existing nonlinear feedback stops on a batch maximum. Use
        # independent cell solves for secondary/CX so rank ownership
        # cannot change the inner stopping iteration.
        local_batch=1 if (enable_secondary or charge_exchange is not None) else batch_size
        for start in range(0,len(active),local_batch):
            loc=active[start:start+local_batch];rows=owned[loc];T=s.temperature_K[rows];nh=s.hydrogen_density_cm3[rows]
            st=PlasmaState(layout,T,nh,s.abundance_per_H,f[rows],s.temperature_origin)
            rf=RadiationField(source.grid.edges_eV,q[loc],L[loc])
            c,a=rates.evaluate_balance(T)
            keys=();cx=None
            if branches is None:
                photo=q[loc]@sigma.T;jumps=();j=np.empty((len(loc),0))
            else:
                photo,j=branches.rates(rf,threads=threads,library=library);jumps=branches.upward_jumps
                if charge_exchange is not None:
                    keys,cx,_=charge_exchange.evaluate(layout,T,outside=cx_outside,invalid=cx_invalid)
                    if not keys:cx=None
            if enable_secondary or charge_exchange is not None:
                eq=solve_coupled_equilibrium(rates,T,nh,s.abundance_per_H,branches,rf,
                    charge_exchange=charge_exchange,cx_outside=cx_outside,cx_invalid=cx_invalid,
                    primary_bands=bands if enable_secondary else None,deposition=bands.deposition if enable_secondary else None,
                    threads=threads,library=library,tolerance=min(1e-9,tolerance*.01)).equilibrium
                if enable_secondary:photo=photo+bands.feedback(st,bands.rates(rf)).frequencies_s
            else:
                eq=solve_equilibrium(layout,T,nh,s.abundance_per_H,c,a,photoionization_s=photo,
                    upward_jumps=jumps,jump_rates_s=j if jumps else None,
                    tolerance=1e-13,threads=threads,library=library)
            candidate[loc]=eq.state.fractions
            res[loc]=reaction_residual(st,ne[rows],c,a,photo,jumps,j,keys,cx)
            # Dark gas with zero electrons must still be on accepted CIE
            # branch. The fixed-point comparison below checks this directly.
        delta=float(np.max(np.abs(candidate-f[owned])/np.maximum(np.maximum(candidate,f[owned]),1e-14),initial=0.))
        return candidate,res,q,L,tau,delta,float(np.max(res,initial=0.)),qerr,lerr

    for step in range(len(history)+1,max_iterations+1):
        candidate,res,q,L,tau,delta,re,qerr,lerr=_collect(comm,lambda:fused_step(f) if fused_backend else local_step(f))
        metrics=np.max(np.asarray(comm.allgather((delta,re,qerr,lerr))),axis=0)
        history.append(PIEIteration(step,*map(float,metrics)))
        if max(metrics[:2])<=tolerance:
            if return_field:
                if fused_backend:q,L,tau=_collect(comm,lambda:final_fused_spectra(f))
                gathered=comm.allgather((owned,res,q,L,tau))
                R=np.empty(n);Q=np.empty((n,g));LL=np.empty_like(Q);TT=np.empty_like(Q)
                for ix,rr,qq,ll,tt in gathered:R[ix]=rr;Q[ix]=qq;LL[ix]=ll;TT[ix]=tt
                field=RadiationField(source.grid.edges_eV,Q,LL)
                depth=_readonly(TT)
            else:
                R=np.empty(n)
                for ix,rr in comm.allgather((owned,res)):R[ix]=rr
                field=depth=None
            current=PlasmaState(layout,s.temperature_K,s.hydrogen_density_cm3,s.abundance_per_H,f,s.temperature_origin)
            # Keep the last pre-convergence checkpoint as a restartable
            # previous iterate; the converged state is a separate result.
            return AMRPIEResult(FixedIonicState(mesh,current,mesh.ids),_readonly(s.hydrogen_density_cm3*np.sum(f*charge,axis=1)),
                field,depth,_readonly(R),tuple(history),signature,comm.size,rank_counts,total_segments,
                'direct center-ray quadrature; per-ray closure, not global volume photon closure'+('; rates-only result (no spectra)' if not return_field else ''),physics)
        # Allgather only packed population update, not spectra.
        for ix,fc in comm.allgather((owned,candidate)):
            f[ix]=(1-damping)*f[ix]+damping*fc
        # Validate without normalization/clipping (preserve charge-chain sums).
        PlasmaState(layout,s.temperature_K,s.hydrogen_density_cm3,s.abundance_per_H,f,s.temperature_origin)
        if checkpoint is not None:
            _collect(comm,lambda:_checkpoint(checkpoint,signature,f,history) if comm.rank==0 else None)
    raise PIEConvergenceError(f'PIE did not converge within {max_iterations} iterations; no accepted state returned')


@dataclass(frozen=True,eq=False)
class AngularEscape:
    escaped_photon_s: np.ndarray
    absorbed_photon_s: np.ndarray
    escaped_energy_erg_s: np.ndarray
    absorbed_energy_erg_s: np.ndarray
    photon_closure: np.ndarray
    energy_closure: np.ndarray
    direction_count: int
    rank_count: int


def audit_angular_escape(mesh,state,prepared,source,origin_cm,directions,weights,*,comm=None,threads=1):
    """Independent angular escape audit, not volume-deposition coupling.

    Caller-defined solid-angle fractions must sum to one. Each ray extends
    beyond the mesh and each carries only its assigned luminosity, using
    M12.9.2. Reduction is in deterministic direction order. This conserves
    the discrete angular luminosity but does not prove sky quadrature
    convergence or volume-integrated local ionization conservation.
    """
    comm=_Serial() if comm is None else comm
    def validate():
        if not isinstance(mesh,LeafMesh) or not isinstance(state,FixedIonicState) or state.mesh is not mesh or not np.all(state.supported):
            raise ValueError('complete aligned state required')
        op=prepared.energy.opacity if isinstance(prepared,(PreparedBranchRadial,PreparedBoundFreeBranches)) else prepared
        if not isinstance(op,PreparedIonicOpacity) or not isinstance(source,GroupedSED):
            raise TypeError('prepared opacity and grouped source required')
        d=np.asarray(directions,float);w=np.asarray(weights,float);o=np.asarray(origin_cm,float)
        if d.ndim!=2 or d.shape[1]!=3 or w.shape!=(len(d),) or not np.isfinite(d).all() or not np.isfinite(w).all() or np.any(w<=0) or not np.isclose(w.sum(),1,rtol=0,atol=2e-14):
            raise ValueError('finite directions and positive solid-angle weights summing to one required')
        if o.shape!=(3,) or not np.isfinite(o).all():raise ValueError('invalid source position')
        radius=float(np.linalg.norm(np.maximum(abs(mesh.domain_left_cm-o),abs(mesh.domain_right_cm-o))))
        stop=np.nextafter(radius,np.inf)
        if not np.isfinite(stop) or stop<=0:raise ValueError('invalid outer ray extent')
        signature=_hash_arrays(mesh.geometry_sha256,state.plasma.fractions,state.plasma.hydrogen_density_cm3,state.plasma.abundance_per_H,op.sigma_cm2,source.grid.edges_eV,source.photon_rate_s,source.luminosity_erg_s,o,d,w)
        return op,d,w,o,stop,signature
    op,d,w,o,stop,sig=_collect(comm,validate)
    if len(set(comm.allgather(sig)))!=1:raise ValueError('angular audit rank input identities differ')
    def run():
        index=LeafIndex(mesh);out=[]
        for i in range(comm.rank,len(d),comm.size):
            p=trace_ray(index,Ray(o,d[i],stop))
            r=direct_spectrum(p,state,op,source,backend='native',threads=threads,beam_fraction=w[i])
            out.append((i,r.escaped_photon_s,r.absorbed_photon_s.sum(axis=0),r.escaped_energy_erg_s,r.absorbed_energy_erg_s.sum(axis=0)))
        return out
    allrows=sorted([row for batch in comm.allgather(_collect(comm,run)) for row in batch],key=lambda x:x[0])
    if [row[0] for row in allrows]!=list(range(len(d))):raise RuntimeError('angular ray ownership mismatch')
    q,aq,L,aL=np.sum(np.asarray([row[1:] for row in allrows]),axis=0)
    def closure(x,y,initial):
        z=np.divide(x,initial,out=np.zeros_like(x),where=initial>0)+np.divide(y,initial,out=np.zeros_like(y),where=initial>0)-(initial>0)
        if not np.isfinite(z).all() or np.max(abs(z))>2e-12:raise ValueError('angular moment budget failed')
        return z
    return AngularEscape(*map(_readonly,(q,aq,L,aL,closure(q,aq,source.photon_rate_s),closure(L,aL,source.luminosity_erg_s))),len(d),comm.size)
