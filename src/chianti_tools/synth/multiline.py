"""Reusable, instance-local CIE atomic data and sparse coefficient lattices.

No persistent global population cache or modification of the M10/M11.7 solver.
Temperature nodes span each line's support; density nodes are anchored at
log10(ne)=0. Only occupied corners are solved. Cache limits fail explicitly.
"""
from dataclasses import dataclass
from pathlib import Path
import hashlib
import math
import numpy as np
from .. import cie, emissivity, io, solver
from .model import Composition, _log_grid, _normalized_stages
from .phases import MultiphaseCIE, SelectedEmission, _fields, _selection
from .emission import _bracket


@dataclass(frozen=True)
class LineSpec:
    """A vacuum-wavelength CEL target and optional level truncation."""
    ion: str
    wavelength: float
    nlevels: int | None = None
    max_delta: float = 1.


class _AtomicContext:
    def __init__(self, root, ioneq_path):
        self.root=io._require_root(root).resolve()
        self.table=cie.read_ioneq(root=self.root,path=ioneq_path)
        self.grid=_log_grid(self.table).copy()
        self._ions={}; self._stages={}; self._hashes={}

    def ion_data(self,name,levels):
        key=(name,levels)
        if key not in self._ions:
            self._ions[key]=emissivity._load_ion_data_for_emissivity(name,nlevels=levels,root=self.root)
        return self._ions[key]

    def stages(self,z):
        if z not in self._stages:
            self._stages[z]=_normalized_stages(self.table,z)
        return self._stages[z]

    def digest(self,path):
        p=Path(path).resolve()
        if p not in self._hashes:
            self._hashes[p]=hashlib.sha256(p.read_bytes()).hexdigest()
        return self._hashes[p]


class _CoefficientGroup:
    """One ion/level set/support lattice; solve all transitions at each node."""
    def __init__(self, context, evaluators, nlevels, step_t, step_n, limit, solver, method):
        self.evaluators=evaluators
        ev=evaluators[0]
        self.data=context.ion_data(ev.provenance['ion'],nlevels)
        self.nlevels=ev.provenance['nlevels_used']; self.solver=solver
        self.pairs=[(x.provenance['lower_level'],x.provenance['upper_level']) for x in evaluators]
        lo,hi=np.log10(ev.temperature_bounds)
        span=(hi-lo)/step_t if method=='grid' else 0.
        if not np.isfinite(span) or span>limit-1:
            raise ValueError('Temperature lattice exceeds max_grid_points; increase step or limit')
        count=math.ceil(span)+1
        self.x=np.linspace(lo,hi,count); self.temperature_nodes=10.**self.x
        self.temperature_nodes[0]=ev.temperature_bounds[0]
        if count>1: self.temperature_nodes[-1]=ev.temperature_bounds[1]
        self.step_n=step_n; self.limit=limit
        self.cache={}; self.solves=0; self.hits=0

    def solve(self,t,n):
        elj,omij,aij=self.data
        p=emissivity.calc_populations(float(t),float(n),elj,omij,aij,nlevels=self.nlevels,pop_solver=self.solver)
        result=np.array([emissivity._emissivity_from_pop(p,n,list(pair),elj,aij) for pair in self.pairs])
        if not np.isfinite(result).all() or np.any(result<0):
            raise ValueError('Invalid atomic coefficient')
        self.solves+=1
        return result

    def evaluate(self,t,n,method):
        if not len(t): return np.empty((0,len(self.pairs)))
        if method=='direct': return np.array([self.solve(a,b) for a,b in zip(t,n)])
        i,j,a=_bracket(self.x,np.log10(t))
        # Integer lattice in log density, independent of chunk extrema. Keep
        # indices representable and reject pathological requested steps.
        y=np.log10(n)/self.step_n
        if not np.isfinite(y).all() or np.any(np.abs(y)>2**50):
            raise ValueError('Density lattice index out of range')
        k=np.floor(y).astype(np.int64); l=k+1; b=np.clip(y-k,0,1)
        # Pack signed density indices with the bounded temperature index.
        # 1-D integer unique is much faster than sorting 2-D coordinate rows.
        stride=len(self.x)
        if np.any(np.abs(k)>((2**63-1)//stride-2)):
            raise ValueError('Packed coefficient index out of range')
        packed=np.concatenate([kk*stride+ii for ii,kk in ((i,k),(j,k),(i,l),(j,l))])
        nodes,inverse=np.unique(packed,return_inverse=True)
        keys=nodes.tolist()
        missing=[key for key in keys if key not in self.cache]
        if len(self.cache)+len(missing)>self.limit:
            raise ValueError('Occupied coefficient nodes exceed max_grid_points; increase limit or grid steps')
        self.hits+=len(keys)-len(missing)
        for key in missing:
            v,u=divmod(key,stride)
            with np.errstate(over='ignore',under='ignore',invalid='ignore'):
                density=10.**np.float64(v*self.step_n)
            if not np.isfinite(density) or density<=0:
                raise ValueError('Density interpolation node is not representable')
            self.cache[key]=self.solve(self.temperature_nodes[u],density)
        vals=np.array([self.cache[key] for key in keys])[inverse].reshape(4,len(t),len(self.pairs))
        w=np.stack(((1-a)*(1-b),a*(1-b),(1-a)*b,a*b))[:,:,None]
        out=np.sum(w*vals,axis=0)
        positive=np.all(vals>0,axis=0)
        # Same mixed log/linear interpolation as M10; no log(0).
        if np.any(positive):
            logs=np.log(vals,where=vals>0,out=np.zeros_like(vals))
            out[positive]=np.exp(np.sum(w*logs,axis=0)[positive])
        return out


class MultiLineCIE:
    """Evaluate ordered CEL targets in one leaf-chunk pass.

    Uses per-line support/status and a shared charge grid. Compatible model
    temperatures share n_e; same-ion/level/support targets share population
    solves. The sparse coefficient lattice is fixed for the evaluator's
    lifetime. Create a new evaluator if atomic files, abundance mixture,
    solver or settings change. Not thread-safe; no implicit extrapolation.
    `max_grid_points` bounds occupied nodes per ion/level/support group.
    `method='direct'` is the shared exact reference without grid caching.
    """
    def __init__(self,composition,lines,*,root=None,ioneq_path=None,pop_solver=None,
                 method='grid',logt_step=.0125,logne_step=.125,max_grid_points=100000,**selection):
        if not isinstance(composition,Composition): raise TypeError('Expected Composition')
        if method not in ('grid','direct'): raise ValueError('Expected grid or direct')
        if any(not np.isfinite(x) or x<=0 for x in (logt_step,logne_step)):
            raise ValueError('Grid steps must be finite and positive')
        if isinstance(max_grid_points,(bool,np.bool_)) or not isinstance(max_grid_points,(int,np.integer)) or max_grid_points<1:
            raise ValueError('max_grid_points must be a positive integer')
        self.lines=tuple(lines)
        if not self.lines or any(not isinstance(s,LineSpec) for s in self.lines):
            raise ValueError('Supply one or more LineSpec targets')
        self._context=_AtomicContext(root,ioneq_path); self.composition=composition; self.method=method
        requested_solver=pop_solver
        pop_solver=solver._normalize_population_solver(pop_solver)
        self._ev=[]; self._groups=[]; groups={}; self._plasma_evaluations=0
        seen=set()
        for i,s in enumerate(self.lines):
            ev=MultiphaseCIE(composition,s.ion,s.wavelength,root=self._context.root,
                pop_solver=pop_solver,method=method,logt_step=logt_step,logne_step=logne_step,
                max_grid_points=max_grid_points,nlevels=s.nlevels,max_delta=s.max_delta,
                _atomic_context=self._context,**selection)
            name=ev.provenance['ion']; actual=ev.provenance['nlevels_used']
            key=(name,ev.provenance['lower_level'],ev.provenance['upper_level'],actual)
            if key in seen: raise ValueError('Duplicate matched transition and level count')
            seen.add(key)
            z,stage,element=cie.ion_to_z_stage(name)
            directory=io.ion_path(self._context.root,element,stage)
            for ext,label in (('elvlc','levels'),('wgfa','radiative')):
                p=directory/f'{io.ion_basename(element,stage)}.{ext}'
                ev.provenance[label+'_sha256']=self._context.digest(p)
            ev.provenance.update(cache_model='sparse-fixed-lattice-v1' if method=='grid' else 'shared-direct-v1',density_log_origin=0.,
                temperature_log_bounds=list(map(float,np.log10(ev.temperature_bounds))),
                requested_pop_solver=requested_solver,
                coefficient_node_limit=int(max_grid_points))
            self._ev.append(ev)
            groups.setdefault((name,s.nlevels,ev.temperature_bounds),[]).append(i)
        self._mass_per_hydrogen=composition.mass_per_hydrogen
        self._charge=np.zeros_like(self._context.grid)
        for z,ab in composition.abundances.items():
            if ab: self._charge+=ab*(np.arange(z+1)@self._context.stages(z))
        for (_,nlevels,_),indices in groups.items():
            group=_CoefficientGroup(self._context,[self._ev[i] for i in indices],nlevels,
                        logt_step,logne_step,max_grid_points,pop_solver,method)
            self._groups.append((indices,group))

    @property
    def temperature_bounds(self):
        """Ordered numerical support intervals (K), one per line."""
        return tuple(ev.temperature_bounds for ev in self._ev)

    def provenance_for(self,cells):
        """Per-line provenance with the M11.7 composition guard."""
        return tuple(ev.provenance_for(cells) for ev in self._ev)

    def cache_info(self):
        """Report actual loads, plasma evaluations, solves and occupied nodes."""
        return dict(equilibrium_loads=1,atomic_data_loads=len(self._context._ions),
            normalized_elements=len(self._context._stages),plasma_evaluations=self._plasma_evaluations,
            population_solves=sum(g.solves for _,g in self._groups),
            cached_nodes=sum(len(g.cache) for _,g in self._groups),
            cache_hits=sum(g.hits for _,g in self._groups),
            groups=[dict(lines=ids,population_solves=g.solves,cached_nodes=len(g.cache),cache_hits=g.hits) for ids,g in self._groups])

    def __call__(self,c):
        t,_,_,_,xyz=_fields(c)
        provenance=self.provenance_for(c)
        ev=self._ev[0]
        selected=_selection(c,xyz,ev.predicate,ev.sink_radius_pc,ev.sink_center_pc,ev.region)
        states={}; results=[None]*len(self.lines)
        for indices,group in self._groups:
            ev=self._ev[indices[0]]; lo,hi=ev.temperature_bounds
            key=ev.temperature_bounds
            if key not in states:
                below=selected&(t<lo); above=selected&(t>hi); ok=selected&~(below|above)
                if ev.bounds=='raise' and np.any(below|above): raise ValueError('Selected temperatures outside CIE line support')
                status=np.zeros(t.shape,np.uint8); status[ok]=1
                status[below]=4 if ev.bounds=='clip' else 2; status[above]=5 if ev.bounds=='clip' else 3
                known=np.isin(status,[1,4,5]); model_t=np.full(t.shape,np.nan); model_t[known]=np.clip(t[known],lo,hi)
                lt=np.log10(model_t[known]); nh=c.mass_density[known]/self._mass_per_hydrogen
                ne=nh*np.interp(lt,self._context.grid,self._charge)
                states[key]=(status,known,model_t,lt,nh,ne,{})
                self._plasma_evaluations+=1
            status,known,mt,lt,nh,ne,ions=states[key]
            z,stage,_=cie.ion_to_z_stage(ev.ion)
            if (z,stage) not in ions:
                ions[z,stage]=nh*self.composition.abundance(z)*np.interp(lt,self._context.grid,self._context.stages(z)[stage-1])
            ni=ions[z,stage]; active=(ne>0)&(ni>0)
            coeff=group.evaluate(mt[known][active],ne[active],self.method)
            for column,idx in enumerate(indices):
                out=np.full(t.shape,np.nan); val=np.zeros(len(ne))
                val[active]=ne[active]*ni[active]*coeff[:,column]; out[known]=val
                results[idx]=SelectedEmission(c,out,status,mt,provenance[idx])
        return tuple(results)
