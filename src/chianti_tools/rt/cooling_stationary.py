"""Opt-in M12.5f.2 stationary and first-order metastable CEL models.

No population clipping, floors, or modification of original atomic records.
A unique reachable closed class is required; disconnected classes are not
assigned arbitrary weights. Radiative exclusion remains explicit.
"""
import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.csgraph import breadth_first_order, connected_components
from scipy.sparse.linalg import splu
from .cooling_compat import (CompatibleChiantiCooling, CompatibleChiantiCoolingTable,
    prepare_bound_cooling_model, _modern_levels, _modern_radiative, _diagnostic_scups, _auto_upper)

__all__=['stationary_level_populations','robust_level_cooling','MetastableCoolingModel','RobustChiantiCooling']


def stationary_level_populations(n,src,dst,rate,*,initial=0,return_method=False):
    """Solve a column-oriented rate network via an embedded jump chain.

    Eliminate transient states in the unique reachable closed class. Solve
    the anchored jump-chain balance, then undo departure-rate weighting.
    For large closed classes, first try a cycle-certified reversible log
    solution. Otherwise retain the anchored sparse solve and its fallback.
    Validate original event fluxes; no negative solution is clipped.
    """
    raw_src,raw_dst=np.asarray(src),np.asarray(dst)
    if not np.issubdtype(raw_src.dtype,np.number) or not np.issubdtype(raw_dst.dtype,np.number) or not np.isfinite(raw_src).all() or not np.isfinite(raw_dst).all() or np.any(raw_src!=np.floor(raw_src)) or np.any(raw_dst!=np.floor(raw_dst)):raise ValueError('invalid level index')
    src,dst,rate=raw_src.astype(int),raw_dst.astype(int),np.asarray(rate,float)
    if n<1 or not 0<=initial<n or src.shape!=dst.shape or src.shape!=rate.shape or src.ndim!=1 or np.any((src<0)|(src>=n)|(dst<0)|(dst>=n)) or not np.isfinite(rate).all() or np.any(rate<0):raise ValueError('invalid rate network')
    keep=(src!=dst)&(rate>0);src,dst,rate=src[keep],dst[keep],rate[keep]
    m=coo_matrix((rate,(dst,src)),shape=(n,n)).tocsc();m.eliminate_zeros()
    active=np.sort(breadth_first_order(m.T.tocsr(),initial,directed=True,return_predecessors=False));a=m[active,:][:,active]
    nc,labels=connected_components(a,directed=True,connection='strong');edges=a.tocoo();closed=np.ones(nc,bool);cross=labels[edges.row]!=labels[edges.col];closed[labels[edges.col[cross]]]=False
    if closed.sum()!=1:raise ValueError('multiple reachable closed stationary classes')
    ids=active[closed[labels]];a=m[ids,:][:,ids];p=np.zeros(n);method="absorbing"
    if len(ids)==1:p[ids[0]]=1.
    else:
        s=np.asarray(a.sum(axis=0)).ravel()
        if np.any(s<=0) or not np.isfinite(s).all():raise ValueError('invalid departure rate')
        # Large reversible networks can be nearly decomposable, so a small
        # sparse stationarity residual alone need not certify populations.
        # Certify reciprocal *aggregated* rates on every edge, not just a tree.
        if len(ids)>=128:
            candidate=_reversible_log_populations(a)
            if candidate is not None:
                p[ids]=candidate
                try:
                    _check_flux(p,src,dst,rate)
                except ValueError:
                    p[ids]=0.
                else:
                    return (p,"reversible_log") if return_method else p
        # Divide each sparse column directly, avoiding reciprocal overflow.
        jump=a.copy();jump.data/=np.repeat(s,np.diff(jump.indptr))
        # Prefer long-lived anchors, with alternatives for ill-conditioned cases.
        anchors=list(dict.fromkeys([int(np.searchsorted(ids,initial)) if initial in ids else 0, *np.argsort(s)[:min(8,len(s))]])); last=None
        for anchor in anchors:
            try:
                mask=np.arange(len(ids))!=anchor
                b=jump[mask,anchor].toarray().ravel();mat=eye(len(ids)-1,format='csc')-jump[mask,:][:,mask]
                lu=splu(mat);w=np.ones(len(ids));w[mask]=lu.solve(b)
                if not np.isfinite(w).all() or np.any(w<0):raise ValueError('negative or nonfinite embedded population')
                positive=w>0;logp=np.full(len(w),-np.inf);logp[positive]=np.log(w[positive])-np.log(s[positive]);v=np.exp(logp-np.max(logp));p[ids]=v/v.sum()
                _check_flux(p,src,dst,rate);method="sparse_jump";break
            except (ValueError,RuntimeError) as exc:last=exc
        else:
            # Positive state elimination (GTH-type) is a bounded fallback
            # for near-decomposable jump chains; it never subtracts a
            # near-unit transition probability to obtain a departure rate.
            if len(ids)>1500:raise ValueError(f'embedded stationary solve failed: {last}')
            p[ids]=_positive_elimination(a.toarray());method="positive_elimination"
    _check_flux(p,src,dst,rate)
    return (p,method) if return_method else p


def _reversible_log_populations(a):
    """Return a cycle-certified detailed-balance candidate or None.

    Input is the positive, aggregated column-oriented recurrent subgraph.
    No division of potentially extreme rates, no floor, no clipped population.
    The absolute log-flux mismatch is limited to 1e-12 on *every* edge;
    this is a roundoff-scale certificate, not an assumption of reversibility
    from reciprocal graph structure alone. Long-double accumulation reduces
    path error where supported; the certificate is required on all platforms.
    """
    a=a.tocsc(copy=True);a.sum_duplicates();a.sort_indices()
    b=a.T.tocsc();b.sort_indices()
    if (not np.array_equal(a.indptr,b.indptr) or
            not np.array_equal(a.indices,b.indices)):
        return None
    if not np.isfinite(a.data).all() or np.any(a.data<=0):
        return None
    delta=np.log(a.data.astype(np.longdouble))-np.log(b.data.astype(np.longdouble))
    n=a.shape[0]; logp=np.full(n,np.nan,dtype=np.longdouble);logp[0]=0
    queue=[0]
    for j in queue:
        for k in range(a.indptr[j],a.indptr[j+1]):
            i=a.indices[k]
            if np.isnan(logp[i]):
                logp[i]=logp[j]+delta[k];queue.append(i)
    if len(queue)!=n:return None
    src=np.repeat(np.arange(n),np.diff(a.indptr))
    if np.max(np.abs(logp[a.indices]-logp[src]-delta),initial=0)>1e-12:
        return None
    v=np.exp(logp-logp.max());p=np.asarray(v/v.sum(),dtype=float)
    # If conversion to binary64 loses a positive population, defer to the
    # historical general solver rather than certify a truncated solution.
    if not np.isfinite(p).all() or np.any(p<=0):return None
    return p/p.sum()


def _positive_elimination(a):
    """Column-oriented nonnegative state reduction, O(n^3), bounded by caller."""
    n=len(a);depart=np.zeros(n)
    for k in range(n-1,0,-1):
        s=a[:k,k].sum();depart[k]=s
        if not np.isfinite(s) or s<=0:raise ValueError('singular positive state elimination')
        a[:k,:k]+=np.outer(a[:k,k]/s,a[k,:k]);np.fill_diagonal(a[:k,:k],0.)
    # Work in log populations during back substitution to avoid overflow.
    from scipy.special import logsumexp
    logp=np.full(n,-np.inf);logp[0]=0.
    for k in range(1,n):
        row=a[k,:k];mask=row>0
        logp[k]=logsumexp(np.log(row[mask])+logp[:k][mask])-np.log(depart[k])
    v=np.exp(logp-np.max(logp));return v/v.sum()


def _check_flux(p,src,dst,rate):
    if not np.isfinite(p).all() or np.any(p<0) or abs(p.sum()-1)>1e-9:raise ValueError('invalid stationary level population')
    flux=p[src]*rate;gain=np.bincount(dst,weights=flux,minlength=len(p));loss=np.bincount(src,weights=flux,minlength=len(p))
    if np.max(abs(gain-loss))>1e-8*max(float(np.max(gain+loss)),1e-300):raise ValueError('level stationarity failed')
    # Stronger per-level flux check prevents a globally small residual from
    # concealing a large relative error in a weakly populated level.
    total=gain+loss
    if not np.isfinite(total).all():raise ValueError("nonfinite event flux")
    if np.any(abs(gain-loss)>1e-8*total+1e-300):raise ValueError('local level stationarity failed')


def robust_level_cooling(model,t,ne,*,return_method=False):
    """Return radiative and collisional coefficients and unclipped populations."""
    if not np.isfinite(ne) or ne<=0:raise ValueError('positive electron density required')
    u,d=model.coefficients([t]);u,d=u[0],d[0]
    src=np.r_[model.cl,model.cu,model.ru];dst=np.r_[model.cu,model.cl,model.rl];rate=np.r_[ne*u,ne*d,model.a]
    p,method=stationary_level_populations(model.n,src,dst,rate,return_method=True)
    rad=np.sum(p[model.ru]*model.a*model.rde)/ne;coll=np.sum((p[model.cl]*u-p[model.cu]*d)*model.de)
    if not np.isfinite([rad,coll]).all() or rad<0 or abs(rad-coll)>1e-7*max(rad,abs(coll),1e-300):raise ValueError('level energy closure failed')
    return (rad,coll,p,method) if return_method else (rad,coll,p)


class MetastableCoolingModel:
    """First-order stationary low-density limit for acyclic radiative networks.

    Radiative sinks are singleton closed classes. A cascade absorption matrix
    B maps every excited level onto these sinks. The reduced collision graph
    includes collisions out of sinks followed by instantaneous radiative
    cascades. If the reduced graph has multiple accessible closed classes,
    higher-order density effects may select a limit; reject rather than guess.
    """
    def __init__(self,model):
        self.model=model;n=model.n
        a=coo_matrix((model.a,(model.rl,model.ru)),shape=(n,n)).tocsc();a.eliminate_zeros();s=np.asarray(a.sum(axis=0)).ravel();self.sinks=np.flatnonzero(s==0)
        if 0 not in self.sinks:raise ValueError('ground not a radiative sink')
        # Acyclic networks only, including equal-energy edges: Kahn traversal
        # from sinks, then predecessors, ensures every cascade is resolved.
        b=np.zeros((n,len(self.sinks)));b[self.sinks,np.arange(len(self.sinks))]=1
        outgoing=np.diff(a.indptr).copy();rev=a.tocsr();queue=list(self.sinks);done=0
        while queue:
            i=queue.pop();done+=1
            for j in rev.indices[rev.indptr[i]:rev.indptr[i+1]]:
                outgoing[j]-=1
                if outgoing[j]==0:
                    k=slice(a.indptr[j],a.indptr[j+1]);b[j]=(a.data[k]/s[j])@b[a.indices[k]];queue.append(j)
        if done!=n or not np.allclose(b.sum(1),1,rtol=1e-12,atol=1e-14):raise ValueError('unresolved radiative cascade or cycle')
        # Drop only radiative sinks structurally unreachable from ground in
        # the union of ALL recorded collisions and positive radiative edges.
        # A sink accessible only after multiple collisions is NOT dropped.
        graph=coo_matrix((np.ones(2*len(model.cl)+np.count_nonzero(model.a>0)),
            (np.r_[model.cl,model.cu,model.ru[model.a>0]],np.r_[model.cu,model.cl,model.rl[model.a>0]])),shape=(n,n)).tocsr()
        active=breadth_first_order(graph,0,directed=True,return_predecessors=False)
        reachable=np.isin(self.sinks,active);self.unreachable_sinks=self.sinks[~reachable];self.sinks=self.sinks[reachable];b=b[:,reachable]
        if not np.allclose(b[active].sum(1),1,rtol=1e-12,atol=1e-14):raise ValueError('unresolved reachable radiative cascade')
        self.absorption=b;self.cascade_energy=model.energy-b@model.energy[self.sinks]
        if np.any(self.cascade_energy < -1e-12*max(float(np.max(abs(model.energy))),1e-300)):raise ValueError('negative cascade energy')
        # Independent recurrence avoids subtracting nearly equal energies.
        emitted=np.zeros(n); queue=list(np.flatnonzero(s==0));outgoing=np.diff(a.indptr).copy()
        while queue:
            i=queue.pop()
            for j in rev.indices[rev.indptr[i]:rev.indptr[i+1]]:
                outgoing[j]-=1
                if outgoing[j]==0:
                    k=slice(a.indptr[j],a.indptr[j+1]);dest=a.indices[k];emitted[j]=(a.data[k]/s[j])@(model.energy[j]-model.energy[dest]+emitted[dest]);queue.append(j)
        self.emitted=emitted
        self.src=np.r_[model.cl,model.cu];self.dst=np.r_[model.cu,model.cl];lookup=np.full(n,-1,int);lookup[self.sinks]=np.arange(len(self.sinks));self.selected=np.flatnonzero(lookup[self.src]>=0);self.si=lookup[self.src[self.selected]];self.di=self.dst[self.selected]
        self.edges,self.targets=np.nonzero(b[self.di]);self.weights=b[self.di[self.edges],self.targets]

    def _rates(self,t):
        m=self.model;ncol=len(m.rows);idx=self.selected%ncol;unique,inv=np.unique(idx,return_inverse=True);u,d=m.coefficients(t,unique)
        return np.where(self.selected[None,:]<ncol,u[:,inv],d[:,inv])

    def evaluate(self,t):
        return self._evaluate_rates(self._rates([t])[0])

    def _evaluate_rates(self,rate):
        m=self.model;ns=len(self.sinks)
        # Require every radiative sink reachable in the reduced first-order
        # graph to belong to one recurrent class. If an inaccessible sink can
        # be populated via higher-order paths, the first-order limit is not
        # identified by this approximation. Reject all disconnected sinks.
        src=self.si[self.edges];dst=self.targets;v=rate[self.edges]*self.weights
        graph=coo_matrix((v,(dst,src)),shape=(ns,ns)).tocsc();graph.eliminate_zeros()
        if connected_components(graph,directed=True,connection='strong')[0]!=1:raise ValueError('metastable first-order network not irreducible')
        p=stationary_level_populations(ns,src,dst,v);events=p[self.si]*rate
        rad=np.sum(events*self.emitted[self.di]);coll=np.sum(events*(m.energy[self.di]-m.energy[self.src[self.selected]]))
        if not np.isfinite([rad,coll]).all() or rad<0 or abs(rad-coll)>1e-7*max(rad,abs(coll),1e-300):raise ValueError('metastable energy closure failed')
        full=np.zeros(m.n);full[self.sinks]=p;return rad,coll,full

    def low_density(self,t):
        t=np.atleast_1d(t);result=[]
        for start in range(0,len(t),32):
            result.extend(self._evaluate_rates(row)[0] for row in self._rates(t[start:start+32]))
        return np.array(result)


class RobustChiantiCooling(CompatibleChiantiCooling):
    """Preserve represented f.1 coefficients; optionally recover metastable ions.

    Only low-density preparation is supported here. Finite-density diagnostics
    use robust_level_cooling on the retained models. No automatic promotion
    of inverted-radiative exclusion or generalized metastable cooling.
    """
    def prepare_table(self,layout,temperature_grid,*,missing='raise',exclude_inverted_radiative=False,generalized_metastable=False):
        if missing not in ('raise','partial'):raise ValueError('invalid cooling policy')
        base=super().prepare_table(layout,temperature_grid,missing='partial',exclude_inverted_radiative=exclude_inverted_radiative)
        self.compatibility_table=base;self.metastable_models={};a=base.coefficients.copy();mask=base.missing_cel.copy()
        if generalized_metastable:
            for (z,q),reason in list(self.issues.items()):
                if 'without radiative path to ground' not in reason:continue
                info=self.recovery_audit[z,q]
                try:
                    p=self.provider;files=[p._file(z,q,e) for e in ('elvlc','wgfa','scups')];auto=_auto_upper(p._file(z,q,'auto')) if files[0].with_suffix('.auto').is_file() else set()
                    m,audit=prepare_bound_cooling_model(_modern_levels(files[0]),_modern_radiative(files[1]),_diagnostic_scups(files[2]),p._ip[z,q],auto_upper=auto,exclude_inverted_radiative=exclude_inverted_radiative)
                    meta=MetastableCoolingModel(m);values=meta.low_density(base.temperature_K);i=layout.stage_index(z,q);a[:,i,0]=values;mask[i]=False;self.models[z,q]=m;self.metastable_models[z,q]=meta;del self.issues[z,q];info.update(audit,status='recovered',metastable_limit=True,metastable_sink_indices=meta.sinks.tolist(),unreachable_sink_indices=meta.unreachable_sinks.tolist());info.pop('remaining_issue',None)
                except (ValueError,KeyError,FileNotFoundError) as exc:info['metastable_failure']=str(exc)
        if missing=='raise' and (mask.any() or any(x.get('partial_network') for x in self.recovery_audit.values() if x['status']=='recovered')):raise ValueError('unresolved or partial CEL stages')
        return CompatibleChiantiCoolingTable(layout,base.temperature_K,a,missing_cel=mask,source_sha256=self.provider.source_sha256,issues=self.issues,recovery_audit=self.recovery_audit)

    def finite_density(self,z,q,temperature_K,electron_density_cm3,*,return_method=False):
        """Evaluate a represented bound model at a prescribed T and density.

        Call prepare_table first to select and audit the atomic submodel.
        Returns (radiative coefficient, collisional coefficient, populations)
        and optionally the numerical method. Omitted models raise.
        """
        if not hasattr(self,'compatibility_table'):raise ValueError('prepare the cooling provider first')
        if (z,q) not in self.models:raise ValueError(f'CEL model unavailable: Z={z} q={q}')
        return robust_level_cooling(self.models[z,q],temperature_K,electron_density_cm3,return_method=return_method)
