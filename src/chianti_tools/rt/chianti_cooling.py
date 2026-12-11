"""Partial electron-only CHIANTI 11.0.2 cooling; never add to GF2012.

Burgess & Tully (1992), CHIANTI SCUPS conventions, and the accepted M12.4f
DI/EA prescription. Two-photon decays are counted in excitation losses,
not again as continuum. No proton excitation, recombination or free-free.
"""
from dataclasses import dataclass
from types import MappingProxyType
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order
from scipy.sparse.linalg import spsolve
from .. import io
from .state import IonLayout, PlasmaState
from .cooling import _readonly, _temperatures
from .electron_rates import (ChiantiElectronRates, _SYMBOLS, _K, _EV, _RYD,
    _CM_EV, _EA_CONST, _di_parameters, _split_di_rate, _ea_rate, _sha)

__all__=['ChiantiCooling','ChiantiCoolingTable','ChiantiCoolingRates','inventory_chianti_cooling']


def _validate_scups(row):
    """Reject malformed coordinates rather than silently losing transitions."""
    x,y=row.scaled_x,row.scaled_y;c=row.c_param;k=row.spline_type
    if (row.delta_e_ryd<=0 or c<=0 or k not in range(1,7) or
        (k in (1,4) and c<=1) or len(x)<2 or len(x)!=len(y) or
        not np.isfinite(np.r_[x,y,c,row.delta_e_ryd]).all() or
        np.any(np.diff(x)<=0) or x[0]<0 or x[-1]>1):
        raise ValueError('invalid SCUPS scaling record')


def _read_scups(path):
    """Strict CHIANTI 11 SCUPS three-block reader for the new backend.

    Only a standalone -1 at a record boundary is a terminator. Negative
    log-strength knots (type 6), including a leading -1, are numerical data.
    Do not reuse the legacy reader's permissive malformed-record skipping.
    """
    lines=iter(line.strip() for line in Path(path).read_text(errors='replace').splitlines()
               if line.strip() and not line.lstrip().startswith('%'))
    out=[];seen=set()
    def floats(n):
        values=[]
        while len(values)<n:
            try:line=next(lines)
            except StopIteration as exc:raise ValueError('truncated SCUPS block') from exc
            vals=[float(v.replace('D','E').replace('d','e')) for v in line.replace(',',' ').split()]
            values.extend(vals)
            if len(values)>n:raise ValueError('excess SCUPS knots')
        return np.asarray(values)
    for line in lines:
        if line=='-1':
            if not out:raise ValueError('empty SCUPS file')
            return out
        fields=line.replace(',',' ').split()
        if len(fields)!=8:raise ValueError('invalid SCUPS header')
        lo,up=int(fields[0]),int(fields[1]);de,gf,high=(float(v.replace('D','E').replace('d','e')) for v in fields[2:5]);n,k=int(fields[5]),int(fields[6]);c=float(fields[7].replace('D','E').replace('d','e'))
        if lo<=0 or up<=0 or lo==up or n<2 or (lo,up) in seen or not np.isfinite([de,gf,high,c]).all():raise ValueError('invalid or duplicate SCUPS transition')
        row=io.CollisionTransition(lo,up,de,gf,high,k,c,floats(n),floats(n),'scups');_validate_scups(row);out.append(row);seen.add((lo,up))
    raise ValueError('missing SCUPS terminator')


def _upsilon(row, t):
    """BT inverse scaling; not the legacy emissivity descaler."""
    _validate_scups(row);u=_K*_temperatures(t)/(_EV*_RYD*row.delta_e_ryd);c=row.c_param;k=row.spline_type
    x,y=row.scaled_x,row.scaled_y
    s=1-np.log(c)/np.log(u+c) if k in (1,4) else u/(u+c)
    v=CubicSpline(x,y)(np.clip(s,x[0],x[-1]))
    # CHIANTI convention: negative interpolated upsilons are suppressed;
    # type 6 stores log10(Upsilon), not a signed collision strength.
    if k==6: v=10**v
    else:
        v=np.maximum(v,0)
        if k==1:v*=np.log(u+np.e)
        elif k==3:v/=u+1
        elif k==4:v*=np.log(u+c)
        elif k==5:v/=u
    if not np.isfinite(v).all():raise ValueError('nonfinite effective collision strength')
    return v


class _Ion:
    def __init__(self, levels, radiative, collisions):
        levels=sorted(levels,key=lambda r:r.level)
        ids=[r.level for r in levels]; lookup={k:i for i,k in enumerate(ids)}
        if len(ids)!=len(lookup) or ids[0]!=1:raise ValueError('invalid level IDs')
        # Prefer observed energies, with zero excited observed energies treated
        # as missing when a positive theoretical value exists.
        self.energy=np.array([r.energy_theory if r.level!=1 and r.energy_obs==0 and r.energy_theory>0 else r.energy for r in levels])*_CM_EV*_EV
        self.g=np.array([r.g for r in levels]); self.n=len(ids)
        if not np.isfinite(np.r_[self.energy,self.g]).all() or np.any(self.g<=0) or np.any(self.energy<self.energy[0]):raise ValueError('invalid level energies or weights')
        def pair(r):
            a,b=lookup[r.lower],lookup[r.upper]
            if a==b or self.energy[b]<self.energy[a]:raise ValueError('invalid transition energy ordering')
            return a,b
        self.excluded_auto=sum(r.lower<=0 or r.upper<=0 for r in radiative)
        rad=[r for r in radiative if r.lower>0 and r.upper>0]
        self.rl,self.ru=np.array([pair(r) for r in rad],dtype=int).reshape(-1,2).T
        self.a=np.array([r.a_value for r in rad]); self.two_photon=sum(r.wavelength==0 for r in rad)
        self.cl,self.cu=np.array([pair(r) for r in collisions],dtype=int).reshape(-1,2).T
        self.rows=collisions
        if not np.isfinite(self.a).all() or np.any(self.a<0) or not len(collisions):raise ValueError('invalid or empty radiative/collision model')
        self.de=self.energy[self.cu]-self.energy[self.cl];self.rde=self.energy[self.ru]-self.energy[self.rl]

    def coefficients(self,t,indices=None):
        t=np.atleast_1d(_temperatures(t)); idx=np.arange(len(self.rows)) if indices is None else np.asarray(indices,dtype=int)
        ups=np.array([_upsilon(self.rows[i],t) for i in idx]).reshape(len(idx),len(t)).T
        d=_EA_CONST*ups/np.sqrt(t[:,None])/self.g[self.cu[idx]]
        u=d*self.g[self.cu[idx]]/self.g[self.cl[idx]]*np.exp(-self.de[idx]/(_K*t[:,None]))
        return u,d

    def low_density(self,t):
        t=np.atleast_1d(_temperatures(t))
        # Ground excitation only, require radiative path to ground for every
        # excited level fed directly from ground (metastable traps are errors).
        reachable={0}
        while True:
            more=reachable|{int(u) for l,u,a in zip(self.rl,self.ru,self.a) if a>0 and l in reachable}
            if more==reachable:break
            reachable=more
        mask=self.cl==0
        if not np.any(mask):raise ValueError("no ground excitation collision records")
        if any(u not in reachable for u in self.cu[mask]):raise ValueError('ground excitation feeds a level without radiative path to ground')
        idx=np.flatnonzero(mask); result=np.zeros(len(np.atleast_1d(t)))
        for start in range(0,len(idx),256):
            block=idx[start:start+256]; u,_=self.coefficients(t,block); result+=u@self.de[block]
        return result

    def finite_density(self,t,ne):
        if not np.isfinite(ne) or ne<=0:raise ValueError('positive electron density required')
        u,d=self.coefficients([t]); u=u[0];d=d[0]
        src=np.r_[self.cl,self.cu,self.ru];dst=np.r_[self.cu,self.cl,self.rl];v=np.r_[ne*u,ne*d,self.a]
        m=coo_matrix((v,(dst,src)),shape=(self.n,self.n)).tocsc();m.eliminate_zeros()
        # Eliminate unreachable levels, never fabricate populations there.
        active=np.sort(breadth_first_order(m.T.tocsr(),0,directed=True,return_predecessors=False))
        m=m[active,:][:,active]; m=m-coo_matrix((np.asarray(m.sum(axis=0)).ravel(),(np.arange(len(active)),np.arange(len(active)))),shape=m.shape).tocsc()
        scale=np.max(np.abs(m.data)) if m.nnz else 1.; m=m.tolil()/scale;m[0,:]=1.;b=np.zeros(len(active));b[0]=1.
        p=np.zeros(self.n);p[active]=spsolve(m.tocsc(),b)
        if not np.isfinite(p).all() or np.min(p)<-1e-12 or abs(p.sum()-1)>1e-9:raise ValueError('invalid stationary level population')
        p=np.maximum(p,0);p/=p.sum()
        flux=p[src]*v
        gain=np.bincount(dst,weights=flux,minlength=self.n);loss=np.bincount(src,weights=flux,minlength=self.n)
        if np.max(np.abs(gain-loss))>1e-8*max(float(np.max(gain+loss)),1e-300):raise ValueError("level stationarity failed")
        rad=np.sum(p[self.ru]*self.a*self.rde)/ne
        coll=np.sum((p[self.cl]*u-p[self.cu]*d)*self.de)
        if abs(rad-coll)>1e-7*max(rad,abs(coll),1e-300):raise ValueError('level energy closure failed')
        return rad,coll,p


def inventory_chianti_cooling(root,layout):
    """Report every bound-stage file presence and digest, not completeness of physics."""
    if not isinstance(layout,IonLayout) or max(layout.atomic_numbers)>30:raise ValueError("require H–Zn IonLayout")
    root=Path(root);result={}; hashes={}
    if (root/"ip/chianti.ip").is_file():hashes["ip/chianti.ip"]=_sha(root/"ip/chianti.ip")
    for z in layout.atomic_numbers:
        for q in range(z):
            name=f'{_SYMBOLS[z]}_{q+1}';base=root/_SYMBOLS[z]/name/name
            flags={}
            for ext in ('elvlc','wgfa','scups','diparams','easplups','auto'):
                p=base.with_suffix('.'+ext);flags[ext]=p.is_file()
                if p.is_file():hashes[p.relative_to(root).as_posix()]=_sha(p)
            result[name]=flags
    return dict(version=(root/'VERSION').read_text().strip(),stages=result,source_sha256=hashes)


@dataclass(frozen=True)
class ChiantiCoolingRates:
    """Partial cooling, erg cm^-3 s^-1. Missing CEL stages flagged separately."""
    electron_density_cm3: np.ndarray
    line_power: np.ndarray
    direct_ionization_power: np.ndarray
    excitation_autoionization_power: np.ndarray
    ion_power: np.ndarray
    total_power: np.ndarray
    missing_cel: np.ndarray
    ion_process_power: np.ndarray


class ChiantiCoolingTable:
    """Explicit partial coefficients, shape (temperature, packed ion, process)."""
    def __init__(self,layout,temperature_K,coefficients,*,missing_cel=None,source_sha256=None,density_cm3=None,issues=None):
        if not isinstance(layout,IonLayout) or max(layout.atomic_numbers)>30:raise ValueError("require H–Zn IonLayout")
        if density_cm3 is not None and (not np.isfinite(density_cm3) or density_cm3<=0):raise ValueError("invalid prepared density")
        t=_temperatures(temperature_K); a=np.asarray(coefficients,float)
        if t.ndim!=1 or len(t)<2 or np.any(np.diff(t)<=0) or a.shape!=(len(t),layout.nstages,3) or not np.isfinite(a).all() or np.any(a<0):raise ValueError('invalid modern cooling table')
        self.layout=layout;self.temperature_K=_readonly(t);self.coefficients=_readonly(a)
        mask=np.zeros(layout.nstages,bool) if missing_cel is None else np.array(missing_cel,bool,copy=True)
        if mask.shape!=(layout.nstages,):raise ValueError('invalid coverage mask')
        mask.setflags(write=False);self.missing_cel=mask;self.source_sha256=MappingProxyType(dict(source_sha256 or {}));self.density_cm3=density_cm3;self.density_mode="low_density" if density_cm3 is None else "fixed_density";self.issues=MappingProxyType(dict(issues or {}))
        bare=np.asarray(layout.offsets[1:])-1
        if np.any(a[:,bare]) or np.any(mask[bare]):raise ValueError("bare stages must have zero CEL/DI/EA and no missing mask")
        if np.any(a[:,mask,0]):raise ValueError("omitted CEL coefficients must be zero")

    def evaluate(self,temperature_K):
        t=_temperatures(temperature_K);f=t.reshape(-1);g=self.temperature_K
        if np.any((f<g[0])|(f>g[-1])):raise ValueError('outside cooling table')
        hi=np.clip(np.searchsorted(g,f,side='right'),1,len(g)-1);lo=hi-1
        w=((np.log(f)-np.log(g[lo]))/(np.log(g[hi])-np.log(g[lo])))[:,None,None]
        a,b=self.coefficients[lo],self.coefficients[hi]; positive=(a>0)&(b>0)
        v=np.where(positive,np.exp((1-w)*np.log(np.where(positive,a,1))+w*np.log(np.where(positive,b,1))),a+(b-a)*w)
        v[f==g[lo]]=a[f==g[lo]];v[f==g[hi]]=b[f==g[hi]]
        return v.reshape(t.shape+(self.layout.nstages,3))

    def volume_rates(self,state):
        if not isinstance(state,PlasmaState) or state.layout!=self.layout:raise ValueError('layout mismatch')
        a=np.repeat(state.abundance_per_H,np.diff(self.layout.offsets));q=np.concatenate([np.arange(z+1) for z in self.layout.atomic_numbers]);n=state.hydrogen_density_cm3[:,None]*state.fractions*a;ne=n@q
        if self.density_cm3 is not None and not np.allclose(ne,self.density_cm3,rtol=1e-10,atol=0):raise ValueError('prepared density differs from state')
        p=n[:,:,None]*ne[:,None,None]*self.evaluate(state.temperature_K)
        if not np.isfinite(p).all():raise ValueError('nonfinite cooling power')
        return ChiantiCoolingRates(*map(_readonly,(ne,p[:,:,0].sum(1),p[:,:,1].sum(1),p[:,:,2].sum(1),p.sum(2),p.sum((1,2)))),self.missing_cel,_readonly(p))


class ChiantiCooling:
    """Restricted electron-only provider. Explicit partial policy omits unsupported CEL stages."""
    def __init__(self,chianti_root):
        self.provider=ChiantiElectronRates(chianti_root);self.root=self.provider.root;self.issues={};self.models={}

    def prepare_table(self,layout,temperature_grid,*,density_mode='low_density',electron_density_cm3=None,missing='raise'):
        if missing not in ('raise','partial') or density_mode not in ('low_density','fixed_density'):raise ValueError('invalid cooling policy')
        if density_mode=='fixed_density' and (electron_density_cm3 is None or not np.isfinite(electron_density_cm3) or electron_density_cm3<=0):raise ValueError('fixed density requires positive electron density')
        if density_mode=='low_density' and electron_density_cm3 is not None:raise ValueError('density not used in low-density mode')
        if not isinstance(layout,IonLayout) or max(layout.atomic_numbers)>30:raise ValueError("require H–Zn IonLayout")
        t=_temperatures(temperature_grid)
        if t.ndim!=1 or len(t)<2 or np.any(np.diff(t)<=0) or t[0]<100 or t[-1]>1e8:raise ValueError('require increasing 100–1e8 K grid')
        a=np.zeros((len(t),layout.nstages,3));mask=np.zeros(layout.nstages,bool);self.issues={};self.models={};p=self.provider
        if _sha(p.root/"ip/chianti.ip")!=p._source["ip/chianti.ip"]:raise ValueError("ionization potential file changed; recreate provider")
        p._source={"ip/chianti.ip":p._source["ip/chianti.ip"]}
        for z in layout.atomic_numbers:
            for q in range(z):
                i=layout.stage_index(z,q);ip=p._ip[z,q];n=z-q
                fits,ea=_di_parameters(p._file(z,q,'diparams'),z,q,interpolation='local_pchip')
                seq=(n==1 and z>=6) or (n==2 and z>=10)
                a[:,i,1]=_split_di_rate(t,ip,fits,z=z,n=n,sequence=seq,order=24,negative='error')*ip*_EV
                if ea.size and not seq:a[:,i,2]=_ea_rate(p._file(z,q,'easplups'),ea,t)*ip*_EV
                try:
                    files=[p._file(z,q,e) for e in ('elvlc','wgfa','scups')]
                    levels=io.read_levels_raw(files[0]); radiative=io.read_aij_raw(files[1]); collisions=_read_scups(files[2])
                    if len(levels)!=len(io._data_lines(files[0])) or len(radiative)!=len(io._data_lines(files[1])):raise ValueError("unparsed level or radiative records")
                    model=_Ion(levels,radiative,collisions)
                    if files[0].with_suffix('.auto').is_file():
                        p._file(z,q,'auto');raise ValueError('autoionizing model requires separate treatment')
                    if model.excluded_auto:raise ValueError('autoionizing model requires separate treatment')
                    if np.any(model.energy[np.unique(np.r_[model.cl,model.cu])]-model.energy[0]>=ip*_EV):raise ValueError('collision-connected levels at/above ionization threshold require separate treatment')
                    a[:,i,0]=model.low_density(t) if density_mode=='low_density' else [model.finite_density(v,electron_density_cm3)[0] for v in t]
                    self.models[z,q]=model
                except (ValueError,KeyError,FileNotFoundError) as exc:
                    if missing=='raise':raise ValueError(f'CEL Z={z} q={q}: {exc}') from exc
                    mask[i]=True;self.issues[z,q]=str(exc)
        return ChiantiCoolingTable(layout,t,a,missing_cel=mask,source_sha256=p.source_sha256,density_cm3=electron_density_cm3,issues=self.issues)
