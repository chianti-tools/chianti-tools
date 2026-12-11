"""M12.5f.1 opt-in bound-network recovery, not complete CEL physics.

Preserve M12.5f accepted models and DI/EA. Never reverse a radiative A
coefficient. Retain original IDs and record every excluded channel.
"""
from dataclasses import dataclass, replace
from types import MappingProxyType
import numpy as np
from .. import io
from .chianti_cooling import (ChiantiCooling, ChiantiCoolingTable, ChiantiCoolingRates, _Ion,
                             _validate_scups, _CM_EV, _RYD, _readonly)

__all__ = ['CompatibleChiantiCooling', 'CompatibleChiantiCoolingTable',
           'CompatibleChiantiCoolingRates', 'prepare_bound_cooling_model']


class _CompatibilityError(ValueError):
    def __init__(self, message, **details):
        super().__init__(message); self.details=details


def prepare_bound_cooling_model(levels, radiative, collisions, ip_eV, *,
                                auto_upper=(), exclude_inverted_radiative=False):
    """Select bound levels and orient collisional pairs by a single energy map.

    Prefer observed energies with theoretical fallback; try an entirely
    theoretical map if it removes radiative inversions without changing
    bound membership. Optional inverted radiative exclusion is a partial
    model, not a repair of the atomic A value. SCUPS fit energies are retained.
    Returns an ordinary M12.5f model and JSON-compatible provenance.
    """
    if not np.isfinite(ip_eV) or ip_eV <= 0:
        raise ValueError('invalid ionization potential')
    lev = {r.level:r for r in levels}
    if len(lev)!=len(levels) or 1 not in lev:
        raise ValueError('invalid level IDs')
    obs = {i:(r.energy_theory if (not np.isfinite(r.energy_obs) or r.energy_obs<0 or (i!=1 and r.energy_obs==0)) else r.energy_obs) for i,r in lev.items()}
    theory = {i:r.energy_theory for i,r in lev.items()}
    def valid(e):
        return all(np.isfinite(v) and v>=e[1] for v in e.values())
    if not valid(obs):
        raise ValueError('invalid preferred energies')
    auto=set(auto_upper) | {r.upper for r in radiative if r.lower<=0 and r.upper>0 and r.a_value>0}
    if 1 in auto or not auto.issubset(lev):
        raise ValueError('invalid autoionizing upper-level IDs')
    def bound(e):
        return {i for i,v in e.items() if i not in auto and (v-e[1])*_CM_EV<ip_eV}
    keep=bound(obs)
    for r in collisions:
        _validate_scups(r)
        if r.lower not in lev or r.upper not in lev:
            raise ValueError('unknown SCUPS level ID')
    for r in radiative:
        if r.lower>0 and r.upper>0 and (r.lower not in lev or r.upper not in lev):
            raise ValueError('unknown WGFA level ID')
        if not np.isfinite(r.a_value) or r.a_value<0:
            raise ValueError('invalid radiative A')
    def inversions(e):
        return [r for r in radiative if r.lower in keep and r.upper in keep and r.a_value>0 and e[r.upper]<e[r.lower]]
    e=obs; basis='preferred'
    if inversions(obs) and valid(theory) and bound(theory)==keep and not inversions(theory):
        e=theory;basis='theoretical'
    bad=inversions(e)
    if bad and not exclude_inverted_radiative:
        raise _CompatibilityError('inverted bound radiative transition remains',
            preferred_inversions=[[r.lower,r.upper,obs[r.lower],obs[r.upper],theory[r.lower],theory[r.upper]] for r in inversions(obs)])
    rad=[];excluded_rad=[];cols=[];excluded_col=[];swapped=[];seen=set()
    for r in radiative:
        if r.lower not in keep or r.upper not in keep or e[r.upper]<e[r.lower]:
            excluded_rad.append([r.lower,r.upper,r.a_value,r.wavelength]);continue
        rad.append(r)
    for r in collisions:
        if r.lower not in keep or r.upper not in keep:
            excluded_col.append([r.lower,r.upper,r.delta_e_ryd]);continue
        a,b=r.lower,r.upper
        if e[b]<e[a]:
            a,b=b,a;swapped.append([r.lower,r.upper])
        key=tuple(sorted((a,b)))
        if key in seen:raise ValueError('duplicate unordered SCUPS transition')
        seen.add(key);cols.append(replace(r,lower=a,upper=b))
    # Preserve ground at index zero; energy sorting is not needed for _Ion.
    selected=[replace(lev[i],energy=e[i]-e[1],energy_obs=e[i]-e[1],energy_theory=e[i]-e[1]) for i in sorted(keep)]
    audit=dict(energy_basis=basis,original_levels=len(lev),retained_level_ids=sorted(keep),
               excluded_level_ids=sorted(set(lev)-keep),auto_upper_ids=sorted(auto),
               reversed_collision_pairs=swapped,excluded_radiative=excluded_rad,
               excluded_collision=excluded_col,inverted_radiative_count=len(bad),
               original_radiative_count=len(radiative),original_collision_count=len(collisions),
               preferred_inversions=[[r.lower,r.upper,obs[r.lower],obs[r.upper],theory[r.lower],theory[r.upper]] for r in inversions(obs)])
    audit['partial_network']=bool(excluded_rad or excluded_col or set(lev)-keep)
    try:model=_Ion(selected,rad,cols)
    except (ValueError,KeyError) as exc:raise _CompatibilityError(str(exc),**audit) from exc
    # Diagnostic only: SCUPS fit energy differs from the level-based thermal gap.
    gaps=np.array([(e[r.upper]-e[r.lower])*_CM_EV/_RYD for r in cols]);fit=np.array([r.delta_e_ryd for r in cols])
    audit['max_scaled_fit_energy_difference']=float(np.max(np.abs(gaps-fit)/np.maximum(gaps,fit)))
    return model,audit


def _records(path):
    """Read through negative-index records; only standalone -1 terminates."""
    out=[]
    for raw in path.read_text().splitlines():
        if raw.strip()=='-1':return out
        if raw.strip() and not raw.lstrip().startswith('%'):out.append(raw)
    raise ValueError('missing atomic record terminator')


def _modern_levels(path):
    """CHIANTI modern fixed-width i7,a30,a5,i5,a5,f5.1,2f15.3."""
    out=[]
    for raw in _records(path):
        if len(raw)<87:
            raise ValueError('not a modern fixed-width ELVLC record')
        i=int(raw[:7]);conf=raw[7:37].strip();mult=int(raw[42:47]);symbol=raw[47:52].strip();j=float(raw[52:57]);obs=float(raw[57:72]);theory=float(raw[72:87])
        if i<1 or not np.isfinite([j,obs,theory]).all() or j<0:raise ValueError('invalid ELVLC record')
        out.append(io.Level(i,conf,f'{mult}{symbol}',mult,symbol,j,2*j+1,obs if obs>=0 else theory,obs,theory))
    if not out:raise ValueError('empty ELVLC file')
    return out


def _modern_radiative(path):
    out=[]
    for raw in _records(path):
        fields=raw.split()
        if len(fields)<5:raise ValueError('invalid WGFA record')
        lo,up=map(int,fields[:2]);wave,gf,a=map(float,fields[2:5]);
        if not np.isfinite([wave,gf,a]).all():raise ValueError('nonfinite WGFA record')
        out.append(io.RadiativeTransition(lo,up,wave,gf,a,' '.join(fields[5:])))
    return out


def _auto_upper(path):
    """CHIANTI AUTO records: residual-ion level, autoionizing upper level, rate."""
    upper=set()
    for line in _records(path):
        fields=line.split()
        if len(fields)<3:raise ValueError('invalid AUTO record')
        lo,up=int(fields[0]),int(fields[1]);rate=float(fields[2].replace('D','E'))
        if lo<1 or up<1 or not np.isfinite(rate) or rate<0:raise ValueError('invalid AUTO record')
        if rate>0:upper.add(up)
    if not upper:raise ValueError('no positive AUTO rates; inspect source')
    return upper


def _diagnostic_scups(path):
    """Strict three-block SCUPS reader with offending record provenance.

    No automatic duplicate merging or invalid scaling repair. Negative type-6
    knots are data; only standalone -1 at a header boundary terminates.
    """
    lines=iter(enumerate(path.read_text().splitlines(),1));out=[];seen=set()
    def next_data():
        for n,s in lines:
            if s.strip() and not s.lstrip().startswith('%'):return n,s.strip()
        raise ValueError('unexpected end of SCUPS')
    def knots(n):
        v=[]
        while len(v)<n:
            _,s=next_data();v.extend(float(x.replace('D','E').replace('d','e')) for x in s.replace(',',' ').split())
            if len(v)>n:raise ValueError('excess SCUPS knots')
        return np.array(v)
    while True:
        lineno,head=next_data()
        if head=='-1':
            if not out:raise ValueError('empty SCUPS file')
            return out
        try:
            f=head.replace(',',' ').split()
            if len(f)!=8:raise ValueError('invalid SCUPS header')
            lo,up=int(f[0]),int(f[1]);de,gf,high=(float(x.replace('D','E').replace('d','e')) for x in f[2:5]);n,k=int(f[5]),int(f[6]);c=float(f[7].replace('D','E').replace('d','e'))
            if lo<=0 or up<=0 or lo==up or n<2 or not np.isfinite([de,gf,high,c]).all():raise ValueError('invalid SCUPS transition')
            key=tuple(sorted((lo,up)))
            if key in seen:raise ValueError('duplicate unordered SCUPS transition')
            x,y=knots(n),knots(n);row=io.CollisionTransition(lo,up,de,gf,high,k,c,x,y,'scups');_validate_scups(row);out.append(row);seen.add(key)
        except ValueError as exc:raise _CompatibilityError(str(exc),scups_line=lineno,scups_header=head) from exc


@dataclass(frozen=True)
class CompatibleChiantiCoolingRates(ChiantiCoolingRates):
    """Includes a separate mask for represented but incomplete bound networks."""
    partial_cel: np.ndarray


class CompatibleChiantiCoolingTable(ChiantiCoolingTable):
    """Ordinary coefficient table plus recovery audit and partial-network mask."""
    def __init__(self,*args,recovery_audit,**kwargs):
        super().__init__(*args,**kwargs)
        self.recovery_audit=MappingProxyType(dict(recovery_audit))
        partial=np.zeros(self.layout.nstages,bool)
        for (z,q),audit in recovery_audit.items():
            if audit['status']=='recovered' and audit['partial_network']:partial[self.layout.stage_index(z,q)]=True
        partial.setflags(write=False);self.partial_cel=partial

    def volume_rates(self,state):
        rates=super().volume_rates(state)
        return CompatibleChiantiCoolingRates(**vars(rates),partial_cel=self.partial_cel)


class CompatibleChiantiCooling(ChiantiCooling):
    """Recover omitted stages only; retain baseline coefficients byte-for-byte.

    Explicit partial mode is mandatory when any extracted network is partial.
    Audit includes original failure, all excluded channels, and residual omissions.
    Low-density metastable traps remain rejected, not treated as ground cooling.
    """
    def prepare_table(self,layout,temperature_grid,*,density_mode='low_density',
                      electron_density_cm3=None,missing='raise',
                      exclude_inverted_radiative=False):
        if missing not in ('raise','partial'):raise ValueError('invalid cooling policy')
        baseline=super().prepare_table(layout,temperature_grid,density_mode=density_mode,
                                        electron_density_cm3=electron_density_cm3,missing='partial')
        self.baseline_table=baseline; self.recovery_audit={}; self.original_issues=dict(self.issues)
        t=baseline.temperature_K;a=baseline.coefficients.copy();mask=baseline.missing_cel.copy()
        for (z,q),reason in self.original_issues.items():
            info={'original_issue':reason,'status':'omitted'};self.recovery_audit[z,q]=info
            try:
                p=self.provider;files=[p._file(z,q,e) for e in ('elvlc','wgfa','scups')]
                levels=_modern_levels(files[0]);rad=_modern_radiative(files[1]);
                # Compare the old token parser with the independent field layout.
                try:
                    legacy={r.level:r for r in io.read_levels_raw(files[0])};differences=[]
                    for r in levels:
                        v=legacy.get(r.level)
                        if v is None or (r.energy_obs,r.energy_theory,r.g)!=(v.energy_obs,v.energy_theory,v.g):
                            differences.append([r.level,[r.energy_obs,r.energy_theory,r.g],None if v is None else [v.energy_obs,v.energy_theory,v.g]])
                    info['legacy_level_difference_count']=len(differences);info['legacy_level_difference_sample']=differences[:20]
                except ValueError as exc:info['legacy_level_parse_error']=str(exc)
                cols=_diagnostic_scups(files[2])
                auto=_auto_upper(p._file(z,q,'auto')) if files[0].with_suffix('.auto').is_file() else set()
                model,audit=prepare_bound_cooling_model(levels,rad,cols,p._ip[z,q],auto_upper=auto,exclude_inverted_radiative=exclude_inverted_radiative)
                info.update(audit)
                if audit['partial_network'] and missing=='raise':raise ValueError('partial bound network requires missing=partial')
                v=model.low_density(t) if density_mode=='low_density' else np.array([model.finite_density(x,electron_density_cm3)[0] for x in t])
                i=layout.stage_index(z,q);a[:,i,0]=v;mask[i]=False;self.models[z,q]=model;del self.issues[z,q];info['status']='recovered'
            except (ValueError,KeyError,FileNotFoundError) as exc:
                info.update(getattr(exc,'details',{}));info['remaining_issue']=str(exc);self.issues[z,q]=str(exc)
        if missing=='raise' and mask.any():raise ValueError(f'unresolved CEL stages: {self.issues}')
        table=CompatibleChiantiCoolingTable(layout,t,a,missing_cel=mask,source_sha256=self.provider.source_sha256,density_cm3=electron_density_cm3,issues=self.issues,recovery_audit=self.recovery_audit)
        return table
