"""D5d candidate emissivity synthesis: read-only, no population solver."""
import numpy as np
from . import bhw_xray_continuous as c, bhw_xray_lines as x, hydrogenic_hot as hot
from .bhw_hydrogenic_emission import LINES
from .bhw_hybrid_emission import D2Lines
from .bhw_prepare import require

class CompiledIon:
    """Searchsorted equivalent to the D5c reference evaluator."""
    def __init__(self,table):
        self.label=table['label'];self.n=len(table['components'])
        self.bounds=x.temperature_bounds(self.label)
        if self.bounds is None:return
        self.t=np.array([p['T_K'] for p in table['points']])
        v=[c.values(p,self.n) for p in table['points']]
        self.v=np.stack([p[0] for p in v]);self.ok=np.stack([p[1] for p in v])
        self.lo=np.array([i['lo_K'] for i in table['intervals']]);self.hi=np.array([i['hi_K'] for i in table['intervals']])
        self.enabled=np.array([i['enabled'] for i in table['intervals']],bool)
        self.a=self.v[np.searchsorted(self.t,self.lo)];self.b=self.v[np.searchsorted(self.t,self.hi)]
        require(np.all(np.diff(self.t)>0) and np.all(self.hi>self.lo) and np.array_equal(self.lo[1:],self.hi[:-1]),'table order')
    def evaluate(self,t,ne):
        t,ne=np.asarray(t,float),np.asarray(ne,float)
        require(t.ndim==1 and ne.shape==t.shape and np.all(np.isfinite(t)&(t>0)&np.isfinite(ne)&(ne>=0)),'state')
        y=np.zeros((len(t),self.n));s=np.zeros(y.shape,np.uint8)
        if self.bounds is None:return y,s
        eligible=(t>=self.bounds[0])&(t<=self.bounds[1])&(ne<=x.NE_MAX)
        j=np.minimum(np.searchsorted(self.t,t),len(self.t)-1)
        direct=eligible&(t==self.t[j])
        ok=direct[:,None]&self.ok[j]
        y[ok]=self.v[j][ok];s[ok]=1
        i=np.clip(np.searchsorted(self.hi,t,side='right'),0,len(self.hi)-1)
        interior=eligible&(t>self.lo[i])&(t<self.hi[i])
        w=np.clip(np.log(t/self.lo[i])/np.log(self.hi[i]/self.lo[i]),0.,1.)
        pred=c.log_interp(self.a[i],self.b[i],w[:,None])
        ok=(s==0)&interior[:,None]&self.enabled[i]&np.isfinite(pred)&(pred>0)
        y[ok]=pred[ok];s[ok]=2
        return y,s

class RefreshModel:
    def __init__(self,d2,continuous,rr):
        self.tables=[CompiledIon(q) for q in continuous['ions']]
        self.ions=d2.ions
        self.xnames=list(d2.lines)
        require(self.xnames==[j['label'] for q in continuous['ions'] for j in q['components']],'component identity')
        self.lines=self.xnames+[r[0]+'_D5b_RR' for r in LINES]
        self.rr=rr['series']
    def evaluate(self,t,ne):
        z=[m.evaluate(t,ne) for m in self.tables]
        return np.concatenate([v for v,s in z],1),np.concatenate([s for v,s in z],1)
    def power(self,t,nh,ne,f,vol,layout,ab):
        p,s=D2Lines.power(self,t,nh,ne,f,vol,layout,ab)
        t,nh,ne,f,vol,ab=map(np.asarray,(t,nh,ne,f,vol,ab))
        rr=np.zeros((len(t),6));st=np.zeros(rr.shape,np.uint8)
        for k,(_,z,u,l) in enumerate(LINES):
            v,q=hot.series_eval(self.rr[f'Z{z}/A/RR/{u}-{l}'],t)
            ok=(q>0)&(ne<=100)&(t>hot.TLO)
            parent=nh*ab[layout.atomic_numbers.index(z)]*f[:,layout.stage_index(z,z)]
            rr[ok,k]=ne[ok]*parent[ok]*v[ok]*vol[ok];st[ok,k]=q[ok]
        require(np.all(np.isfinite(rr)&(rr>=0)),'RR power')
        return np.concatenate((p,rr),1),np.concatenate((s,st),1)

def combine(base,power,known,seen):
    """Retain C8 exactly and add only disjoint high-T RR; replace D2 X-rays."""
    xp=power[:,:,:,:18];xv=known[:,:,:,:18]
    rp=power[:,:,:,18:].sum(1);rv=known[:,:,:,18:].sum(1)
    hp=base['hydrogenic_power_erg_s'].copy();hv=base['hydrogenic_known_volume_cm3'].copy()
    # C8 and D5b are disjoint at the actual input temperature; coarse hot bins
    # may contain multiple cells. Enforce phase volume closure after adding.
    require(np.all(hv[:,:,:,0]+rv<=seen[:,:,None]*(1+2e-8)),'RR support overlap / phase volume')
    hp[:,:,:,0]+=rp;hv[:,:,:,0]+=rv
    old=base['d2_power_erg_s'][:,0];oldv=base['d2_known_volume_cm3'][:,0]
    require(np.all(xp[:,0]>=old) and np.all(xv[:,0]>=oldv),'D2 exact contribution lost')
    oi=[list(base['legacy_line_names']).index(k) for k in ('OVII_21p60','OVIII_18p97')]
    # Do not add the old D2 diagnostic or exact contribution again.
    selected=base['known_power_erg_s'][:,2]+base['legacy_line_power_erg_s'][:,:,oi].sum((0,2))+xp.sum((0,1,3))
    require(np.all(selected[base['known_volume_cm3']==0]==0),'selected support')
    return dict(d5c_xray_power_erg_s=xp,d5c_xray_known_volume_cm3=xv,
                d5b_rr_increment_power_erg_s=rp,d5b_rr_increment_known_volume_cm3=rv,
                refreshed_hydrogenic_power_erg_s=hp,refreshed_hydrogenic_known_volume_cm3=hv,
                refreshed_selected_xray_known_power_erg_s=selected)
