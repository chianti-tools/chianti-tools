"""Read-only known optically thin hybrid contributions; no population solver.

D2 accepted exact nodes only. Midpoint-passed interval interpolation is a
separate diagnostic, not an accepted line coefficient or a complete spectrum.
"""
import numpy as np
from .bhw_prepare import require
from .bhw_pie_maps import map_plane

BANDS=("optical","UV","Xray_0p1_10keV")
PHASES=("warm_PIE","hot_CIE_HHe","hot_CIE_bare_metals","residual_conditional_HHe")
NE_MAX=100.

def geometry(edges,ids):
    e=np.asarray(edges,float)
    require(e.ndim==2 and e.shape[0]==3 and e.shape[1]>1 and np.isfinite(e).all(),"edges")
    n=e.shape[1]-1;d=np.diff(e,axis=1);w=d[:,0]
    require(np.array_equal(ids,np.arange(n**3)) and (w>0).all() and
            np.allclose(d,w[:,None],rtol=1e-8,atol=0),"uniform canonical geometry")
    return n,w,float(np.prod(w))

def checked_power(p,v,shape,cap):
    p,v=np.asarray(p,float),np.asarray(v,float)
    require(p.shape==v.shape==shape and np.isfinite(p).all() and np.isfinite(v).all() and
            (p>=0).all() and (v>=0).all() and np.all(v<=cap*(1+2e-8)) and
            np.all(p[v==0]==0),"power/coverage support")
    return p,v

def assemble_continuum(grid,metal):
    """Phase additive contributions, shared hot volume counted exactly once."""
    ids=grid['ids'];edges=grid['edges_cm'];n,w,geom=geometry(edges,ids);N=n**3
    require(np.array_equal(metal['ids'],ids) and np.array_equal(metal['edges_cm'],edges)
            and np.array_equal(metal['band_edges_eV'],[[1.5,3.1],[3.1,13.6],[100,10000]])
            and tuple(grid['band_names'])==BANDS,"metal grid/band identity")
    pv=np.asarray(grid['phase_volume_cm3'],float)
    cv=np.asarray(grid['cie_volume_cm3'],float);rv=np.asarray(grid['residual_volume_cm3'],float)
    require(pv.shape==(N,5) and cv.shape==rv.shape==(N,) and np.isfinite(pv).all()
            and np.isfinite(cv).all() and np.isfinite(rv).all() and (pv>=0).all()
            and (cv>=0).all() and (rv>=0).all()
            and np.allclose(pv.sum(1),geom,rtol=2e-8,atol=0)
            and np.allclose(cv+rv,pv[:,2],rtol=2e-8,atol=0),"phase partition")
    require(np.array_equal(metal['native_cie_count'],grid['cie_count']) and
            np.allclose(metal['native_cie_volume_cm3'],cv,rtol=2e-8,atol=0),"hot metal phase identity")
    v=np.stack([pv[:,0],cv,cv,rv])
    p=np.stack([grid['warm_ff_power'],grid['cie_ff_power'],
                metal['known_bare_metal_power_erg_s'],grid['residual_HHe_ff_power']])
    checked_power(p,np.broadcast_to(v[:,:,None],p.shape), (4,N,3),geom)
    b,u=[np.asarray(metal[k],float) for k in ('bare_q2_em_cm3_1','unsupported_partial_q2_em_cm3_1')]
    require(b.shape==u.shape==(N,) and np.isfinite(b).all() and np.isfinite(u).all() and
            (b>=0).all() and (u>=0).all() and np.all(b[cv==0]==0) and np.all(u[cv==0]==0)
            and np.all(p[2,b==0]==0),"metal charge support")
    return dict(power_erg_s=p,phase_term_volume_cm3=v,known_power_erg_s=p[:3].sum(0),
                known_volume_cm3=v[0]+v[1],conditional_power_erg_s=p.sum(0),
                conditional_volume_cm3=v[0]+v[1]+v[3],bare_q2_em_cm3_1=b,
                unsupported_partial_q2_em_cm3_1=u,phase_volume_cm3=pv)

class D2Lines:
    def __init__(self,report,receipt):
        self.lines=[];self.ions=[]
        inv={r['label']:r for r in report['atomic_inventory']['ions']}
        accepted={r['ion']:r for r in receipt['ions']}
        for ion in report['ions']:
            label=ion['label'];meta=inv[label];a=accepted[label];m=len(ion['components'])
            require(m==a['components'] and ion['candidate_bounds_K']==a['temperature_policy_K'],"D2 ion identity")
            start=len(self.lines)
            for x in ion['components']:
                require(100<=12398.419843320026/x['wavelength_A']<=10000,"X-ray line outside band")
                self.lines.append(x['label'])
            if a['temperature_policy_K'] is None:
                require(not ion['nodes'] and not ion['intervals'],"held line has data")
                self.ions.append((start,m,meta['Z'],meta['charge'],None));continue
            nodes=ion['nodes'];t=np.array([r['T_K'] for r in nodes])
            c=np.zeros((len(t),m));ok=np.zeros(c.shape,bool);valid=np.zeros((len(t)-1,m),bool)
            require(len(t)==a['nodes'] and np.all(np.diff(t)>0) and
                    np.array_equal(t[[0,-1]],a['temperature_policy_K']),"D2 nodes")
            for i,r in enumerate(nodes):
                if r['status']=='computed_finite_bound_model':
                    c[i]=r['coefficient_erg_cm3_s'];ok[i]=r['density_enabled']
            require(np.isfinite(c).all() and np.all(c>=0) and np.all(c[ok]>0) and
                    np.array_equal(ok.sum(0),a['enabled_nodes_per_component']),"D2 enabled nodes")
            for i,r in enumerate(ion['intervals']):
                require(r['lo_K']==t[i] and r['hi_K']==t[i+1],"interval alignment")
                valid[i]=np.asarray(r['midpoint_test_pass'],bool)&ok[i]&ok[i+1]
            require(np.array_equal(valid.sum(0),a['passed_midpoint_intervals_per_component']),"midpoint diagnostic identity")
            self.ions.append((start,m,meta['Z'],meta['charge'],(t,c,ok,valid)))
        require(len(self.lines)==receipt['counts']['identified_components']==18 and len(set(self.lines))==18,"unique D2 components")
    def evaluate(self,t,ne):
        t,ne=np.asarray(t,float),np.asarray(ne,float)
        require(t.ndim==1 and ne.shape==t.shape and np.isfinite(t).all() and np.isfinite(ne).all()
                and (t>0).all() and (ne>=0).all(),"temperature/density")
        val=np.zeros((len(t),len(self.lines)));status=np.zeros(val.shape,np.uint8)
        for start,m,z,q,data in self.ions:
            if data is None:continue
            x,c,ok,valid=data
            j=np.searchsorted(x,t);safe=np.minimum(j,len(x)-1)
            exact=(j<len(x))&(t==x[safe])&(ne<=NE_MAX)
            inside=(j>0)&(j<len(x))&(~exact)&(t!=x[safe])&(ne<=NE_MAX)
            i=np.clip(j-1,0,len(x)-2)
            for k in range(m):
                s=exact&ok[safe,k];val[s,start+k]=c[safe[s],k];status[s,start+k]=1
                s=inside&valid[i,k]
                ii=i[s];f=np.log(t[s]/x[ii])/np.log(x[ii+1]/x[ii])
                val[s,start+k]=np.exp((1-f)*np.log(c[ii,k])+f*np.log(c[ii+1,k]))
                status[s,start+k]=2
        require(np.isfinite(val).all() and (val>=0).all() and np.all(val[status==0]==0),"line coefficient support")
        return val,status
    def power(self,t,nh,ne,f,vol,layout,ab):
        t,nh,ne,f,vol,ab=map(lambda x:np.asarray(x,float),(t,nh,ne,f,vol,ab))
        n=len(t)
        require(nh.shape==ne.shape==vol.shape==(n,) and f.shape==(n,layout.nstages) and
                ab.shape==(len(layout.atomic_numbers),) and all(np.isfinite(x).all() for x in (nh,ne,f,vol,ab))
                and (nh>0).all() and (ne>=0).all() and (vol>0).all() and (f>=0).all() and
                (ab>0).all() and ab[0]==1,"frozen state")
        for a,b in zip(layout.offsets[:-1],layout.offsets[1:]):
            require(np.allclose(f[:,a:b].sum(1),1,rtol=0,atol=2e-10),"frozen charge normalization")
        c,s=self.evaluate(t,ne)
        for start,m,z,q,_ in self.ions:
            c[:,start:start+m]*=(ne*nh*ab[layout.atomic_numbers.index(z)]*f[:,layout.stage_index(z,q)]*vol)[:,None]
        require(np.isfinite(c).all() and (c>=0).all(),"line powers")
        return c,s

def maps(p,v,edges,index):
    """Known contribution diluted by full geometric bin; coverage is not completeness."""
    n=len(edges[0])-1;_,w,geom=geometry(edges,np.arange(n**3))
    p,v=checked_power(p,v,(n**3,),geom)
    require(0<=index<n,"slice")
    out={}
    for ax,los in enumerate("xyz"):
        h,z=[i for i in range(3) if i!=ax];area=w[h]*w[z]
        ps=map_plane(p,n,ax,index);vs=map_plane(v,n,ax,index)
        pp=map_plane(p,n,ax);vv=map_plane(v,n,ax)
        require(np.isclose(pp.sum(),p.sum(),rtol=2e-12,atol=0),"projection conservation")
        intensity=np.where(vv>0,pp/(4*np.pi*area),np.nan)
        require(np.isclose(np.nansum(intensity)*4*np.pi*area,p.sum(),rtol=2e-12,atol=0),"intensity conservation")
        out[los]=dict(slice_value=np.where(vs>0,ps/geom,np.nan),
                      slice_status=np.where(vs>0,1,0),pixel_known_power=np.where(vv>0,pp,np.nan),
                      intrinsic_intensity=intensity,known_geometric_fraction=np.clip(vv/(n*geom),0,1),
                      horizontal_edges_cm=edges[h],vertical_edges_cm=edges[z],
                      slice_center_cm=(edges[ax][index]+edges[ax][index+1])/2)
    return out
