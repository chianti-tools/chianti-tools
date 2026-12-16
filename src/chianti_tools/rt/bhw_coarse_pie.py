"""Scoped coarse PIE: validated bin states, matched native leaf convergence.

No new atomic physics. All spatial errors are measured, not hidden by a
clumping correction. Proxies below are ionic emission measures, not lines.
"""
from pathlib import Path
import math
import numpy as np
from .bhw_prepare import require,digest
from .bhw_coarsen import V,M,MT,N2,Domain,flatten,NO_ELIGIBLE,SOURCE_INTERSECTION

def load_grid(directory,record,dom):
    p=Path(directory)/record['file']
    require(p.is_file() and p.stat().st_size==record['bytes'] and digest(p)==record['sha256'],'coarse input product identity '+p.name)
    keys=('n','ids','native_count','eligible_count','eligible_moments','coarse_flags','eligible_for_coarse_trial',
          'temperature_K','nH_cm3','center_dilution_cm2_inv','clumping_nH','native_volume_mean_dilution_cm2_inv',
          'velocity_dispersion_km_s','native_eligible_min','native_eligible_max')
    with np.load(p,allow_pickle=False) as x:d={k:x[k] for k in keys}
    n=int(d['n']);ids=d['ids'];e=d['eligible_moments'];s=record['summary']
    require(n==s['n'] and len(ids)==s['bins'] and np.all(np.diff(ids)>0) and ids[0]>=0 and ids[-1]<n**3,'grid keys')
    require(np.all(np.isfinite(e)) and np.all(e[:,V]>=0) and np.all(e[:,M]>=0),'grid extensive moments')
    valid=d['eligible_count']>0;flags=d['coarse_flags'];usable=d['eligible_for_coarse_trial']
    require(np.array_equal(usable,valid&~dom.intersection(ids,n)) and
            np.array_equal(valid,(flags&NO_ELIGIBLE)==0) and
            np.array_equal(dom.intersection(ids,n),(flags&SOURCE_INTERSECTION)!=0),'grid eligibility')
    require(np.array_equal(valid,e[:,V]>0) and np.array_equal(valid,e[:,M]>0) and
            int(d['eligible_count'].sum())==s['eligible_native_cells'] and int(usable.sum())==s['coarse_trial_bins'],'grid candidate closure')
    require(np.allclose(d['temperature_K'][valid],e[valid,MT]/e[valid,M],rtol=2e-12,atol=0) and
            np.allclose(d['nH_cm3'][valid],e[valid,M]/(e[valid,V]*dom.mass_per_H),rtol=2e-12,atol=0),'coarse state moment identity')
    r=np.linalg.norm(dom.center(ids[usable],n)-dom.source,axis=1)
    require(np.allclose(d['center_dilution_cm2_inv'][usable],1/(4*np.pi*r*r),rtol=2e-12,atol=0),'coarse source identity')
    return d

def solve_mask(d,lo,hi):
    flags=np.zeros(len(d['ids']),np.uint8)
    usable=d['eligible_for_coarse_trial'];flags[~usable]=1
    t=d['temperature_K'];flags[usable&((t<lo)|(t>hi))]=2
    require(np.all(np.isfinite(t[usable])&(t[usable]>0)),'invalid coarse T')
    return flags

def select_grid(d,rep,lo,hi,limit=256,luminosity=1.567e45):
    """Select deterministic bin candidates: coverage strata and extrema.
    Return both complete-membership and coarse-only high-count candidates.
    """
    flags=solve_mask(d,lo,hi);ix=np.flatnonzero(flags==0)
    if not len(ix):return []
    e=d['eligible_moments'];ids=d['ids'];n=int(d['n']);count=d['eligible_count']
    T=d['temperature_K'];nh=d['nH_cm3'];D=d['center_dilution_cm2_inv']
    xi=4*np.pi*luminosity*D[ix]/nh[ix]
    # Fixed bins rather than rank-based sampling (same physical strata across grids).
    bt=np.clip(np.floor(np.log10(T[ix]/lo)*4/np.log10(hi/lo)),0,3).astype(int)
    bx=np.clip(np.floor((np.log10(xi)+8)/4),0,3).astype(int)
    small=ix[count[ix]<=limit];picked={}
    def add(i,reason):
        i=int(i);picked.setdefault(i,[]).append(reason)
    for k in np.unique(4*bt+bx):
        jj=ix[(4*bt+bx)==k];jj=jj[count[jj]<=limit]
        if len(jj):add(jj[0],f'T_xi_stratum_{k}')
    def extreme(pool,values,reason):
        if len(pool):add(pool[np.argmax(values[pool])],reason)
    if len(small):
        for key,val in [('mass',e[:,M]),('density_squared',e[:,N2]),('clumping',d['clumping_nH']),
            ('dispersion',d['velocity_dispersion_km_s']),('member_count',count)]:
            extreme(small,val,'complete_max_'+key)
        for flag in (4,8):
            pool=small[(d['coarse_flags'][small]&flag)!=0];extreme(pool,e[:,N2],f'complete_flag_{flag}')
        single=small[(count[small]==1)&(d['native_count'][small]==1)]
        if len(single):add(single[0],'single_native_leaf_control')
    big=ix[count[ix]>limit]
    for key,val in [('mass',e[:,M]),('density_squared',e[:,N2]),('clumping',d['clumping_nH']),('members',count)]:
        extreme(big,val,'coarse_only_max_'+key)
    rows=[]
    for i,why in picked.items():
        rows.append(dict(rep=rep,n=n,id=int(ids[i]),count=int(count[i]),complete=bool(count[i]<=limit),single_native_leaf=bool(count[i]==1 and d['native_count'][i]==1),reasons=why,
            T=float(T[i]),nh=float(nh[i]),D=float(D[i]),D_mean=float(d['native_volume_mean_dilution_cm2_inv'][i]),
            mass=float(e[i,M]),volume=float(e[i,V]),nH2V=float(e[i,N2]),clumping=float(d['clumping_nH'][i]),flags=int(d['coarse_flags'][i])))
    return rows

def choose_samples(candidates,per_rep=24):
    """Retain controls/extrema and one per stratum globally; deduplicate levels.
    Prefer stronger density-squared signal within a reason across adaptive levels.
    """
    out=[]
    for rep in ('uniform64','uniform128','adaptive'):
        rows=[r for r in candidates if r['rep']==rep];chosen={}
        reasons=sorted({s for r in rows for s in r['reasons']},key=lambda s:(s.startswith('T_xi'),s))
        for reason in reasons:
            eligible=[r for r in rows if reason in r['reasons']]
            r=max(eligible,key=lambda r:(r['nH2V'],-r['n'],-r['id']))
            chosen[(r['n'],r['id'])]=r
        require(len(chosen)<=per_rep+4,'sample budget logic')
        out.extend(sorted(chosen.values(),key=lambda r:(r['n'],r['id'])))
    return out

def collect_members(chunks,dom,groups,lo,hi):
    """Gather EVERY eligible leaf of each chosen complete bin (one stream).
    A native row may appear in multiple representations; solve it only once.
    """
    byn={}
    for i,r in enumerate(groups):
        if r['complete']:byn.setdefault(r['n'],{}).setdefault(r['id'],[]).append(i)
    lookup={n:(np.array(sorted(d),np.int64),d) for n,d in byn.items()}
    members={i:[] for i,r in enumerate(groups) if r['complete']}
    values={}
    for q in chunks:
        p=q.prepared;c=p.cells
        ii=np.flatnonzero(q.flags==0);center=c.members['source_center_cm'][ii];width=c.members['source_width_cm'][ii]
        for n,(keys,mapper) in lookup.items():
            ids=flatten(np.floor((center-dom.left)/dom.width(n)).astype(np.int64),n)
            j=np.searchsorted(keys,ids);hit=(j<len(keys))&(keys[np.minimum(j,len(keys)-1)]==ids)
            if not np.any(hit):continue
            require(np.array_equal(dom.row_ids(center[hit],width[hit],n),ids[hit]),'sample native containment')
            for key,k in zip(ids[hit],ii[hit]):
                row=int(p.start+k);t=float(c.temperature[k])
                require(lo<=t<=hi,'sample native rate domain')
                values[row]=(t,float(p.hydrogen_density_adopted[k]),float(q.geometric_dilution_cm2_inv[k]),float(c.cell_volume[k]))
                for group in mapper[int(key)]:members[group].append(row)
    for i,rows in members.items():
        r=groups[i];require(len(rows)==len(set(rows))==r['count'],'complete native membership')
        t,nh,D,v=np.array([values[j] for j in rows]).T
        for a,b in ((v.sum(),r['volume']),((nh*v).sum()*dom.mass_per_H,r['mass']),
                    ((nh*v*t).sum()*dom.mass_per_H,r['mass']*r['T']),((nh*nh*v).sum(),r['nH2V']),
                    ((D*v).sum()/v.sum(),r['D_mean'])):
            require(math.isclose(a,b,rel_tol=2e-10),'sample native moment closure')
    return values,members

def compare_bin(f_coarse,ne_coarse,nh_coarse,volume,f_native,ne_native,nh_native,v_native,offsets):
    """Mass/H-number-weighted ion fractions; electron and ionic EM integrals.
    Ionic EM=∫ne*nH*f_i dV; multiply by abundance for real ion EM.
    Not a photon luminosity or emissivity, no clumping correction.
    """
    w=nh_native*v_native;w0=nh_coarse*volume
    require(math.isclose(float(w.sum()),float(w0),rel_tol=2e-10),'H-number closure')
    avg=np.sum(f_native*w[:,None],axis=0)/w.sum()
    native_em=np.sum(f_native*(w*ne_native)[:,None],axis=0)
    coarse_em=f_coarse*w0*ne_coarse
    tv=[];em=[]
    for l,u in zip(offsets[:-1],offsets[1:]):
        tv.append(float(.5*np.abs(avg[l:u]-f_coarse[l:u]).sum()))
        den=native_em[l:u].sum();require(den>0,'native EM')
        em.append(float(np.abs(native_em[l:u]-coarse_em[l:u]).sum()/den))
    ne_rel=abs(ne_coarse*volume/np.dot(ne_native,v_native)-1)
    return dict(max_element_TV=max(tv),element_TV=tv,relative_electron_number_error=float(ne_rel),
                max_element_ionic_EM_L1=max(em),element_ionic_EM_L1=em,
                native_fraction=avg,native_ionic_EM=native_em,coarse_ionic_EM=coarse_em)

def matched_descendants(d,rep,parents,lo,hi):
    """All eligible nested bins in each selected, complete 64^3 region.
    No partial or source-blocked bin silently promoted. Parent not crossing
    nuclear sphere implies no nested intersection. Explicitly reject mismatch.
    """
    if rep=='uniform64':return []
    n=int(d['n']);require(n>=64 and n%64==0,'nested grid resolution')
    from .bhw_coarsen import coords
    keys=flatten(coords(d['ids'],n)//(n//64),64)
    rows=[];flags=solve_mask(d,lo,hi);e=d['eligible_moments']
    for i,r in parents:
        hit=(keys==r['id'])&(d['eligible_count']>0)
        require(np.all(flags[hit]==0),'matched region contains unqualified child')
        for j in np.flatnonzero(hit):
            rows.append(dict(parent=i,rep=rep,n=n,id=int(d['ids'][j]),count=int(d['eligible_count'][j]),
                T=float(d['temperature_K'][j]),nh=float(d['nH_cm3'][j]),D=float(d['center_dilution_cm2_inv'][j]),
                mass=float(e[j,M]),volume=float(e[j,V])))
    return rows

def compare_region(f_coarse,ne_coarse,nh_coarse,v_coarse,f_native,ne_native,nh_native,v_native,offsets):
    """Same region resolved at two grids: exact H number and volume closure."""
    require(math.isclose(float(np.sum(v_coarse)),float(np.sum(v_native)),rel_tol=2e-10),'matched region volume closure')
    w=nh_coarse*v_coarse
    ne=float(np.dot(ne_coarse,v_coarse)/sum(v_coarse))
    # Weighted fraction for ionic mass; EM needs independent weighting.
    f=np.sum(f_coarse*w[:,None],axis=0)/sum(w)
    result=compare_bin(f,ne,float(sum(w)/sum(v_coarse)),float(sum(v_coarse)),
                      f_native,ne_native,nh_native,v_native,offsets)
    cem=np.sum(f_coarse*(w*ne_coarse)[:,None],axis=0)
    nem=result['native_ionic_EM'];em=[]
    for l,u in zip(offsets[:-1],offsets[1:]):
        em.append(float(np.abs(cem[l:u]-nem[l:u]).sum()/nem[l:u].sum()))
    result.update(coarse_ionic_EM=cem,element_ionic_EM_L1=em,max_element_ionic_EM_L1=max(em))
    return result
