"""Bounded, rank-independent Uniform-grid population checkpoint primitives."""
import json
import os
import shutil
import zipfile
from pathlib import Path
import numpy as np
from .bhw_prepare import digest, require
from .bhw_coarsen import V, M, MT, NO_ELIGIBLE, SOURCE_INTERSECTION
from .bhw_coarse_pie import solve_mask
from .bhw_pie import PopulationResult

KEYS = ('ids','native_count','eligible_count','eligible_moments','coarse_flags',
        'eligible_for_coarse_trial','temperature_K','nH_cm3','center_dilution_cm2_inv')
FIELDS = ('fractions','electron_density','stationarity','charge_error',
          'feedback_error','steps','missing_auger_fraction')

def stage(path, record, dest):
    """Extract only exact accepted NPY members; ranks map read-only arrays."""
    require(path.name == record['file'] and path.stat().st_size == record['bytes']
            and digest(path) == record['sha256'], 'uniform product identity')
    with zipfile.ZipFile(path) as z:
        require(len(z.namelist()) == len(set(z.namelist())), 'duplicate NPZ member')
        for k in ('n',)+KEYS:
            with z.open(k+'.npy') as src, (dest/(k+'.npy')).open('xb') as dst:
                shutil.copyfileobj(src,dst,1024*1024)
    require(digest(path)==record['sha256'], 'uniform product changed while staging')

class UniformGrid:
    def __init__(self, directory, record, domain, lo, hi, batch):
        self.a={k:np.load(directory/(k+'.npy'),mmap_mode='r',allow_pickle=False) for k in ('n',)+KEYS}
        self.n=int(self.a['n']);self.rows=self.n**3;self.batch=batch
        self.dom=domain;self.lo=lo;self.hi=hi
        require(1<=batch<=8192 and self.n==record['summary']['n'] and self.rows==record['summary']['bins'],'grid size')
        require(all(self.a[k].shape==(self.rows,) for k in KEYS if k!='eligible_moments')
                and self.a['eligible_moments'].ndim==2 and self.a['eligible_moments'].shape[0]==self.rows,'grid shapes')
        self.chunks=(self.rows+batch-1)//batch
    def read(self,i):
        require(0<=i<self.chunks,'chunk bounds')
        start=i*self.batch;stop=min(start+self.batch,self.rows)
        d={k:self.a[k][start:stop] for k in KEYS}
        ids=d['ids'];e=d['eligible_moments'];valid=d['eligible_count']>0
        hit=self.dom.intersection(ids,self.n);usable=d['eligible_for_coarse_trial']
        require(np.array_equal(ids,np.arange(start,stop)) and usable.dtype==np.bool_,'dense grid IDs/mask')
        require(np.all(d['eligible_count']>=0) and np.all(d['native_count']>=d['eligible_count']),'native counts')
        require(np.isfinite(e).all() and np.all(e[:,V]>=0) and np.all(e[:,M]>=0)
                and np.array_equal(valid,e[:,V]>0) and np.array_equal(valid,e[:,M]>0),'moments')
        require(np.array_equal(usable,valid&~hit) and np.array_equal(valid,(d['coarse_flags']&NO_ELIGIBLE)==0)
                and np.array_equal(hit,(d['coarse_flags']&SOURCE_INTERSECTION)!=0),'eligibility')
        require(np.allclose(d['temperature_K'][valid],e[valid,MT]/e[valid,M],rtol=2e-12,atol=0)
                and np.allclose(d['nH_cm3'][valid],e[valid,M]/(e[valid,V]*self.dom.mass_per_H),rtol=2e-12,atol=0),'state closure')
        r=np.linalg.norm(self.dom.center(ids[usable],self.n)-self.dom.source,axis=1)
        require(np.allclose(d['center_dilution_cm2_inv'][usable],1/(4*np.pi*r*r),rtol=2e-12,atol=0),'dilution')
        flags=solve_mask(d,self.lo,self.hi);ix=flags==0
        states=np.column_stack([d[k][ix] for k in ('temperature_K','nH_cm3','center_dilution_cm2_inv')])
        require(np.isfinite(states).all() and np.all(states>0),'solver states')
        return dict(ids=ids,coarse_flags=d['coarse_flags'],solve_flags=flags,solved_ids=ids[ix],
                    states=states,native_count=d["native_count"],eligible_count=d["eligible_count"],
                    eligible_volume_cm3=e[:,V],eligible_mass_g=e[:,M]),int(d['eligible_count'].sum()),int(usable.sum())
    def audit(self,record):
        native=usable=solved=all_native=trial_native=0
        mass=volume=0.0
        for i in range(self.chunks):
            data,a,b=self.read(i);native+=a;usable+=b;solved+=len(data['states'])
            all_native+=int(data["native_count"].sum())
            trial_native+=int(data["eligible_count"][data["solve_flags"]!=1].sum())
            mass+=float(data["eligible_mass_g"].sum());volume+=float(data["eligible_volume_cm3"].sum())
        s=record['summary']
        require(native==s['eligible_native_cells'] and usable==s['coarse_trial_bins'],'full grid count closure')
        if 'native_cells' in s:
            require(all_native==s['native_cells'] and trial_native==s['coarse_trial_native_cells'], 'native count closure')
            require(np.isclose(mass,s['eligible_moments'][M],rtol=2e-10,atol=0) and
                    np.isclose(volume,s['eligible_moments'][V],rtol=2e-10,atol=0),'eligible mass/volume closure')
        return dict(rows=self.rows,native_cells=all_native,eligible_native_cells=native,trial_bins=usable,
                    trial_native_cells=trial_native,rate_supported_bins=solved,eligible_mass_g=mass,eligible_volume_cm3=volume)

def syncdir(path):
    fd=os.open(path,os.O_DIRECTORY)
    try: os.fsync(fd)
    finally: os.close(fd)

def atomic(path,writer):
    tmp=path.with_name(path.name+'.tmp')
    with tmp.open('xb') as f:
        writer(f);f.flush();os.fsync(f.fileno())
    os.link(tmp,path) # no overwrite, even in case of competing process
    tmp.unlink();syncdir(path.parent)

def write_json(path,obj):
    atomic(path,lambda f:f.write((json.dumps(obj,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()))

def paths(root,i):
    p=root/f'chunk-{i:06d}.npz'
    return p,p.with_suffix('.json')

def validate(x,states,layout,ab):
    n=len(states)
    require(x.fractions.shape==(n,layout.offsets[-1]) and all(getattr(x,k).shape==(n,) for k in FIELDS[1:]),'population shapes')
    require(all(np.isfinite(getattr(x,k)).all() and np.all(getattr(x,k)>=0) for k in FIELDS),'finite nonnegative results')
    require(np.all(x.stationarity<=1e-9) and np.all(x.feedback_error<=1e-9) and np.all(x.charge_error<=2e-10),'solver residuals')
    ne=np.zeros(n)
    for ai,l,u in zip(ab,layout.offsets[:-1],layout.offsets[1:]):
        require(np.allclose(x.fractions[:,l:u].sum(1),1,rtol=0,atol=2e-10),'element normalization')
        ne+=ai*(x.fractions[:,l:u]@np.arange(u-l))
    require(np.all(x.electron_density>0) and np.allclose(x.electron_density,ne*states[:,1],rtol=2e-10,atol=0),'charge closure')
    require(x.cx_outside>=0 and x.cx_invalid>=0,'CX counters')

def commit(root,i,inputs,identity,x):
    p,r=paths(root,i)
    require(not p.exists() and not r.exists(),'refuse overwrite')
    atomic(p,lambda f:np.savez(f,**inputs,**{k:getattr(x,k) for k in FIELDS},
                               cx_outside=x.cx_outside,cx_invalid=x.cx_invalid))
    write_json(r,dict(identity=identity,chunk=i,sha256=digest(p),rows=len(inputs['ids']),solved=len(inputs['states'])))

def read(root,i,inputs,identity):
    p,r=paths(root,i)
    require(p.is_file() and r.is_file(),'incomplete checkpoint')
    expected=dict(identity=identity,chunk=i,sha256=digest(p),rows=len(inputs['ids']),solved=len(inputs['states']))
    require(json.loads(r.read_text())==expected,'checkpoint receipt mismatch')
    with np.load(p,allow_pickle=False) as z:
        require(set(z.files)==set(inputs)|set(FIELDS)|{'cx_outside','cx_invalid'},'checkpoint fields')
        require(all(np.array_equal(z[k],v) for k,v in inputs.items()),'checkpoint input mismatch')
        return PopulationResult(*(z[k] for k in FIELDS),int(z['cx_outside']),int(z['cx_invalid']))

def inventory(root,limit):
    names={p.name for p in root.iterdir()}-{'run.json','.lock'}
    existing=[]
    for i in range(limit):
        p,r=paths(root,i)
        if p.name in names or r.name in names:
            require({p.name,r.name}<=names,'orphan checkpoint; inspect before recovery')
            names-={p.name,r.name};existing.append(i)
    require(not names,'unexpected checkpoint files: '+str(sorted(names)))
    return existing
