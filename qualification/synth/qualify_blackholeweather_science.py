#!/usr/bin/env python3
"""M11.11 closure: fresh selected CIE, multiscale maps, PPV and FITS validation.

The fixture mode tests algorithms only. Real closure requires the original
snapshot, atomic data, accepted M11.8/10 NPZs, and Astropy. No changes to the
qualified atomic or native numerical kernels. Numerical convergence here means
nested bin conservation, not convergence of the hydrodynamic simulation.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import time
import numpy as np
import h5py
from scipy.special import ndtr
from chianti_tools import synth, cie, io, __version__
from chianti_tools.synth.readers._common import PC, KB
from chianti_tools.synth.model import _WEIGHTS
from chianti_tools.synth.spectra import _AMU
from qualify_multiline import DEFAULT_LINES, _peak_mib

TOL=1e-10

def announce(text):
    print('[M11.11] '+text,file=sys.stderr,flush=True)

def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(8*1024**2),b''):h.update(block)
    return h.hexdigest()

def l1(a,b):
    a,b=np.asarray(a,float),np.asarray(b,float)
    if a.shape!=b.shape: raise ValueError('Incompatible comparison shapes')
    den=np.abs(b).sum(); num=np.abs(a-b).sum()
    return float(num/den) if den else (0. if num==0 else float('inf'))

def rebin_map(a,n):
    """Conservative sums, not interpolation of surface brightness."""
    a=np.asarray(a); ny,nx=a.shape[-2:]
    if n<1 or ny%n or nx%n: raise ValueError('Non-nested spatial grid')
    return a.reshape(a.shape[:-2]+(n,ny//n,n,nx//n)).sum(axis=(-3,-1))

def rebin_spectral(a,n):
    a=np.asarray(a)
    if n<1 or len(a)%n: raise ValueError('Non-nested spectral grid')
    return a.reshape((n,len(a)//n)+a.shape[1:]).sum(axis=1)

def overlap(pos,width,axis,edges,depth=None):
    """Independent rectangular aperture fraction; not production footprints."""
    bounds={j:(edges[0],edges[-1]) for j in range(3) if j!='xyz'.index(axis)}
    if depth is not None: bounds['xyz'.index(axis)]=depth
    out=np.ones(len(pos))
    for j,(left,right) in bounds.items():
        lo=pos[:,j]-width[:,j]/2; hi=pos[:,j]+width[:,j]/2
        f=np.clip((np.minimum(hi,right)-np.maximum(lo,left))/width[:,j],0,1)
        f[(lo>=left)&(hi<=right)]=1.
        out*=f
    return out

def gaussian_moments(v,s,limit):
    """Unnormalized truncated Gaussian P, E[v 1_W], E[v² 1_W].

    Use the survival-function difference in the positive tail. The finite
    window has no artificial renormalization. Moments are aggregated before
    division; very remote underflowed tails have negligible weight.
    """
    a=(-limit-v)/s; b=(limit-v)/s
    p=np.where(a>=0,ndtr(-a)-ndtr(-b),ndtr(b)-ndtr(a))
    pa=np.exp(-a*a/2)/np.sqrt(2*np.pi); pb=np.exp(-b*b/2)/np.sqrt(2*np.pi)
    d=pa-pb
    return p,v*p+s*d,(v*v+s*s)*p+2*v*s*d+s*s*(a*pa-b*pb)

def moments(w,v,q):
    """Convert integrated power, first and second raw moments to mean/sigma."""
    if w<=0: return [float(w),None,None]
    mu=v/w; var=q/w-mu*mu
    if var < -1e-10*max(abs(q/w),mu*mu,1): raise ValueError('Negative moment variance')
    return [float(w),float(mu),float(np.sqrt(max(var,0.)))]

def profile_moments(q):
    p=q.profile().luminosity; v=q.velocity_centers_kms; w=p.sum()
    if not w: return [0.,None,None]
    u=float(np.dot(p,v)/w)
    return [float(w),u,float(np.sqrt(np.dot(p,(v-u)**2)/w))]

def merged_moments(w,mu,sigma):
    keep=w>0; w,mu,sigma=w[keep],mu[keep],sigma[keep]
    if not w.size: return [0.,None,None]
    if not np.isfinite(mu).all() or not np.isfinite(sigma).all(): raise ValueError('Invalid reference moments')
    total=w.sum(); mean=np.dot(w,mu)/total
    return [float(total),float(mean),float(np.sqrt(np.dot(w,sigma**2+(mu-mean)**2)/total))]

def moment_parity(a,b,tolerance):
    if l1(a[:1],b[:1])>TOL: return False
    if a[0]==0: return b[0]==0
    return bool(max(abs(a[i]-b[i]) for i in (1,2))<=tolerance)

def same_edges(a,b): return np.array_equal(a,b)

def read_raw(path,windows,indices,provenance,limits,chunk_size,branch_ratio):
    """One independent raw-HDF5 pass for window powers and spectral moments."""
    masses=np.array([_WEIGHTS[cie.ion_to_z_stage(provenance[i]['ion'])[0]]*_AMU for i in indices])
    totals={key:np.zeros(len(provenance)) for key in windows}
    vol={key:0. for key in windows}; mass={key:0. for key in windows}
    infinite=np.zeros((len(indices),3)); finite=np.zeros((len(indices),len(limits),3)); finite_lsf=np.zeros(3)
    branch_num=branch_den=0.; status_ok=True; source=np.zeros(len(provenance)); count=0
    with h5py.File(path,'r') as f:
        n=int(f.attrs['cells']); kind=json.loads(f.attrs['cell_metadata'])['kind']
        for start in range(0,n,chunk_size):
            sl=slice(start,min(start+chunk_size,n)); r=f['cells'][sl]; st=f['selection_status'][sl,:]; e=f['emissivity'][sl,:]
            if kind=='blackholeweather':
                pos=r['source_center_cm']; width=r['source_width_cm']; V=r['source_volume_cm3']; rho=r['density_g_cm3']; t=r['temperature_K']; vel=r['velocity_km_s']
            else:
                pos=r['position_cm']; width=r['width_cm']; V=r['cell_volume']; rho=r['mass_density']; t=r['temperature']; vel=r['velocity_cm_s']/1e5
            if np.any((st==4)|(st==5)): raise ValueError('Clipped temperatures are outside thermal qualification scope')
            known=st==1
            status_ok &= bool(np.isin(st,[0,1,2,3]).all() and np.isfinite(e[known]).all() and np.all(e[known]>=0) and np.isnan(e[~known]).all())
            powers=np.where(known,e,0.)*V[:,None]; source+=powers.sum(axis=0); count+=len(V)
            status_ok &= bool(np.array_equal(st[:,0],st[:,1]))
            branch_num+=float(np.abs(powers[:,0]-branch_ratio*powers[:,1]).sum())
            branch_den+=float(powers[:,0].sum())
            for key,(axis,edges,depth) in windows.items():
                frac=overlap(pos,width,axis,edges,depth); totals[key]+=(powers*frac[:,None]).sum(axis=0)
                vol[key]+=float(np.dot(V,frac)); mass[key]+=float(np.dot(V*rho,frac))
                if key!='central_y':continue
                for k,i in enumerate(indices):
                    w=powers[:,i]*frac; keep=w>0; w=w[keep]; v=vel[keep,1]; s=np.sqrt(KB*t[keep]/masses[k])/1e5
                    infinite[k]+=[w.sum(),np.dot(w,v),np.dot(w,v*v+s*s)]
                    for z,lim in enumerate(limits):
                        p,m1,m2=gaussian_moments(v,s,lim)
                        finite[k,z]+=[np.dot(w,p),np.dot(w,m1),np.dot(w,m2)]
                    if k==0:
                        p,m1,m2=gaussian_moments(v,np.hypot(s,20/np.sqrt(8*np.log(2))),limits[1])
                        finite_lsf += [np.dot(w,p),np.dot(w,m1),np.dot(w,m2)]
            if count==n or (count//1000000)!=(start//1000000):announce(f'raw audit: {count:,}/{n:,} cells')
    return dict(cells=count,source=source,windows=totals,volumes=vol,masses=mass,status_ok=status_ok,
        branching_error=branch_num/branch_den if branch_den else float('inf'),
        infinite=[moments(*x) for x in infinite],finite=[[moments(*x) for x in y] for y in finite],finite_lsf=moments(*finite_lsf))

def check_fits(q,obs,provenance,outdir,label):
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy import units as u
    checks={}
    for kind in ('velocity','wavelength','energy'):
        path=outdir/f'{label}_{kind}.fits.gz'
        synth.write_fits(obs or q,path,spectral_axis=kind,quantity='flux_density',distance_pc=1e7,
                         sky_center_deg=(180,30),sky_pa_deg=27,chianti_version=provenance['line'].get('chianti_version'),provenance=provenance)
        with fits.open(path,checksum=True) as f:
            f.verify('exception'); a=f['AXES'].data; ref=q.luminosity_cube[::-1] if kind=='energy' else q.luminosity_cube
            lum=f['LUMINOSITY'].data; widths=a['UPPER']-a['LOWER']; L=q.total_luminosity
            recovered=float((f['SCI'].data*widths[:,None,None]).sum()*4*np.pi*(1e7*PC)**2)
            w=WCS(f['SCI'].header,fobj=f); pix=np.column_stack((np.zeros(len(a)),np.zeros(len(a)),np.arange(len(a))))
            world=w.all_pix2world(pix,0); centers=(a['CENTER']*u.Unit(f['AXES'].columns['CENTER'].unit)).to_value(u.Unit(w.wcs.cunit[2]))
            mm=synth.moment_maps(q); good=mm.moment0>0
            good_mom=all(np.allclose(f[name].data[good],x[good],rtol=1e-12,atol=1e-8) for name,x in [('MOMENT1',mm.moment1),('MOMENT2',mm.moment2)])
            e=float(np.max(np.abs(w.all_world2pix(world,0)-pix)))
            center=w.all_pix2world([[*(w.wcs.crpix[:2]-1),0]],0)[0][:2]
            sky_ok=bool(np.allclose(center,[180,30],rtol=0,atol=1e-9))
            checks[kind]=dict(cube_L1=l1(lum,ref),flux_L1=l1([recovered],[L]),map_L1=l1(f['MOMENT0'].data,q.luminosity_map),pixel_roundtrip=e,checksums=all(h.verify_checksum()==1 and h.verify_datasum()==1 for h in f),
                provenance=synth.read_fits_provenance(path)==provenance,axis_centers=bool(np.allclose(world[:,2],centers,rtol=1e-12,atol=1e-10)),sky_center=sky_ok,moments=bool(good_mom),file=path.name,sha256=digest(path))
            u.Unit(f['SCI'].header['BUNIT'],format='fits')
    return checks

def fresh_replay(a,meta,edges,expected,gate,report):
    """Fresh raw snapshot CIE with same accepted scientific configuration."""
    specs=[synth.LineSpec(ion,float(w),int(n),float(d)) for ion,w,n,d in (s.split(',') for s in DEFAULT_LINES)]
    ev=synth.MultiLineCIE(synth.Composition.from_chianti(a.abund_file),specs,root=a.root,ioneq_path=a.ioneq,pop_solver='numpy',bounds='mask',sink_radius_pc=3.052,composition_metallicity_solar=1,allow_composition_mismatch=a.allow_composition_mismatch)
    count=0; errors=np.zeros(len(specs)); norm=np.zeros(len(specs)); status_ok=True; geometry_ok=True
    def source():
        nonlocal count,status_ok,geometry_ok
        # Strictly aligned source rows and old store; compare every cell's
        # calculated contribution and selection, not just integrated totals.
        from itertools import zip_longest
        for c,old in zip_longest(synth.iter_snapshot(a.snapshot,chunk_size=a.chunk_size),synth.iter_multiline_store(a.store,chunk_size=a.chunk_size)):
            if c is None or old is None:raise ValueError('Raw and store chunk counts differ')
            r=ev(c); b=old[0].cells; count+=len(c.cell_volume)
            geometry_ok &= all(np.array_equal(x,y) for x,y in zip((*c.position_cm,*c.width_cm,*c.velocity_cm_s,c.cell_volume,c.mass_density,c.temperature,c.pressure),(*b.position_cm,*b.width_cm,*b.velocity_cm_s,b.cell_volume,b.mass_density,b.temperature,b.pressure)))
            geometry_ok &= isinstance(c,synth.BlackHoleWeatherCells) and isinstance(b,synth.BlackHoleWeatherCells) and np.array_equal(c.members.view(np.uint8),b.members.view(np.uint8))
            for j,(x,y) in enumerate(zip(r,old)):
                status_ok &= np.array_equal(x.status,y.status) and np.array_equal(x.model_temperature,y.model_temperature,equal_nan=True)
                errors[j]+=np.dot(np.abs(x.contribution-y.contribution),c.cell_volume); norm[j]+=np.dot(y.contribution,c.cell_volume)
            yield r
            if count==meta['cells'] or count//1000000!=(count-len(c.cell_volume))//1000000: announce(f'fresh CIE: {count:,}/{meta["cells"]:,} cells')
    start=time.perf_counter(); new=synth.project_multiline(source(),axis='y',horizontal_edges_cm=edges,vertical_edges_cm=edges,backend=a.backend,threads=a.threads,chunk_size=a.chunk_size)
    # Paths can differ after relocating CHIANTI; compare scientific values and hashes.
    keys=('ion','matched_wavelength_A','lower_level','upper_level','nlevels_used','chianti_version','ioneq_sha256','collision_sha256','radiative_sha256','levels_sha256','temperature_bounds_K','bounds','abundances','composition_metallicity_solar','sink_radius_pc','sink_center_pc','allow_composition_mismatch','line_options','pop_solver','cache_model','predicate','region')
    def canonical(value):return json.loads(json.dumps(value,sort_keys=True,allow_nan=False))
    mismatches=[dict(line=i,keys=[k for k in keys if canonical(p.get(k))!=canonical(r.get(k))]) for i,(p,r) in enumerate(zip(new.provenance,meta['line_provenance']))]
    gate('fresh_atomic_provenance',not any(x['keys'] for x in mismatches) and len(new.provenance)==len(meta['line_provenance']))
    report['fresh_provenance_mismatches']=mismatches
    error=np.divide(errors,norm,out=np.where(errors==0,0.,np.inf),where=norm>0)
    me=[l1(x.luminosity_map,y.luminosity_map) for x,y in zip(new.maps,expected.maps)]
    gate('fresh_cell_geometry_status',count==meta['cells'] and geometry_ok and status_ok)
    gate('fresh_cell_power',max(error)<=TOL); gate('fresh_map_power',max(me)<=TOL)
    gate('fresh_phase_counts',np.array_equal(new.phase_status_cell_counts,expected.phase_status_cell_counts))
    report['fresh']=dict(seconds=time.perf_counter()-start,cells=count,cell_power_L1=error.tolist(),map_L1=me,cache=ev.cache_info(),snapshot_sha256=digest(a.snapshot),abundance_sha256=digest(a.abund_file))

def run(a):
    start=time.perf_counter(); out=a.products; out.mkdir(parents=True,exist_ok=False)
    meta=synth.multiline_store_metadata(a.store); prov=meta['line_provenance']; nl=len(prov)
    if nl!=5 or [p['ion'] for p in prov]!=['o_3','o_3','n_2','o_6','o_7']: raise ValueError('Expected ordered accepted five-line M11.8 store')
    if any(s['clipped_above']['cells'] or s['clipped_below']['cells'] for s in meta['line_summaries']):raise ValueError('Clipped-cell broadening not qualified')
    if not a.fixture and (meta['cells']!=20447232 or any(p.get('chianti_version')!='11.0.2' or p.get('bounds')!='mask' for p in prov)):raise ValueError('Real closure is scoped to accepted 88.82 Myr BHW/CHIANTI 11.0.2 store')
    ns=sorted(set(a.bins)); finest=ns[-1]; coarsest=ns[0]; channels=sorted(set(a.channels)); nchan=channels[-1]; limits=[a.vmax/2,a.vmax,a.vmax*2]
    if len(ns)<2 or len(channels)<2 or any(finest%n for n in ns) or any(nchan%n for n in channels) or nchan%4:raise ValueError('Require nested bins/channels, finest channels multiple of four')
    if not np.isfinite([a.vmax,a.micro_kpc,a.meso_kpc,a.fov_kpc,a.full_fov_kpc]).all() or min(ns+channels)<1 or not 0<a.vmax<299792.458/2 or not 0<a.micro_kpc<=a.meso_kpc<=a.fov_kpc<=a.full_fov_kpc:raise ValueError('Invalid geometry or spectral window')
    if any(i<0 or i>=nl for i in a.line_indices): raise ValueError('Invalid line index')
    # No hidden conversion of synthetic fixture into real-data acceptance.
    gates={}; report=dict(scope='synthetic fixture only, not CIE' if a.fixture else 'BlackHoleWeather selected optically thin CIE, not all physical emission',version=__version__,source=meta['source'],store_sha256=digest(a.store),reference_sha256=digest(a.reference_npz),kinematics_sha256=digest(a.reference_kinematics),line_provenance=prov,store_line_summaries=meta['line_summaries'],cells=meta['cells'],map_runs={},spectral_runs={},fits={},tolerances=dict(relative=TOL,independent_moment_kms=1e-6,finite_bin_bound='half bin width + 1e-6 km/s'),gates=gates)
    def gate(name,value):gates[name]=bool(value)
    if not a.fixture:
        evidence=Path(__file__).resolve().parent
        gate('archived_reference_identity',report['reference_sha256']==digest(evidence/'evidence_m11_8/workstation/bhw_multiline_xz.npz') and report['kinematics_sha256']==digest(evidence/'evidence_m11_10/workstation/bhw_phase_kinematics.npz'))
        for milestone,filename in [(8,'multiline_qualification.json'),(9,'native_synth_qualification.json'),(10,'kinematics_qualification.json')]:
            previous=json.loads((evidence/f'evidence_m11_{milestone}/workstation'/filename).read_text())
            gate(f'M11_{milestone}_archived_acceptance',previous['status']=='PASS' and bool(previous['gates']) and all(previous['gates'].values()))
        previous=json.loads((evidence/'evidence_m11_7/workstation/multiphase_qualification.json').read_text())
        gate('M11_7_archived_acceptance',len(previous)==3 and all(x['status']=='PASS' and len(x['gates'])==16 and all(x['gates'].values()) for x in previous.values()))
        previous=json.loads((evidence/'evidence_m11_9/workstation/native_pipeline_profile.json').read_text())
        gate('M11_9_archived_pipeline',previous['status']=='PASS' and len(previous['gates'])==3 and all(previous['gates'].values()))
        gate('historical_milestone_status',all('ACCEPTED' in (evidence/f'M11_{i}_STATUS.md').read_text().splitlines()[2] for i in range(1,11)))
    def grid(fov,n):return np.linspace(-fov/2,fov/2,n+1)*1000*PC
    def project(axis,fov,n,depth=None):
        e=grid(fov,n); t=time.perf_counter(); m=synth.project_multiline(synth.iter_multiline_store(a.store,chunk_size=a.chunk_size),axis=axis,horizontal_edges_cm=e,vertical_edges_cm=e,depth_cm=depth,backend=a.backend,threads=a.threads,chunk_size=a.chunk_size)
        return m,time.perf_counter()-t
    # Same-upper-level branching ratio from actual radiative data, independent
    # of populations; synthetic fixtures have a declared artificial ratio.
    if a.fixture: ratio=1/.346; ratio_source='fixture artificial powers ratio 1/0.346'
    else:
        gate('shared_upper_level',prov[0]['upper_level']==prov[1]['upper_level'] and prov[0]['lower_level']!=prov[1]['lower_level'])
        path=io.ion_path(a.root,'o',3)/'o_3.wgfa'; h=digest(path); gate('branch_radiative_hash',all(p['radiative_sha256']==h for p in prov[:2]))
        rec=io.read_aij_raw(path)
        def rate(p):
            r=[x for x in rec if (x.lower,x.upper)==(p['lower_level'],p['upper_level']) and abs(abs(x.wavelength)-p['matched_wavelength_A'])<1e-5]
            if len(r)!=1 or r[0].a_value<=0:raise ValueError('Ambiguous branching transition')
            return r[0].a_value/p['matched_wavelength_A']
        ratio=rate(prov[0])/rate(prov[1]); ratio_source='matched CHIANTI A_ul / vacuum wavelength'
    report['branch_ratio']=dict(expected=ratio,source=ratio_source)
    windows={f'central_{axis}':(axis,grid(a.fov_kpc,coarsest),None) for axis in 'xyz'}
    windows.update({f'full_{axis}':(axis,grid(a.full_fov_kpc,coarsest),None) for axis in 'xyz'})
    for label,fov in [('meso_y',a.meso_kpc),('micro_y',a.micro_kpc)]:
        depth=tuple(np.array([-fov/2,fov/2])*1000*PC); windows[label]=('y',grid(fov,coarsest),depth)
    announce('Independent HDF5 aperture, branch and continuous velocity-moment audit')
    raw=read_raw(a.store,windows,a.line_indices,prov,limits,a.chunk_size+13,ratio)
    gate('raw_status_count',raw['status_ok'] and raw['cells']==meta['cells']); gate('raw_source_power',max(l1([x],[s['calculated_luminosity_erg_s']]) for x,s in zip(raw['source'],meta['line_summaries']))<=TOL)
    gate('cell_branch_ratio',raw['branching_error']<=TOL);report['branch_ratio']['cell_L1']=raw['branching_error']
    def map_checks(m,key,elapsed,n):
        powers=[x.total_luminosity for x in m.maps]; volume=m.maps[0].volume_map_cm3.sum(); ref=raw['windows'][key]
        e=max(l1([x],[y]) for x,y in zip(powers,ref)); vol=l1([volume],[raw['volumes'][key]])
        tag=f'{key}_{n}'; gate(tag+'_aperture',max(e,vol)<=TOL); gate(tag+'_budget',all(l1([x.total_luminosity+x.lost_luminosity],[x.input_luminosity])<=TOL for x in m.maps))
        br=l1(m.maps[0].luminosity_map,ratio*m.maps[1].luminosity_map);gate(tag+'_branch',br<=TOL)
        report['map_runs'][tag]=dict(seconds=elapsed,luminosity=powers,volume_cm3=float(volume),mass_g=raw['masses'][key],raw_power_L1=e,raw_volume_L1=vol,branch_L1=br)
    announce(f'Central y: {finest}² reference map'); fine,elapsed=project('y',a.fov_kpc,finest);map_checks(fine,'central_y',elapsed,finest)
    synth.write_multiline_maps_npz(out/f'central_y_{finest}.npz',fine)
    with np.load(a.reference_npz,allow_pickle=False) as f:
        rn=len(f['horizontal_edges_cm'])-1; common=min(rn,finest)
        if rn%common or finest%common or str(f['los_axis'])!='y' or f['depth_cm'].size or not same_edges(f['horizontal_edges_cm'],grid(a.fov_kpc,rn)) or not same_edges(f['vertical_edges_cm'],grid(a.fov_kpc,rn)):raise ValueError('Incompatible accepted map geometry')
        gate('accepted_map_identity',np.array_equal(f['ions'],[p['ion'] for p in prov]) and np.array_equal(f['wavelengths_A'],[p['matched_wavelength_A'] for p in prov]) and int(f['input_cells'])==meta['cells'])
        errs=[l1(rebin_map(x.luminosity_map,common),rebin_map(y,common)) for x,y in zip(fine.maps,f['luminosity_map'])]
        gate('accepted_maps',max(errs+[l1(rebin_map(fine.maps[0].volume_map_cm3,common),rebin_map(f['volume_map_cm3'],common))])<=TOL)
        gate('accepted_phase_status',np.array_equal(f['phase_status_cell_counts'],fine.phase_status_cell_counts) and max(l1(getattr(fine,k),f[k]) for k in ('phase_status_mass_g','phase_status_volume_cm3','phase_calculated_luminosity_erg_s'))<=TOL)
        report['accepted_map_L1']=errs
    for n in ns[:-1]:
        announce(f'Central y: independent {n}² map'); m,elapsed=project('y',a.fov_kpc,n);map_checks(m,'central_y',elapsed,n)
        es=[l1(x.luminosity_map,rebin_map(y.luminosity_map,n)) for x,y in zip(m.maps,fine.maps)]
        gate(f'nested_spatial_{n}',max(es+[l1(m.maps[0].volume_map_cm3,rebin_map(fine.maps[0].volume_map_cm3,n))])<=TOL)
        report['map_runs'][f'central_y_{n}']['nested_L1']=es
        synth.write_multiline_maps_npz(out/f'central_y_{n}.npz',m)
    for key,(axis,e,dep) in windows.items():
        if key=='central_y':continue
        fov=a.micro_kpc if key.startswith('micro') else a.meso_kpc if key.startswith('meso') else a.full_fov_kpc if key.startswith('full') else a.fov_kpc
        announce(key); m,elapsed=project(axis,fov,coarsest,dep);map_checks(m,key,elapsed,coarsest)
        if key.startswith('full'):
            gate(key+'_full_domain',all(l1([x.total_luminosity],[x.input_luminosity])<=TOL for x in m.maps) and l1([m.maps[0].volume_map_cm3.sum()],[meta['volume_cm3']])<=TOL)
        synth.write_multiline_maps_npz(out/f'{key}_{coarsest}.npz',m)
        del m
    # Independent intrinsic moments vs accepted M11.10 on exactly same aperture.
    with np.load(a.reference_kinematics,allow_pickle=False) as k:
        if str(k['los_axis'])!='y' or int(k['los_sign'])!=1 or float(k['systemic_velocity_kms'])!=0 or k['depth_cm'].size or not np.allclose(k['horizontal_edges_cm'][[0,-1]],grid(a.fov_kpc,1),rtol=1e-14,atol=0) or not np.allclose(k['vertical_edges_cm'][[0,-1]],grid(a.fov_kpc,1),rtol=1e-14,atol=0):raise ValueError('Incompatible accepted kinematic aperture')
        km=json.loads(str(k['metadata_json']));gate('accepted_kinematics_identity',bool(km['thermal']) and km['instrumental_fwhm_kms']==0 and int(k['source_cell_count'])==meta['cells'] and np.array_equal(k['ions'],[p['ion'] for p in prov]) and np.array_equal(k['wavelengths_A'],[p['matched_wavelength_A'] for p in prov]))
        for j,i in enumerate(a.line_indices):
            mr=merged_moments(k['aperture_weight'][i+2],k['aperture_centroid_kms'][i+2],k['aperture_line_sigma_kms'][i+2]);gate(f'line_{i}_intrinsic_moments',moment_parity(raw['infinite'][j],mr,1e-6))
    if a.snapshot:announce('Fresh raw snapshot CIE replay');fresh_replay(a,meta,grid(a.fov_kpc,finest),fine,gate,report)
    # Direct fine/wide PPV and independently generated coarse grids. Compare
    # exact nested channel sums, finite-window analytic moments, and report
    # finite-tail moment offsets instead of demanding them vanish.
    e=grid(a.fov_kpc,coarsest)
    spectral_arrays={}
    with tempfile.TemporaryDirectory(prefix='ct-m1111-',dir=a.scratch) as td:
        for j,i in enumerate(a.line_indices):
            p=prov[i]; label=f'line_{i}'; line_report={};report['spectral_runs'][label]=line_report
            def cube(lim,n,thermal=True,lsf=0,spatial_bins=None):
                sn=coarsest if spatial_bins is None else spatial_bins
                se=e if sn==coarsest else grid(a.fov_kpc,sn)
                return synth.ppv_amr(synth.iter_multiline_contribution(a.store,i,chunk_size=a.chunk_size),np.linspace(-lim,lim,n+1),ion=p['ion'],wavelength=p['matched_wavelength_A'],axis='y',horizontal_edges_cm=se,vertical_edges_cm=se,thermal=thermal,instrumental_fwhm_kms=lsf,backend=a.backend,threads=a.threads,chunk_size=a.chunk_size,output_dir=Path(td)/f'{i}_{lim}_{n}_{thermal}_{lsf}_{sn}')
            def audit(q,lim,ref,name):
                got=profile_moments(q); half=float(np.max(np.diff(q.velocity_edges_kms))/2); full=raw['infinite'][j]
                gate(name+'_budget',l1([q.total_luminosity+q.lost_luminosity],[q.input_luminosity])<=TOL and l1([q.sky_luminosity],[full[0]])<=TOL and l1([q.spectral_lost_luminosity+q.total_luminosity],[full[0]])<=TOL)
                gate(name+'_finite_moments',moment_parity(got,ref,half+1e-6))
                spectral_arrays[name+'_velocity_edges_kms']=q.velocity_edges_kms
                spectral_arrays[name+'_profile_erg_s']=q.profile().luminosity
                spectral_arrays[name+'_moments']=np.asarray(got,float)
                spectral_arrays[name+'_continuous_moments']=np.asarray(ref,float)
                spectral_arrays[name+'_infinite_moments']=np.asarray(full,float)
                line_report[name]=dict(window_kms=[-lim,lim],channels=len(q.velocity_centers_kms),bin_width_kms=2*half,ppv_moments=got,continuous_window_moments=ref,infinite_moments=full,spectral_loss=float(q.spectral_lost_luminosity),retained_fraction=q.total_luminosity/full[0] if full[0] else None)
            announce(f'{label} wide thermal PPV'); wide=cube(limits[2],2*nchan);audit(wide,limits[2],raw['finite'][j][2],label+'_wide')
            announce(f'{label} standard thermal PPV'); std=cube(a.vmax,nchan);audit(std,a.vmax,raw['finite'][j][1],label+'_standard')
            s=nchan//2;err=l1(std.luminosity_cube,wide.luminosity_cube[s:s+nchan]);gate(label+'_nested_window',err<=TOL);line_report['nested_window_L1']=err
            # A finite spectral window may only remove calculated pixel power.
            sky=rebin_map(fine.maps[i].luminosity_map,coarsest); residual=sky-std.luminosity_map
            gate(label+'_sky_map_budget',float(np.maximum(-residual,0).sum())<=TOL*sky.sum() and abs(float(residual.sum())-std.spectral_lost_luminosity)<=TOL*sky.sum())
            spectral_arrays[label+'_sky_map_erg_s']=sky
            mm=synth.moment_maps(std)
            for name,arr in [('moment0',mm.moment0),('moment1',mm.moment1),('moment2',mm.moment2)]:spectral_arrays[label+'_'+name]=arr
            for n in channels[:-1]:
                announce(f'{label} coarse spectral {n}'); coarse=cube(a.vmax,n);audit(coarse,a.vmax,raw['finite'][j][1],f'{label}_channels_{n}')
                err=l1(coarse.luminosity_cube,rebin_spectral(std.luminosity_cube,n));gate(f'{label}_nested_channels_{n}',err<=TOL);line_report[f'channels_{n}_L1']=err
                if j==0 and n==channels[0]:
                    for sn in ns[1:]:
                        announce(f'{label} spatial PPV {sn}² x {n} channels'); high=cube(a.vmax,n,spatial_bins=sn)
                        err=l1(rebin_map(high.luminosity_cube,coarsest),coarse.luminosity_cube)
                        gate(f'{label}_nested_ppv_spatial_{sn}',err<=TOL and l1([high.total_luminosity+high.lost_luminosity],[high.input_luminosity])<=TOL)
                        line_report[f'spatial_ppv_{sn}_L1']=err;del high
                del coarse
            announce(f'{label} narrow thermal PPV'); narrow=cube(limits[0],nchan//2);audit(narrow,limits[0],raw['finite'][j][0],label+'_narrow')
            s=nchan//4;gate(label+'_nested_narrow_window',l1(narrow.luminosity_cube,std.luminosity_cube[s:s+nchan//2])<=TOL)
            gate(label+'_window_monotonic',narrow.total_luminosity<=std.total_luminosity*(1+TOL) and std.total_luminosity<=wide.total_luminosity*(1+TOL))
            # Instrument response is applied only once to a thermal-only cube.
            # The idealized PSF and LSF are test parameters, not calibration.
            if j==0:
                announce('Instrument response and FITS/WCS'); obs=synth.observe(std,distance_pc=1e7,psf_fwhm_pc=2*(e[1]-e[0])/PC,lsf_fwhm_kms=20.)
                gate('instrument_budget',l1([obs.cube.total_luminosity+obs.spatial_lost_luminosity+obs.spectral_lost_luminosity],[std.total_luminosity])<=TOL)
                direct=cube(a.vmax,nchan,lsf=20.);expected=raw['infinite'][j].copy();expected[2]=float(np.hypot(expected[2],20/np.sqrt(8*np.log(2))))
                gate('direct_lsf_budget',l1([direct.total_luminosity+direct.lost_luminosity],[direct.input_luminosity])<=TOL)
                gate('direct_lsf_finite_moments',moment_parity(profile_moments(direct),raw['finite_lsf'],a.vmax/nchan+1e-6))
                # Separable linear response: compare sequential PSF then LSF
                # against the single combined response, with identical edges.
                psf_only=synth.observe(std,psf_fwhm_pc=obs.psf_fwhm_pc)
                sequential=synth.observe(psf_only.cube,lsf_fwhm_kms=20.)
                gate('instrument_separable_parity',l1(sequential.cube.luminosity_cube,obs.cube.luminosity_cube)<=TOL)
                del psf_only,sequential
                spectral_arrays['instrument_profile_erg_s']=obs.cube.profile().luminosity
                spectral_arrays['direct_lsf_profile_erg_s']=direct.profile().luminosity
                spectral_arrays['instrument_velocity_edges_kms']=obs.cube.velocity_edges_kms
                gate('instrument_fwhm',obs.cube.instrumental_fwhm_kms==20 and direct.instrumental_fwhm_kms==20 and std.instrumental_fwhm_kms==0)
                try:synth.observe(direct,lsf_fwhm_kms=20.)
                except ValueError:gate('double_lsf_rejected',True)
                else:gate('double_lsf_rejected',False)
                report['instrument']=dict(psf_fwhm_pc=list(obs.psf_fwhm_pc),lsf_fwhm_kms=20,source=std.total_luminosity,observed=obs.cube.total_luminosity,spatial_loss=obs.spatial_lost_luminosity,spectral_loss=obs.spectral_lost_luminosity,direct_lsf_moments=profile_moments(direct),expected_infinite_lsf_moments=expected,continuous_finite_lsf_moments=raw['finite_lsf'])
                if not a.skip_fits:
                    base=dict(schema='chianti-tools-selected-ppv-provenance-v1',scope=report['scope'],source=meta['source'],store_sha256=report['store_sha256'],line=p,line_summary=meta['line_summaries'][i],power_semantics=meta['power_semantics'],deposition=std.deposition,axis='y',los_sign=std.los_sign,depth_cm=None,spatial_edges_cm=e.tolist(),velocity_edges_kms=std.velocity_edges_kms.tolist(),thermal=True,input_luminosity=std.input_luminosity,sky_luminosity=std.sky_luminosity,spatial_lost_luminosity=std.spatial_lost_luminosity,spectral_lost_luminosity=std.spectral_lost_luminosity,prebin_lsf_fwhm_kms=0,qualification_version=__version__,distance_pc=1e7,sky_center_deg=[180,30],sky_pa_deg=27,sky_frame_scope='illustrative synthetic sky placement; not measured source coordinates')
                    for name,q,ob,pv in [('intrinsic',std,None,base),('observed',obs.cube,obs,{**base,'instrument':report['instrument'],'distance_pc':1e7,'sky_center_deg':[180,30],'sky_pa_deg':27,'response_scope':'idealized Gaussian, not calibrated instrument'})]:
                        checks=check_fits(q,ob,pv,out,name);report['fits'][name]=checks
                        for kind,x in checks.items():gate('fits_'+name+'_'+kind,max(x['cube_L1'],x['flux_L1'],x['map_L1'])<=1e-12 and x['pixel_roundtrip']<=1e-5 and all(x[k] for k in ('checksums','provenance','axis_centers','sky_center','moments')))
                del obs,direct
            del wide,std,narrow
    report['status']='FAIL' if not all(gates.values()) else ('PASS_FIXTURE' if a.fixture else 'PASS_REPLAY_ONLY' if a.replay_only or not a.snapshot or a.skip_fits else 'PASS')
    from chianti_tools.synth.multiline_products import _save_npz
    keys=list(report['map_runs']); spectral_arrays.update(map_labels=np.asarray(keys),map_luminosities_erg_s=np.asarray([report['map_runs'][k]['luminosity'] for k in keys]),map_volumes_cm3=np.asarray([report['map_runs'][k]['volume_cm3'] for k in keys]),map_masses_g=np.asarray([report['map_runs'][k]['mass_g'] for k in keys]),ions=np.asarray([p['ion'] for p in prov]),wavelengths_A=np.asarray([p['matched_wavelength_A'] for p in prov]),line_indices=np.asarray(a.line_indices),source_luminosities_erg_s=raw['source'],horizontal_edges_cm=e,vertical_edges_cm=e,metadata_json=json.dumps(dict(schema='chianti-tools-m11-closure-v1',scope=report['scope'],status=report['status'],power_semantics=meta['power_semantics'],store_sha256=report['store_sha256'],fov_kpc=a.fov_kpc,full_fov_kpc=a.full_fov_kpc,micro_kpc=a.micro_kpc,meso_kpc=a.meso_kpc,relative_tolerance=TOL,moment_order=['luminosity_erg_s','centroid_kms','dispersion_kms'])))
    _save_npz(out/'science_diagnostics.npz',**spectral_arrays)
    report['gate_count']=len(gates); report['peak_rss_mib']=_peak_mib();report['seconds']=time.perf_counter()-start
    return report

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('store','reference-npz','reference-kinematics','out','products'):p.add_argument('--'+k,type=Path,required=True)
    for k in ('snapshot','root','ioneq','abund-file','scratch'):p.add_argument('--'+k,type=Path)
    p.add_argument('--allow-composition-mismatch',action='store_true');p.add_argument('--fixture',action='store_true');p.add_argument('--replay-only',action='store_true');p.add_argument('--skip-fits',action='store_true')
    p.add_argument('--bins',type=int,nargs='+',default=[128,256,512]);p.add_argument('--channels',type=int,nargs='+',default=[50,100,200]);p.add_argument('--vmax',type=float,default=1000.);p.add_argument('--line-indices',type=int,nargs='+',default=[0,3,4]);p.add_argument('--fov-kpc',type=float,default=20.);p.add_argument('--full-fov-kpc',type=float,default=100.);p.add_argument('--micro-kpc',type=float,default=.2);p.add_argument('--meso-kpc',type=float,default=2.)
    p.add_argument('--backend',choices=['python','cpp'],default='cpp');p.add_argument('--threads',type=int,default=8);p.add_argument('--chunk-size',type=int,default=65536)
    a=p.parse_args()
    if a.out.exists() or a.products.exists():p.error('Use new output paths')
    if not a.fixture and not a.root:p.error('Real branching-ratio audit requires --root')
    if not a.fixture and not a.replay_only and (not all((a.snapshot,a.root,a.ioneq,a.abund_file)) or a.skip_fits):p.error('Full closure requires original snapshot, root, ioneq, abundance and FITS; use --replay-only for partial qualification')
    if a.fixture and a.snapshot:p.error('Fixture mode cannot use a real snapshot')
    if a.snapshot and not all((a.root,a.ioneq,a.abund_file)):p.error('Fresh CIE needs root, ioneq and abundance paths')
    if not a.skip_fits:
        try:import astropy
        except ImportError:p.error('Astropy required; --fixture/--replay-only --skip-fits is partial validation only')
    if min(a.threads,a.chunk_size)<1 or len(set(a.line_indices))!=len(a.line_indices):p.error('Invalid threads, chunks or repeated lines')
    if a.backend=='python' and a.threads!=1:p.error('Python backend requires --threads 1')
    if not a.fixture and not a.replay_only and (a.bins!=[128,256,512] or a.channels!=[50,100,200] or a.line_indices!=[0,3,4] or a.fov_kpc!=20 or a.full_fov_kpc!=100 or a.micro_kpc!=.2 or a.meso_kpc!=2 or a.vmax!=1000):p.error('Full closure requires canonical grids, windows and representative lines; use --replay-only for other configurations')
    report=run(a)
    # Nonfinite errors are failures; encode them as strings, never nonstandard JSON.
    def clean(x):
        if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
        if isinstance(x,(list,tuple)):return [clean(v) for v in x]
        if isinstance(x,(float,np.floating)) and not np.isfinite(x):return str(x)
        if isinstance(x,np.generic):return x.item()
        return x
    encoded=json.dumps(clean(report),indent=2,allow_nan=False)+'\n';a.out.write_text(encoded);print(encoded);announce(report['status']);return int(report['status']=='FAIL')

if __name__=='__main__':raise SystemExit(main())
