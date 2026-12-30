#!/usr/bin/env python3
"""M12.14.1 application suite: frozen physical BHW products, common geometry,
and a bounded native all-33 intrinsic projection pilot. No old solve replay."""
import argparse, csv, hashlib, json, math, os, resource, sys, tarfile, time, zipfile
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / 'frozen-references'
F5 = REF / 'v0.6.11-M12.11.5'
F6 = REF / 'v0.6.11-M12.11.6'
F1 = REF / 'v0.6.12-M12.12.1'
F8 = REF / 'v0.6.8-BHW-Uniform64-full33'
F9 = REF / 'v0.6.9-M12.9.7'
F7 = REF / 'v0.6.11-M12.11.8/closeout-evidence'
SPEC = ROOT / 'examples/bhw_uniform64/reference_inputs.json'
SED = ROOT / 'examples/sed/pg1211_spectrum.dat'
PC = 3.0856775814913673e18
MiB = 1024**2
RTOL = 2e-8
PLAN_BYTES = 512*MiB
RSS_LIMIT = 1024*MiB

def need(ok, message):
    if not ok:
        raise ValueError(message)

def read(p): return json.loads(Path(p).read_text())

def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda: f.read(MiB), b''):
            h.update(block)
    return h.hexdigest()

def exact(p, expected):
    need(Path(p).is_file() and sha(p) == expected, 'identity mismatch: '+str(p))

def verify_source():
    prior=ROOT/'M12.13.6-FROZEN-SHA256SUMS.json'
    exact(prior,'fdb0f3b5e1d6c0c93e49ecfca7d0cdca1db594f885f6c3ad66e7fadd48d08b0c')
    now=ROOT/'M12.14.1-CANDIDATE-SHA256SUMS.json'
    a,b=read(prior),read(now)
    allowed={'CHANGELOG.md','pyproject.toml','src/chianti_tools/__init__.py'}
    need(len(a)==1890 and set(a)<=set(b) and {k for k,v in a.items() if b[k]!=v}==allowed,'unexpected predecessor drift')
    for k,v in b.items(): exact(ROOT/k,v)
    need(all(str(p.relative_to(ROOT)) in b for p in (ROOT/'src/chianti_tools').rglob('*.py')),'unmanifested package Python')
    return dict(entries=len(b),candidate_manifest_sha256=sha(now),predecessor_manifest_sha256=sha(prior))

def dump(p, data):
    tmp = p.with_suffix(p.suffix+'.tmp')
    with tmp.open('x') as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write('\n'); f.flush(); os.fsync(f.fileno())
    os.replace(tmp,p)

def rss():
    v = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(v if sys.platform=='darwin' else v*1024)

def check_budget():
    need(rss() <= RSS_LIMIT, 'process peak RSS exceeds 1 GiB qualification gate')

def bounded_npz(path, keys, max_bytes):
    # Bound owned array allocation before decompressing. No object arrays.
    with zipfile.ZipFile(path) as z:
        members=z.infolist()
        need(len(members)==len({x.filename for x in members}) and
             sum(x.file_size for x in members)<=max_bytes, 'NPZ uncompressed budget')
    with np.load(path, allow_pickle=False) as z:
        need(set(keys)<=set(z.files),'NPZ fields missing')
        return {k:z[k] for k in keys}

def finite(x, nonnegative=False):
    x=np.asarray(x)
    need(np.isfinite(x).all() and (not nonnegative or np.all(x>=0)), 'nonfinite/negative physical quantity')
    return x

def check_close(a,b,msg,rtol=2e-12):
    a,b=finite(a),finite(b)
    need(a.shape==b.shape and np.allclose(a,b,rtol=rtol,atol=0),msg)

def csv_lines(p,names,waves):
    with p.open() as f: rows=list(csv.DictReader(f))
    need([r['line'] for r in rows]==names, '33-line inventory: '+str(p))
    check_close(np.array([float(r['wavelength_A']) for r in rows]),waves,'wavelength identity')
    return rows

def cols(rows,k): return finite(np.array([float(r[k]) for r in rows]),True)

def frozen_compact(out):
    meta=read(SPEC); phys=meta['physical_input_metadata']
    names=phys['line_names']; waves=np.asarray(phys['wavelength_A'])
    need(len(names)==len(set(names))==33 and phys['reference_ionizing_luminosity_erg_s']==1.567e45,'frozen source/line inventory')
    exact(SED,phys['sed_sha256'])
    strict=read(F8/'strict-run.json')['identity']
    # Historical uniform and global adaptive spectra are separate physical models.
    a64=F6/'a64'; rep=read(a64/'REPORT.json')
    ident={k:read(F5/k/'REPORT.json')['identity'] for k in ('u64','a64','a128')}
    for k,i in ident.items():
        need(i['geometry']==k and i['source_mask_side']==32 and i['sed_sha256']==phys['sed_sha256'] and
             i['input_manifest']==strict['inputs'],'matched adaptive input controls')
        need(i['shield_report_sha256']==rep['shield_report_sha256'] and
             i['shield_state_sha256']==rep['shield_state_sha256'],'common shielding identity')
    need(rep['geometry_sha256']==ident['a64']['geometry_sha256'] and rep['emission_leaves']==131069
         and rep['shield_leaves']==4096 and rep['actual_groups']==934,'accepted A64 scope')
    exact(a64/'recovery_ledger.npz',rep['ledger_sha256'])
    acc=read(F6/'prior-33.json')
    exact(a64/'REPORT.json',acc['report_sha256'])
    need(acc['status']=='PASS_SAME_GEOMETRY_33','accepted 33-line receipt')
    z=bounded_npz(a64/'recovery_ledger.npz',('line_names','coefficient_paths','power','volume','eligible_volume','geometry_volume'),4*MiB)
    need(z['line_names'].tolist()==names and z['power'].shape==z['volume'].shape==(3,33,6),'A64 ledger shape')
    power=finite(z['power'],True); vol=finite(z['volume'],True); eligible=finite(z['eligible_volume'],True); domain=float(z['geometry_volume'])
    need(domain>0 and eligible.shape==(3,) and eligible.sum()<=domain*(1+2e-12) and not np.any(power[:,:,0]),'A64 unavailable power or domain')
    check_close(vol.sum(2),np.broadcast_to(eligible[:,None],(3,33)),'A64 path volume')
    a=csv_lines(a64/'selected_line_spectrum.csv',names,waves)
    u=csv_lines(F9/'m12_9_7-bhw64-uniform/selected_line_spectrum.csv',names,waves)
    old=csv_lines(F9/'m12_9_7-bhw64-adaptive/selected_line_spectrum.csv',names,waves)
    check_close(cols(a,'intrinsic_erg_s'),power.sum((0,2)),'A64 power closure')
    check_close(cols(a,'known_geometric_fraction'),vol[:,:,1:].sum((0,2))/domain,'A64 support closure')
    check_close(cols(a,'approximate_recovery_erg_s'),power[:,:,2:].sum((0,2)),'A64 approximation closure')
    native=read(F1/'native512-REPORT.json')
    need(native['status']=='PASS_M12121_INTRINSIC' and native['rows']==512 and native['line_names']==names and native['input_manifest']==strict['inputs'],'native receipt')
    pv=finite(native['totals']['power_by_path'],True); vv=finite(native['totals']['volume_by_path'],True)
    nv=float(native['volume_cm3']); npow=finite(native['totals']['line_power_erg_s'],True)
    need(pv.shape==vv.shape==(33,6) and npow.shape==(33,) and not np.any(pv[:,0]) and nv>0,'native ledger')
    check_close(pv.sum(1),npow,'native path power')
    check_close(vv.sum(1),np.full(33,nv),'native path volume')
    # New common 33-line table, not ratios between different domains.
    with (out/'production-33.csv').open('x') as f:
        w=csv.writer(f)
        w.writerow(['line','wavelength_A','historical_uniform64_intrinsic_erg_s','historical_adaptive_intrinsic_erg_s',
                    'a64_intrinsic_erg_s','a64_known_geometric_fraction','a64_approximate_power_erg_s',
                    'a64_emergent_x_isotropic_equiv_erg_s','a64_emergent_y_isotropic_equiv_erg_s','a64_emergent_z_isotropic_equiv_erg_s',
                    'native512_local_source_intrinsic_erg_s','native512_local_source_known_fraction','native512_local_source_approximate_power_erg_s'])
        for j,n in enumerate(names):
            w.writerow([n,waves[j],u[j]['intrinsic_erg_s'],old[j]['intrinsic_erg_s'],a[j]['intrinsic_erg_s'],
                        a[j]['known_geometric_fraction'],a[j]['approximate_recovery_erg_s'],
                        *[a[j][f'emergent_{axis}_isotropic_equiv_erg_s'] for axis in 'xyz'],
                        npow[j],vv[j,1:].sum()/nv,pv[j,2:].sum()])
    return dict(status='PASS_M12141_COMPACT',line_count=33,snapshot_sha256=meta['snapshot_sha256'],
                sed_sha256=phys['sed_sha256'],ionizing_luminosity_erg_s=phys['reference_ionizing_luminosity_erg_s'],
                geometries=ident,a64_report_sha256=sha(a64/'REPORT.json'),a64_ledger_sha256=sha(a64/'recovery_ledger.npz'),
                native_report_sha256=sha(F1/'native512-REPORT.json'),a64_eligible_fraction=float(eligible.sum()/domain),
                a64_known_fraction_range=[float(cols(a,'known_geometric_fraction').min()),float(cols(a,'known_geometric_fraction').max())],
                native_local_source_scope='controlled local point source; not global attenuated AGN',
                raw_geometry_or_snapshot_checked=False,table_sha256=sha(out/'production-33.csv'))

def coords(ids,n):
    return np.stack((ids//(n*n),(ids//n)%n,ids%n),axis=1)

def flat(x,n): return (x[:,0]*n+x[:,1])*n+x[:,2]

def parent_moments(side,ids,q,mask,left,right,source,radius,parent=32):
    """Reduce complete dyadic partition to common source-mask-scale parents.
    Signed momentum uses a mass times 1e9 cm/s error scale."""
    side=np.asarray(side); ids=np.asarray(ids); mask=np.asarray(mask)
    need(side.ndim==1 and side.shape==ids.shape==mask.shape and side.dtype.kind in 'iu' and ids.dtype.kind in 'iu'
         and mask.dtype.kind=='b' and 0<len(ids)<=262144,'geometry arrays')
    q=finite(q); need(q.shape==(len(ids),3,6) and np.all(q[:,:,:3]>=0),'phase moments')
    levels=np.unique(side); top=int(levels[-1])
    need(all(int(n)>=parent and int(n)<=128 and int(n)&(int(n)-1)==0 and int(n)%parent==0 for n in levels),'dyadic parent compatibility')
    need(left.shape==right.shape==source.shape==(3,) and np.all(right>left) and radius>0,'domain')
    acc=np.zeros((parent**3,3,6)); counts=np.zeros(parent**3,np.int64)
    width=(right-left)/parent; pcent=left+(coords(np.arange(parent**3),parent)+.5)*width
    exclude=np.linalg.norm(np.maximum(np.abs(pcent-source)-width/2,0),axis=1)<=radius*(1+8*np.finfo(float).eps)
    old={}
    for n in levels:
        n=int(n); take=np.flatnonzero(side==n); jj=ids[take]
        need(np.all((jj>=0)&(jj<n**3)) and len(np.unique(jj))==len(jj),'duplicate/out of bounds leaves')
        xyz=coords(jj,n)
        for k,keys in old.items(): need(not np.isin(flat(xyz//(n//k),k),keys).any(),'overlapping ancestors')
        old[n]=jj
        pp=flat(xyz//(n//parent),parent)
        need(np.array_equal(mask[take],exclude[pp]),'source mask mismatch')
        check_close(q[take,:,0].sum(1),np.full(len(take),np.prod((right-left)/n)),'leaf volume',rtol=RTOL)
        np.add.at(counts,pp,(top//n)**3)
        np.add.at(acc,pp,q[take])
    need(np.all(counts==(top//parent)**3),'parent coverage gap')
    return acc,exclude

def compare_parents(a,b):
    scale=np.maximum(abs(a),abs(b))
    # If a phase momentum nearly cancels, the mass velocity scale stays meaningful.
    scale[:,:,3:]=np.maximum(scale[:,:,3:],np.maximum(a[:,:,1,None],b[:,:,1,None])*1e9)
    delta=abs(a-b)
    err=np.divide(delta,scale,out=np.zeros_like(delta),where=scale>0)
    need(not np.any(delta[scale==0]) and float(err.max())<=RTOL,'matched parent hydro moments')
    return float(err.max())

def direct_flux(tau,targets,origin,photon_rate,energy_rate):
    tau=finite(tau,True); targets=finite(targets); origin=finite(origin)
    q=finite(photon_rate,True); e=finite(energy_rate,True)
    need(targets.ndim==2 and targets.shape[1]==3 and origin.shape==(3,) and
         tau.shape==(len(targets),len(q)) and q.shape==e.shape and q.ndim==1,'direct field dimensions')
    area=4*np.pi*np.sum((targets-origin)**2,axis=1)
    need(np.all(np.isfinite(area)&(area>0)),'source singularity')
    a=np.exp(-tau)/area[:,None]
    return a*q[None,:],a*e[None,:]

def native_projection(index,power,code,vol,side):
    """Intrinsic power per projected pixel (not emergent intensity); complete
    uniform pilot, no new level populations. Conservatively restrict to side/2."""
    idx=np.asarray(index); p=finite(power,True); v=finite(vol,True); c=np.asarray(code)
    n=side**3
    need(idx.shape==(n,3) and idx.dtype.kind in 'iu' and np.all((idx>=0)&(idx<side)) and
         len(np.unique(flat(idx,side)))==n,'native partition')
    need(p.shape==c.shape==(n,33) and c.dtype.kind in 'iu' and np.all((c>=0)&(c<6)) and not np.any(p[c==0])
         and v.shape==(n,) and np.all(v>0),'native line support')
    fine=np.zeros((3,side,side,33)); known=np.zeros_like(fine); volume=np.zeros((3,side,side))
    coarse=np.zeros((3,side//2,side//2,33))
    for axis in range(3):
        ij=idx[:,[i for i in range(3) if i!=axis]]
        np.add.at(fine[axis],tuple(ij.T),p)
        np.add.at(known[axis],tuple(ij.T),v[:,None]*(c>0))
        np.add.at(volume[axis],tuple(ij.T),v)
        np.add.at(coarse[axis],tuple((ij//2).T),p)
        check_close(fine[axis].sum((0,1)),p.sum(0),'native projection power')
        check_close(coarse[axis],fine[axis].reshape(side//2,2,side//2,2,33).sum((1,3)),'native 8 to 4 restriction')
        check_close(known[axis].sum((0,1)),(v[:,None]*(c>0)).sum(0),'native projection support')
        check_close(np.array(volume[axis].sum()),np.array(v.sum()),'native projection volume')
    return fine,coarse,known,volume

def authenticate_kit(inputs,receipt):
    files={str(p.relative_to(inputs)) for p in inputs.rglob('*') if p.is_file()}
    need(files==set(receipt),'input kit inventory')
    for k,h in receipt.items(): exact(inputs/k,h)
    p=read(inputs/'prepared.json'); g=read(inputs/'illumination.json')
    need(p['snapshot_sha256']==read(SPEC)['snapshot_sha256'],'prepared snapshot')
    d=p['geometry']; s=g['source']
    return tuple(map(lambda a:finite(np.asarray(a,float)),(d['domain_left_cm'],d['domain_right_cm'],np.asarray(s['position_pc'])*PC))),float(s['inner_radius_pc'])*PC

def physical_geometry(a,compact,out):
    ident=compact['geometries']
    (left,right,source),radius=authenticate_kit(a.inputs,ident['a64']['input_manifest'])
    reference=None; exclusion=None; reftot=None; rows={}
    for k,path in [('u64',a.u64_geometry),('a64',a.a64_geometry),('a128',a.a128_geometry)]:
        t=time.monotonic(); exact(path,ident[k]['geometry_sha256'])
        z=bounded_npz(path,('side','ids','phase_moments','nuclear_excluded','native_totals'),64*MiB)
        need(len(z['ids'])=={'u64':262144,'a64':131069,'a128':131069}[k],'physical leaf count')
        parent,mask=parent_moments(z['side'],z['ids'],z['phase_moments'],z['nuclear_excluded'],left,right,source,radius)
        total=parent.sum(0); nt=finite(z['native_totals'])
        need(nt.shape==(3,6),'native total shape')
        diff=compare_parents(total[None],nt[None])
        if reference is None: reference=parent; exclusion=mask; reftot=nt
        need(np.array_equal(mask,exclusion),'matched nuclear exclusion')
        error=compare_parents(parent,reference); compare_parents(nt[None],reftot[None])
        rows[k]=dict(leaves=len(z['ids']),geometry_sha256=sha(path),masked_parents=int(mask.sum()),
                     eligible_phase_volume_cm3=parent[~mask,:,0].sum(0).tolist(),max_parent_scaled_error=error,
                     total_scaled_error=diff,seconds=time.monotonic()-t,peak_rss_bytes=rss())
        del z,parent; check_budget()
    # A64 physical mask volume must also match the line ledger.
    ledger=bounded_npz(F6/'a64/recovery_ledger.npz',('eligible_volume','geometry_volume'),4*MiB)
    check_close(np.asarray(rows['a64']['eligible_phase_volume_cm3']),ledger['eligible_volume'],'A64 eligible phase volume',rtol=RTOL)
    check_close(np.array(np.prod(right-left)),ledger['geometry_volume'],'A64 geometry volume',rtol=RTOL)
    np.savez_compressed(out/'matched-parent-hydro.npz',parent_side=32,phase_moments=reference,nuclear_excluded=exclusion,left_cm=left,right_cm=right)
    return dict(status='PASS_MATCHED_PHYSICAL_GEOMETRY',rows=rows,product_sha256=sha(out/'matched-parent-hydro.npz')), (left,right,source,radius)

def native_physical(a,compact,domain,out):
    import h5py
    t=time.monotonic()
    s=read(a.stage/'STAGE.json')
    n=read(F1/'native512-REPORT.json')
    exact(a.stage/'STAGE.json',n['geometry_receipt_sha256'])
    exact(a.intrinsic/'REPORT.json',compact['native_report_sha256'])
    audit=read(F7/'M12.11.8-INDEPENDENT-RECEIPT-AUDIT.json')
    arc=F7/'m12_11_7-workstation-review.tar.gz'
    exact(arc,audit['compact_review']['sha256'])
    with tarfile.open(arc) as tf:
        need(tf.extractfile('./native8/STAGE.json').read()==(a.stage/'STAGE.json').read_bytes(),'exact accepted stage')
    need(s['rows']==512 and s['root']==[8,8,8] and s['levels']==[0] and s['identity']['source_sha256']==compact['snapshot_sha256']
         and len(s['shards'])==len(n['shards'])==8,'native512 pilot identity')
    # Fail before the potentially long snapshot hash if retained shards are missing.
    for sh,em in zip(s['shards'],n['shards']):
        exact(a.stage/sh['file'],sh['sha256']); exact(a.intrinsic/em['file'],em['sha256'])
    before=a.snapshot.stat()
    exact(a.snapshot,compact['snapshot_sha256'])
    snapshot_hash_seconds=time.monotonic()-t
    names=read(SPEC)['physical_input_metadata']['line_names']; waves=np.array(read(SPEC)['physical_input_metadata']['wavelength_A'])
    left,right,src,radius=domain; lo,hi=np.asarray(s['left']),np.asarray(s['right'])
    need(np.all(lo>=left) and np.all(hi<=right),'native box contained in global domain')
    index=[];ids=[];power=[];codes=[];vols=[];mass=[]
    fields=('source_center_cm','source_width_cm','source_volume_cm3','density_g_cm3','temperature_K','velocity_km_s')
    # Native stage raw records are checked against exact snapshot rows (sorted HDF indexing).
    with h5py.File(a.snapshot,'r') as h:
        tab=h['members']
        need(len(tab)==s['identity']['source_rows_scanned']==20447232,'snapshot leaf count')
        for i,(sh,em) in enumerate(zip(s['shards'],n['shards'])):
            need(sh['range']==[64*i,64*(i+1)] and em['rows']==64 and sh['file']==em['file']==f'chunk-{i:08d}.npz','native chunk partition')
            sp=a.stage/sh['file']; ep=a.intrinsic/em['file']
            exact(sp,sh['sha256']); exact(ep,em['sha256'])
            z=bounded_npz(sp,('ids','indices','levels','T','nh','native'),8*MiB)
            q=bounded_npz(ep,('ids','temperature_K','hydrogen_density_cm3','volume_cm3','mass_g','line_names','wavelength_A','line_power_erg_s','line_code','coefficient_paths'),8*MiB)
            need(np.array_equal(z['ids'],q['ids']) and len(z['ids'])==64 and np.all(z['levels']==0),'native row binding')
            need(z['ids'].dtype.kind in 'iu' and np.all((z['ids']>=0)&(z['ids']<len(tab))) and len(np.unique(z['ids']))==64,'native raw IDs')
            # Compare all preserved common raw fields, including row IDs/kinematics if available.
            common=list(z['native'].dtype.names)
            need(set(common)<=set(tab.dtype.names) and set(fields)<=set(common),'raw row schema')
            order=np.argsort(z['ids']); raw=tab.fields(common)[z['ids'][order]]
            for key in common:
                need(np.array_equal(raw[key],z['native'][key][order],equal_nan=raw[key].dtype.kind in 'fc'),'raw snapshot field mismatch: '+key)
            check_close(q['temperature_K'],z['T'],'native temperature'); check_close(q['hydrogen_density_cm3'],z['nh'],'native density')
            v=np.full(64,np.prod((hi-lo)/8))
            check_close(q['volume_cm3'],v,'native volume')
            check_close(q['mass_g'],z['native']['density_g_cm3']*v,'native raw hydro mass')
            check_close(z['native']['source_volume_cm3'],v,'native source volume',rtol=3e-6)
            need(q['line_names'].tolist()==names and q['coefficient_paths'].tolist()==n['coefficient_paths'],'native inventory')
            check_close(q['wavelength_A'],waves,'native wavelengths')
            center=lo+(z['indices']+.5)*(hi-lo)/8
            need(np.allclose(center,z['native']['source_center_cm'],rtol=2e-12,atol=1e-12*min((hi-lo)/8)),'native physical centers')
            # Same *global* mask checked geometrically, but native ionization is LOCAL.
            par=np.floor((center-left)/((right-left)/32)).astype(int)
            pc=left+(par+.5)*(right-left)/32
            need(not np.any(np.linalg.norm(np.maximum(abs(pc-src)-(right-left)/64,0),axis=1)<=radius*(1+8*np.finfo(float).eps)),'native pilot intersects global nuclear mask')
            ids.extend(z['ids'].tolist()); index.append(z['indices']); power.append(q['line_power_erg_s']); codes.append(q['line_code']); vols.append(v); mass.append(q['mass_g'])
            check_budget()
    after=a.snapshot.stat()
    need((before.st_size,before.st_mtime_ns,before.st_ino)==(after.st_size,after.st_mtime_ns,after.st_ino),'snapshot changed during audit')
    need(len(set(ids))==512,'native unique raw rows')
    index,p,c,v,m=map(np.concatenate,(index,power,codes,vols,mass))
    fine,coarse,known,volume=native_projection(index,p,c,v,8)
    check_close(p.sum(0),np.asarray(n['totals']['line_power_erg_s']),'native 33 reference')
    check_close(np.stack([(p*(c==k)).sum(0) for k in range(6)],axis=1),np.asarray(n['totals']['power_by_path']),'native path power')
    check_close(np.stack([(v[:,None]*(c==k)).sum(0) for k in range(6)],axis=1),np.asarray(n['totals']['volume_by_path']),'native path volume')
    check_close(np.array(m.sum()),np.array(n['mass_g']),'native total mass')
    np.savez_compressed(out/'native512-projection-33.npz',line_names=names,wavelength_A=waves,axes=['x','y','z'],
                        power_8_erg_s=fine,power_4_erg_s=coarse,known_volume_8_cm3=known,total_volume_8_cm3=volume,
                        left_cm=lo,right_cm=hi,source_row_ids=np.asarray(ids),local_source_cm=np.asarray(s['origin']))
    check_budget()
    return dict(status='PASS_NATIVE512_ALL33_PROJECTION',rows=512,lines=33,raw_rows_verified=512,stage_sha256=sha(a.stage/'STAGE.json'),
                source_scope='controlled local point source, not global attenuated PG1211+143',
                product_sha256=sha(out/'native512-projection-33.npz'),snapshot_hash_seconds=snapshot_hash_seconds,
                seconds=time.monotonic()-t,peak_rss_bytes=rss(),projection_side=[8,4],mass_g=float(m.sum()),volume_cm3=float(v.sum()))

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--out-dir',type=Path,required=True)
    p.add_argument('--compact-only',action='store_true')
    for key in ('snapshot','inputs','u64-geometry','a64-geometry','a128-geometry','stage','intrinsic'):
        p.add_argument('--'+key,type=Path)
    a=p.parse_args(); out=a.out_dir.resolve()
    need(out.is_relative_to(ROOT) and out!=ROOT,'output must be inside candidate working tree')
    inputs=[getattr(a,k) for k in ('snapshot','inputs','u64_geometry','a64_geometry','a128_geometry','stage','intrinsic')]
    need(not a.compact_only or not any(x is not None for x in inputs),'compact mode takes no physical paths')
    need(a.compact_only or all(x is not None for x in inputs),'all physical paths required')
    need(not any(out.is_relative_to(x.resolve()) or x.resolve().is_relative_to(out) for x in inputs if x is not None),'output aliases input')
    out.mkdir(parents=True,exist_ok=False); start=time.monotonic()
    result=dict(status='RUNNING',prior_campaigns_repeated=False,native_build_repeated=False,planning_workspace_bytes=PLAN_BYTES,peak_rss_gate_bytes=RSS_LIMIT)
    try:
        result['source']=verify_source(); check_budget()
        result['compact']=frozen_compact(out); check_budget(); dump(out/'REPORT.json',result)
        if a.compact_only: result['status']='PASS_M12141_COMPACT_PHYSICAL_PENDING'
        else:
            result['geometry'],dom=physical_geometry(a,result['compact'],out); dump(out/'REPORT.json',result)
            result['native']=native_physical(a,result['compact'],dom,out)
            result['status']='PASS_M12141_GEOMETRY_NATIVE_REFERENCE_PENDING_AGN_PILOT'
        result['wall_seconds']=time.monotonic()-start; result['peak_rss_bytes']=rss(); check_budget()
        dump(out/'REPORT.json',result); print(result['status'], flush=True)
    except BaseException as e:
        result.update(status='FAIL',error=repr(e),wall_seconds=time.monotonic()-start,peak_rss_bytes=rss())
        dump(out/'REPORT.json',result); raise

if __name__=='__main__': main()
