#!/usr/bin/env python3
"""Private compact receipt/precision audit. No real atomic/hydro solver campaign."""
import argparse, hashlib, io, json, math, os, platform, re, resource, sys, tarfile, time
from pathlib import Path
from decimal import Decimal, localcontext
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
FROZEN='0ff69784b786b7a951e617e983a141d07ab76fa117d163f282094524f3a78e10'
PUBLIC='4e8c90eb9e41f8a6efd9adfae68f33a6ce4b59e81489218325e834cb630dce5f'
PRIOR={'2ebf26c836c6169f3dbf4d21917408e58ece4b2c8638e21e81a909cf31fac344','e2b1bab8bb3a35dc1a4e1d6e05405ba753373a10e2994aefd30ff6d08fb50611'}
BACKUP='private-documentation/original-frozen/'
ALLOWED={'README.md','CHANGELOG.md','pyproject.toml','src/chianti_tools/__init__.py','conda/feedstock/conda-forge.yml','conda/recipe/recipe.yaml','.github/workflows/pypi-release.yml','docs/conf.py','docs/index.rst','docs/sphinx/api_reference.rst','docs/sphinx/generate_api_reference.py','qualification/release/README.md'}
MIB=2**20
def need(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p):
    with Path(p).open('rb') as f:
        h=hashlib.sha256()
        for b in iter(lambda:f.read(MIB),b''):h.update(b)
        return h.hexdigest()
def read(p):return json.loads(Path(p).read_text())
def expected(h):need(isinstance(h,str) and re.fullmatch('[0-9a-f]{64}',h),'invalid digest');return h
def filecheck(root,k,h):
    p=root/k
    need(not Path(k).is_absolute() and '..' not in Path(k).parts and p.resolve().is_relative_to(root.resolve()) and not p.is_symlink() and p.is_file() and sha(p)==expected(h),'identity mismatch '+k)
def source(root,pin):
    m=root/'M12.15.1-CANDIDATE-SHA256SUMS.json'
    need(sha(m)==expected(pin),'candidate manifest pin mismatch')
    manifest=read(m)
    for k,h in manifest.items():filecheck(root,k,h)
    f=root/'M12.14.5-FROZEN-SHA256SUMS.json'
    need(sha(f)==FROZEN,'historic manifest identity')
    old=read(f);need(len(old)==1988,'historic entry count')
    changed=set()
    for k,h in old.items():
        need(k in manifest,'lost historical entry '+k)
        if manifest[k]!=h:
            need(k in ALLOWED,'unapproved frozen drift '+k)
            filecheck(root,BACKUP+k,h);changed.add(k)
    need(changed==ALLOWED,'unexpected set of historical changes')
    p=read(root/'M12.15.1-PUBLIC-BASELINE.json')
    need(p['archive_sha256']==PUBLIC,'public distribution identity')
    science=p['scientific_inventory']
    scoped={k:v for k,v in old.items() if k.startswith(('src/chianti_tools/','atomic/'))}
    need(science==scoped,'public and private scientific inventory mismatch')
    for k,h in science.items():
        if k=='src/chianti_tools/__init__.py':
            need((root/k).read_text()==(root/(BACKUP+k)).read_text().replace('"0.6.14"','"0.6.15"',1),'non-version package delta')
        else:need(manifest[k]==h,'scientific drift '+k)
    need((root/'pyproject.toml').read_text()==(root/(BACKUP+'pyproject.toml')).read_text().replace('"0.6.14"','"0.6.15"',1),'metadata delta')
    need(manifest['.github/workflows/pypi-release.yml']==p['public_workflow_sha256'] and manifest['docs/conf.py']==p['public_docs_config_sha256'],'public repair drift')
    # Reject unknown package/atomic/frozen evidence files; native build products
    # specifically permitted only at the named libctrt path; no overlay source.
    for d in ('src/chianti_tools','atomic','frozen-references'):
        for q in (root/d).rglob('*'):
            if q.is_file() or q.is_symlink():
                k=q.relative_to(root).as_posix()
                need(k in manifest or k=='src/chianti_tools/cpp/libctrt.so','unmanifested protected file '+k)
    receipts={}
    for k,h in old.items():
        if k.startswith('frozen-references/') and k.endswith('/ACCEPTANCE.json'):
            r=read(root/k);receipts[k]={'sha256':h,'status':r.get('status')}
    need(len(receipts)>=30,'incomplete acceptance chain')
    return dict(entries=len(manifest),frozen_entries=len(old),historical_backup_count=len(changed),historical_changed=sorted(changed),public_scientific_entries=len(science),candidate_manifest_sha256=pin,frozen_manifest_sha256=FROZEN,public_source_archive_sha256=PUBLIC,acceptance_receipts=receipts)
def member(path,suffix):
    with tarfile.open(path,'r:gz') as t:
        ms=[m for m in t if m.name.endswith(suffix)]
        need(len(ms)==1 and ms[0].isfile() and ms[0].size<=32*MIB,'invalid or excessive archive member '+suffix)
        return t.extractfile(ms[0]).read()
def arrays(raw):
    with np.load(io.BytesIO(raw),allow_pickle=False) as z:
        return {k:z[k] for k in z.files}
def close(a,b,rtol=2e-12,atol=0):
    np.testing.assert_allclose(a,b,rtol=rtol,atol=atol,equal_nan=False)
def population(f,nh,ne,zs,ab):
    f,nh,ne=map(lambda x:np.asarray(x,dtype=float),(f,nh,ne))
    need(nh.ndim==1 and ne.shape==nh.shape,'invalid density shape')
    need(f.shape==(len(nh),sum(z+1 for z in zs)) and len(ab)==len(zs) and np.all(np.isfinite(f)&(f>=0)) and np.all(np.isfinite(nh)&(nh>0)) and np.all(np.isfinite(ne)&(ne>0)),'invalid populations')
    i=0;norm=0.;charge=np.zeros(len(nh))
    for z,a in zip(zs,ab):
        b=f[:,i:i+z+1];i+=z+1
        norm=max(norm,float(np.max(abs(b.sum(1)-1))))
        charge+=a*(b@np.arange(z+1))
    err=float(np.max(abs(charge*nh-ne)/ne))
    need(norm<=2e-12 and err<=1e-7,'archived population closure')
    return dict(normalization=norm,charge=err)
def bhw(root):
    ref=root/'frozen-references/v0.6.14-M12.14.5';a=read(ref/'ACCEPTANCE.json')
    p=ref/'m12_14_5-workstation-xPoXjUO6-review.tar.gz';need(sha(p)==a['workstation_review_sha256'],'BHW archive hash')
    raw=member(p,'native4096/agn-native4096-33.npz');need(hashlib.sha256(raw).hexdigest()==a['product_sha256'],'BHW product hash')
    z=arrays(raw)
    ref1=root/'frozen-references/v0.6.14-M12.14.1';a1=read(ref1/'ACCEPTANCE.json');p1=ref1/'m12_14_1-workstation-TVxTfAvi-review.tar.gz'
    need(sha(p1)==a1['workstation_review_sha256'],'native512 archive hash')
    raw1=member(p1,'agn-native512/agn-native512-33.npz');need(hashlib.sha256(raw1).hexdigest()==read(ref1/'agn-native512-REPORT.json')['product_sha256'],'native512 product hash')
    b=arrays(raw1)
    ids=z['ids'];idx=z['indices'];need(ids.shape==(4096,) and idx.shape==(4096,3) and len(np.unique(ids))==4096 and len(np.unique(idx,axis=0))==4096 and np.all((idx>=0)&(idx<16)),'native partition')
    j=np.argsort(ids);ix=j[np.searchsorted(ids[j],b['ids'])]
    keys=('ids','indices','temperature_K','hydrogen_density_cm3','electron_density_cm3','fractions','line_power_erg_s','line_code','photon_flux_cm2_s','energy_flux_erg_cm2_s')
    for k in keys:np.testing.assert_array_equal(z[k][ix],b[k])
    for k in ('line_names','wavelength_A','energy_edges_eV'):np.testing.assert_array_equal(z[k],b[k])
    np.testing.assert_array_equal(np.sort(ix),np.flatnonzero(z['reused']))
    need(len(ix)==512 and z['eligible'].all() and not z['masked'].any(),'BHW support/reuse')
    zs=(1,2,6,7,8,10,12,14,16,26);meta=read(root/'examples/bhw_uniform64/reference_inputs.json')['physical_input_metadata']
    pop=population(z['fractions'],z['hydrogen_density_cm3'],z['electron_density_cm3'],zs,[meta['composition_abundance_per_H'][str(k)] for k in zs])
    power=z['line_power_erg_s'];code=z['line_code'];need(power.shape==code.shape==(4096,33) and np.all(np.isfinite(power)&(power>=0)) and np.all((code>0)&(code<6)),'power/support')
    L=np.array([math.fsum(power[:,i]) for i in range(33)])
    cube=np.zeros((16,16,16,33));cube[tuple(idx.T)]=power
    maps=np.stack([cube.sum(axis=i) for i in range(3)])
    close(z['power_16_erg_s'],maps);close(z['power_8_erg_s'],maps.reshape(3,8,2,8,2,33).sum((2,4)))
    close(maps.sum((1,2)),np.broadcast_to(L,(3,33)))
    e=12398.419843320026/z['wavelength_A'];bands={}
    for k,lo,hi in [('optical',1.5,3.5),('uv',3.5,100),('xray',100,10000)]:
        bands[k]=math.fsum(L[(e>=lo)&(e<hi)]);close(bands[k],a['band_luminosity_erg_s'][k])
    need(len(z['energy_edges_eV'])==935,'group identity')
    return dict(rows=4096,exact_reused_rows=512,new_rows=3584,population=pop,band_luminosity_erg_s=bands,known_line_support=1.,map_restriction='PASS',scope=a['scope'])
def transport(width,k,inc,face,dep):
    need(np.all(np.isfinite(k)&(k>=0)) and np.all(np.isfinite(inc)&(inc>=0)) and np.all(np.isfinite(face)&(face>=0)) and np.all(np.isfinite(dep)&(dep>=0)),'invalid transport input')
    tau=width[:,None]*k
    expected_face=np.exp(-np.vstack([np.zeros(len(inc)),np.cumsum(tau,axis=0)]))
    expected_dep=expected_face[:-1]*(-np.expm1(-tau))
    scale=np.where(inc>0,inc,1)
    err=max(float(np.max(abs(face/scale-expected_face*(inc>0)))),float(np.max(abs(dep/scale-expected_dep*(inc>0)))),float(np.max(abs(face[-1]/scale+(dep/scale).sum(0)-(inc>0)))))
    need(err<=2e-12,'transport precision')
    return err
def superwind(root):
    d=root/'frozen-references/v0.6.14-M12.14.2';a=read(d/'ACCEPTANCE.json');p=d/'m12_14_2-workstation-Qk8gYIRm-review.tar.gz'
    need(sha(p)==a['workstation_review_sha256'],'superwind archive hash');z=arrays(member(p,'benchmark/archive.npz'))
    w=np.diff(z['faces_cm']);need(w.shape==(128,) and np.all(np.isfinite(w)&(w>0)),'superwind domain')
    results={}
    for i,name in enumerate(z['mode_names']):
        pop=population(z['fractions'][i],z['hydrogen_density_cm3'],z['electron_density_cm3'][i],z['atomic_numbers'],z['abundance_per_H'])
        results[str(name)]={'population':pop}
        for name2,suffix,dep in [('Q','photon_face_s','photon_absorbed_s'),('L','energy_face_erg_s','energy_absorbed_erg_s')]:
            inc=z['incident_'+name2];face=z[f'{name}_{suffix}']
            results[str(name)][name2]=transport(w,z[f'{name}_opacity_cm1'],inc,face,z[f'{name}_{dep}'])
            close(math.fsum(face[-1])/math.fsum(inc),a['escape_fraction'][str(name)][name2])
    name='full_NEI';results['prescribed_NEI_full10']={'population':population(z['full_NEI_fractions'],z['hydrogen_density_cm3'],z['full_NEI_ne_cm3'],z['full_atomic_numbers'],z['full_abundance_per_H'])}
    for k,suffix,dep in [('Q','photon_face_s','photon_absorbed_s'),('L','energy_face_erg_s','energy_absorbed_erg_s')]:
        inc=z['full_incident_'+k];face=z[f'{name}_{suffix}'];results['prescribed_NEI_full10'][k]=transport(w,z[f'{name}_opacity_cm1'],inc,face,z[f'{name}_{dep}'])
        close(math.fsum(face[-1])/math.fsum(inc),a['escape_fraction']['prescribed_NEI_full10'][k])
    need(a['deferred']['performed'] is False,'distinct pair incorrectly promoted')
    return dict(domain_pc=a['domain_pc'],pair=a['pair_identity'],modes=results,second_pair=a['deferred'])
def decimal_slab(t):
    with localcontext() as c:
        c.prec=80;x=Decimal(str(t));ex=(-x).exp()
        return float(2*ex),float(6 if x==0 else 6*(1-ex)/x)
def native_precision(lib):
    from chianti_tools.rt import LeafMesh,LeafIndex,ObserverSources,ObserverExtinction,CellField,stream_observer_map
    m=LeafMesh.uniform([0,0,0],[2,1,1],[2,1,1]);idx=LeafIndex(m)
    s=ObserverSources(m,('A',),np.full((2,1),12*np.pi),np.ones((2,1),bool),'manufactured')
    zero=ObserverExtinction.transparent(m,1);results=[]
    for tau in (0.,1e-15,1e-12,1e-6,.01,1.,30.,100.,1000.):
        x=ObserverExtinction(CellField(m,np.full((2,1),tau/2)),zero.bound_bound,zero.scattering_out,('prescribed','zero','zero'))
        ref=np.asarray(decimal_slab(tau));values=[]
        for threads in (1,2):
            q=stream_observer_map(idx,s,x,[0,1],[0,1],axis=0,incident=[2.],library=str(lib),threads=threads,retain_maps=False)
            got=q['known_emergent'][:,0,0];close(got,ref,rtol=2e-12,atol=0)
            close(q['known_emergent']+q['internal_removed'].sum(1),q['intrinsic_known'])
            values.append(got)
        np.testing.assert_array_equal(*values)
        results.append(dict(tau=tau,reference=ref.tolist(),native=values[0].tolist(),max_relative=float(np.max(np.divide(abs(values[0]-ref),abs(ref),out=np.zeros_like(ref),where=ref!=0)))))
    return results
def main():
    p=argparse.ArgumentParser();p.add_argument('--manifest-sha256',required=True);p.add_argument('--library',type=Path,required=True);p.add_argument('--library-sha256',required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    need(a.out.resolve().is_relative_to(ROOT) and not a.out.exists(),'new output inside candidate root required')
    t=time.monotonic();r=source(ROOT,a.manifest_sha256)
    lib=a.library.resolve();h=sha(lib);need(h==expected(a.library_sha256),'library digest mismatch')
    import chianti_tools
    need(chianti_tools.__version__=='0.6.15' and Path(chianti_tools.__file__).resolve().is_relative_to(ROOT/'src'),'package version/origin')
    b=bhw(ROOT);sw=superwind(ROOT);prec=native_precision(lib)
    rr=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;rss=int(rr if sys.platform=='darwin' else rr*1024)
    need(rss<=1024*MIB,'observed RSS exceeded')
    elapsed=time.monotonic()-t;need(elapsed<=120,'wall budget exceeded')
    report=dict(status='PASS_M12151_COMPACT_PRECISION_PENDING_REVIEW',source=r,library_sha256=h,library_identity='historically accepted binary' if h in PRIOR else 'explicitly pinned binary; manufactured scope only',python=platform.python_version(),numpy=np.__version__,platform=platform.platform(),bhw=b,superwind=sw,decimal_slab=prec,wall_seconds=elapsed,peak_process_rss_bytes=rss,prior_campaigns_repeated=False,raw_physical_inputs_replayed=False,physical_rebuilt_binary_bridge='NOT_PERFORMED; no claim of physical cross-host equivalence',inherited=dict(small_speedup='NOT_MET',second_pair='DEFERRED',external_1G_RSS='NOT_MET; historical 4 GiB exception',observables='scoped sensitivity, not statistical uncertainty or full convergence'),scope='compact arrays and manufactured native tests only; no diffuse PIE or hydro backreaction')
    a.out.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n');print(report['status'])
if __name__=='__main__':main()
