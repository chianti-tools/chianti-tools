#!/usr/bin/env python3
"""M12.14.3 bounded independent fixed-temperature H/He/O one-zone and slab comparison."""
import argparse,csv,hashlib,json,math,os,re,resource,subprocess,tarfile,time
from pathlib import Path
import numpy as np
from qualify_m12_14_1 import sha,exact,read,dump,need
from chianti_tools.rt.reference_models import ReferenceCase,Zone,BAND_EV,SYMBOLS,moments,normalize,zone_diagnostics
from chianti_tools.rt.sed import SED,EV_ERG,RYD_EV
from chianti_tools.rt import cloudy_onezone as co,xstar_onezone as xo
ROOT=Path(__file__).resolve().parents[2]
PRIOR='e6d752d6be9cf64f384e5f48e83ae6ef4618090a0b5eab26621ffb70bdbecad7'
AB={'H':1.,'He':.1,'O':4.9e-4}
ELEMENTS=('H','He','O')
NH=1e4; TEMP=2e4; U=.01; SLAB=1e20; ONE=1e10
MIB=2**20

def verify_source():
    p=ROOT/'M12.14.2-FROZEN-SHA256SUMS.json';exact(p,PRIOR)
    a=read(p);b=read(ROOT/'M12.14.3-CANDIDATE-SHA256SUMS.json')
    need(len(a)==1930 and all(b.get(k)==v for k,v in a.items()),'predecessor drift')
    for k,h in b.items():exact(ROOT/k,h)
    need(all(str(p.relative_to(ROOT)) in b for p in (ROOT/'src/chianti_tools').rglob('*.py')),'unmanifested package Python')
    return dict(entries=len(b),candidate_manifest_sha256=sha(ROOT/'M12.14.3-CANDIDATE-SHA256SUMS.json'),predecessor_manifest_sha256=PRIOR)
def cases():
    sed=normalize(SED.powerlaw(*BAND_EV,-1.),NH,convention='U_common',value=U)
    return {label:ReferenceCase(label,NH,AB,sed,'fixed_T',TEMP,col) for label,col in [('onezone',ONE),('slab',SLAB)]}
def decks(case):
    slab=case.name=='slab'
    text,shape,loss=co.deck(case,case.column_cm2,resolution=.1)
    if slab:
        text='\n'.join(x for x in text.splitlines() if not x.startswith('set dr ') and x!='stop zone 1')+'\n'
        text=text.replace('iterate 2',f'stop column density {math.log10(case.column_cm2):.16g}\nstop zone 512\niterate 2')
    p=xo.parameters(case,case.column_cm2,ncn2=19999)
    if slab:p.update(nsteps=1000,emult=.02,rlrad38=1e4)  # numerical refinement only; native actual cells gated
    # actual XSTAR radius also used by chianti-tools for this case; slab is quasi-plane.
    radius=math.sqrt(p['rlrad38']*1e38/(case.n_H*10**p['rlogxi']))
    need(case.column_cm2/case.n_H/radius<=.001,'external geometry not thin relative to radius')
    xs,xloss=xo.shape(case)
    return text,shape,loss,p,xs,xloss,radius
def line_refs():
    base=ROOT/'docs/validation'; report={}
    for v in ('17','25'):
        p=base/'cloudy_o3_hydrogen'/f'cloudy_o3_hydrogen_cloudy{v}_lines.csv'
        with p.open() as f:rows={r['label']:float(r['emissivity_erg_cm-3_s-1']) for r in csv.DictReader(f)}
        need(set(rows)=={'Halpha','Hbeta','OIII_4363','OIII_4959','OIII_5007'} and min(rows.values())>0,'reference line inventory')
        report['cloudy'+v]=dict(source_sha256=sha(p),ratios={'Halpha/Hbeta':rows['Halpha']/rows['Hbeta'],'OIII_5007/4959':rows['OIII_5007']/rows['OIII_4959'],'OIII_4363/5007':rows['OIII_4363']/rows['OIII_5007']},scope='historical fixed-T local-volume-emissivity ratio reference, not a matched new benchmark')
    for short in ('o7_triplet','o8_lya'):
        p=base/'xstar_test_lines'/f'xstar_{short}_lines.csv'
        with p.open() as f:rows=list(csv.DictReader(f))
        report[short]=dict(source_sha256=sha(p),lines=[dict(ion=r['ion'],lower=r['lower_level'],upper=r['upper_level'],wavelength_A=float(r['wavelength'])) for r in rows],scope='historical transition/wavelength reference only; inward/outward model luminosities not local coefficients')
    return report
def zones_summary(case,zones,widths):
    w=np.asarray(widths,float);need(w.ndim==1 and len(w)==len(zones) and 1<=len(w)<=512 and np.all(np.isfinite(w)&(w>0)),'finite-cell widths missing or excessive')
    nh=np.array([z.n_H for z in zones]); col=nh*w
    need(abs(col.sum()/case.column_cm2-1)<=.01,'actual H column mismatch')
    charge=[abs(zone_diagnostics(case,z)['charge_residual_per_H']) for z in zones]
    need(max(charge)<=.001,'charge closure')
    f={el:np.average([z.fractions[el] for z in zones],weights=col,axis=0).tolist() for el in ELEMENTS}
    return dict(zones=len(w),population_notes=sorted({note for z in zones for note in z.notes}),column_H_cm2=float(col.sum()),max_charge_residual_per_H=max(charge),mean_fractions=f,mean_ne_cm3=float(np.average([z.n_e for z in zones],weights=col)),mean_temperature_K=float(np.average([z.temperature_K for z in zones],weights=col)),column_faces_cm2=np.r_[0,np.cumsum(col)].tolist(),zone_fractions={el:[z.fractions[el].tolist() for z in zones] for el in ELEMENTS},heating_integral_erg_cm2_s=float(np.dot(w,[z.heating for z in zones])),cooling_integral_erg_cm2_s=float(np.dot(w,[z.cooling for z in zones])))
def compare(a,b):
    result={}
    for el in ELEMENTS:
        x=np.array(a['mean_fractions'][el]);y=np.array(b['mean_fractions'][el]);m=(x>=1e-6)&(y>=1e-6)
        result[el]=dict(signed_difference=(x-y).tolist(),total_variation=float(np.sum(abs(x-y))/2),max_absolute=float(np.max(abs(x-y))),max_abs_log10_ratio=float(np.max(abs(np.log10(x[m]/y[m])))) if m.any() else None,stages_log_compared=int(m.sum()),mean_charge_delta=float(np.dot(np.arange(len(x)),x-y)))
    return dict(ions=result,ne_difference_cm3=a['mean_ne_cm3']-b['mean_ne_cm3'],transmission_difference={k:a['transmission'][k]-b['transmission'][k] for k in ('Q','L')},basis='column-H-weighted populations; native transmitted continua diagnostic, no forced agreement or common diffuse/line physics')
def cumulative_reference(case,lo,hi):
    a=np.maximum(lo,BAND_EV[0]);b=np.minimum(hi,BAND_EV[1]);m=b>a
    A=case.spectrum.luminosity_erg_s_eV[0]*BAND_EV[0]
    E=np.zeros_like(a);Q=E.copy()
    E[m]=A*np.log(b[m]/a[m]);Q[m]=A*(1/a[m]-1/b[m])/EV_ERG
    return E,Q
def continuum_gate(case,lo,hi,E,Q,transE,transQ):
    # Actual full native incident support checked by L1 of integrated interval moments.
    need(len(lo)>1 and lo.shape==hi.shape==E.shape==Q.shape==transE.shape==transQ.shape and np.all(np.diff(lo)>0) and np.all(np.isfinite(lo)&np.isfinite(hi)&(lo>0)&(hi>lo)) and lo[0]<=BAND_EV[0] and hi[-1]>=BAND_EV[1],'continuum coverage')
    for v in (E,Q,transE,transQ):need(np.isfinite(v).all() and (v>=0).all(),'invalid spectral moments')
    rE,rQ=cumulative_reference(case,lo,hi);mm=moments(case.spectrum,case.n_H)
    et=mm['F_ion_erg_cm2_s'];qt=mm['phi_common_cm2_s']
    need(abs(rE.sum()/et-1)<=.001 and abs(rQ.sum()/qt-1)<=.001,'native partition does not cover common band')
    le=float(np.abs(E-rE).sum()/et);lq=float(np.abs(Q-rQ).sum()/qt)
    me=float(abs(E.sum()/et-1));mq=float(abs(Q.sum()/qt-1))
    need(max(le,lq)<=.01 and max(me,mq)<=.001,'incident spectral input mismatch')
    return dict(energy_L1=le,photon_L1=lq,incident_energy_error=me,incident_photon_error=mq,transmission=dict(L=float(transE.sum()/et),Q=float(transQ.sum()/qt)),native_transmitted_semantics='native transmitted output; may include transfer conventions absent from direct BF model')
MAX_CLOUDY_BINS=200_000

def native_data_lines(path,header):
    """Stream native rows, insisting on the declared header and bounded line size."""
    with path.open('rb') as f:
        first=f.readline(4097)
        need(len(first)<=4096 and first.lstrip().startswith(b'#') and header.lower() in first.lower(),
             f'{path}: invalid native header')
        while True:
            line=f.readline(4097)
            if not line:break
            need(len(line)<=4096 and not line.lstrip().startswith(b'#'),f'{path}: unexpected native row/header')
            if line.strip():yield line

def first_three(line):
    v=line.split(None,3)
    need(len(v)>=3,'Cloudy short native row')
    a=tuple(float(x) for x in v[:3])
    need(all(math.isfinite(x) for x in a),'Cloudy nonfinite native row')
    return a

def cloudy_mesh(path,n,expected_zones):
    """One mesh or one identical complete mesh per final zone; O(n) storage.

    LAST continuum has n rows; bin SAVE may include a single extra high-energy
    sentinel and emit the identical grid once per final zone. Check every
    repeated block by raw-row SHA256, not just the first/last block.
    """
    need(2<n<=MAX_CLOUDY_BINS and 1<=expected_zones<=512,'Cloudy mesh budget')
    lines=iter(native_data_lines(path,b'Ryd'))
    first=[];h=hashlib.sha256()
    for _ in range(n):
        line=next(lines,None);need(line is not None,'Cloudy incomplete initial mesh')
        first.append(first_three(line));h.update(line)
    b=np.array(first)
    need(np.all(np.diff(b[:,0])>0) and (b[:,2]>0).all(),'Cloudy invalid initial mesh')
    line=next(lines,None);sentinel=0
    if line is not None:
        extra=first_three(line)
        if extra[0]>b[-1,0]:
            need(extra[2]>0 and math.isclose(extra[0],extra[1],rel_tol=5e-4),'Cloudy invalid mesh sentinel')
            h.update(line);sentinel=1;line=next(lines,None)
    blockrows=n+sentinel;digest=h.hexdigest();blocks=1
    while line is not None:
        need(blocks<expected_zones,'Cloudy excessive mesh blocks')
        h=hashlib.sha256();h.update(line)
        for _ in range(blockrows-1):
            line=next(lines,None);need(line is not None,'Cloudy truncated repeated mesh')
            h.update(line)
        need(h.hexdigest()==digest,'Cloudy nonidentical repeated mesh')
        blocks+=1;line=next(lines,None)
    need(blocks in (1,expected_zones),'Cloudy mesh block/zone count mismatch')
    return b,dict(mesh_blocks=blocks,expected_final_zones=expected_zones,rows_per_mesh=blockrows,
                  continuum_rows=n,extra_high_energy_sentinel=sentinel,mesh_block_sha256=digest,
                  repeated_blocks_byte_identical=True)

def cloudy_continuum(case,root,expected_zones=1):
    rows=[]
    for line in native_data_lines(root/'continuum.dat',b'incident'):
        need(len(rows)<MAX_CLOUDY_BINS,'Cloudy continuum row budget')
        rows.append(first_three(line))
    c=np.asarray(rows,float)
    b,mesh=cloudy_mesh(root/'bins.dat',len(c),expected_zones)
    e=b[:,0]*RYD_EV;dw=b[:,2]*RYD_EV
    need(np.all(np.diff(e)>0) and np.all(dw>0) and np.allclose(b[:,0],b[:,1],rtol=5e-4,atol=0) and np.allclose(c[:,0],b[:,0],rtol=5e-4,atol=0),'Cloudy mesh mismatch')
    lo=e-dw/2;hi=e+dw/2
    need(np.all(abs(lo[1:]-hi[:-1])<=.003*np.maximum(dw[1:],dw[:-1])+5e-4*e[1:]),'Cloudy native bins discontinuous')
    fe=c[:,1]/e;ft=c[:,2]/e
    # input audit full native support, output only common band
    l=np.maximum(lo,BAND_EV[0]);h=np.minimum(hi,BAND_EV[1]);m=h>l;te=np.zeros_like(fe);tq=te.copy()
    te[m]=ft[m]*(h[m]-l[m]);tq[m]=ft[m]*np.log(h[m]/l[m])/EV_ERG
    audit=continuum_gate(case,lo,hi,fe*dw,fe*np.log(hi/lo)/EV_ERG,te,tq)
    audit["mesh_layout"]=mesh
    return audit
def xstar_continuum(case,root,radius):
    from astropy.io import fits
    with fits.open(root/'xout_cont1.fits',memmap=False) as h:
        a=h['XSTAR_SPECTRA'].data;e=np.asarray(a['energy'],float);inc=np.asarray(a['incident'],float);tr=np.asarray(a['transmitted'],float)
    return xstar_spectrum_arrays(case,e,inc,tr,radius)
def xstar_spectrum_arrays(case,e,inc,tr,radius):
    need(e.ndim==1 and inc.shape==tr.shape==e.shape and np.all(np.diff(e)>0) and e[0]<=BAND_EV[0] and e[-1]>=BAND_EV[1] and np.all(np.isfinite(inc)&(inc>=0)) and np.all(np.isfinite(tr)&(tr>=0)),'XSTAR native spectrum')
    factor=1e38*EV_ERG/(4*np.pi*radius**2)
    x=np.unique(np.r_[e,*BAND_EV]);lo=x[:-1];hi=x[1:]
    def integrate(y):
        v=np.interp(x,e,y)*factor;a,b=v[:-1],v[1:];ratio=(hi-lo)/lo;l=np.log1p(ratio)
        rem=np.where(ratio<1e-4,lo*ratio**2*(.5-ratio/3+ratio**2/4),hi-lo-lo*l)
        return (a+b)*(hi-lo)/2,(a*l+(b-a)*rem/(hi-lo))/EV_ERG
    E,Q=integrate(inc);te,tq=integrate(tr);mask=(lo>=BAND_EV[0])&(hi<=BAND_EV[1])
    return continuum_gate(case,lo,hi,E,Q,te*mask,tq*mask)
def cloudy_zones(case,root):
    o=co.rows(root/'overview.dat',5,'hden',5);c=co.rows(root/'cooling.dat',4,'depth',4);r=co.rows(root/'radius.dat',4,'dr',4)
    lines=(root/'species.dat').read_text().splitlines();labels=co.species_labels(case)
    need([x.strip().split() for x in lines if x.lstrip().startswith('#')]==[['#depth','densities',*labels]],'Cloudy species header')
    tokens=[x.split() for x in lines if x.strip() and not x.lstrip().startswith('#')]
    sp=np.array([list(map(float,x)) for x in tokens])
    need(all(v==0 or re.fullmatch(r'[0-9]\.[0-9]{4,}[eE][+-]?[0-9]+',t) for row,vals in zip(sp,tokens) for v,t in zip(row[1:],vals[1:])),'Cloudy species precision')
    n=len(o);need(2<=n<=512 and len(c)==len(r)==len(sp)==n and sp.shape==(n,len(labels)+1) and np.isfinite(sp).all(),'Cloudy slab coverage')
    need(np.array_equal(r[:,0],np.arange(1,n+1)) and np.allclose(o[:,0],sp[:,0],rtol=.001) and np.allclose(c[:,0],o[:,0],rtol=.001) and np.allclose(c[:,1],o[:,1],rtol=.001),'Cloudy zone alignment')
    zones=[]
    for i in range(n):
        fr={};off=1
        for el in ELEMENTS:
            cnt=SYMBOLS.index(el)+2;v=sp[i,off:off+cnt];off+=cnt
            need((v>=0).all() and abs(v.sum()/(case.abundance[el]*o[i,3])-1)<=.001,'Cloudy abundance closure')
            fr[el]=v/v.sum()
        zones.append(Zone(o[i,3],o[i,4],o[i,1],c[i,2],c[i,3],fr,('native Cloudy species densities',)))
    return zones,r[:,3]
def xstar_zones(case,root,params,radius):
    from astropy.io import fits
    from chianti_tools.rt.reference_models import xstar_zone
    with fits.open(root/'xout_abund1.fits',memmap=False) as h:
        tables={name:{k.lower():np.asarray(h[name].data[k],float) for k in h[name].columns.names} for name in ('ABUNDANCES','HEATING','COOLING')}
    return xstar_zone_tables(case,tables,root,params,radius)
def xstar_zone_tables(case,tables,root,params,radius):
    from chianti_tools.rt.reference_models import xstar_zone
    a=tables['ABUNDANCES'];n=len(a['radius'])
    need(n<=2048 and all(all(len(v)==n and np.isfinite(v).all() for v in t.values()) for t in tables.values()),'XSTAR table coverage')
    for t in tables.values():
        for k in ('radius','delta_r','n_p','temperature','ion_parameter','x_e'):need(np.array_equal(a[k],t[k]),'XSTAR table geometry mismatch')
    log=(root/'xout_step.log').read_text()
    if params['lstep']==1:
        # XSTAR pprint(12) stores rdel (cumulative depth), not delr.
        # jk=1 is the zero-step illuminated face. Each following row is
        # solved before the radius advance. A final pprint(12,jkp) rewrites
        # only the last row's geometry to the outer boundary, reusing xii,
        # heating and cooling from the last transport step.
        w=slab_trace_widths(case,params,log)
        m=len(w);idx=np.arange(1,m+1)
        need(n==m+2 and all(np.all(v[m+1:]==0) for t in tables.values() for v in t.values()),'XSTAR cumulative row count/padding')
        faces=np.r_[0,np.cumsum(w)]
        expected=np.r_[0,faces[:-2],faces[-1]]
        need(len(expected)==m+1 and np.allclose(a['delta_r'][:m+1],expected,rtol=1e-5,atol=0),'XSTAR cumulative depth/layout mismatch')
        need(abs(a['radius'][0]/radius-1)<=.001 and np.allclose(a['radius'][:m+1],a['radius'][0]+expected,rtol=1e-5,atol=0)
             and np.all(np.diff(a['radius'][1:m+1])>=0) and np.max(abs(a['radius'][:m+1]/radius-1))<=.002,'XSTAR cumulative radius mismatch')
    else:
        idx=np.flatnonzero(a['delta_r']>0)
        need(2<=len(idx)<=512 and idx[0] in (0,1) and np.array_equal(idx,np.arange(idx[0],idx[-1]+1)) and np.all(a['delta_r']>=0),'XSTAR active finite cells')
        need(all(np.all(v[idx[-1]+1:]==0) for t in tables.values() for v in t.values()),'XSTAR nonzero padding')
        need(abs(a['radius'][0]/radius-1)<=.001 and np.all(np.diff(a['radius'][idx])>0) and np.max(abs(a['radius'][idx]/radius-1))<=.002,'XSTAR quasi-plane radial geometry mismatch')
        w=a['delta_r'][idx]
    xo.abundance_audit(case,log)
    return [xstar_zone(*({k:v[i] for k,v in tables[name].items()} for name in ('ABUNDANCES','HEATING','COOLING')),abundance=case.abundance,density_convention='n_p=n_H;x_e=n_e/n_H') for i in idx],w,float(a['radius'][0])
def native_chianti(case,radius,atomic,lib,out):
    from chianti_tools.rt.amr_applications import prepare,rate_table,radial_solve
    from chianti_tools.rt.radial_transport import SphericalShellGrid
    n=1 if case.name=='onezone' else 32
    def run(n):
        grid=SphericalShellGrid(radius+np.linspace(0,case.column_cm2/case.n_H,n+1));T=np.full(n,case.temperature_K);nh=np.full(n,case.n_H)
        sed=case.spectrum.normalized('scale',4*np.pi*radius**2)
        p,src=prepare(atomic,sed,512,BAND_EV,lib); need(len(src.photon_rate_s)<=1024,'group budget')
        rates=rate_table(atomic,T,extended=True);ab=np.array([AB[el] for el in ELEMENTS])
        states,arr,r=radial_solve(grid,(grid.faces_cm[1:]+grid.faces_cm[:-1])/2,T,nh,ab,rates,p,src,lib)
        need(r['max_residual']<=1e-7 and r['energy_closure']<=1e-10,'chianti equilibrium/energy gate')
        f=states[2].fractions;ne=arr['electron_density_cm3'][2];zones=[]
        for i in range(n):
            off=0;fr={}
            for el,Z in zip(ELEMENTS,(1,2,8)):fr[el]=f[i,off:off+Z+1];off+=Z+1
            zones.append(Zone(nh[i],ne[i],T[i],0.,0.,fr,('no heating/cooling comparison requested',)))
        s=zones_summary(case,zones,grid.widths_cm)
        # Zero values in temporary Zone are placeholders, not physical heating/cooling.
        for k in ('heating_integral_erg_cm2_s','cooling_integral_erg_cm2_s'):s.pop(k)
        s.update(transmission=dict(Q=float(arr['photon_faces_s'][2,-1].sum()/src.photon_rate_s.sum()),L=float(arr['energy_faces_erg_s'][2,-1].sum()/src.luminosity_erg_s.sum())),rate_provenance=r['rate_provenance'],stationarity=r['max_residual'],energy_closure=r['energy_closure'],actual_groups=len(src.photon_rate_s))
        np.savez_compressed(out/f'chianti-{n}.npz',faces_cm=grid.faces_cm,energy_edges_eV=src.grid.edges_eV,fractions=f,ne=ne,photon_faces_s=arr['photon_faces_s'][2],energy_faces_erg_s=arr['energy_faces_erg_s'][2],incident_Q=src.photon_rate_s,incident_L=src.luminosity_erg_s)
        return s
    s=run(n)
    if n>1:
        fine=run(2*n);diff=compare(fine,s);s=fine;s['32_64_spatial_sensitivity']=diff
        # This is a diagnostic, not a new atomic convergence campaign; distinguish nonconvergence.
        s['spatial_status']='MET' if max(max(v['total_variation'] for v in diff['ions'].values()),max(abs(v) for v in diff['transmission_difference'].values()))<=.01 else 'NOT_MET'
    return s
def run_command(args,cwd,env):
    with (cwd/'process.log').open('w') as f:
        t=time.monotonic();r=subprocess.run(args,cwd=cwd,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=240,check=False)
    need(r.returncode==0,'external executable failed '+str(args[0]));return time.monotonic()-t
def physical(case,root,a,report):
    cdir=root/'cloudy';xdir=root/'xstar';cdir.mkdir();xdir.mkdir()
    inp,shape,loss,p,xshape,xloss,radius=decks(case)
    ct=native_chianti(case,radius,a.atomic_root,a.library,root);report['chianti']=ct
    (cdir/'case.in').write_text(inp);(cdir/'shape.sed').write_text(shape);(xdir/'shape.dat').write_text(xshape);dump(xdir/'parameters.json',p)
    env=os.environ.copy();env['CLOUDY_DATA_PATH']=co.cloudy_search_path(cdir,a.cloudy_data)
    elapsed=run_command([str(a.cloudy_exe.resolve()),'-r','case'],cdir,env)
    advisory=co.validate_cloudy_log((cdir/'case.out').read_text(),a.cloudy_version)
    if case.name=='onezone':
        z,g=co.read_zone(case,cdir,case.column_cm2);cz=[z];cw=[g['actual_column_cm2']/z.n_H];co.audit_continuum(case,cdir)
    else:cz,cw=cloudy_zones(case,cdir)
    cs=zones_summary(case,cz,cw);cc=cloudy_continuum(case,cdir,len(cz));cs.update(transmission=cc['transmission'],incident_audit=cc,advisories=advisory,wall_s=elapsed)
    report['cloudy']=cs
    xs=run_xstar(case,xdir,a,p,radius);report['xstar']=xs
    report['comparisons']={'chianti_minus_cloudy':compare(ct,cs),'chianti_minus_xstar':compare(ct,xs),'cloudy_minus_xstar':compare(cs,xs)}
    report['status']='MATCHED_INPUT_DIAGNOSTIC_COMPARISON_COMPLETE'
def run_xstar(case,xdir,a,p,radius):
    loc=xo.resolve_heasoft_installation(a.headas,a.headas/'bin/xstar',a.headas/'refdata',a.headas/'syspfiles/xstar.par')
    par=Path(loc['resolved']['parameter_template']);xo.check_par_file(par,p)
    pfiles=xdir/'pfiles';pfiles.mkdir();env=os.environ.copy();env.update(HEADAS=str(a.headas.resolve()),PFILES=str(pfiles)+';'+str(a.headas/'syspfiles'),HEADASNOQUERY='1',HEADASPROMPT='/dev/null')
    elapsed=run_command([loc['resolved']['executable'],*xo.parameter_args(p)],xdir,env)
    return summarize_xstar(case,xdir,p,radius,elapsed)

def summarize_xstar(case,xdir,p,radius,elapsed):
    log=(xdir/'process.log').read_text(errors='replace')+'\n'+(xdir/'xout_step.log').read_text(errors='replace');ver=xo.reported_version(log)
    if case.name=='onezone':
        z,g,_=xo.read_native_probe(case,xdir,p);xz=[z];xw=[g['geometry']['delta_r_cm']];actual_radius=g['geometry']['radius_cm']
    else:xz,xw,actual_radius=xstar_zones(case,xdir,p,radius)
    xs=zones_summary(case,xz,xw);xc=xstar_continuum(case,xdir,actual_radius)
    xs.update(transmission=xc['transmission'],incident_audit=xc,version=ver,wall_s=elapsed,actual_finite_cells=len(xz),max_cell_column_fraction=float(np.max(np.diff(xs['column_faces_cm2']))/xs['column_H_cm2']),numerical_controls={k:p[k] for k in ('nsteps','emult','lstep','taumax')})
    if p['lstep']==1:
        xs['slab_cap_audit']=audit_slab_cap(case,p,(xdir/'xout_step.log').read_text(errors='replace'),xw)
        xs['spatial_output_layout']='XSTAR cumulative rdel; transport widths from checked trace; rows 1..N correspond to pre-advance step states, last row geometry overwritten to outer face'
    return xs

# Only the user's verified second workstation archive may supply the completed
# comparison receipts. Do not trust arbitrary JSON or skip failed gates.
RESUME_ARCHIVE_SHA='8f577665b2a12587b354fc74ed9ffc41815e26aab9b157edd71ce5bffada9e72'
RESUME_REPORT_SHA='0fdb199d278cec7e79c6564ca069873034e25461388dedf21211e49a14a074a9'
RESUME_MANIFEST_SHA='e87fbf42250577112c937025c108eba9cce7d5180518069ef486d52fb0f69b94'
RESUME_PREFIX='m12_14_3-workstation-UyZo6UOB/results/'

def validate_resume_installation(old,current,patched_sha=None):
    if patched_sha is None:
        need(old==current,'workstation installation changed')
        return
    need(re.fullmatch(r'[0-9a-f]{64}',patched_sha) is not None,'invalid patched XSTAR SHA256')
    need(set(old)==set(current) and old.get('xstar_exe_sha256')!=patched_sha
         and current.get('xstar_exe_sha256')==patched_sha,'patched XSTAR executable identity')
    need(all(old[k]==current[k] for k in old if k!='xstar_exe_sha256'),
         'non-XSTAR workstation installation changed')

def patched_slab_deck(case,n):
    need(case.name=='slab' and n in (32,64),'patched slab resolution')
    _,_,_,p,shape,_,radius=decks(case)
    p.update(lstep=1,nsteps=n)
    return p,shape,radius

def slab_trace_widths(case,p,raw_log):
    n=p['nsteps']
    need(p['lstep']==1 and n in (32,64),'patched slab controls')
    pattern=r'M12\.14\.3 slab cap:\s*(\d+)\s+(\d+)\s+([+0-9.EeDd-]+)\s+([+0-9.EeDd-]+)'
    rows=re.findall(pattern,raw_log)
    need(len(rows)>=n and len(rows)<=512,'patched XSTAR trace/cell count')
    idx=np.array([int(r[0]) for r in rows]);ns=[int(r[1]) for r in rows]
    v=np.array([[float(x.replace('D','E').replace('d','e')) for x in r[2:]] for r in rows])
    w=v[:,0];cap=case.column_cm2/case.n_H/n
    need(np.array_equal(idx,np.arange(2,len(w)+2)) and all(x==n for x in ns),'patched XSTAR trace index/resolution')
    need(np.isfinite(v).all() and np.all(w>0) and np.all(w<=cap*1.00002),'patched XSTAR slab cap exceeded')
    need(np.allclose(v[:,1],np.r_[0,np.cumsum(w[:-1])]*case.n_H,rtol=2e-5,atol=1e-8*case.column_cm2)
         and abs(w.sum()*case.n_H/case.column_cm2-1)<=.001,'patched XSTAR trace geometry mismatch')
    return w

def audit_slab_cap(case,p,raw_log,widths):
    w=slab_trace_widths(case,p,raw_log);other=np.asarray(widths,float)
    need(w.shape==other.shape and np.allclose(w,other,rtol=2e-5,atol=0),'patched XSTAR trace geometry mismatch')
    return dict(trace_cells=len(w),requested_nsteps=p['nsteps'],nominal_cap_cm=case.column_cm2/case.n_H/p['nsteps'],
                max_actual_width_cm=float(max(w)),trace_marker='M12.14.3 slab cap:',fits_geometry='cumulative depth verified separately')

def resume_review(path,installation,patched_sha=None):
    exact(path,RESUME_ARCHIVE_SHA)
    hashes={};prior=None
    with tarfile.open(path,'r|gz') as t:
        for m in t:
            if not m.name.startswith(RESUME_PREFIX) or m.isdir():continue
            key=m.name[len(RESUME_PREFIX):]
            need(m.isfile() and key not in hashes,'unexpected review member')
            f=t.extractfile(m);h=hashlib.sha256()
            if key=='REPORT.json':
                data=f.read(2*1024*1024+1);need(len(data)<=2*1024*1024,'review report size')
                prior=json.loads(data);h.update(data)
            else:
                for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
            hashes[key]=h.hexdigest()
    need(prior is not None and hashes.pop('REPORT.json',None)==RESUME_REPORT_SHA,'review report identity')
    need(len(hashes)==59 and hashes==prior['artifact_sha256'],'review artifact identity mismatch')
    need(prior['source']['candidate_manifest_sha256']==RESUME_MANIFEST_SHA and prior['source']['predecessor_manifest_sha256']==PRIOR,'review source identity')
    need(prior['status']=='FAIL' and prior['error']=="ValueError('XSTAR active finite cells')",'unexpected resume failure')
    validate_resume_installation(prior['installation'],installation,patched_sha)
    for name,case in cases().items():
        need(prior['cases'][name]['case_identity']==case.identity,'review case identity')
    need(prior['cases']['onezone']['status']=='MATCHED_INPUT_DIAGNOSTIC_COMPARISON_COMPLETE' and prior['cases']['slab']['chianti']['spatial_status']=='MET' and prior['cases']['slab']['cloudy']['incident_audit']['mesh_layout']['mesh_blocks']==35,'review prerequisites')
    return prior

RESOLVED32_ARCHIVE_SHA='2f9a8998f9c5883d92b04350521f5a72f56e99f3dce2870e20257dbad8ddecfd'
RESOLVED32_REPORT_SHA='cf7c31f91f7db87378687e600b779ceaf28adbf80621dbfb417dd77242afc4a1'
RESOLVED32_PREFIX='m12_14_3-workstation-XW2dwbPz/results/'
RESOLVED32_MANIFEST_SHA='929d4044b781a6662c7ea433e3df501fca2e327042dd3d468383f4a358d6769e'

def replay_resolved32(path,installation,prior,root,case,p,shape,radius):
    exact(path,RESOLVED32_ARCHIVE_SHA)
    hashes={};report=None
    with tarfile.open(path,'r:gz') as t:
        for m in t:
            if not m.name.startswith(RESOLVED32_PREFIX) or m.isdir():continue
            key=m.name[len(RESOLVED32_PREFIX):]
            need(m.isfile() and key not in hashes and m.size<=16*1024*1024,'unexpected resolved32 archive member')
            data=t.extractfile(m).read();hashes[key]=hashlib.sha256(data).hexdigest()
            if key=='REPORT.json':
                report=json.loads(data)
            elif key=='prior_report_copy.json':
                need(json.loads(data)==prior,'resolved32 prior report changed')
            else:
                prefix='slab-xstar-lstep1-n32/'
                need(key.startswith(prefix) and '..' not in Path(key).parts,'unexpected resolved32 path')
                target=root/key[len(prefix):];target.parent.mkdir(parents=True,exist_ok=True)
                target.write_bytes(data)
    need(report is not None and hashes.pop('REPORT.json',None)==RESOLVED32_REPORT_SHA and len(hashes)==12
         and hashes==report['artifact_sha256'],'resolved32 artifact identity')
    need(report['source']['candidate_manifest_sha256']==RESOLVED32_MANIFEST_SHA
         and report['source']['predecessor_manifest_sha256']==PRIOR and report['installation']==installation
         and report['status']=='FAIL' and report['error']=="ValueError('XSTAR active finite cells')",'resolved32 provenance')
    need(read(root/'parameters.json')==p and read(root/'case.json')==case.descriptor() and (root/'shape.dat').read_text()==shape,'resolved32 frozen input mismatch')
    xs=summarize_xstar(case,root,p,radius,report['wall_seconds'])
    xs['wall_s_scope']='upper bound: entire archived workstation run; reanalysis only'
    return xs,dict(archive_sha256=RESOLVED32_ARCHIVE_SHA,report_sha256=RESOLVED32_REPORT_SHA,verified_artifacts=12,
                   source_manifest_sha256=RESOLVED32_MANIFEST_SHA,prior_peak_rss_bytes=report['combined_peak_rss_bytes'],
                   reused='raw resolved32 data fully revalidated; no solver rerun')

def retry_slab(a,out,report,prior):
    report['cases']=json.loads(json.dumps(prior['cases']))
    report['reuse_receipt']=dict(archive_sha256=RESUME_ARCHIVE_SHA,report_sha256=RESUME_REPORT_SHA,verified_artifacts=59,source_manifest_sha256=RESUME_MANIFEST_SHA,reused=['onezone triad','slab chianti-tools','slab Cloudy'],not_reused=['under-resolved XSTAR slab'],previous_peak_rss_bytes=prior['peak_rss_bytes'],previous_wall_seconds=prior['wall_seconds'])
    # Keep original report exactly as received by archive identity; normalized
    # JSON copy is for convenient inspection, not a new raw original hash.
    dump(out/'prior_report_copy.json',prior)
    case=cases()['slab'];r=report['cases']['slab']
    report['xstar_provenance']=dict(previous_installation=prior['installation'],current_installation=report['installation'],
        permitted_change='XSTAR executable SHA256 only',expected_patched_executable_sha256=a.patched_xstar_sha256,
        source_patch_sha256='4cf15cdf87bd6ec0b461b339bc182a57e32313a82c248a365074a37553c73cf9',
        source_patch_identity_basis='maintainer reports recompilation; actual executable digest and native opt-in trace checked; binary/source build identity not independently verified',
        reused_xstar_onezone='original executable, not newly requalified')
    r['xstar_slab_resolution_runs']={}
    for n in (32,64):
        p,xshape,radius=patched_slab_deck(case,n)
        root=out/f'slab-xstar-lstep1-n{n}';root.mkdir()
        if n==32:
            xs,receipt=replay_resolved32(a.resolved32_review,report['installation'],prior,root,case,p,xshape,radius)
            report['resolved32_reuse_receipt']=receipt
            peaks=report['reuse_receipt']['previous_peak_rss_bytes']
            report['reuse_receipt']['previous_peak_rss_bytes']={k:max(v,receipt['prior_peak_rss_bytes'][k]) for k,v in peaks.items()}
        else:
            dump(root/'case.json',case.descriptor());(root/'shape.dat').write_text(xshape);dump(root/'parameters.json',p)
            report['external_runs_performed']=True
            exact(a.headas/'bin/xstar',a.patched_xstar_sha256)
            xs=run_xstar(case,root,a,p,radius)
            exact(a.headas/'bin/xstar',a.patched_xstar_sha256)
        r['xstar_slab_resolution_runs'][str(n)]=xs
        dump(root/'summary.json',xs)
    low,high=(r['xstar_slab_resolution_runs'][str(n)] for n in (32,64))
    sensitivity=compare(high,low)
    change=max(max(v['total_variation'] for v in sensitivity['ions'].values()),max(abs(v) for v in sensitivity['transmission_difference'].values()))
    r['xstar_spatial_sensitivity']=dict(comparison=sensitivity,maximum_ionic_TV_or_absolute_transmission_change=change,
        diagnostic_target=.01,target_met=bool(change<=.01),scope='32/64 opt-in slab refinement only; not cross-code agreement')
    r['xstar']=high
    r['comparisons']={'chianti_minus_cloudy':compare(r['chianti'],r['cloudy']),'chianti_minus_xstar':compare(r['chianti'],high),'cloudy_minus_xstar':compare(r['cloudy'],high)}
    r['status']='MATCHED_INPUT_DIAGNOSTIC_COMPARISON_COMPLETE'
    r['xstar_spatial_scope']='actual finite cells and opt-in trace checked; 32/64 sensitivity reported; no forced inter-code parity'
    need(change<=.01,'XSTAR 32/64 slab spatial sensitivity target not met')
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out-dir',type=Path,required=True);p.add_argument('--prepare-only',action='store_true')
    for k in ('cloudy-exe','cloudy-data','headas','atomic-root','library'):p.add_argument('--'+k,type=Path)
    p.add_argument('--cloudy-version',default='25.00')
    p.add_argument('--external-rss-mib',type=int,choices=(1024,4096),default=1024,help='explicit opt-in external-only diagnostic peak RSS ceiling (MiB); original 1024 MiB target always reported')
    p.add_argument('--resume-review',type=Path,help='verified second workstation archive; rerun only under-resolved XSTAR slab')
    p.add_argument('--resolved32-review',type=Path,help='authenticated original resolved32 archive; revalidate raw data and run only 64')
    p.add_argument('--patched-xstar-sha256',help='explicit expected newly built XSTAR executable SHA256; only permitted with authenticated resume')
    a=p.parse_args();need(bool(a.resume_review)==bool(a.patched_xstar_sha256)==bool(a.resolved32_review),'patched XSTAR SHA256 and both resume reviews required together');out=a.out_dir.resolve();need(out.is_relative_to(ROOT) and out!=ROOT,'output inside current candidate')
    paths=[v.resolve() for k,v in vars(a).items() if k not in ('out_dir','resume_review','resolved32_review') and isinstance(v,Path)]
    need(not any(out.is_relative_to(x) or x.is_relative_to(out) for x in paths),'independent output')
    need(not a.resume_review or (not a.prepare_only and not a.resume_review.resolve().is_relative_to(out) and not a.resolved32_review.resolve().is_relative_to(out)),'invalid resume path/mode')
    out.mkdir(parents=True,exist_ok=False);t=time.monotonic();report={'status':'RUNNING','prior_campaigns_repeated':False,'external_runs_performed':False,'cases':{}}
    try:
        report['source']=verify_source();report['historical_emissivity_references']=line_refs()
        report['scope']='HHeO fixed T; one-zone and bounded quasi-plane slab; matched inputs not forced physical parity; native transmitted spectra not assumed identical to direct BF; no thermal, diffuse or hydrodynamic equivalence'
        if not a.prepare_only:
            need(len(paths)==5 and all(x.exists() for x in paths),'external engine paths, atomic root and library required')
            co.validate_cloudy_version(a.cloudy_version)
            import astropy
            report['astropy_version']=astropy.__version__
            need(a.cloudy_exe.is_file() and os.access(a.cloudy_exe,os.X_OK) and a.cloudy_data.is_dir(),'invalid Cloudy installation')
            exact(a.library,read(ROOT/'frozen-references/v0.6.14-M12.14.2/ACCEPTANCE.json')['native_library_sha256'])
            spec=read(ROOT/'examples/bhw_uniform64/reference_inputs.json');exact(a.atomic_root/'RESTORED-DATA-SHA256.json',spec['restored_manifest_sha256'])
            for k,v in read(a.atomic_root/'RESTORED-DATA-SHA256.json')['files'].items():exact(a.atomic_root/k,v['sha256'])
            report['installation']=dict(cloudy_version=a.cloudy_version,cloudy_exe_sha256=sha(a.cloudy_exe),cloudy_data=str(a.cloudy_data.resolve()),headas=str(a.headas.resolve()),xstar_exe_sha256=sha(a.headas/'bin/xstar'),xstar_par_sha256=sha(a.headas/'syspfiles/xstar.par'),native_library_sha256=sha(a.library),external_database_contents_not_fully_hashed=True)
        if a.resume_review:
            prior=resume_review(a.resume_review,report['installation'],a.patched_xstar_sha256);retry_slab(a,out,report,prior)
        for name,case in (() if a.resume_review else cases().items()):
            root=out/name;root.mkdir();inp,shape,loss,par,xshape,xloss,radius=decks(case)
            r=dict(case=case.descriptor(),case_identity=case.identity,cloudy_tail_bound=loss,xstar_floor_wing_bound=xloss,xstar_radius_cm=radius,status='PREPARED_ONLY')
            report['cases'][name]=r
            dump(root/'case.json',case.descriptor());(root/'cloudy.in').write_text(inp);(root/'shape.sed').write_text(shape);(root/'shape.dat').write_text(xshape);dump(root/'xstar-parameters.json',par)
            if not a.prepare_only:
                report['external_runs_performed']=True;physical(case,root,a,r)
        report['status']='PASS_M12143_PREPARED_PHYSICAL_PENDING' if a.prepare_only else 'PASS_M12143_MATCHED_INPUT_COMPARISONS_PENDING_REVIEW'
        if not a.prepare_only and report['cases']['slab']['chianti']['spatial_status']!='MET':raise ValueError('slab spatial sensitivity gate not met')
        peaks=report.get('reuse_receipt',{}).get('previous_peak_rss_bytes',{})
        parent=max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,peaks.get('parent',0))
        child=max(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024,peaks.get('largest_reaped_child',0))
        need(parent<1024*MIB,'1 GiB observed parent peak RSS gate')
        need(child<a.external_rss_mib*MIB,'external observed peak RSS budget exceeded')
        if not a.prepare_only and child>=1024*MIB:
            report['status']='PASS_M12143_MATCHED_INPUT_COMPARISONS_EXTERNAL_RSS_EXCEPTION_PENDING_REVIEW'
    except BaseException as e:
        report.update(status='FAIL',error=repr(e));raise
    finally:
        report['wall_seconds']=time.monotonic()-t
        report['peak_rss_bytes']={k:int(resource.getrusage(v).ru_maxrss*1024) for k,v in [('parent',resource.RUSAGE_SELF),('largest_reaped_child',resource.RUSAGE_CHILDREN)]}
        peaks=report.get('reuse_receipt',{}).get('previous_peak_rss_bytes',{})
        report['combined_peak_rss_bytes']={k:max(v,peaks.get(k,0)) for k,v in report['peak_rss_bytes'].items()}
        parent=report['combined_peak_rss_bytes']['parent'];child=report['combined_peak_rss_bytes']['largest_reaped_child']
        report['resource_gates']=dict(parent_limit_mib=1024,external_original_target_mib=1024,external_opt_in_limit_mib=a.external_rss_mib,parent_target_met=parent<1024*MIB,external_original_target_met=child<1024*MIB,external_selected_budget_met=child<a.external_rss_mib*MIB,external_exception_requested=a.external_rss_mib>1024,scope='observed peak per process, not process-tree memory or hard enforcement')
        report['artifact_sha256']={str(p.relative_to(out)):sha(p) for p in sorted(out.rglob('*')) if p.is_file() and not p.is_symlink() and p.name!='REPORT.json'}
        dump(out/'REPORT.json',report)
    print(report['status'],flush=True)
if __name__=='__main__':main()
