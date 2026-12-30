#!/usr/bin/env python3
"""M12.14.4 bounded postprocessing of authenticated existing application products."""
import argparse,csv,hashlib,json,resource,tarfile,time
from pathlib import Path
import numpy as np
from qualify_m12_14_1 import sha,exact,read,dump,need,bounded_npz
from chianti_tools.rt import scientific_observables as o
ROOT=Path(__file__).resolve().parents[2];REF=ROOT/'frozen-references'
PRIOR='6e824ea5b40298847d2994172c374e9f4ec0bdd6c98d3081d31db89fc1eecc40'
MIB=2**20
def verify_source():
    p=ROOT/'M12.14.3-FROZEN-SHA256SUMS.json';exact(p,PRIOR)
    old=read(p);new=read(ROOT/'M12.14.4-CANDIDATE-SHA256SUMS.json')
    need(len(old)==1949 and all(new.get(k)==v for k,v in old.items()),'predecessor drift')
    for k,v in new.items():exact(ROOT/k,v)
    need(all(str(p.relative_to(ROOT)) in new for p in (ROOT/'src/chianti_tools').rglob('*.py')),'unmanifested package source')
    return dict(entries=len(new),candidate_manifest_sha256=sha(ROOT/'M12.14.4-CANDIDATE-SHA256SUMS.json'),predecessor_manifest_sha256=PRIOR)
def extract(archive,member,target,expected,max_bytes=64*MIB):
    with tarfile.open(archive,'r:gz') as t:
        m=t.getmember(member);need(m.isfile() and m.size<=max_bytes,'bounded archive member')
        target.write_bytes(t.extractfile(m).read())
    exact(target,expected)
def inputs(out):
    a=REF/'v0.6.14-M12.14.1';b=REF/'v0.6.14-M12.14.2'
    x=read(a/'ACCEPTANCE.json');y=read(b/'ACCEPTANCE.json')
    ar=a/'m12_14_1-workstation-TVxTfAvi-review.tar.gz';sw=b/'m12_14_2-workstation-Qk8gYIRm-review.tar.gz'
    exact(ar,x['workstation_review_sha256']);exact(sw,y['workstation_review_sha256'])
    br=read(a/'agn-native512-REPORT.json');sr=read(b/'REPORT.json')
    p=out/'accepted-agn-native512.npz';q=out/'accepted-superwind.npz';r=out/'accepted-local-native512.npz'
    extract(ar,'./agn-native512/agn-native512-33.npz',p,br['product_sha256'])
    extract(ar,'./suite/native512-projection-33.npz',r,read(a/'suite-REPORT.json')['native']['product_sha256'])
    extract(sw,'./benchmark/archive.npz',q,sr['pairs']['archive']['product_sha256'])
    return p,q,r,dict(bhw_archive_sha256=sha(ar),superwind_archive_sha256=sha(sw),bhw_product_sha256=sha(p),superwind_product_sha256=sha(q),local_reference_sha256=sha(r))
def load_stage(stage,z):
    a=REF/'v0.6.11-M12.11.8/closeout-evidence/m12_11_7-workstation-review.tar.gz'
    with tarfile.open(a) as t:expected=t.extractfile('./native8/STAGE.json').read()
    need((stage/'STAGE.json').read_bytes()==expected,'exact accepted stage identity')
    s=json.loads(expected);need(s['rows']==512 and s['root']==[8,8,8] and len(s['shards'])==8,'native stage dimensions')
    ids=[];index=[];T=[];nh=[];velocity=[]
    for sh in s['shards']:
        p=stage/sh['file'];exact(p,sh['sha256'])
        b=bounded_npz(p,('ids','indices','T','nh','native'),8*MIB)
        need(b['native'].dtype.names is not None and 'velocity_km_s' in b['native'].dtype.names,'missing native velocities')
        ids.extend(b['ids']);index.extend(b['indices']);T.extend(b['T']);nh.extend(b['nh']);velocity.extend(b['native']['velocity_km_s'])
    ids=np.asarray(ids);need(len(ids)==512 and len(np.unique(ids))==512,'native velocity identity')
    order=np.argsort(ids);target=np.argsort(z['ids']);need(np.array_equal(ids[order],z['ids'][target]),'velocity IDs differ')
    perm=order[np.argsort(target)]
    need(np.array_equal(np.asarray(index)[perm],z['indices']),'velocity grid mismatch')
    o.close(np.asarray(T)[perm],z['temperature_K'],'velocity temperature binding');o.close(np.asarray(nh)[perm],z['hydrogen_density_cm3'],'velocity density binding')
    v=o.finite(np.asarray(velocity)[perm]);need(v.shape==(512,3),'native velocity shape')
    return v,dict(stage_sha256=sha(stage/'STAGE.json'),shards=8,rows=512,raw_snapshot_reopened=False)
def bhw(p,local,out,stage):
    keys=('ids','indices','temperature_K','hydrogen_density_cm3','line_power_erg_s','line_code','line_names','wavelength_A','power_8_erg_s','power_4_erg_s','known_volume_8_cm3','total_volume_8_cm3')
    z=bounded_npz(p,keys,32*MIB);r=bounded_npz(local,('line_names','wavelength_A','power_8_erg_s','left_cm','right_cm','source_row_ids'),8*MIB)
    names=z['line_names'].tolist();w=z['wavelength_A'];need(len(names)==33 and len(set(names))==33 and names==r['line_names'].tolist() and np.array_equal(w,r['wavelength_A']),'frozen 33 line inventory')
    need(set(z['ids'])==set(r['source_row_ids']),'matched native rows')
    left,right=r['left_cm'],r['right_cm'];v=np.full(512,np.prod((right-left)/8))
    maps,k,vol=o.projected_lines(z['indices'],z['line_power_erg_s'],z['line_code'],v)
    coarse=np.stack([o.restrict2(x) for x in maps]);kc=np.stack([o.restrict2(x) for x in k]);vc=np.stack([o.restrict2(x) for x in vol])
    for a,b in ((maps,z['power_8_erg_s']),(coarse,z['power_4_erg_s']),(k,z['known_volume_8_cm3']),(vol,z['total_volume_8_cm3'])):o.close(a,b,'archived projection match')
    ratios,valid=o.ratio_maps(maps,k,vol,names);rc,ok=o.ratio_maps(coarse,kc,vc,names)
    strict=np.where(np.isclose(k,vol[...,None],rtol=1e-12,atol=0),maps,np.nan)
    supported=np.minimum(k.sum((1,2))/vol.sum((1,2))[:,None],1.);L=z['line_power_erg_s'].sum(0)
    localL=r['power_8_erg_s'][0].sum((0,1));paths=np.stack([(z['line_power_erg_s']*(z['line_code']==i)).sum(0) for i in range(6)])
    path_vol=np.stack([(v[:,None]*(z['line_code']==i)).sum(0) for i in range(6)])/v.sum()
    o.close(paths.sum(0),L,'line coefficient path budget')
    pixel_area=np.array([np.prod((right-left)[[d for d in range(3) if d!=ax]]/8) for ax in range(3)])
    arr=dict(projected_area_cm2=pixel_area,known_intensity_erg_s_cm2_sr=maps/(4*np.pi*pixel_area[:,None,None,None]),strict_intensity_erg_s_cm2_sr=strict/(4*np.pi*pixel_area[:,None,None,None]),line_names=z['line_names'],wavelength_A=w,left_cm=left,right_cm=right,axes=np.array(['x','y','z']),
        known_power8_erg_s=maps,strict_power8_erg_s=strict,known_power4_erg_s=coarse,known_volume8_cm3=k,total_volume8_cm3=vol,
        known_volume_fraction=supported,ratio_names=np.array([a+'/'+b for a,b in o.RATIOS]),ratio8=ratios,ratio8_complete=valid,ratio4=rc,ratio4_complete=ok,
        line_luminosity_erg_s=L,coefficient_path_power_erg_s=paths,coefficient_path_volume_fraction=path_vol,local_source_line_luminosity_erg_s=localL)
    spec=o.rest_spectra(w,L,supported.min(0),256);co=o.rest_spectra(w,L,supported.min(0),128)
    band={}
    for label,(e,f,s) in spec.items():
        o.close(f.reshape(128,2).sum(1),co[label][1],'rest spectral restriction')
        arr.update({label+'_energy_edges_eV':e,label+'_rest_line_power_erg_s':f})
        band[label]=dict(intrinsic_line_luminosity_erg_s=float(f.sum()),minimum_volume_support=s)
    # Resolution sensitivity of line ratios: compare each fine value with its
    # coarse (ratio of sums) parent, denominator-weighted mean absolute change.
    mix={}
    for j,(a,b) in enumerate(o.RATIOS):
        coarse_up=np.repeat(np.repeat(rc[...,j],2,axis=1),2,axis=2);den=maps[...,names.index(b)]
        m=valid[...,j]&np.isfinite(coarse_up)
        mix[a+'/'+b]=float(np.sum(den[m]*abs(ratios[...,j][m]-coarse_up[m]))/np.sum(den[m])) if np.sum(den[m])>0 else None
    np.savez_compressed(out/'bhw-observables.npz',**arr)
    with (out/'bhw-line-budgets.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['line','wavelength_A','agn_known_intrinsic_L_erg_s','local_source_known_intrinsic_L_erg_s','volume_support_fraction','signed_model_difference_erg_s'])
        for j,name in enumerate(names):wr.writerow([name,w[j],L[j],localL[j],supported[:,j].min(),L[j]-localL[j]])
    rep=dict(rows=512,lines=33,scope='AGN shielded warm native512 intrinsic emitted lines, not emergent or whole-domain',support_fraction_min=float(supported.min()),line_power_total_erg_s=float(L.sum()),bands=band,ratio_complete_fraction={a+'/'+b:float(valid[...,j].mean()) for j,(a,b) in enumerate(o.RATIOS)},
        ratio_spatial_mixing_absolute_sensitivity=mix,local_source_model_sensitivity_L1=float(np.abs(L-localL).sum()/max(L.sum(),1e-300)),projection_restriction='MET exact extensive budget; not emissivity convergence',uncertainty_scope='resolution mixing and alternate illumination sensitivity only, no statistical or atomic uncertainty')
    if stage is not None:
        velocity,rec=load_stage(stage,z)
        pp,d=o.ppv(z['indices'],z['line_power_erg_s'],z['line_code'],z['temperature_K'],velocity,names)
        pp['line_names']=z['line_names'];pp['wavelength_A']=w;pp['left_cm']=left;pp['right_cm']=right
        pp['velocity_kms']=velocity
        pp['strict_ppv_erg_s']=np.where(pp['complete'][...,None],pp['known_ppv_erg_s'],np.nan)
        pp['strict_profile_erg_s']=np.where(pp['profile_complete'][...,None],pp['known_profile_erg_s'],np.nan)
        for ax in range(3):
            sp=o.broadened_spectra(w,pp['velocity_edges_kms'],pp['known_profile_erg_s'][ax])
            for k,(e,f) in sp.items():
                pp[k+'_energy_edges_eV']=e;pp.setdefault(k+'_broadened_line_power_erg_s',[]).append(f)
                lo,hi=o.BANDS[k];members=(o.HC_EV_A/w>=lo)&(o.HC_EV_A/w<hi)
                pp.setdefault(k+'_broadened_complete',[]).append(bool(pp['profile_complete'][ax,members].all()))
        np.savez_compressed(out/'bhw-ppv-pv-moments.npz',**pp)
        rep.update(ppv_status='MET',velocity_receipt=rec,ppv=d,velocity_sign='positive Cartesian component is recession for observer at negative-axis infinity')
    else:rep['ppv_status']='DEFERRED_AUTHENTICATED_STAGE_REQUIRED'
    return rep
def superwind(p,out):
    keys=('faces_cm','hydrogen_density_cm3','temperature_K','velocity_km_s','atomic_numbers','abundance_per_H','mode_names','fractions','energy_edges_eV','incident_Q','incident_L','full_atomic_numbers','full_abundance_per_H','full_NEI_fractions','full_energy_edges_eV','full_incident_Q','full_incident_L')
    modes=('CIE_HHeO','thin_PIE_HHeO','direct_PIE_HHeO','prescribed_NEI_HHeO','full_NEI')
    keys+=tuple(m+'_'+k for m in modes for k in ('photon_face_s','photon_absorbed_s','energy_face_erg_s','energy_absorbed_erg_s','opacity_cm1'))
    z=bounded_npz(p,keys,64*MIB);r=z['faces_cm'];nh=z['hydrogen_density_cm3'];b=np.linspace(0,r[-1],65)
    need(z['mode_names'].tolist()==list(modes[:4]) and len(nh)==128,'superwind mode inventory')
    outarr=dict(faces_cm=r,impact_edges_cm=b,velocity_km_s=z['velocity_km_s'],temperature_K=z['temperature_K'],atomic_numbers=z['atomic_numbers'],full_atomic_numbers=z['full_atomic_numbers'])
    rep={}
    for j,m in enumerate(modes):
        full=m=='full_NEI';f=z['full_NEI_fractions'] if full else z['fractions'][j]
        pre='full_' if full else ''
        radial,proj,dens=o.ionic_columns(r,nh,z[pre+'abundance_per_H'],z[pre+'atomic_numbers'],f,b)
        _,co,_=o.ionic_columns(r,nh,z[pre+'abundance_per_H'],z[pre+'atomic_numbers'],f,b[::2])
        area=np.pi*np.diff(b*b);o.close((proj*area[:,None]).reshape(32,2,-1).sum(1),co*np.pi*np.diff(b[::2]**2)[:,None],'annular restriction')
        e=z[pre+'energy_edges_eV'];Q,Qc=o.direct_budget(e,z[pre+'incident_Q'],z[m+'_photon_face_s'],z[m+'_photon_absorbed_s']);L,Lc=o.direct_budget(e,z[pre+'incident_L'],z[m+'_energy_face_erg_s'],z[m+'_energy_absorbed_erg_s'])
        tau=np.diff(r)@o.finite(z[m+'_opacity_cm1'],True)
        outarr.update({m+'_radial_ionic_column_cm2':radial,m+'_projected_ionic_column_cm2':proj,m+'_energy_edges_eV':e,m+'_photon_budget_s':Q,m+'_energy_budget_erg_s':L,m+'_tau':tau,m+'_velocity_column_weight_cm2':np.diff(r)[:,None]*dens})
        rep[m]=dict(populations='prescribed NEI' if 'NEI' in m else 'fixed T equilibrium',energy_escape=float(L[1].sum()/L[0].sum()),photon_escape=float(Q[1].sum()/Q[0].sum()),energy_absorbed_erg_s=float(L[2].sum()),photon_absorbed_s=float(Q[2].sum()),support_fraction=1.,annular_and_spectral_restriction='MET')
    np.savez_compressed(out/'superwind-observables.npz',**outarr)
    with (out/'superwind-transport-budgets.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['mode','energy_escape','photon_escape','energy_absorbed_erg_s','photon_absorbed_s'])
        for m,a in rep.items():wr.writerow([m,a['energy_escape'],a['photon_escape'],a['energy_absorbed_erg_s'],a['photon_absorbed_s']])
    return dict(modes=rep,model_escape_spread_HHeO={k:max(rep[m][k] for m in modes[:4])-min(rep[m][k] for m in modes[:4]) for k in ('energy_escape','photon_escape')},scope='central-source direct BF attenuation, spherical annular ionic columns; not emission-line maps or synthetic line absorption',domain_pc=[1.,16.5625],uncertainty_scope='mode spread is model sensitivity not statistical error; group restriction only',optical_continuum='unsupported below 13.6 eV',emission_line_coefficients='not provided by accepted benchmark')
def figures(out,has_ppv):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    def save(fig,name):
        fig.tight_layout()
        for ext in ('png','pdf','eps'):fig.savefig(out/(name+'.'+ext),dpi=150)
        plt.close(fig)
    with np.load(out/'bhw-observables.npz',allow_pickle=False) as z:
        names=z['line_names'].tolist();fig,ax=plt.subplots(1,3,figsize=(10,3.2))
        for a,line in zip(ax,('Halpha','OVII_21p60','FeXXV_w')):
            d=z['strict_intensity_erg_s_cm2_sr'][2,:,:,names.index(line)];d=np.where(d>0,np.log10(np.maximum(d,1e-300)),np.nan)
            im=a.imshow(d.T,origin='lower',cmap='magma');a.set_title(line);a.set_xlabel('pixel x');a.set_ylabel('pixel y');fig.colorbar(im,ax=a,label='log10 I [erg s$^{-1}$ cm$^{-2}$ sr$^{-1}$]')
        save(fig,'bhw-intrinsic-maps')
        fig,ax=plt.subplots(1,2,figsize=(9,3.4))
        for a,band in zip(ax,('optical','xray')):
            e=z[band+'_energy_edges_eV'];f=z[band+'_rest_line_power_erg_s'];a.stairs(f/np.diff(e),e);a.set_xscale('log');a.set_yscale('log');a.set_xlabel('Rest energy (eV)');a.set_ylabel('Line luminosity per eV');a.set_title(band+' (33-line list only)')
        save(fig,'bhw-rest-line-spectra')
    with np.load(out/'superwind-observables.npz',allow_pickle=False) as z:
        fig,ax=plt.subplots(1,2,figsize=(9,3.4))
        for m in ('CIE_HHeO','thin_PIE_HHeO','direct_PIE_HHeO','prescribed_NEI_HHeO','full_NEI'):
            e=z[m+'_energy_edges_eV'];v=z[m+'_energy_budget_erg_s'];a=np.divide(v[1],v[0],out=np.zeros_like(v[0]),where=v[0]>0)
            ax[0].stairs(a,e,label=m)
        ax[0].set_xscale('log');ax[0].set_xlabel('Energy (eV)');ax[0].set_ylabel('Direct transmission');ax[0].legend(fontsize=7)
        b=z['impact_edges_cm']/3.0856775814913674e18;v=z['full_NEI_projected_ionic_column_cm2'];ax[1].stairs(v[:,0],b);ax[1].set_yscale('log');ax[1].set_xlabel('Impact radius (pc)');ax[1].set_ylabel('Prescribed NEI H I column (cm$^{-2}$)')
        save(fig,'superwind-absorption-columns')
    if has_ppv:
        with np.load(out/'bhw-ppv-pv-moments.npz',allow_pickle=False) as z:
            j=z['line_names'].tolist().index('OVII_21p60');v=z['velocity_edges_kms'];data=z['known_pv_h_erg_s'][2,j]
            fig,ax=plt.subplots(1,2,figsize=(8,3.5));im=ax[0].imshow(np.where(data.T>0,np.log10(np.maximum(data.T,1e-300)),np.nan),origin='lower',aspect='auto',extent=[0,8,v[0],v[-1]],cmap='magma')
            ax[0].set_xlabel('pixel x');ax[0].set_ylabel('recession velocity (km/s)');fig.colorbar(im,ax=ax[0],label='log10 L per bin')
            im=ax[1].imshow(z['strict_moments'][2,j,1].T,origin='lower',cmap='coolwarm');ax[1].set_title('O VII centroid');fig.colorbar(im,ax=ax[1],label='km/s');save(fig,'bhw-OVII-pv-moment')
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out-dir',type=Path,required=True);p.add_argument('--stage',type=Path);p.add_argument('--archive-only',action='store_true');p.add_argument('--no-figures',action='store_true');a=p.parse_args()
    out=a.out_dir.resolve();need(out.is_relative_to(ROOT) and out!=ROOT and not out.exists(),'new output inside candidate');need(a.archive_only!=(a.stage is not None),'choose archive-only or authenticated stage')
    out.mkdir();t=time.monotonic();r=dict(status='RUNNING',prior_campaigns_repeated=False,physical_solvers_executed=False)
    try:
        r['source']=verify_source();b,s,l,r['inputs']=inputs(out)
        r['bhw']=bhw(b,l,out,a.stage);r['superwind']=superwind(s,out)
        if not a.no_figures:figures(out,a.stage is not None)
        r['status']='PASS_M12144_ARCHIVED_OBSERVABLES_PPV_PENDING' if a.archive_only else 'PASS_M12144_SCOPED_OBSERVABLES_PENDING_REVIEW'
        need(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024<1024*MIB and time.monotonic()-t<300,'bounded postprocessing gate')
    except BaseException as e:
        r.update(status='FAIL',error=repr(e));raise
    finally:
        r.update(wall_seconds=time.monotonic()-t,peak_rss_bytes=int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024))
        r['artifact_sha256']={str(p.relative_to(out)):sha(p) for p in sorted(out.rglob('*')) if p.is_file() and p.name!='REPORT.json'}
        dump(out/'REPORT.json',r)
    print(r['status'],flush=True)
if __name__=='__main__':main()
