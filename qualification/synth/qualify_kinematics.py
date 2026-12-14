#!/usr/bin/env python3
"""M11.10: qualify phase histograms and kinematics against raw HDF5 rows.

Two production passes at different chunk sizes plus an independent two-pass
raw-file audit of counts, powers, histograms, aperture and selected-pixel
moments. Compare coarsened accepted M11.8 maps if provided. No new CIE solves.
Use the actual BHW store for real qualification; a fixture is only a fixture.
"""
import argparse
import json
from pathlib import Path
import sys
import time
try:
    import resource
except ImportError:
    resource=None
import numpy as np
from chianti_tools import synth, cie
from chianti_tools.synth.readers._common import PC, KB
from chianti_tools.synth.model import _WEIGHTS
from chianti_tools.synth.spectra import _AMU
from chianti_tools.synth.phases import DEFAULT_PHASE_EDGES, C_KMS


def l1(a,b):
    a,b=np.asarray(a,dtype=float),np.asarray(b,dtype=float)
    num=np.abs(a-b).sum(); den=np.abs(b).sum()
    return float(num/den) if den else (0. if num==0 else float('inf'))


def per_weight(a,b,axis):
    """Never normalize a luminosity error by volume or mass."""
    return [l1(x,y) for x,y in zip(np.moveaxis(a,axis,0),np.moveaxis(b,axis,0))]


def moment_error(actual,ref,weight):
    # Materially weighted groups/pixels, separately per weight field. Tiny
    # Gaussian/atomic tails are not a useful absolute velocity test.
    a,b,w=np.asarray(actual),np.asarray(ref),np.asarray(weight)
    largest=np.max(w,axis=tuple(range(1,w.ndim)),keepdims=True)
    good=(w>0)&(w>=np.maximum(1e-300,largest*1e-12))
    if not np.isfinite(a[good]).all() or not np.isfinite(b[good]).all(): return float('inf')
    return float(np.max(np.abs(a[good]-b[good]),initial=0))


def _announce(text): print('[M11.10] '+text,file=sys.stderr,flush=True)


def progress(label,total,every):
    start=time.perf_counter(); next_report=every
    def callback(done):
        nonlocal next_report
        if every and (done>=next_report or done==total):
            _announce(f'{label}: {done:,}/{total:,} cells; {time.perf_counter()-start:.1f} s')
            next_report=(done//every+1)*every
    return callback


def raw_audit(path,product,chunk,report_every):
    """Independent raw row/overlap oracle; no synth reader or deposition calls."""
    import h5py
    a=product.arrays; meta=product.metadata; nl=len(a['ions']); nw=nl+2
    ns,np_=len(a['radial_edges_pc'])+1,len(a['phase_edges_K'])+1; ng=ns*np_
    h,v=[i for i in range(3) if 'xyz'[i]!=str(a['los_axis'])]; d='xyz'.index(str(a['los_axis']))
    he,ve=a['horizontal_edges_cm'],a['vertical_edges_cm']; depth=a['depth_cm']
    nx,ny=len(he)-1,len(ve)-1
    aggregate=a['pixel_weight'].sum(axis=(1,2))
    samples=sorted({(ny//2,nx//2),(0,0),*(tuple(map(int,np.unravel_index(np.argmax(x),x.shape))) for x in aggregate)})
    base={h:(he[0],he[-1]),v:(ve[0],ve[-1])}
    if len(depth): base[d]=tuple(depth)
    windows=[{},base]+[{**base,h:(he[ix],he[ix+1]),v:(ve[iy],ve[iy+1])} for iy,ix in samples]
    nwin=len(windows); W=np.zeros((nwin,nw,ng)); V=np.zeros_like(W); Q=np.zeros_like(W); H=np.zeros_like(W)
    counts=np.zeros(ng,np.int64); st=np.zeros((nl,ng*6),np.int64); positive=np.zeros((nl,ng),np.int64); zero=np.zeros_like(positive)
    sm=np.zeros((2,nl,ng*6)); sv=np.zeros_like(sm); hydro_mass=np.zeros((2,ng)); hydro_vol=np.zeros_like(hydro_mass)
    rapid=np.zeros((2,nw,ng)); hot=np.zeros_like(rapid)
    specs=(('temperature_density',a['temperature_edges_K'],a['density_edges_g_cm3']),('temperature_pressure',a['temperature_edges_K'],a['pressure_edges_erg_cm3']),('radius_radial_velocity',a['radius_hist_edges_pc'],a['radial_velocity_edges_kms']))
    hist={name:np.zeros((2,nw,len(x)-1,len(y)-1)) for name,x,y in specs}; outside={name:np.zeros((2,nw)) for name,_,_ in specs}
    ion_mass=np.asarray([_WEIGHTS[cie.ion_to_z_stage(i)[0]]*_AMU for i in a['ions']]); center=a['center_pc']*PC
    with h5py.File(path,'r') as f:
        n=int(f.attrs['cells']); kind=json.loads(f.attrs['cell_metadata'])['kind']
        for stage in (0,1):
            callback=progress('independent raw audit '+str(stage+1),n,report_every)
            for start in range(0,n,chunk):
                sl=slice(start,min(n,start+chunk)); rows=f['cells'][sl]; status=f['selection_status'][sl,:]; e=f['emissivity'][sl,:]
                if kind=='blackholeweather':
                    pos=rows['source_center_cm']; width=rows['source_width_cm']; vol=rows['source_volume_cm3']; rho=rows['density_g_cm3']; t=rows['temperature_K']; pressure=rows['pressure_erg_cm3']; velocity=rows['velocity_km_s']*1e5
                else:
                    pos=rows['position_cm']; width=rows['width_cm']; vol=rows['cell_volume']; rho=rows['mass_density']; t=rows['temperature']; pressure=rows['pressure']; velocity=rows['velocity_cm_s']
                mass=rho*vol; x=pos-center
                radius=np.hypot(np.hypot(x[:,0],x[:,1]),x[:,2]); rp=radius/PC
                vr=np.divide(np.einsum('ij,ij->i',x,velocity),radius,out=np.zeros_like(radius),where=radius>0)/1e5
                los=int(a['los_sign'])*velocity[:,d]/1e5-float(a['systemic_velocity_kms'])
                g=np.searchsorted(a['radial_edges_pc'],rp,side='right')*np_+np.searchsorted(a['phase_edges_K'],t,side='right')
                ref=np.ones(len(t),bool) if meta['reference_scope']=='all' else np.all(status!=0,axis=1)
                known=(status==1)|(status==4)|(status==5)
                weights=np.column_stack([vol*ref,mass*ref,np.where(known,e,0.)*vol[:,None]]).T
                # Raw overlap of individual cell intervals with each rectangular
                # window, independent of production footprint batches/pair sums.
                lo=pos-width/2; hi=pos+width/2
                if stage==0:
                    counts+=np.bincount(g,minlength=ng)
                    fast=np.linalg.norm(velocity,axis=1)/1e5>=meta['rapid_fraction_c']*C_KMS; veryhot=t>=meta['hot_temperature_K']
                    for j in range(nl):
                        st[j]+=np.bincount(g*6+status[:,j],minlength=ng*6)
                        good=known[:,j]&(e[:,j]>0); positive[j]+=np.bincount(g[good],minlength=ng)
                        good=known[:,j]&(e[:,j]==0); zero[j]+=np.bincount(g[good],minlength=ng)
                for i,bounds in enumerate(windows):
                    fraction=np.ones(len(t))
                    for k,(left,right) in bounds.items():
                        overlap=np.maximum(0,np.minimum(hi[:,k],right)-np.maximum(lo[:,k],left))/width[:,k]
                        overlap[(lo[:,k]>=left)&(hi[:,k]<=right)]=1.
                        fraction*=np.clip(overlap,0,1)
                    # Skip zero-overlap rows before repeated moments (important
                    # for real samples whose pixel footprints are tiny).
                    keep=fraction>0; gr=g[keep]; wl=weights[:,keep]*fraction[keep]; vl=los[keep]
                    for j,w in enumerate(wl):
                        if stage==0:
                            W[i,j]+=np.bincount(gr,weights=w,minlength=ng)
                            V[i,j]+=np.bincount(gr,weights=w*vl,minlength=ng)
                            if j>=2 and meta['thermal']: H[i,j]+=np.bincount(gr,weights=w*KB*t[keep]/ion_mass[j-2]/1e10,minlength=ng)
                        else: Q[i,j]+=np.bincount(gr,weights=w*(vl-mean[i,j,gr])**2,minlength=ng)
                    if stage==0 and i<2:
                        hydro_mass[i]+=np.bincount(gr,weights=mass[keep]*fraction[keep],minlength=ng); hydro_vol[i]+=np.bincount(gr,weights=vol[keep]*fraction[keep],minlength=ng)
                        for j in range(nl):
                            ix=gr*6+status[keep,j]; sm[i,j]+=np.bincount(ix,weights=mass[keep]*fraction[keep],minlength=ng*6); sv[i,j]+=np.bincount(ix,weights=vol[keep]*fraction[keep],minlength=ng*6)
                        for j,w in enumerate(wl):
                            rapid[i,j]+=np.bincount(gr[fast[keep]],weights=w[fast[keep]],minlength=ng)
                            hot[i,j]+=np.bincount(gr[veryhot[keep]],weights=w[veryhot[keep]],minlength=ng)
                        for (name,xe,ye),(xx,yy) in zip(specs,((t[keep],rho[keep]),(t[keep],pressure[keep]),(rp[keep],vr[keep]))):
                            inside=(xx>=xe[0])&(xx<=xe[-1])&(yy>=ye[0])&(yy<=ye[-1])
                            for j,w in enumerate(wl):
                                hist[name][i,j]+=np.histogram2d(xx,yy,bins=(xe,ye),weights=w)[0]
                                outside[name][i,j]+=w[~inside].sum()
                callback(sl.stop)
            if stage==0: mean=np.divide(V,W,out=np.zeros_like(W),where=W>0)
    def sig(q): return np.sqrt(np.divide(q,W,out=np.full_like(W,np.nan),where=W>0))
    bulk=sig(Q); line=sig(Q+H+W*meta['instrumental_fwhm_kms']**2/(8*np.log(2))); line[:,:2]=np.nan
    mean[W==0]=np.nan
    return dict(cells=n,samples=samples,weight=W.reshape(nwin,nw,ns,np_),mean=mean.reshape(nwin,nw,ns,np_),bulk=bulk.reshape(nwin,nw,ns,np_),line=line.reshape(nwin,nw,ns,np_),counts=counts.reshape(ns,np_),status=st.reshape(nl,ns,np_,6),positive=positive.reshape(nl,ns,np_),zero=zero.reshape(nl,ns,np_),
        mass=hydro_mass.reshape(2,ns,np_),volume=hydro_vol.reshape(2,ns,np_),status_mass=sm.reshape(2,nl,ns,np_,6),status_volume=sv.reshape(2,nl,ns,np_,6),rapid=rapid.reshape(2,nw,ns,np_),hot=hot.reshape(2,nw,ns,np_),hist=hist,outside=outside)


def kplot_gates(a,gates):
    edges=a['kplot_edges_kms']
    for kind,weight,shift,sigma in [('bulk',a['pixel_weight'],a['pixel_velocity_offset_kms'],a['pixel_bulk_sigma_kms']),('line',a['pixel_weight'][2:],a['pixel_velocity_offset_kms'][2:],a['pixel_line_sigma_kms'][2:])]:
        hc=a[f'kplot_{kind}_pixel_counts']; hw=a[f'kplot_{kind}_weight']; oc=a[f'kplot_{kind}_outside_pixels']; ow=a[f'kplot_{kind}_outside_weight']
        positive=weight>0
        gates[kind+'_kplot_count_partition']=np.array_equal(hc.sum(axis=(-2,-1))+oc,positive.sum(axis=(-2,-1)))
        gates[kind+'_kplot_weight_partition']=max(per_weight(hw.sum(axis=(-2,-1))+ow,weight.sum(axis=(-2,-1)),0))<=1e-10
        exact=True; power=True; zeros=True
        for idx in np.ndindex(weight.shape[:-2]):
            good=positive[idx]; w=weight[idx][good]; x=np.abs(shift[idx][good]); y=sigma[idx][good]
            ref=np.histogram2d(x,y,bins=(edges,edges))[0]; refw=np.histogram2d(x,y,bins=(edges,edges),weights=w)[0]
            exact=exact and np.array_equal(hc[idx],ref)
            power=power and l1(hw[idx],refw)<=1e-10
            z=(x==0)|(y==0); zeros=zeros and np.count_nonzero(z)==a[f'kplot_{kind}_zero_pixels'][idx] and l1([w[z].sum()],[a[f'kplot_{kind}_zero_weight'][idx]])<=1e-10
        gates[kind+'_kplot_independent_counts']=exact; gates[kind+'_kplot_independent_weights']=power; gates[kind+'_kplot_zero_diagnostic']=zeros


def run(a):
    meta=synth.multiline_store_metadata(a.store); n=meta['cells']
    ph=DEFAULT_PHASE_EDGES if a.phase_preset=='m11' else synth.BHW_PHASE_EDGES
    edge=np.linspace(-a.fov_kpc/2,a.fov_kpc/2,a.bins+1)*1000*PC
    center=np.asarray(a.center_pc)*PC; h,v=[j for j in range(3) if 'xyz'[j]!=a.axis]; d='xyz'.index(a.axis)
    depth=None if a.depth_kpc is None else center[d]+np.array([-a.depth_kpc/2,a.depth_kpc/2])*1000*PC
    kw=dict(horizontal_edges_cm=edge+center[h],vertical_edges_cm=edge+center[v],axis=a.axis,center_pc=a.center_pc,depth_cm=depth,phase_edges=ph,radial_edges_pc=a.radial_edges_pc,kplot_edges_kms=np.geomspace(.1,1e5,a.kplot_bins+1),instrumental_fwhm_kms=a.fwhm_kms,reference_scope='all',max_output_bytes=a.max_output_mib*1024**2)
    _announce('Python reference diagnostics'); start=time.perf_counter()
    p=synth.phase_kinematics(synth.iter_multiline_store(a.store,chunk_size=a.chunk_size),**kw,chunk_size=a.chunk_size,pair_budget=a.pair_budget,progress=progress('Python diagnostics',n,a.progress_every))
    elapsed=time.perf_counter()-start; arr=p.arrays; gates={}; errors={}; timing={'python_seconds':elapsed}
    # Conservation and independent accepted maps.
    sums=arr['phase_shell_weight']; source=sums[0].sum(axis=(1,2)); window=sums[1].sum(axis=(1,2)); nl=len(arr['ions'])
    gates['store_cell_count']=int(arr['source_cell_count'])==n==int(arr['phase_shell_cells'].sum())
    gates['store_mass_volume']=l1([source[0]],[meta['volume_cm3']])<=1e-10 and l1([source[1]],[meta['mass_g']])<=1e-10
    gates['store_line_luminosity']=all(l1([x],[r['calculated_luminosity_erg_s']])<=1e-10 for x,r in zip(source[2:],meta['line_summaries']))
    gates['spatial_budget']=max(per_weight(sums[1]+arr['phase_shell_spatial_lost_weight'],sums[0],0))<=1e-10
    gates['pixel_budget']=max(per_weight(arr['pixel_weight'].sum(axis=(-2,-1)),sums[1],0))<=1e-10
    gates['integrated_budget']=max(per_weight(arr['aperture_weight'],sums[1],0)+per_weight(arr['source_weight'],sums[0],0))<=1e-10
    gates['status_count_partition']=np.array_equal(arr['phase_shell_status_cells'].sum(axis=-1),np.broadcast_to(arr['phase_shell_cells'],(nl,*arr['phase_shell_cells'].shape)))
    gates['known_positive_zero_partition']=np.array_equal(arr['phase_shell_positive_cells']+arr['phase_shell_zero_calculated_cells'],arr['phase_shell_status_cells'][...,[1,4,5]].sum(axis=-1))
    for key in ('mass_g','volume_cm3'):
        value=arr['phase_shell_status_'+key].sum(axis=-1); ref=np.broadcast_to(arr['phase_shell_hydro_'+key][:,None],value.shape)
        gates['status_'+key+'_partition']=max(per_weight(value,ref,1))<=1e-10
    for k in ('temperature_density','temperature_pressure','radius_radial_velocity'):
        gates[k+'_histogram_budget']=max(per_weight(arr['hist_'+k].sum(axis=(-2,-1))+arr['hist_'+k+'_outside_weight'],sums.sum(axis=(-2,-1)),1))<=1e-10
    gates['empty_moments_nan']=all(np.isnan(arr['pixel_'+key][arr['pixel_weight']==0]).all() for key in ('centroid_kms','bulk_sigma_kms','line_sigma_kms'))
    kplot_gates(arr,gates)
    if a.reference_npz:
        with np.load(a.reference_npz,allow_pickle=False) as f:
            if str(f['los_axis'])!=a.axis or f['depth_cm'].size or depth is not None or not np.array_equal(f['ions'],arr['ions']) or not np.array_equal(f['wavelengths_A'],arr['wavelengths_A']): raise ValueError('Reference axis/depth/line order must match')
            ny,nx=f['volume_map_cm3'].shape
            if nx%a.bins or ny%a.bins: raise ValueError('Reference maps must be exactly coarsenable to requested bins')
            rx,ry=nx//a.bins,ny//a.bins
            for name,step in [('horizontal_edges_cm',rx),('vertical_edges_cm',ry)]:
                e=f[name][::step]; target=arr[name]
                if not np.allclose(e,target,rtol=1e-13,atol=np.max(np.abs(e))*1e-13): raise ValueError('Reference aperture grid differs')
            coarse=f['luminosity_map'].reshape(nl,a.bins,ry,a.bins,rx).sum(axis=(2,4)); cv=f['volume_map_cm3'].reshape(a.bins,ry,a.bins,rx).sum(axis=(1,3))
            errors['accepted_map_L1']=per_weight(arr['pixel_weight'][2:].sum(axis=(1,2)),coarse,0)
            errors['accepted_volume_L1']=l1(arr['pixel_weight'][0].sum(axis=(0,1)),cv)
            gates['accepted_map_and_volume']=max(errors['accepted_map_L1']+[errors['accepted_volume_L1']])<=1e-10
            gates['accepted_line_budgets']=all(max(per_weight(x,y,0))<=1e-10 for x,y in [(source[2:],f['input_luminosity']),(window[2:],f['total_luminosity'])])
            if np.array_equal(f['phase_edges_K'],arr['phase_edges_K']):
                gates['accepted_phase_counts']=np.array_equal(arr['phase_shell_cells'].sum(axis=0),f['phase_cell_counts']) and np.array_equal(arr['phase_shell_status_cells'].sum(axis=1),f['phase_status_cell_counts'])
                gates['accepted_phase_budgets']=max(per_weight(arr['phase_shell_status_mass_g'][0].sum(axis=1),f['phase_status_mass_g'],0)+per_weight(arr['phase_shell_status_volume_cm3'][0].sum(axis=1),f['phase_status_volume_cm3'],0)+per_weight(sums[0,2:].sum(axis=1),f['phase_calculated_luminosity_erg_s'],0))<=1e-10
    _announce('Independent raw HDF5 reference'); start=time.perf_counter(); ref=raw_audit(a.store,p,a.replay_chunk_size,a.progress_every); timing['raw_two_pass_seconds']=time.perf_counter()-start
    for name,actual,expected,axis in [('weight',sums,ref['weight'][:2],1),('mass',arr['phase_shell_hydro_mass_g'],ref['mass'],0),('volume',arr['phase_shell_hydro_volume_cm3'],ref['volume'],0),('status_mass',arr['phase_shell_status_mass_g'],ref['status_mass'],1),('status_volume',arr['phase_shell_status_volume_cm3'],ref['status_volume'],1),('rapid',arr['phase_shell_rapid_weight'],ref['rapid'],1),('hot',arr['phase_shell_hot_weight'],ref['hot'],1)]:
        e=max(per_weight(actual,expected,axis)); errors['raw_'+name+'_L1']=e; gates['raw_'+name]=e<=1e-10
    gates['raw_phase_counts']=np.array_equal(arr['phase_shell_cells'],ref['counts']) and np.array_equal(arr['phase_shell_status_cells'],ref['status']) and np.array_equal(arr['phase_shell_positive_cells'],ref['positive']) and np.array_equal(arr['phase_shell_zero_calculated_cells'],ref['zero'])
    for k in ref['hist']:
        e=max(per_weight(arr['hist_'+k],ref['hist'][k],1)+per_weight(arr['hist_'+k+'_outside_weight'],ref['outside'][k],1)); errors['raw_'+k+'_L1']=e; gates['raw_'+k]=e<=1e-10
    for i,scope in enumerate(('source','aperture')):
        w=ref['weight'][i]
        e=max(moment_error(arr[scope+'_velocity_offset_kms'],ref['mean'][i],w),moment_error(arr[scope+'_bulk_sigma_kms'],ref['bulk'][i],w),moment_error(arr[scope+'_line_sigma_kms'][2:],ref['line'][i,2:],w[2:])); errors['raw_'+scope+'_moment_max_kms']=e; gates['raw_'+scope+'_moments']=e<=1e-6
    pixel_err=[]; weight_err=[]
    for i,(iy,ix) in enumerate(ref['samples'],2):
        w=ref['weight'][i]; weight_err.extend(per_weight(arr['pixel_weight'][...,iy,ix],w,0))
        pixel_err.extend([moment_error(arr['pixel_velocity_offset_kms'][...,iy,ix],ref['mean'][i],w),moment_error(arr['pixel_bulk_sigma_kms'][...,iy,ix],ref['bulk'][i],w),moment_error(arr['pixel_line_sigma_kms'][2:,...,iy,ix],ref['line'][i,2:],w[2:])])
    errors['raw_sample_pixel_L1']=max(weight_err); errors['raw_sample_pixel_moment_max_kms']=max(pixel_err); gates['raw_sample_pixels']=max(weight_err)<=1e-10 and max(pixel_err)<=1e-6
    _announce(f'Replay with chunk size {a.replay_chunk_size}, {a.replay_backend}/{a.threads}'); start=time.perf_counter()
    q=synth.phase_kinematics(synth.iter_multiline_store(a.store,chunk_size=a.replay_chunk_size),**kw,chunk_size=a.replay_chunk_size,pair_budget=max(1,a.pair_budget//2),backend=a.replay_backend,threads=a.threads,progress=progress('Replay diagnostics',n,a.progress_every)); timing['replay_seconds']=time.perf_counter()-start
    b=q.arrays; e=max(per_weight(b['pixel_weight'],arr['pixel_weight'],0)+per_weight(b['phase_shell_weight'],sums,1)); errors['replay_weight_L1']=e; gates['replay_weights']=e<=1e-10
    e=max(moment_error(b[k],arr[k],arr['pixel_weight'] if 'line_sigma' not in k else np.where(np.arange(arr['pixel_weight'].shape[0])[:,None,None,None,None]>=2,arr['pixel_weight'],0.)) for k in ('pixel_velocity_offset_kms','pixel_bulk_sigma_kms','pixel_line_sigma_kms')); errors['replay_moment_max_kms']=e; gates['replay_moments']=e<=1e-6
    gates['replay_status_counts']=np.array_equal(b['phase_shell_status_cells'],arr['phase_shell_status_cells']) and np.array_equal(b['phase_shell_zero_calculated_cells'],arr['phase_shell_zero_calculated_cells'])
    gates['replay_histograms']=all(max(per_weight(b['hist_'+k],arr['hist_'+k],1))<=1e-10 for k in ref['hist'])
    # Log-bin boundary ties may move under floating-point summation. Verify
    # each replay's histograms independently, not exact bin-count equality.
    extra={}; kplot_gates(b,extra); gates.update({'replay_'+k:v for k,v in extra.items()})
    if a.npz_out: synth.write_kinematics_npz(a.npz_out,p)
    # Timings include Python, reading and validation. No speedup gate.
    result=dict(scope='supplied shared HDF5 selected powers; raw independent audit; no new atomic calculation',store=str(a.store),source=meta['source'],accepted_reference=None if a.reference_npz is None else str(a.reference_npz),cells=n,ions=arr['ions'].tolist(),wavelengths_A=arr['wavelengths_A'].tolist(),axis=a.axis,bins=a.bins,fov_kpc=a.fov_kpc,radial_edges_pc=arr['radial_edges_pc'].tolist(),phase_edges_K=arr['phase_edges_K'].tolist(),sample_pixels_yx=[list(x) for x in ref['samples']],source_weight=source.tolist(),aperture_weight=window.tolist(),weight_units=arr['weight_units'].tolist(),source_rapid_weight=arr['phase_shell_rapid_weight'][0].sum(axis=(1,2)).tolist(),source_hot_weight=arr['phase_shell_hot_weight'][0].sum(axis=(1,2)).tolist(),timing=timing,replay_backend=q.metadata['deposition'],errors=errors,peak_rss_mib=None if resource is None else resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024 if sys.platform!='darwin' else 1024**2),gates={k:bool(v) for k,v in gates.items()},status='PASS' if all(gates.values()) else 'FAIL')
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--store',type=Path,required=True); p.add_argument('--reference-npz',type=Path)
    p.add_argument('--axis',choices=list('xyz'),default='y'); p.add_argument('--center-pc',nargs=3,type=float,default=(0,0,0)); p.add_argument('--fov-kpc',type=float,default=20); p.add_argument('--depth-kpc',type=float)
    p.add_argument('--bins',type=int,default=128); p.add_argument('--kplot-bins',type=int,default=120); p.add_argument('--phase-preset',choices=['m11','bhw'],default='m11'); p.add_argument('--radial-edges-pc',type=float,nargs='*',default=[100,1000,10000,50000]); p.add_argument('--fwhm-kms',type=float,default=0.)
    p.add_argument('--chunk-size',type=int,default=65536); p.add_argument('--replay-chunk-size',type=int,default=32768); p.add_argument('--pair-budget',type=int,default=262144); p.add_argument('--max-output-mib',type=int,default=512); p.add_argument('--progress-every',type=int,default=1000000)
    p.add_argument('--replay-backend',choices=['python','cpp'],default='python'); p.add_argument('--threads',type=int,default=1); p.add_argument('--npz-out',type=Path); p.add_argument('--out',type=Path,required=True); a=p.parse_args()
    if a.out.exists() or (a.npz_out is not None and (a.npz_out.exists() or a.npz_out.suffix.lower()!='.npz')): p.error('Output paths must be new, and numerical output must be NPZ')
    if a.fov_kpc<=0 or min(a.bins,a.kplot_bins,a.chunk_size,a.replay_chunk_size,a.pair_budget,a.max_output_mib,a.threads)<1 or a.progress_every<0: p.error('Invalid dimensions')
    report=run(a)
    def clean(x):
        if isinstance(x,dict): return {k:clean(v) for k,v in x.items()}
        if isinstance(x,list): return [clean(v) for v in x]
        if isinstance(x,(float,np.floating)) and not np.isfinite(x): return str(x)
        return x
    encoded=json.dumps(clean(report),indent=2,allow_nan=False); a.out.write_text(encoded+'\n'); print(encoded)
    return 0 if report['status']=='PASS' else 1


if __name__=='__main__': raise SystemExit(main())
