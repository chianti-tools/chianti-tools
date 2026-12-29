"""Bounded, support-aware observables from existing fixed-hydro applications.

Powers are intrinsic luminosities, not emergent fluxes. No population solve,
opacity feedback, or diffuse field is performed. Numerical sensitivity is not
an atomic error bar. Spherical projected columns are not emission maps.
"""
import numpy as np
from .bhw_ppv import deposit, moments

K_B=1.380649e-16
AMU=1.66053906660e-24
HC_EV_A=12398.419843320026
C_KMS=299792.458
BANDS={'optical':(1.5,3.5),'uv':(3.5,100.),'xray':(100.,10000.)}
RATIOS=(('OIII_4363','OIII_5007'),('SII_6716','SII_6731'),('Halpha','Hbeta'),('OIII_5007','Hbeta'),('NII_6584','Halpha'),('OVIII_18p97','OVII_21p60'),('FeXXV_z','FeXXV_w'))
MASS={'H':1.00784,'He':4.002602,'C':12.011,'N':14.007,'O':15.999,'Si':28.085,'S':32.06,'Fe':55.845}

def require(ok,msg):
    if not ok:raise ValueError(msg)
def finite(a,nonnegative=False):
    a=np.asarray(a,float);require(np.isfinite(a).all() and (not nonnegative or np.all(a>=0)),'invalid observable array');return a
def close(a,b,msg,rtol=2e-10):
    a,b=np.asarray(a),np.asarray(b)
    require(a.shape==b.shape and np.all(np.abs(a-b)<=rtol*np.maximum(np.abs(b),1e-280)),msg)
def edge(e):
    e=finite(e);require(e.ndim==1 and len(e)>=2 and np.all(np.diff(e)>0),'invalid edges');return e
def restrict2(a):
    a=np.asarray(a);n=a.shape[0];require(a.ndim>=2 and a.shape[1]==n and n%2==0,'even square projection')
    return a.reshape(n//2,2,n//2,2,*a.shape[2:]).sum((1,3))
def line_mass(name):
    for el in ('Fe','Si','He','H','C','N','O','S'):
        if name.startswith(el):return MASS[el]
    if name=='Lya':return MASS['H']
    raise ValueError('unknown line mass '+name)
def projected_lines(index,power,code,volume,side=8):
    i=np.asarray(index);p=finite(power,True);c=np.asarray(code);v=finite(volume,True)
    n=side**3
    require(side in (4,8,16) and i.shape==(n,3) and i.dtype.kind in 'iu' and np.all((i>=0)&(i<side)) and len(np.unique(i,axis=0))==n,'incomplete cell partition')
    require(p.shape==c.shape==(n,33) and c.dtype.kind in 'iu' and np.all((c>=0)&(c<6)) and not np.any(p[c==0]) and v.shape==(n,) and np.all(v>0),'line support')
    maps=np.zeros((3,side,side,33));known=np.zeros_like(maps);vol=np.zeros((3,side,side))
    for ax in range(3):
        j=tuple(i[:,[d for d in range(3) if d!=ax]].T)
        np.add.at(maps[ax],j,p);np.add.at(known[ax],j,v[:,None]*(c>0));np.add.at(vol[ax],j,v)
        close(maps[ax].sum((0,1)),p.sum(0),'map budget')
        close(known[ax].sum((0,1)),(v[:,None]*(c>0)).sum(0),'support budget')
    return maps,known,vol
def ratio_maps(power,known,volume,names):
    p=finite(power,True);k=finite(known,True);v=finite(volume,True)
    require(p.shape==k.shape and p.shape[-1]==len(names) and v.shape==p.shape[:-1] and np.all(v>0),'ratio shapes')
    require(np.all(k<=v[...,None]*(1+1e-12)),'support exceeds geometry')
    good=np.isclose(k,v[...,None],rtol=1e-12,atol=0)
    out=[];mask=[]
    for a,b in RATIOS:
        i,j=names.index(a),names.index(b);ok=good[...,i]&good[...,j]&(p[...,j]>0)
        r=np.divide(p[...,i],p[...,j],out=np.full(v.shape,np.nan),where=ok);out.append(r);mask.append(ok)
    return np.stack(out,-1),np.stack(mask,-1)
def rest_spectra(waves,powers,support,n=128):
    w=finite(waves,True);p=finite(powers,True);s=finite(support,True)
    require(w.shape==p.shape==s.shape and np.all(w>0) and np.all(s<=1+1e-12),'line spectrum inputs')
    e=HC_EV_A/w;out={};assigned=np.zeros(len(e),bool)
    for label,(lo,hi) in BANDS.items():
        q=(e>=lo)&(e<hi);assigned|=q
        edges=np.geomspace(lo,hi,n+1)
        f=np.histogram(e[q],edges,weights=p[q])[0];close(f.sum(),p[q].sum(),'stick spectrum budget')
        out[label]=(edges,f,float(np.min(s[q])) if q.any() else 1.)
    require(assigned.all(),'unassigned line energy')
    return out
def _l1(a,b):
    a,b=np.asarray(a),np.asarray(b);den=np.abs(b).sum();return float(np.abs(a-b).sum()/den) if den else float(np.abs(a-b).sum())
def ppv(index,power,code,temperature,velocity,names,side=8):
    i=np.asarray(index);p=finite(power,True);c=np.asarray(code);t=finite(temperature,True);v=finite(velocity)
    require(i.shape==(side**3,3) and p.shape==c.shape==(len(i),33) and t.shape==(len(i),) and v.shape==(len(i),3) and np.all(t>0),'PPV shape')
    require(np.max(abs(v))<.01*C_KMS,'nonrelativistic velocity limit')
    sigma=np.sqrt(K_B*t[:,None]/(AMU*np.asarray([line_mass(x) for x in names]))[None,:])/1e5
    vmax=np.ceil((np.max(abs(v))+10*np.max(sigma))/50)*50
    edges=np.linspace(-vmax,vmax,257);coarse=edges[::2]
    cube=np.zeros((3,33,side,side,256));tail=np.zeros((3,33,side,side,2));raw=np.zeros((3,33,4,side,side));complete=np.zeros((3,33,side,side),bool)
    err=0.;spatial_error=0.;centroid_error=0.;dispersion_error=0.
    for ax in range(3):
        ij=i[:,[d for d in range(3) if d!=ax]];pixel=ij[:,0]*side+ij[:,1]
        for l in range(33):
            a=deposit(pixel,v[:,ax],sigma[:,l],p[:,l],edges,side*side)
            b=deposit(pixel,v[:,ax],sigma[:,l],p[:,l],coarse,side*side)
            f=a['thermal'];g=b['thermal'];q=f.reshape(side*side,128,2).sum(-1)
            coarse_pixel=(ij[:,0]//2)*(side//2)+ij[:,1]//2
            spatial=deposit(coarse_pixel,v[:,ax],sigma[:,l],p[:,l],edges,(side//2)**2)['thermal']
            restricted=f.reshape(side//2,2,side//2,2,256).sum((1,3)).reshape((side//2)**2,256)
            spatial_error=max(spatial_error,_l1(restricted,spatial))
            err=max(err,_l1(q,g));close(f.sum()+a['thermal_tails'].sum(),p[:,l].sum(),'PPV luminosity')
            cube[ax,l]=f.reshape(side,side,256);tail[ax,l]=a['thermal_tails'].reshape(side,side,2)
            raw[ax,l]=a['raw_moments'].reshape(4,side,side)
            complete[ax,l]=np.bincount(pixel,weights=(c[:,l]>0),minlength=side*side).reshape(side,side)==side
            full=moments(a['raw_moments'].sum(1))
            if full[0]>0:
                m=f.sum(0);mid=(edges[1:]+edges[:-1])/2;mu=m@mid/m.sum()
                sd=np.sqrt(np.sum(m*(mid-mu)**2)/m.sum())
                centroid_error=max(centroid_error,float(abs(mu-full[1])))
                dispersion_error=max(dispersion_error,float(abs(sd-full[4])))
    require(err<=1e-10 and spatial_error<=1e-10,'PPV channel/spatial restriction')
    require(max(centroid_error,dispersion_error)<=np.diff(edges)[0]*.51,'channel-center moment bound')
    pv_h=cube.sum(3);pv_v=cube.sum(2);profile=cube.sum((2,3))
    close(pv_h.sum(2),profile,'horizontal PV');close(pv_v.sum(2),profile,'vertical PV')
    analytic=np.stack([[moments(raw[a,b]) for b in range(33)] for a in range(3)])
    analytic=np.where(complete[:,:,None],analytic,np.nan)
    return dict(velocity_edges_kms=edges,known_ppv_erg_s=cube,known_tails_erg_s=tail,
        complete=complete,known_pv_h_erg_s=pv_h,known_pv_v_erg_s=pv_v,
        pv_h_complete=complete.all(3),pv_v_complete=complete.all(2),known_profile_erg_s=profile,profile_complete=complete.all((2,3)),
        strict_moments=analytic,raw_moments=raw),dict(channel_restriction_l1=err,spatial_restriction_l1=spatial_error,channel_center_centroid_max_error_kms=centroid_error,channel_center_dispersion_max_error_kms=dispersion_error,channel_width_kms=float(np.diff(edges)[0]),window_tail_fraction=float(tail.sum()/max(cube.sum()+tail.sum(),1e-300)))
def annular_volume(faces,impact):
    r=edge(faces);b=edge(impact)
    require(r[0]>=0 and b[0]==0 and b[-1]==r[-1],'complete projected domain')
    def inside(R):
        z=np.minimum(np.divide(b[:,None],R[None,:],out=np.ones((len(b),len(R))),where=R[None,:]>0)**2,1)
        return 4*np.pi/3*R[None,:]**3*(-np.expm1(1.5*np.log1p(-np.minimum(z,1-1e-15))))*(z<1)+4*np.pi/3*R[None,:]**3*(z>=1)
    c=inside(r);v=np.diff(np.diff(c,axis=0),axis=1)
    require(np.min(v)>=-1e-12*np.max(v),'negative annular volume')
    v=np.maximum(v,0);close(v.sum(0),4*np.pi/3*np.diff(r**3),'annular volume closure')
    return v
def ionic_columns(faces,nh,ab,z,fractions,impact):
    r=edge(faces);h=finite(nh,True);a=finite(ab,True);f=finite(fractions,True);Z=np.asarray(z)
    require(h.shape==(len(r)-1,) and a.shape==Z.shape and Z.dtype.kind in 'iu' and np.all(Z>0) and f.shape==(len(h),int(np.sum(Z+1))),'ionic column layout')
    off=np.r_[0,np.cumsum(Z+1)];dens=np.empty_like(f)
    for j in range(len(a)):
        k=slice(off[j],off[j+1]);close(f[:,k].sum(1),np.ones(len(h)),'ionic normalization',rtol=1e-9)
        dens[:,k]=h[:,None]*a[j]*f[:,k]
    v=annular_volume(r,impact);area=np.pi*np.diff(np.asarray(impact)**2)
    radial=np.diff(r)@dens;projected=(v@dens)/area[:,None]
    close(area@projected,(4*np.pi/3*np.diff(r**3))@dens,'projected ion inventory')
    return radial,projected,dens
def direct_budget(edges,inc,faces,absorbed):
    e=edge(edges);i=finite(inc,True);f=finite(faces,True);a=finite(absorbed,True)
    require(i.shape==(len(e)-1,) and f.shape==(len(a)+1,len(i)) and a.shape[1:]==i.shape,'transport dimensions')
    close(f[0],i,'incident spectrum')
    require(np.all(abs(f[:-1]-f[1:]-a)<=2e-10*np.maximum(f[:-1],1e-280)),'shell transport closure')
    close(f[-1]+a.sum(0),i,'global transport closure')
    # Disjoint adjacent-bin restriction; no sub-bin spectral model.
    coarse=np.arange(0,len(i),2);groups=np.stack([i,f[-1],a.sum(0)])
    b=np.add.reduceat(groups,coarse,axis=1);close(b.sum(1),groups.sum(1),'spectral restriction budget')
    close(b[1]+b[2],b[0],'coarse group closure')
    return groups,b
def broadened_spectra(waves,velocity_edges,profile,n=256):
    """Line-only, piecewise-uniform velocity bins mapped to energy; no continuum."""
    w=finite(waves,True);v=edge(velocity_edges);p=finite(profile,True)
    require(p.shape==(len(w),len(v)-1) and np.all(w>0) and np.max(abs(v))<.02*C_KMS,'broadened spectrum geometry')
    out={}
    for label,(lo,hi) in BANDS.items():
        e=np.geomspace(lo,hi,n+1);f=np.zeros(n);total=0.
        for l,el in enumerate(HC_EV_A/w):
            if not lo<=el<hi:continue
            s=(el*(1-v/C_KMS))[::-1]
            require(s[0]>=lo and s[-1]<=hi,'line crosses band boundary')
            overlap=np.maximum(0,np.minimum(e[1:,None],s[None,1:])-np.maximum(e[:-1,None],s[None,:-1]))
            f+=(overlap/np.diff(s)[None,:])@p[l,::-1];total+=p[l].sum()
        close(f.sum(),total,'broadened spectrum budget');out[label]=(e,f)
    return out
