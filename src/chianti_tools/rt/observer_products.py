"""M12.12.4 direct observer products: finite-window PPV, PV, moments and response.

Pixel/bin values are integrated directional energy [erg/s/sr], not luminosity,
surface brightness or photon counts. Exact axial footprints; oblique views
use explicit bounded midpoint area quadrature, never silently normalized.
"""
from itertools import product
import numpy as np
from .amr_geometry import LeafIndex, projected_volume
from .amr_rays import Ray, trace_ray
from .observer_transfer import FOURPI, RTOL, observer_ray
from .observer_spectrum import _direction, _velocity, _expand, _unpack
from .amr_spectral import HC_EV_A, C_CM_S, MAX_DOPPLER_FRACTION
from .moving_absorption import thermal_width
from .bhw_observations import gaussian_response
from .bhw_velocity_profiles import gaussian_bin
from scipy.special import ndtr

MAX_PRODUCT_VALUES=4_000_000
MAX_RESPONSE_MATRIX=4_000_000

def _edges(a):
    a=np.asarray(a,float)
    if a.ndim!=1 or len(a)<2 or not np.isfinite(a).all() or np.any(np.diff(a)<=0):
        raise ValueError("finite increasing edges required")
    return a

def _values(a,ok):
    a=np.asarray(a,float);ok=np.asarray(ok)
    if a.shape!=ok.shape or ok.dtype.kind!="b" or not np.isfinite(a).all() or np.any(a<0):
        raise ValueError("nonnegative known powers and boolean completeness required")
    return a,ok

def _strict(a,ok):return np.where(ok,a,np.nan)

def _ratio_error(a,b):
    a,b=np.asarray(a,float),np.asarray(b,float)
    if a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("matched finite convergence arrays")
    den=np.sum(np.abs(b));err=np.sum(np.abs(a-b))
    return float(err/den) if den>0 else (0. if err==0 else float("inf"))

def grouped_moments(known,complete,edges):
    """Exact moments of the piecewise-uniform bin model; not sub-bin truth.

    The centroid and variance of a partially known spectrum are not lower
    bounds, so strict moments are undefined for incomplete support.
    """
    a,ok=_values(known,complete);e=_edges(edges)
    if a.ndim<1 or a.shape[-1]!=len(e)-1:raise ValueError("moment bin shape")
    mid=e[:-1]+np.diff(e)/2
    L=a.sum(-1);first=a@mid
    if not np.isfinite(L).all() or not np.isfinite(first).all():raise ValueError("nonrepresentable moment sums")
    mu=np.divide(first,L,out=np.full(L.shape,np.nan),where=L>0)
    delta=mid-np.where(L>0,mu,0)[...,None]
    var=np.divide(np.sum(a*(delta*delta+np.diff(e)**2/12),axis=-1),L,
                  out=np.full(L.shape,np.nan),where=L>0)
    good=ok.all(-1)
    return dict(known_power=L,complete=good,power=_strict(L,good),
                centroid=_strict(mu,good),dispersion=_strict(np.sqrt(var),good),
                known_first=first,known_second=a@(mid*mid+np.diff(e)**2/12))

def line_ppv(cube,component,wavelength_A):
    """Extract local-emission tracer on a recession-velocity grid.
    
    No continuum subtraction (identity tracer), no renormalization.
    Positive recession velocity is redshift. Pixel axes are [vertical,horizontal].
    """
    if component=="continuum" or not np.isfinite(wavelength_A) or wavelength_A<=0:
        raise ValueError("identified line rest wavelength required")
    names=tuple(cube["components"]);idx=names.index(component)
    a,ok=_values(cube["known_emergent"],cube["complete"])
    h,v,e=map(_edges,(cube["h_edges_cm"],cube["v_edges_cm"],cube["energy_edges_eV"]))
    if a.shape!=(len(v)-1,len(h)-1,2,len(names),len(e)-1):raise ValueError("observer cube dimensions")
    velocity=(C_CM_S/1e5*(1-e/(HC_EV_A/wavelength_A)))[::-1]
    ppv=a[:,:,1,idx,::-1];good=ok[:,:,1,idx,::-1]
    pv_h=ppv.sum(axis=0);pv_v=ppv.sum(axis=1);profile=ppv.sum(axis=(0,1))
    hgood=good.all(0);vgood=good.all(1);pgood=good.all((0,1))
    return dict(component=component,velocity_edges_kms=velocity,h_edges_cm=h,v_edges_cm=v,
        known_ppv=ppv,complete=good,ppv=_strict(ppv,good),
        known_pv_horizontal=pv_h,pv_horizontal=_strict(pv_h,hgood),pv_horizontal_complete=hgood,
        known_pv_vertical=pv_v,pv_vertical=_strict(pv_v,vgood),pv_vertical_complete=vgood,
        known_profile=profile,profile=_strict(profile,pgood),profile_complete=pgood,
        moments=grouped_moments(ppv,good,velocity),integrated_moments=grouped_moments(profile,pgood,velocity))

def field_spectrum(cube,distance_cm=None):
    """Sum boundary and local component tracers exactly once; optional flux."""
    a,ok=_values(cube["known_emergent"],cube["complete"])
    if a.ndim!=5 or a.shape[2]!=2:raise ValueError("observer cube")
    components=a.sum((0,1,2));cok=ok.all((0,1,2));s=components.sum(0);good=cok.all(0)
    e=_edges(cube["energy_edges_eV"])
    if len(e)!=len(s)+1:raise ValueError("spectrum edges")
    result=dict(energy_edges_eV=e,components=tuple(cube["components"]),
        known_components=components,component_complete=cok,known=s,complete=good,
        spectrum=_strict(s,good),isotropic_equivalent=_strict(FOURPI*s,good))
    if distance_cm is not None:
        d=float(distance_cm)
        if not np.isfinite(d) or not 0<d<np.sqrt(np.finfo(float).max) or d*d==0:raise ValueError("distance")
        result["flux_erg_s_cm2"]=_strict(s/(d*d),good)
        result["flux_density_erg_s_cm2_eV"]=result["flux_erg_s_cm2"]/np.diff(e)
    return result

def intrinsic_moment_maps(mesh,sp,lines,wavelength_A,mass_u,temperature_K,velocity_cm_s,leaf_ids,
                          h_edges,v_edges,*,axis,sign,turbulent_b_cm_s=0.,depth_cm=None):
    """Analytic FULL Gaussian intrinsic moments and finite-window tail ledgers.

    Geometric volume weights integrate exact axial clipped leaves. No opacity
    or sub-bin emission model used. Unknown velocity/line support remains
    incomplete. Full analytic moments are distinct from attenuated PPV moments.
    """
    if axis not in (0,1,2) or sign not in (-1,1) or not np.array_equal(sp.direction,np.eye(3)[axis]*sign):
        raise ValueError("axial intrinsic moment direction")
    if sp.sources.mesh is not mesh or lines.mesh is not mesh or tuple(lines.names)!=sp.components[:-1]:
        raise ValueError("intrinsic identity")
    h,v=map(_edges,(h_edges,v_edges));n=len(lines.names);shape=(len(v)-1,len(h)-1,n)
    if np.prod(shape,dtype=object)>MAX_PRODUCT_VALUES:raise ValueError("moment output cap")
    # Rest identity is carried through the shared spectral source builder.
    wave=np.asarray(wavelength_A,float);mass=np.asarray(mass_u,float);T=np.asarray(temperature_K,float)
    if wave.shape!=(n,) or mass.shape!=(n,) or T.shape!=(mesh.nleaf,) or np.any(wave<=0) or not np.isfinite(wave).all():
        raise ValueError("line and thermal identities")
    vel,valid=_velocity(mesh,leaf_ids,velocity_cm_s)
    b=np.column_stack([thermal_width(T,a,np.broadcast_to(turbulent_b_cm_s,(mesh.nleaf,))) for a in mass])
    valid=valid[:,None]&(b<=MAX_DOPPLER_FRACTION*C_CM_S)
    u=np.where(valid,-(np.where(valid.any(1)[:,None],vel,0)@sp.direction)[:,None]/1e5,0.)
    sig2=np.where(valid,(b/1e5)**2/2,0.)
    p=np.where(valid,lines.known,0)
    np.testing.assert_allclose(np.where(valid,0.,lines.known),sp.unresolved,rtol=RTOL,atol=0)
    np.testing.assert_array_equal(valid&lines.complete,sp.line_complete)
    raw=np.zeros(shape+(4,));tails=np.zeros(shape+(2,));un=np.zeros(shape);full=np.zeros(shape);complete=np.ones(shape,bool)
    grouped=sp.sources.known.reshape(mesh.nleaf,n+1,-1)[:,:n]
    # Authenticate distribution, not just total power: a wrong velocity or
    # rest wavelength cannot silently produce an inconsistent analytic map.
    for j in range(n):
        rest=HC_EV_A/wave[j];center=rest*(1+(np.where(valid.any(1)[:,None],vel,0)@sp.direction)/C_CM_S)
        sigma=np.where(valid[:,j],rest*b[:,j]/C_CM_S/np.sqrt(2),1.)
        a=(sp.groups.edges_eV[None,:]-center[:,None])/sigma[:,None]
        np.testing.assert_allclose(grouped[:,j],p[:,j,None]*gaussian_bin(a[:,:-1],a[:,1:]),rtol=2e-10,atol=0)
        np.testing.assert_allclose(sp.tails[:,j],p[:,j,None]*np.stack((ndtr(a[:,0]),ndtr(-a[:,-1])),axis=-1),rtol=2e-10,atol=0)
    bins=grouped.sum(-1)
    window=np.zeros(shape);mu=np.full(shape,np.nan);disp=np.full(shape,np.nan)
    for iy,ix in np.ndindex(shape[:2]):
        w=projected_volume(mesh,axis,[h[ix],v[iy]],[h[ix+1],v[iy+1]],depth_cm=depth_cm)/FOURPI
        wpower=w[:,None]*p
        L=wpower.sum(0);M=(wpower*u).sum(0);Q=(wpower*u*u).sum(0);S=(wpower*sig2).sum(0)
        raw[iy,ix]=np.stack((L,M,Q,S),axis=-1)
        center=np.divide(M,L,out=np.zeros(n),where=L>0)
        var=np.divide((wpower*((u-center)**2+sig2)).sum(0),L,out=np.zeros(n),where=L>0)
        mu[iy,ix]=np.where(L>0,center,np.nan);disp[iy,ix]=np.where(L>0,np.sqrt(var),np.nan)
        tails[iy,ix]=np.einsum('i,ijk->jk',w,sp.tails)
        un[iy,ix]=w@sp.unresolved;full[iy,ix]=w@lines.known;window[iy,ix]=w@bins
        complete[iy,ix]=np.all(sp.line_complete|(w==0)[:,None],axis=0)
    np.testing.assert_allclose(window+tails.sum(-1)+un,full,rtol=RTOL,atol=0)
    np.testing.assert_allclose(raw[...,0]+un,full,rtol=RTOL,atol=0)
    return dict(known_full=full,known_window=window,known_tails=tails,known_unresolved=un,
                analytic_raw=raw,complete=complete,analytic_power=_strict(raw[...,0],complete),
                analytic_centroid_kms=_strict(mu,complete),analytic_dispersion_kms=_strict(disp,complete))

def _overlap(source,target):
    a,b=map(_edges,(source,target))
    if (len(a)-1)*(len(b)-1)>MAX_RESPONSE_MATRIX:raise ValueError("response matrix cap")
    return gaussian_response(a,b,0.)

def _apply_axis(a,ok,m,axis):
    # Contract known power and mark any numerically nonzero dependency on
    # an incomplete input. Zero-weight inputs never invalidate a result.
    q=np.moveaxis(a,axis,-1);c=np.moveaxis(ok,axis,-1)
    shape=q.shape[:-1]+(m.shape[0],)
    if np.prod(shape,dtype=object)>MAX_PRODUCT_VALUES:raise ValueError("product workspace cap")
    b=q@m.T
    good=(~c).astype(float)@(m>0).T==0
    return np.moveaxis(b,-1,axis),np.moveaxis(good,-1,axis)

def conservative_rebin(known,complete,source_edges,target_edges,axis=-1):
    """Exact overlap for piecewise-uniform bins, explicit low/high losses."""
    a,ok=_values(known,complete);m,t=_overlap(source_edges,target_edges)
    if a.shape[axis]!=m.shape[1]:raise ValueError("rebin source shape")
    b,c=_apply_axis(a,ok,m,axis);loss,lc=_apply_axis(a,ok,t,axis)
    np.testing.assert_allclose(b.sum(axis)+loss.sum(axis),a.sum(axis),rtol=RTOL,atol=0)
    return dict(known=b,complete=c,strict=_strict(b,c),known_tails=loss,tail_complete=lc)

def aperture_spectrum(known,complete,h_edges,v_edges,rectangle):
    """Rectangular fractional pixel overlap (uniform within pixel).
    For exact non-aligned apertures, retrace a clipped observer footprint.
    """
    a,ok=_values(known,complete);h,v=map(_edges,(h_edges,v_edges));box=np.asarray(rectangle,float)
    if a.ndim!=4 or a.shape[:2]!=(len(v)-1,len(h)-1) or box.shape!=(2,2) or not np.isfinite(box).all() or np.any(box[:,1]<=box[:,0]):
        raise ValueError("aperture shape")
    weights=[]
    for e,(lo,hi) in zip((h,v),box):
        weights.append(np.maximum(0,np.minimum(e[1:],hi)-np.maximum(e[:-1],lo))/np.diff(e))
    w=weights[1][:,None]*weights[0][None,:]
    inside=np.einsum('ij,ijcg->cg',w,a);outside=np.einsum('ij,ijcg->cg',1-w,a)
    ic=np.all(ok|(w==0)[:,:,None,None],axis=(0,1));oc=np.all(ok|(w==1)[:,:,None,None],axis=(0,1))
    np.testing.assert_allclose(inside+outside,a.sum((0,1)),rtol=RTOL,atol=0)
    return dict(known=inside,complete=ic,spectrum=_strict(inside,ic),known_outside=outside,
                outside_complete=oc,weights=w)

def instrument_response(known,complete,h_edges,v_edges,energy_edges,target_h,target_v,target_energy,*,
                        sigma_h_cm=0.,sigma_v_cm=0.,sigma_eV=0.,aperture=None):
    """Separable idealized Gaussian energy/sky response with disjoint losses.

    Input [y,x,component,energy], integrated energy. LSF first, then horizontal
    PSF, then vertical PSF. Off-grid energy, x and y losses are mutually
    exclusive, no normalization, no wrap; optional output aperture is last.
    """
    a,ok=_values(known,complete);h,v,e,hh,vv,ee=map(_edges,(h_edges,v_edges,energy_edges,target_h,target_v,target_energy))
    if a.ndim!=4 or a.shape[:2]!=(len(v)-1,len(h)-1) or a.shape[-1]!=len(e)-1:raise ValueError("response input identity")
    if a.size>MAX_PRODUCT_VALUES:raise ValueError("response workspace cap")
    def matrix(x,y,sig):
        if (len(x)-1)*(len(y)-1)>MAX_RESPONSE_MATRIX:raise ValueError("response matrix cap")
        if not np.isfinite(sig) or sig<0:raise ValueError("response width")
        if sig>0:
            ratio=float(np.max(np.diff(x))/sig)
            if not np.isfinite(ratio) or ratio>4096 or max(1,int(np.ceil(ratio/2)))*16*len(y)>MAX_RESPONSE_MATRIX:
                raise ValueError("response quadrature workspace cap")
        return gaussian_response(x,y,sig)
    losses={};loss_ok={}
    for key,axis,x,y,sig in (("energy",3,e,ee,sigma_eV),("horizontal",1,h,hh,sigma_h_cm),("vertical",0,v,vv,sigma_v_cm)):
        m,t=matrix(x,y,sig);loss,lc=_apply_axis(a,ok,t,axis)
        # Preserve component and disjoint low/high side, sum other dimensions.
        dims=tuple(i for i in range(4) if i not in (axis,2))
        q=loss.sum(dims);c=lc.all(dims)
        if axis<2:q=q.T;c=c.T
        losses[key]=q;loss_ok[key]=c
        a,ok=_apply_axis(a,ok,m,axis)
    ret=dict(known=a,complete=ok,strict=_strict(a,ok),known_losses=losses,loss_complete=loss_ok,
             h_edges_cm=hh,v_edges_cm=vv,energy_edges_eV=ee)
    ret["known_input_by_component"]=np.asarray(known).sum((0,1,3))
    recovered=a.sum((0,1,3))+sum(x.sum(1) for x in losses.values())
    np.testing.assert_allclose(recovered,ret["known_input_by_component"],rtol=RTOL,atol=0)
    if aperture is not None:ret["aperture"]=aperture_spectrum(a,ok,hh,vv,aperture)
    return ret

def orthographic_frame(mesh,direction):
    """Centered orthographic frame covering the complete Cartesian domain."""
    n=_direction(direction);ref=np.eye(3)[np.argmin(np.abs(n))]
    h=np.cross(ref,n);h/=np.linalg.norm(h);v=np.cross(n,h)
    center=mesh.domain_left_cm+(mesh.domain_right_cm-mesh.domain_left_cm)/2
    corners=np.array(list(product(*zip(mesh.domain_left_cm-center,mesh.domain_right_cm-center))))
    q=corners@np.stack((h,v,n)).T
    return dict(center_cm=center,h_direction=h,v_direction=v,direction=n,bounds_cm=np.stack((q.min(0),q.max(0)),axis=1))

def sampled_spectral_map(index,sp,extinction,*,pixels=8,subsamples=2,geometry_backend="reference",library=None,max_rays=65536):
    """Oblique full-domain midpoint footprint quadrature, not exact projection.
    Returns measured material volume and error against the true leaf volume.
    No volume correction applied. Direction-specific spectral sources required.
    """
    if not isinstance(index,LeafIndex) or sp.sources.mesh is not index.mesh or not 1<=pixels<=128 or not 1<=subsamples<=16 or pixels*subsamples>256 or pixels**2*subsamples**2>max_rays:
        raise ValueError("bounded angular ray controls")
    if any(isinstance(k,bool) or not isinstance(k,(int,np.integer)) for k in (pixels,subsamples,max_rays)):
        raise ValueError("integer sampling controls")
    fr=orthographic_frame(index.mesh,sp.direction);n=fr["direction"];b=fr["bounds_cm"]
    h,v=[np.linspace(*z,pixels+1) for z in b[:2]];nchan=len(sp.sources.names)
    if pixels*pixels*nchan*2>MAX_PRODUCT_VALUES:raise ValueError("angular product cap")
    if geometry_backend=="native":
        from .amr_fused import NativeLeafIndex
        trace=NativeLeafIndex(index,library=library).trace
    elif geometry_backend=="reference":trace=lambda ray:trace_ray(index,ray)
    else:raise ValueError("geometry backend")
    x,kw=_expand(sp,extinction,None,None,None)
    shape=(pixels,pixels,2,nchan);out=np.zeros(shape);intr=np.zeros(shape);ok=np.ones(shape,bool);iok=ok.copy();volume=np.zeros(shape[:2])
    # Slightly extend only the requested external ray interval; no cell
    # or optical path is padded. Centering avoids a large absolute origin.
    pad=(b[2,1]-b[2,0])*1e-12
    base=fr["center_cm"]+n*(b[2,0]-pad)
    for iy,ix in np.ndindex(shape[:2]):
        dx=(h[ix+1]-h[ix])/subsamples;dy=(v[iy+1]-v[iy])/subsamples
        for j,k in product(range(subsamples),repeat=2):
            origin=base+fr["h_direction"]*(h[ix]+(k+.5)*dx)+fr["v_direction"]*(v[iy]+(j+.5)*dy)
            path=trace(Ray(origin,n,b[2,1]-b[2,0]+2*pad));r=observer_ray(path,sp.sources,x,**kw)
            area=dx*dy;out[iy,ix]+=area*r["known_emergent"];intr[iy,ix]+=area*r["intrinsic_known"]
            ok[iy,ix]&=r["complete"];iok[iy,ix]&=r["intrinsic_complete"];volume[iy,ix]+=area*path.material_length_cm
    true=index.mesh.volume_cm3.sum()
    nc=len(sp.components);ng=len(sp.groups.edges_eV)-1
    return dict(known_emergent=out.reshape(pixels,pixels,2,nc,ng),complete=ok.reshape(pixels,pixels,2,nc,ng),
        intrinsic_known=intr.reshape(pixels,pixels,2,nc,ng),intrinsic_complete=iok.reshape(pixels,pixels,2,nc,ng),
        h_edges_cm=h,v_edges_cm=v,energy_edges_eV=sp.groups.edges_eV,components=sp.components,
        material_volume_cm3=volume,relative_volume_error=float((volume.sum()-true)/true),
        frame=fr,rays=pixels**2*subsamples**2,scope="sampled projected footprint, not exact geometry")

def angular_diagnostics(directions,weights_sr,known,complete):
    """Explicit directional weighted diagnostic, no implied angular convergence.

    Weights must cover 4pi and directions be distinct. For known directional
    integrated powers, return weighted luminosity estimate and sample spread.
    """
    d=np.asarray(directions,float);w=np.asarray(weights_sr,float);a,ok=_values(known,complete)
    if d.ndim!=2 or d.shape[1]!=3 or len(d)<2 or w.shape!=(len(d),) or a.ndim<1 or a.shape[0]!=len(d):
        raise ValueError("angular sample identity")
    for k in d:_direction(k)
    if len(np.unique(d,axis=0))!=len(d) or not np.isfinite(w).all() or np.any(w<=0) or not np.isclose(w.sum(),FOURPI,rtol=RTOL,atol=0):
        raise ValueError("distinct directions and positive full-sphere weights")
    power=np.tensordot(w,a,axes=1);good=ok.all(0)
    return dict(directions=d,weights_sr=w,known_weighted_luminosity=power,complete=good,
                weighted_luminosity=_strict(power,good),directional_min=_strict(a.min(0),good),
                directional_max=_strict(a.max(0),good),weighted_mean=_strict(power/FOURPI,good),
                complete_weight_sr=np.tensordot(w,ok.astype(float),axes=1))

def axial_directions():
    return np.array([np.eye(3)[k]*s for k in range(3) for s in (-1,1)])
