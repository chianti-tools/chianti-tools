"""M12.11.6 bounded integration diagnostics; no new atomic models."""
import numpy as np
from .application_integration import relative_l1

def refine_radial_faces(faces, factor=2):
    """Split each native radial shell, retaining its constant hydro state.

    This is a radiation discretization diagnostic, not hydro refinement.
    """
    f=np.asarray(faces,float)
    if f.ndim!=1 or len(f)<2 or not np.isfinite(f).all() or f[0]<=0 or np.any(np.diff(f)<=0):
        raise ValueError('positive ordered radial faces')
    if not isinstance(factor,int) or isinstance(factor,bool) or not 2<=factor<=8:
        raise ValueError('bounded subdivision')
    edges=(f[:-1,None]+np.diff(f)[:,None]*np.arange(factor)/factor).ravel()
    edges=np.r_[edges,f[-1]]
    # preserve exact original faces; arithmetic on interior points only
    edges[::factor]=f
    if not np.all(np.diff(edges)>0):raise ValueError('unrepresentable subdivision')
    return edges,np.repeat(np.arange(len(f)-1),factor)

def shell_volume(faces):
    f=np.asarray(faces,float)
    return 4*np.pi/3*np.diff(f)*(f[1:]**2+f[1:]*f[:-1]+f[:-1]**2)

def restrict_shells(coarse,fine,values):
    """Volume-weighted restriction of piecewise constant fine quantities."""
    a=np.asarray(coarse,float); b=np.asarray(fine,float);x=np.asarray(values,float)
    if a.ndim!=1 or b.ndim!=1 or len(a)<2 or len(b)<2 or x.ndim<1 or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('invalid radial arrays')
    if not np.isfinite(x).all() or x.shape[0]!=len(b)-1 or (len(b)-1)%(len(a)-1):
        raise ValueError('fine field shape')
    n=(len(b)-1)//(len(a)-1)
    if n<1 or np.any(np.diff(b)<=0) or not np.array_equal(b[::n],a):
        raise ValueError('not a nested same-domain partition')
    v=shell_volume(b).reshape(-1,n)
    np.testing.assert_allclose(v.sum(1),shell_volume(a),rtol=2e-12,atol=0)
    w=v.reshape(v.shape+(1,)*(x.ndim-1))
    return (x.reshape((len(a)-1,n)+x.shape[1:])*w).sum(1)/w.sum(1)

def finite_field_error(candidate,reference):
    a,b=np.asarray(candidate,float),np.asarray(reference,float)
    if a.shape!=b.shape or np.isinf(a).any() or np.isinf(b).any() or not np.array_equal(np.isfinite(a),np.isfinite(b)):
        raise ValueError('product validity mask mismatch')
    use=np.isfinite(a)
    d=relative_l1(a[use],b[use])
    if d is None:raise ValueError('nonzero where frozen product is zero')
    return d

def paired_moment_error(a,b):
    """Relative power and power-weighted absolute centroid/dispersion error."""
    a,b=np.asarray(a,float),np.asarray(b,float)
    if a.shape!=b.shape or a.ndim<2 or a.shape[0]!=5:raise ValueError('moment shape')
    d=finite_field_error(a[0],b[0])
    if np.any(a[0]<0) or np.any(b[0]<0):raise ValueError('negative power')
    valid=(b[0]>0)
    if not np.array_equal(a[0]>0,valid):raise ValueError('moment support mismatch')
    e=[]
    for k in (1,4):
        if not np.isfinite(a[k][valid]).all() or not np.isfinite(b[k][valid]).all():raise ValueError('invalid supported moment')
        e.append(float(np.average(abs(a[k][valid]-b[k][valid]),weights=b[0][valid])) if valid.any() else 0.)
    return dict(power_l1=d,centroid_weighted_abs_kms=e[0],dispersion_weighted_abs_kms=e[1])
