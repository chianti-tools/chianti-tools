"""Focused integration parity of opt-in fused native pathways."""
import unittest,tempfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from numpy.testing import assert_allclose as close, assert_array_equal as exact
from test_m12_10_7 import LIB,mixed_mesh
import test_m12_10_7 as old
from chianti_tools.rt.amr_fused import (FusedTransport,PreparedBalance,NativeLeafIndex,formal_path_native)
from chianti_tools.rt.amr_native import SparseOpacity,iter_transport
from chianti_tools.rt.amr_geometry import LeafIndex
from chianti_tools.rt.amr_rays import Ray,trace_ray
from chianti_tools.rt.amr_pie import solve_amr_pie,PIEConvergenceError

class Fusion(unittest.TestCase):
    def test_rates_and_spectra(self):
        a=old.NativeAMR();a.setUp();c=a.cache()
        rng=np.random.default_rng(4);b=rng.random((9,45))*1e-19;b[b<3e-20]=0
        src=SimpleNamespace(photon_rate_s=rng.random(45)*1e40,luminosity_erg_s=rng.random(45)*1e30)
        area=np.full(c.nrays,1e36)
        out=[]
        for threads,batch,spectra in [(1,5,True),(2,9,False)]:
            w=FusedTransport(c,a.s,b,src,area,library=LIB,threads=threads,batch_size=batch,spectra=spectra)
            rr=[]
            for sl,r,cl,spec in w.iter_batches(a.d):
                rr.append(r.copy());self.assertLess(cl.max(),2e-12)
                if spectra:
                    tau,q,e=spec
                    col,rt=a.eval(c)
                    close(tau,rt[sl],rtol=2e-13)
                    close(q,src.photon_rate_s*np.exp(-tau)/area[sl,None],rtol=2e-13)
                    close(e,src.luminosity_erg_s*np.exp(-tau)/area[sl,None],rtol=2e-13)
                    close(r,q@b.T,rtol=2e-13)
                else:self.assertEqual(spec,())
            out.append(np.concatenate(rr))
        exact(*out)
        with self.assertRaises(ValueError):FusedTransport(c,a.s,b,src,area,library=LIB,max_bytes=8)
    def test_prepared_balance(self):
        from test_m12_10_4 import manufactured_rates
        t=manufactured_rates();x=np.unique(np.r_[t.temperature_K,np.sqrt(t.temperature_K[:-1]*t.temperature_K[1:])])
        a=PreparedBalance(t,library=LIB,threads=2)
        for u,v in zip(a.evaluate_balance(x),t.evaluate_balance(x)):close(u,v,rtol=2e-13,atol=0)
        with self.assertRaises(ValueError):a.evaluate_balance(x*1e10)
    def test_total_override_and_zero_endpoint(self):
        from chianti_tools.rt.electron_rates import ElectronRateTable
        from chianti_tools.rt.state import IonLayout
        t=ElectronRateTable(IonLayout((1,)),[1e4,1e5],[[0.,0.],[1e-9,0.]],[[0.,1e-12],[0.,1e-13]],
            np.zeros((2,2)),'fixture',[[0.,2e-12],[0.,3e-12]])
        x=np.array([1e4,np.sqrt(1e9),1e5]);a=PreparedBalance(t,library=LIB)
        c,r=a.evaluate_balance(x)
        for u,v in zip((c,r),t.evaluate_balance(x)):close(u,v,rtol=2e-13,atol=0)
        exact(r[[0,2]],t.total_recombination_cm3_s)
    def test_thick_nonzero_escape(self):
        from chianti_tools.rt.amr_native import RayCache
        c=RayCache('fixture',1,np.array([0,1],np.int64),np.array([0],np.int32),np.array([1.]),0.)
        src=SimpleNamespace(photon_rate_s=np.array([1e300]),luminosity_erg_s=np.array([1e290]))
        w=FusedTransport(c,[[800.]],[[1.]],src,[1.],library=LIB,spectra=True)
        _,rate,cl,(tau,q,e)=next(w.iter_batches([[1.]]))
        close(tau,800.);close(q,np.exp(np.log(1e300)-800),rtol=2e-13)
        self.assertGreater(q[0,0],0);close(rate,q);self.assertLess(cl.max(),2e-12)
    def test_bvh(self):
        m=mixed_mesh();idx=LeafIndex(m);n=NativeLeafIndex(idx,library=LIB,threads=2)
        lo,hi=m.domain_left_cm,m.domain_right_cm
        rays=[Ray(lo-[1e18,0,0],[1,.2,.1],1e19),Ray(hi+[1e18,0,0],[-1,-.2,-.1],1e19),
              Ray((lo+hi)/2,[1,0,0],1e19),Ray(hi+[1e18,1e18,1e18],[1,0,0],1e19)]
        for ray,p in zip(rays,n.trace_many(rays)):
            r=trace_ray(idx,ray);exact(r.rows,p.rows);close(r.length_cm,p.length_cm,rtol=2e-14)
        with self.assertRaises(ValueError):n.trace_many(rays,max_bytes=8)
    def test_formal(self):
        from chianti_tools.rt.moving_absorption import formal_path
        t=np.array([[0.,1e-12,1000.],[.7,.3,0.]])
        i=np.array([2.,3.,4.]);j=np.array([[1.,2.,3.],[4.,5.,6.]])
        for a,b in zip(formal_path_native(t,i,j,library=LIB,threads=2),formal_path(t,i,j)):close(a,b,rtol=1e-13,atol=1e-14)
    def test_voigt(self):
        from test_m12_10_5 import fixture,ATOMIC
        from chianti_tools.rt.moving_absorption import refined_grid,direct_voigt_spectrum
        p,s,v,g,sed=fixture(1e17,(-4e6,7e6),mixed=True)
        g=refined_grid(p,g,[v],samples_per_width=16)
        a=direct_voigt_spectrum(p,s,ATOMIC,sed,g,[v],library=LIB)
        b=direct_voigt_spectrum(p,s,ATOMIC,sed,g,[v],library=LIB,transfer_backend='native',threads=2)
        for k in ('known_bb_tau','known_bf_tau','continuum_relative_transmission','ew_eV','ew_A'):close(a[k],b[k],rtol=2e-12,atol=1e-14)
    def test_emergent(self):
        from test_m12_9_4 import fixture,group,FOURPI
        from chianti_tools.rt import CellField,emergent_ray,emergent_cube
        m,p,g=fixture();op=CellField(m,[[0.2,0.3],[0.4,0.5]],[[False,True],[True,True]])
        em=[group(m,g,FOURPI)]
        kw=dict(opacity=op,incident=[2.,3.],emissions=em)
        a=emergent_ray(p,g,**kw);b=emergent_ray(p,g,**kw,transfer_backend='native',library=LIB,threads=2)
        for k in ('known_emergent','emergent','closure','complete'):close(a[k],b[k],rtol=2e-13,atol=1e-14,equal_nan=True)
        a=emergent_cube(LeafIndex(m),g,[0,1],[0,1],axis=0,**kw)
        b=emergent_cube(LeafIndex(m),g,[0,1],[0,1],axis=0,**kw,geometry_backend='native',transfer_backend='native',library=LIB,threads=2)
        close(a['emergent'],b['emergent'],equal_nan=True)
    def test_scattering(self):
        from test_m12_9_5 import slab
        a=slab(absorption=.3,electron=.8,resonance=.9)
        b=slab(absorption=.3,electron=.8,resonance=.9,sweep_backend='native',library=LIB,threads=2)
        for k in ('face_intensity','outgoing_flux_erg_s_cm2','energy_closure_erg_s_cm2','force_density_dyn_cm3'):close(a[k],b[k],rtol=2e-11,atol=1e-13)
    def test_coupled(self):
        from test_m12_9_3 import fixture
        args=fixture(mesh=mixed_mesh());ref=solve_amr_pie(*args,library=LIB)
        for backend in ('native_fused','native_fused_bvh'):
            kw=dict(library=LIB,ray_backend=backend,threads=2)
            r=solve_amr_pie(*args,**kw)
            close(r.fixed_state.plasma.fractions,ref.fixed_state.plasma.fractions,rtol=2e-10,atol=1e-14)
            close(r.optical_depth,ref.optical_depth,rtol=2e-10,atol=1e-14)
            slim=solve_amr_pie(*args,**kw,return_field=False)
            self.assertIsNone(slim.field);self.assertIsNone(slim.optical_depth)
            exact(slim.fixed_state.plasma.fractions,r.fixed_state.plasma.fractions)
            with tempfile.TemporaryDirectory() as td:
                cp=Path(td)/'cp.npz'
                with self.assertRaises(PIEConvergenceError):solve_amr_pie(*args,**kw,checkpoint=cp,max_iterations=3)
                again=solve_amr_pie(*args,**kw,checkpoint=cp,resume=True)
                exact(again.fixed_state.plasma.fractions,r.fixed_state.plasma.fractions)
if __name__=='__main__':unittest.main()
