"""M12.7e new independent convergence and boundary checks only."""
import unittest,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/rt'))
from m12_7e_reference import *
from chianti_tools.rt.radial_coupled import solve_hydrogen_radial
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.energy import EnergyGrid,GroupedSED
from chianti_tools.rt.radial_convergence import aggregate_shells
def run_h(n,ng,*,density=NH,r0=1.,r1=2.5,library=None,threads=1,**opts):
    faces=np.linspace(r0*R,r1*R,n+1);e,q,l,s=grouped(ng)
    return solve_hydrogen_radial(SphericalShellGrid(faces),GroupedSED(EnergyGrid(e),l,q),
         np.full(n,1e4),np.full(n,density),s,np.zeros(n),np.full(n,ALPHA),
         threshold_eV=E0,library=library,threads=threads,**opts)
def errors(r,ref):
    x,q,l,tau=ref;rad=r.radiation
    return np.array([np.max(abs(r.fractions[:,1]-x)),np.max(abs(rad.photon.face.sum(axis=1)-q))/q[0],
                     np.max(abs(rad.energy.face.sum(axis=1)-l))/l[0]])
class TestIndependent(unittest.TestCase):
    def test_reference_refinement(self):
        f=np.linspace(R,2.5*R,65);a=reference(f,*continuum(128));b=reference(f,*continuum(256),rtol=2e-12)
        np.testing.assert_allclose(a[0],b[0],atol=1e-8)
        np.testing.assert_allclose(a[1]/Q0,b[1]/Q0,atol=1e-8)
    def test_spatial_convergence(self):
        _,q,l,s=grouped(32);errs=[]
        for n in [16,32,64]:
            r=run_h(n,32);errs.append(errors(r,reference(r.radiation.grid.faces_cm,q,l,s)))
        self.assertTrue(np.all(errs[-1]<errs[0]))
    def test_spectral_reference(self):
        f=np.linspace(R,2.5*R,65);ref=reference(f,*continuum(256))
        errs=[]
        for n in [8,16,32]:
            _,q,l,s=grouped(n);a=reference(f,q,l,s)
            errs.append(np.max(abs(a[1]-ref[1]))/Q0)
        self.assertLess(errs[-1],errs[0]/4)
    def test_origin(self):
        r=run_h(64,16,r0=0.,r1=2.5);_,q,l,s=grouped(16)
        ref=reference(r.radiation.grid.faces_cm,q,l,s)
        self.assertLess(errors(r,ref)[0],.03)
    def test_strong_attenuation(self):
        r=run_h(64,32,density=1000.)
        self.assertLess(r.radiation.photon.escaped.sum()/Q0,.01)
        self.assertLess(np.max(abs(r.radiation.photon.closure)),1e-12)
    def test_nested_exact_volume(self):
        f=np.linspace(R,2.5*R,65)
        np.testing.assert_allclose(aggregate_shells(np.ones(64),f,f[::4],volume_average=True),1)
        with self.assertRaises(ValueError):aggregate_shells(np.ones(64),f,f[::4]+1e10)
    def test_invalid_optical_depth(self):
        with self.assertRaises(ValueError):run_h(1,8,density=1e308,r1=1e300)
    def test_boundary_nonfinite_and_cap(self):
        with self.assertRaises(ValueError):run_h(8,8,density=np.nan)
        with self.assertRaises(ValueError):run_h(8,8,max_output_bytes=1)
if __name__=='__main__':unittest.main()
