"""New coupled H numerical contract; no historical qualification replay."""
import unittest
import numpy as np
from chianti_tools.rt.radial_coupled import solve_hydrogen_radial
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.energy import EnergyGrid,GroupedSED
from chianti_tools.rt.sed import EV_ERG
from chianti_tools.rt.equilibrium import solve_equilibrium
from chianti_tools.rt.state import IonLayout

def case(n=8,q=(1e47,2e47),density=100.,sigma=(6e-18,1e-18),C=0.,A=2.6e-13,faces=None,**kw):
    g=SphericalShellGrid(np.linspace(1e18,2e18,n+1) if faces is None else faces)
    src=GroupedSED(EnergyGrid([13.6,30.,100.]),np.asarray(q)*EV_ERG*[20.,50.],q)
    return solve_hydrogen_radial(g,src,np.full(n,1e4),np.broadcast_to(density,(n,)),
        sigma,np.broadcast_to(C,(n,)),np.broadcast_to(A,(n,)),threshold_eV=13.6,**kw)

class TestCoupledH(unittest.TestCase):
    def test_dark_branch(self):
        r=case(q=(0.,0.),C=1.3e-13)
        np.testing.assert_allclose(r.fractions,[[2/3,1/3]]*8,rtol=1e-14)
        np.testing.assert_array_equal(r.radiation.photon.face,0)
    def test_dark_neutral(self):
        r=case(q=(0.,0.));np.testing.assert_array_equal(r.fractions,[[1.,0.]]*8)
    def test_vacuum(self):
        r=case(density=0.)
        self.assertFalse(r.valid_plasma.any());self.assertTrue(np.isnan(r.fractions).all())
        np.testing.assert_array_equal(r.electron_density_cm3,0)
        np.testing.assert_array_equal(r.radiation.photon.face,[[1e47,2e47]]*9)
    def test_vacuum_gap(self):
        r=case(n=3,density=[100.,0.,100.],faces=[1e18,1.3e18,1.5e18,2e18])
        self.assertTrue(np.isnan(r.relative_balance_residual[1]))
        np.testing.assert_array_equal(r.radiation.energy.face[1],r.radiation.energy.face[2])
    def test_transparent_nonabsorbing(self):
        r=case(sigma=(0.,0.),C=1e-13)
        np.testing.assert_allclose(r.fractions[:,1],1/3.6,rtol=1e-14)
        np.testing.assert_array_equal(r.radiation.photon.absorbed,0)
    def test_native_local_equilibrium(self):
        r=case(C=2e-13)
        eq=solve_equilibrium(IonLayout((1,)),r.temperature_K,r.hydrogen_density_cm3,[1.],
          [2e-13,0.],[0.,2.6e-13],photoionization_s=np.c_[r.photoionization_s,np.zeros(8)])
        np.testing.assert_allclose(r.fractions,eq.state.fractions,rtol=2e-8,atol=2e-12)
    def test_thin_analytic(self):
        # H-only quadratic with negligible optical depth and exact shell-volume dilution.
        r=case(n=1,q=(1e47,0.),density=1e-5,faces=[1e18,1e18+1e10])
        v=r.radiation.grid.volumes_cm3[0]; dr=r.radiation.grid.widths_cm[0]
        g=1e47*6e-18*dr/v;a=1e-5*2.6e-13
        y=2*a/(2*a+g+np.sqrt(g*g+4*a*g))
        np.testing.assert_allclose(r.fractions[0,0],y,rtol=2e-9)
    def test_moments_and_stationarity(self):
        r=case()
        for m in [r.radiation.photon,r.radiation.energy]:
            self.assertLess(np.max(np.abs(m.closure)),1e-12)
            self.assertTrue(np.all(np.diff(m.face,axis=0)<=0))
        np.testing.assert_allclose(r.fractions.sum(axis=1),1.,rtol=0,atol=2e-16)
        np.testing.assert_allclose(r.electron_density_cm3,r.hydrogen_density_cm3*r.fractions[:,1])
        recomb=np.sum(r.electron_density_cm3**2*2.6e-13*r.radiation.grid.volumes_cm3)
        np.testing.assert_allclose(recomb,r.radiation.photon.absorbed.sum(),rtol=1e-10)
        self.assertLess(np.max(np.abs(r.relative_balance_residual)),1e-10)
    def test_causal_prefix(self):
        r=case(n=2,density=[100.,100.],faces=[1e18,1.5e18,2e18])
        s=case(n=3,density=[100.,100.,1e4],faces=[1e18,1.5e18,2e18,3e18])
        np.testing.assert_array_equal(r.fractions,s.fractions[:2])
        np.testing.assert_array_equal(r.radiation.photon.face,s.radiation.photon.face[:3])
    def test_readonly(self):
        r=case();self.assertFalse(r.fractions.flags.writeable);self.assertFalse(r.opacity_cm1.flags.writeable)
    def test_thread_parity(self):
        a,b=case(threads=1),case(threads=4)
        for k in ("fractions","photoionization_s","relative_balance_residual"):
            np.testing.assert_array_equal(getattr(a,k),getattr(b,k))
        np.testing.assert_array_equal(a.radiation.energy.face,b.radiation.energy.face)
    def test_invalid_input(self):
        for kw in (dict(A=0.),dict(density=-1.),dict(sigma=(-1.,0.)),dict(C=np.nan),dict(threads=True),dict(max_output_bytes=1)):
            with self.subTest(kw=kw),self.assertRaises(ValueError):case(**kw)
    def test_threshold_guard(self):
        g=SphericalShellGrid([1.,2.])
        src=GroupedSED(EnergyGrid([10.,20.]),[15.*EV_ERG],[1.])
        with self.assertRaisesRegex(ValueError,"align"):
            solve_hydrogen_radial(g,src,[1e4],[1.],[1e-18],[0.],[1e-13],threshold_eV=13.6)
        src=GroupedSED(EnergyGrid([10.,13.6]),[12.*EV_ERG],[1.])
        with self.assertRaisesRegex(ValueError,"below"):
            solve_hydrogen_radial(g,src,[1e4],[1.],[1e-18],[0.],[1e-13],threshold_eV=13.6)
    def test_nonconvergence(self):
        with self.assertRaisesRegex(ValueError,"did not converge"):case(max_iterations=1)
    def test_thick_front(self):
        q=1e49;nh=100.;a=2.6e-13;n=32
        rs=(3*q/(4*np.pi*a*nh**2))**(1/3)
        r=case(n=n,q=(q,0.),sigma=(6e-18,0.),faces=np.linspace(0,1.15*rs,n+1))
        self.assertGreater(r.fractions[0,1],.99)
        self.assertLess(r.fractions[-1,1],1e-10)
        self.assertLess(r.radiation.photon.escaped[0]/q,1e-10)
        np.testing.assert_allclose(np.sum(r.electron_density_cm3**2*a*r.radiation.grid.volumes_cm3)/q,1.,rtol=1e-10)
if __name__=="__main__":unittest.main()
