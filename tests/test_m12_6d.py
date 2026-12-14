"""Focused new primary-photoionization tests, no predecessor qualification."""
import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt.radial_photoionization import evaluate_primary_photoionization as evaluate
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.state import IonLayout, PlasmaState
from chianti_tools.rt.energy import EnergyGrid, GroupedSED
from chianti_tools.rt.sed import EV_ERG

ROOT = Path(__file__).resolve().parents[1]

def prepare(z=(1,2), model="hybrid"):
    return PreparedIonicOpacity(ROOT/"atomic",IonLayout(z),EnergyGrid.logarithmic(1,1e4,30),model=model,align_thresholds=True)

def source(p, zero=False):
    e=p.grid.edges_eV
    q=np.full(e.size-1,0. if zero else 1e45)
    return GroupedSED(p.grid,q*np.sqrt(e[:-1]*e[1:])*EV_ERG,q)

def state(p, nh, f, a=(1.,.1)):
    return PlasmaState(p.layout,np.full(len(nh),1e4),nh,a,f)

class TestPrimary(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p=prepare()
        cls.s=state(cls.p,[1.,5.,0.],[[.7,.3,.1,.2,.7],[.4,.6,.3,.3,.4],[1,0,1,0,0]])
        cls.g=SphericalShellGrid([0.,1e18,2e18,4e18])
        cls.q=source(cls.p)

    def run_case(self, **kw):
        return evaluate(self.p,self.g,self.s,self.q,**kw)

    def test_shapes(self):
        r=self.run_case()
        self.assertEqual(r.gamma_s.shape,(3,5))
        self.assertIsNone(r.group_absorbed_photon_rate_s)
        self.assertEqual(r.partition_scratch_shape,(5,self.q.photon_rate_s.size))

    def test_group_retention_and_reduction(self):
        r=self.run_case(retain_group_absorption=True)
        np.testing.assert_array_equal(r.group_absorbed_photon_rate_s.sum(axis=2),r.absorbed_photon_rate_s)
        np.testing.assert_allclose(r.group_absorbed_photon_rate_s.sum(axis=1),r.radial.photons.absorbed_photon_rate_s,rtol=1e-12,atol=0)

    def test_partition_ratio(self):
        r=self.run_case(retain_group_absorption=True)
        a=r.group_absorbed_photon_rate_s[0]
        k=r.ionic_density_cm3[0,:,None]*self.p.sigma_cm2
        np.testing.assert_allclose(a,np.divide(k,k.sum(axis=0),out=np.zeros_like(k),where=k.sum(axis=0)>0)*r.radial.photons.absorbed_photon_rate_s[0],rtol=1e-12,atol=0)

    def test_rate_consistency(self):
        r=self.run_case()
        np.testing.assert_allclose(r.primary_rate_cm3_s,r.ionic_density_cm3*r.gamma_s,rtol=1e-12,atol=0)

    def test_vacuum_rates(self):
        r=evaluate(self.p,SphericalShellGrid([0,1e18]),state(self.p,[0],[[1,0,1,0,0]]),self.q)
        self.assertFalse(r.absorbed_photon_rate_s.any())
        np.testing.assert_allclose(r.mean_photon_flux_cm2_s[0],self.q.photon_rate_s*1e18/(4*np.pi/3*1e54),rtol=1e-12)
        self.assertGreater(r.gamma_s[0,0],0)

    def test_absent_target_nonzero_gamma(self):
        r=evaluate(self.p,SphericalShellGrid([1e18,2e18]),state(self.p,[1],[[0,1,0,0,1]]),self.q)
        self.assertFalse(r.absorbed_photon_rate_s.any())
        self.assertGreater(r.gamma_s[0,0],0)
        self.assertGreater(r.gamma_s[0,2],0)

    def test_zero_abundance(self):
        r=evaluate(self.p,SphericalShellGrid([1e18,2e18]),state(self.p,[1],[[1,0,1,0,0]],(1,0)),self.q)
        self.assertFalse(r.primary_rate_cm3_s[:,2:].any())
        self.assertGreater(r.gamma_s[0,2],0)

    def test_bare_exact_zero(self):
        r=self.run_case(retain_group_absorption=True)
        self.assertFalse(r.gamma_s[:,[1,4]].any())
        self.assertFalse(r.group_absorbed_photon_rate_s[:,[1,4]].any())

    def test_below_threshold(self):
        p=PreparedIonicOpacity(ROOT/"atomic",IonLayout((1,)),EnergyGrid([1.,10.]))
        r=evaluate(p,SphericalShellGrid([0,1e18]),state(p,[1],[[1,0]],(1,)),source(p))
        self.assertFalse(r.gamma_s.any())
        self.assertFalse(r.absorbed_photon_rate_s.any())

    def test_zero_source(self):
        r=evaluate(self.p,self.g,self.s,source(self.p,True))
        self.assertFalse(r.gamma_s.any())
        self.assertFalse(r.absorbed_photon_rate_s.any())
        self.assertFalse(r.global_group_relative_closure.any())

    def test_thin_analytic(self):
        p=prepare((1,))
        s=state(p,[1e-12],[[1,0]],(1,))
        g=SphericalShellGrid([1e18,1.01e18]);q=source(p)
        r=evaluate(p,g,s,q)
        expected=(p.sigma_cm2@q.photon_rate_s)*g.widths_cm[0]/g.volumes_cm3[0]
        np.testing.assert_allclose(r.gamma_s[0],expected,rtol=1e-12,atol=0)
        self.assertGreater(r.absorbed_photon_rate_s[0,0],0)

    def test_thick_analytic(self):
        p=PreparedIonicOpacity(ROOT/"atomic",IonLayout((1,)),EnergyGrid([20.,21.]))
        g=SphericalShellGrid([1e18,2e18]);q=source(p)
        r=evaluate(p,g,state(p,[1e8],[[1,0]],(1,)),q)
        self.assertEqual(r.absorbed_photon_rate_s[0,0],q.photon_rate_s[0])
        np.testing.assert_allclose(r.gamma_s[0,0],q.photon_rate_s[0]/(1e8*g.volumes_cm3[0]),rtol=1e-12)

    def test_subnormal_partition_rounding(self):
        p=PreparedIonicOpacity(ROOT/"atomic",IonLayout((1,2)),EnergyGrid([60.,61.]))
        g=SphericalShellGrid([1e18,2e18,3e18])
        k=p.sigma_cm2[0,0]+.1*p.sigma_cm2[2,0]
        s=state(p,[740/(k*1e18),1/(k*1e18)],[[1,0,1,0,0]]*2)
        q=GroupedSED(p.grid,[60.5*EV_ERG],[1.])
        r=evaluate(p,g,s,q,retain_group_absorption=True)
        self.assertGreater(r.radial.photons.absorbed_photon_rate_s[1,0],0)
        self.assertLess(r.radial.photons.absorbed_photon_rate_s[1,0],np.finfo(float).tiny)
        self.assertLessEqual(abs(r.group_absorbed_photon_rate_s[1,:,0].sum()-r.radial.photons.absorbed_photon_rate_s[1,0]),5*np.nextafter(0.,1.))
        self.assertLessEqual(np.max(abs(r.global_group_relative_closure)),1e-12)

    def test_backend_parity(self):
        a=self.run_case();b=self.run_case(backend="numpy")
        for key in ("gamma_s","absorbed_photon_rate_s","primary_rate_cm3_s"):
            np.testing.assert_allclose(getattr(a,key),getattr(b,key),rtol=1e-12,atol=0)

    def test_readonly(self):
        r=self.run_case(retain_group_absorption=True)
        for k in ("gamma_s","ionic_density_cm3","absorbed_photon_rate_s","primary_rate_cm3_s","mean_photon_flux_cm2_s","group_absorbed_photon_rate_s","shell_group_relative_closure","global_group_relative_closure"):
            self.assertFalse(getattr(r,k).flags.writeable)

    def test_closure(self):
        r=self.run_case()
        self.assertLessEqual(np.max(abs(r.shell_group_relative_closure)),1e-12)
        self.assertLessEqual(np.max(abs(r.global_group_relative_closure)),1e-12)

    def test_budget(self):
        n=3*5*self.q.photon_rate_s.size*8
        with self.assertRaisesRegex(ValueError,"max_group_bytes"):
            self.run_case(retain_group_absorption=True,max_group_bytes=n-1)
        self.assertEqual(self.run_case(retain_group_absorption=True,max_group_bytes=n).group_absorbed_photon_rate_s.nbytes,n)
        self.assertIsNone(self.run_case(max_group_bytes=0).group_absorbed_photon_rate_s)

    def test_invalid_flags(self):
        for kw in ({"max_group_bytes":True},{"max_group_bytes":-1},{"max_group_bytes":1.5},{"retain_group_absorption":1}):
            with self.assertRaises(ValueError):self.run_case(**kw)

    def test_grid_mismatch(self):
        e=self.p.grid.edges_eV*1.01
        q=GroupedSED(EnergyGrid(e),self.q.luminosity_erg_s*1.01,self.q.photon_rate_s)
        with self.assertRaisesRegex(ValueError,"grid mismatch"):evaluate(self.p,self.g,self.s,q)

    def test_shell_mismatch(self):
        with self.assertRaisesRegex(ValueError,"cell count"):evaluate(self.p,SphericalShellGrid([1,2]),self.s,self.q)

    def test_layout_mismatch(self):
        p=prepare((1,))
        with self.assertRaisesRegex(ValueError,"layout"):evaluate(p,self.g,self.s,self.q)

if __name__=="__main__":unittest.main()
