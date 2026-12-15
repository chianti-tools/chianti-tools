"""New isochoric thermal coupling tests only; coefficients are manufactured."""
import unittest
import numpy as np
from test_m12_7c import ATOMIC, fixture as branch_fixture
from chianti_tools.rt.cooling_table import ModernCoolingNodes,WARM_LAYOUT
from chianti_tools.rt.cooling_evaluation import evaluate_modern_cooling_table
from chianti_tools.rt.radial_energy import PreparedRadialEnergy
from chianti_tools.rt.radial_branches import PreparedBranchRadial,solve_branch_radial
from chianti_tools.rt.radial_thermal import solve_radial_thermal,_search
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.electron_rates import ElectronRateTable

# Small but fully threshold-refined spectral interval for thermal integration
# tests. The broad-band energy/spatial convergence campaign is M12.7e.
OPTIONS=dict(damping=1.,feedback_damping=1.)
BOUNDS=(1e4,1e6)
def prepare_thermal(library=None,mode='fs10',chianti_root=None):
    grid=EnergyGrid.logarithmic(100,130,3)
    if mode=='detailed' and chianti_root is None:
        from types import MappingProxyType
        from chianti_tools.rt.spectral import PhotoCrossSections
        from chianti_tools.rt.relaxation import IonizationPotentials
        from chianti_tools.rt.auger import AugerProbabilities
        from chianti_tools.rt.fluorescence import FluorescenceYields
        from chianti_tools.rt.fs10 import FS10Deposition
        from chianti_tools.rt.radial_energy import _prepare_detailed
        p=PreparedRadialEnergy(ATOMIC,WARM_LAYOUT,grid,mode='fs10',library=library)
        data=PhotoCrossSections(ATOMIC);ip=object.__new__(IonizationPotentials)
        ip.values_eV=MappingProxyType({(z,q):min(v[0] for _,_,v in data._partial[z,q])*.99
                for z in WARM_LAYOUT.atomic_numbers for q in range(z)})
        ip.sha256='manufactured-not-qualified'
        p.bands=_prepare_detailed(data,AugerProbabilities(ATOMIC/'auger/table2'),
                FluorescenceYields(ATOMIC/'auger/table3'),ip,p.opacity,FS10Deposition(ATOMIC/'sec'),library)
        p.mode='detailed';p.provenance+=(('chianti.ip',ip.sha256),)
    else:
        p=PreparedRadialEnergy(ATOMIC,WARM_LAYOUT,grid,mode=mode,library=library,chianti_root=chianti_root)
    return PreparedBranchRadial(ATOMIC,p,allow_missing_auger_single=True)

def nodes(scale=5e-24):
    t=np.geomspace(*BOUNDS,41);n=WARM_LAYOUT.nstages
    c=np.zeros((len(t),n,6));neutral=np.array(WARM_LAYOUT.offsets[:-1]);bare=np.array(WARM_LAYOUT.offsets[1:])-1
    # Nonnegative coefficients with the exact accepted physical-zero layout.
    # This is an analytic manufactured cooling curve, not CHIANTI data.
    shape=scale*(t/1e4)**1.25
    c[:,:,0]=shape[:,None]*.3;c[:,bare,0]=0
    c[:,:,1]=shape[:,None]*.1;c[:,bare,1]=0
    c[:,:,2]=shape[:,None]*.1;c[:,bare,2]=0
    c[:,:,3]=shape[:,None]*.2;c[:,neutral,3]=0
    c[:,:,4]=shape[:,None]*.1;c[:,neutral,4]=0;c[:,bare,4]=0
    c[:,:,5]=shape[:,None]*.2;c[:,neutral,5]=0
    return ModernCoolingNodes(t,c,np.zeros(n,bool),np.zeros(n,bool),np.zeros((n,2),bool),
        np.zeros(n,bool),np.zeros((len(t),n),bool),np.zeros((len(t),n),bool),{})

def fixture(p=None,n=1,density=.03,luminosity=3e43,dark=False,faces=None,hydro=2e4):
    p=prepare_thermal() if p is None else p
    args=list(branch_fixture(p,n=n,density=density,luminosity=luminosity,dark=dark,faces=faces))
    # Temperature-dependent adjacent rates deliberately manufactured for all
    # 112 stages; no missing Fe electron rates are inferred from CHIANTI.
    tab=args[-1];t=np.geomspace(*BOUNDS,33)
    c,a=tab.evaluate_balance([1e4])
    args[-1]=ElectronRateTable(p.layout,t,c*(t[:,None]/1e4)**.5,a*(t[:,None]/1e4)**-.4,
        np.zeros((len(t),p.layout.nstages)),'M12.7d manufactured T-dependent adjacent rates')
    args[3]=np.full(n,hydro)
    return tuple(args)

def run(args,cooling=None,**kw):
    opts=dict(mode='equilibrium',allow_partial_cooling=True,compton_backend='none',
              temperature_bounds_K=BOUNDS,scan_points=5,branch_options=OPTIONS)
    opts.update(kw)
    return solve_radial_thermal(*args,nodes() if cooling is None else cooling,**opts)

class TestThermalRootSearch(unittest.TestCase):
    def test_analytic_log_root(self):
        s=_search(lambda t:(3.,t/1e4),BOUNDS,5,1e-7,64,'unique',2e4)
        self.assertAlmostEqual(s.selected.temperature_K/3e4,1,places=6)
        self.assertEqual(s.selected.crossing,'heating_to_cooling')
    def test_multiple_roots_policies(self):
        def evaluate(t):
            x=np.log10(t);return 10+(x-4.3)*(x-5.6),10.
        for policy,target in [('lowest',4.3),('highest',5.6),('nearest_hydro',5.6)]:
            s=_search(evaluate,BOUNDS,9,1e-8,64,policy,4e5)
            self.assertEqual(len(s.roots),2)
            self.assertAlmostEqual(np.log10(s.selected.temperature_K),target,places=5)
        with self.assertRaisesRegex(ValueError,'multiple'):_search(evaluate,BOUNDS,9,1e-8,64,'unique',4e5)
    def test_no_root(self):
        with self.assertRaisesRegex(ValueError,'no detected'):_search(lambda t:(1.,2.),BOUNDS,5,1e-7,64,'unique',2e4)
    def test_zero_power(self):
        with self.assertRaisesRegex(ValueError,'degenerate'):_search(lambda t:(0.,0.),BOUNDS,5,1e-7,64,'unique',2e4)
    def test_iteration_budget(self):
        with self.assertRaisesRegex(ValueError,'iteration budget'):_search(lambda t:(3.,t/1e4),BOUNDS,5,1e-8,1,'unique',2e4)
    def test_exact_sampled_root(self):
        s=_search(lambda t:(1.,t/1e5),BOUNDS,3,1e-8,64,'unique',2e4)
        self.assertEqual(s.selected.temperature_K,1e5)
    def test_trial_failure_rejected(self):
        def f(t):
            if t>=1e5:raise ValueError('coefficient unavailable')
            return 3.,t/1e4
        with self.assertRaisesRegex(ValueError,'unavailable'):_search(f,BOUNDS,5,1e-7,64,'unique',2e4)

class TestRadialThermal(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p=prepare_thermal()
        cls.args=fixture(cls.p,n=3,density=[.03,0,.03])
        cls.cool=nodes()
        cls.r=run(cls.args,cls.cool,compton_backend='thomson')
        cls.h=run(cls.args,cls.cool,mode='hydro_T',compton_backend='thomson')
    def test_roots_and_hydro_preservation(self):
        r=self.r;v=r.valid_plasma
        np.testing.assert_array_equal(r.hydro_temperature_K,self.args[3])
        self.assertTrue(np.all(r.thermal_root_mask[v]))
        self.assertEqual(r.radial.state.temperature_origin,"external")
        self.assertGreater(np.max(abs(r.temperature_K[v]-self.args[3][v])),1000)
        self.assertLessEqual(np.nanmax(r.thermal_residual),1e-6)
        self.assertGreater(np.max(abs(r.radial.fractions[v]-self.h.radial.fractions[v])),1e-4)
    def test_final_cooling_reference(self):
        r=self.r
        ref=evaluate_modern_cooling_table(self.cool,r.radial.state)
        np.testing.assert_allclose(r.modern_cooling.process_cooling,ref.process_cooling,rtol=1e-12)
        np.testing.assert_allclose(r.total_cooling,ref.total_cooling+r.compton_cooling,rtol=1e-12)
        np.testing.assert_allclose(r.total_heat,r.photo_heat+r.compton_heat,rtol=1e-12)
        self.assertLess(r.native_cooling_relative_error,1e-10)
    def test_final_photo_heat(self):
        r=self.r
        np.testing.assert_allclose(r.photo_heat*self.args[1].volumes_cm3,r.radial.energy.heat_erg_s,rtol=1e-14)
        self.assertGreater(r.compton_heat.sum(),0)
    def test_vacuum(self):
        r=self.r
        self.assertTrue(np.isnan(r.temperature_K[1]))
        self.assertIsNone(r.thermal_search[1])
        self.assertTrue(np.isnan(r.thermal_residual[1]))
        self.assertEqual(r.total_cooling[1]+r.total_heat[1],0.)
        np.testing.assert_array_equal(r.radial.radiation.photon.face[1],r.radial.radiation.photon.face[2])
    def test_fixed_hydro_T(self):
        h=self.h
        np.testing.assert_array_equal(h.radial.state.temperature_K,self.args[3])
        self.assertFalse(h.thermal_root_mask.any())
        self.assertEqual(h.radial.state.temperature_origin,"hydro")
        self.assertTrue(all(x is None for x in h.thermal_search))
        ref=solve_branch_radial(*self.args,**OPTIONS)
        np.testing.assert_array_equal(h.radial.fractions,ref.fractions)
        self.assertGreater(np.nanmax(h.thermal_residual),.01)
    def test_strict_bound_rejection(self):
        with self.assertRaisesRegex(ValueError,'strict domains'):run(self.args,self.cool,temperature_bounds_K=(9999.,1e6))
    def test_partial_opt_in(self):
        with self.assertRaisesRegex(ValueError,'opt-in'):run(self.args,self.cool,allow_partial_cooling=False)
    def test_dark_no_root_and_hydro(self):
        a=fixture(self.p,dark=True)
        with self.assertRaisesRegex(ValueError,'no detected'):run(a,self.cool,scan_points=3)
        r=run(a,self.cool,mode='hydro_T')
        np.testing.assert_array_equal(r.total_heat,0.)
        self.assertGreater(r.total_cooling[0],0)
    def test_inner_failed(self):
        with self.assertRaisesRegex(ValueError,'thermal shell 0'):run(self.args,self.cool,branch_options=dict(max_iterations=1))
    def test_root_policy_and_feedback_validated(self):
        for kw in (dict(root_policy='automatic'),dict(branch_options=dict(enable_secondary=False)),dict(compton_backend='auto')):
            with self.subTest(kw=kw),self.assertRaises(ValueError):run(self.args,self.cool,**kw)
    def test_causal_prefix(self):
        a=list(self.args);from chianti_tools.rt.radial_transport import SphericalShellGrid
        a[1]=SphericalShellGrid(a[1].faces_cm[:2]);a[3]=a[3][:1];a[4]=a[4][:1]
        r=run(tuple(a),self.cool,compton_backend='thomson')
        np.testing.assert_array_equal(r.temperature_K,self.r.temperature_K[:1])
        np.testing.assert_array_equal(r.radial.radiation.photon.face,self.r.radial.radiation.photon.face[:2])
if __name__=='__main__':unittest.main()
