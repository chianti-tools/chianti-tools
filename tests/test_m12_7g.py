import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt.radial_pie_native import PreparedNativePIE
from chianti_tools.rt.radial_branches import PreparedBranchRadial
from chianti_tools.rt.radial_branches_f import solve_branch_radial_f
from chianti_tools.rt.radial_energy import PreparedRadialEnergy
from chianti_tools.rt.state import IonLayout
from chianti_tools.rt.energy import EnergyGrid,GroupedSED
from chianti_tools.rt.sed import EV_ERG
from chianti_tools.rt.legacy_rates import LegacyElectronRates
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.radial_native import transport_moments_native
ROOT=Path(__file__).resolve().parents[1]
class TestNativePIE(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.layout=IonLayout((1,2))
        cls.p=PreparedBranchRadial(ROOT/'atomic',PreparedRadialEnergy(ROOT/'atomic',cls.layout,EnergyGrid.logarithmic(13.6,100,8),mode='fs10'),allow_missing_auger_single=True)
        cls.a=np.array([1.,.1]);cls.m=PreparedNativePIE(cls.p,cls.a)
        cls.T=np.array([2e4,3e4]);cls.nh=np.array([10.,20.]);cls.grid=SphericalShellGrid(np.linspace(1e18,1.02e18,3))
        e=cls.p.grid.edges_eV;q=np.full(len(e)-1,1e43);cls.src=GroupedSED(cls.p.grid,q*np.sqrt(e[:-1]*e[1:])*EV_ERG,q)
        cls.rates=LegacyElectronRates(ROOT/'atomic').prepare_table(cls.layout,np.unique(np.r_[1e4,cls.T,1e8]))
    def solve(self,**kw):return self.m.solve(self.grid,self.src,self.T,self.nh,self.rates,**kw)
    def test_reference(self):
        a=self.solve();b=solve_branch_radial_f(self.p,self.grid,self.src,self.T,self.nh,self.a,self.rates)
        np.testing.assert_allclose(a.fractions,b.fractions,atol=1e-10,rtol=0)
        np.testing.assert_allclose(a.ne,b.electron_density_cm3,rtol=1e-8)
        np.testing.assert_allclose(a.heat,b.energy.heat_erg_s/self.grid.volumes_cm3,rtol=1e-8)
    def test_transport(self):
        a=self.solve();b=transport_moments_native(self.grid,a.opacity,self.src.photon_rate_s,self.src.luminosity_erg_s)
        np.testing.assert_allclose(a.escaped_Q,b.photon.escaped,rtol=1e-12);np.testing.assert_allclose(a.escaped_L,b.energy.escaped,rtol=1e-12)
        assert max(np.max(abs(b.photon.closure)),np.max(abs(b.energy.closure)))<=1e-12
    def test_threads(self):
        a=self.solve();b=self.solve(threads=2)
        for k in vars(a):
            if isinstance(getattr(a,k),np.ndarray):np.testing.assert_array_equal(getattr(a,k),getattr(b,k))
    def test_caps(self):
        for kw in ({'max_io_bytes':1},{'max_scratch_bytes':1}):
            with self.assertRaises(ValueError):self.solve(**kw)
        with self.assertRaises(ValueError):PreparedNativePIE(self.p,self.a,max_model_bytes=1)
    def test_vacuum(self):
        a=self.m.solve(self.grid,self.src,self.T,[0,0],self.rates)
        assert np.isnan(a.fractions).all() and np.isnan(a.stationarity).all() and not a.ne.any()
        np.testing.assert_array_equal(a.escaped_Q,self.src.photon_rate_s)
    def test_persistent_and_readonly(self):
        a=self.solve();b=self.solve();assert not self.m.model.flags.writeable and not a.fractions.flags.writeable
        np.testing.assert_array_equal(a.fractions,b.fractions)
    def test_concurrent(self):
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=2) as e:a,b=list(e.map(lambda _:self.solve(),range(2)))
        np.testing.assert_array_equal(a.fractions,b.fractions)
    def test_invalid(self):
        for nh in ([1,-1],[1,np.nan]):
            with self.assertRaises(ValueError):self.m.solve(self.grid,self.src,self.T,nh,self.rates)
    def test_product_rounding(self):
        m=PreparedNativePIE(self.p,[1,1e-310]);a=m.solve(self.grid,self.src,self.T,self.nh,self.rates)
        assert a.opacity_count.sum()>0 and np.max(a.opacity_log_bound)<=-14
    def test_memory_shell_independent(self):
        a=self.solve();n=8;g=SphericalShellGrid(np.linspace(1e18,1.02e18,n+1));b=self.m.solve(g,self.src,np.full(n,self.T[0]),np.full(n,10.),self.rates)
        assert a.scratch_bound_bytes==b.scratch_bound_bytes and a.output_bytes<b.output_bytes
class TestNativeThermal(unittest.TestCase):
    def test_native_trial_and_root(self):
        from test_m12_7d import fixture,nodes,prepare_thermal,BOUNDS
        from chianti_tools.rt.cooling_total import prepare_modern_cooling_total
        from chianti_tools.rt.radial_pie_native import solve_native_thermal
        p,g,src,T,nh,a,rates=fixture(prepare_thermal())
        model=PreparedNativePIE(p,a)
        with prepare_modern_cooling_total(nodes()) as cool:
            h=solve_native_thermal(model,g,src,T,nh,rates,cool,mode='hydro_T',temperature_bounds_K=BOUNDS,allow_partial_cooling=True)
            r=solve_native_thermal(model,g,src,T,nh,rates,cool,mode='equilibrium',temperature_bounds_K=BOUNDS,allow_partial_cooling=True,scan_points=5)
            np.testing.assert_array_equal(h.state.temperature_K,T)
            assert r.residual[0]<=1e-6 and r.state.temperature_origin=='external'
if __name__=='__main__':unittest.main()
