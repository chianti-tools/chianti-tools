import numpy as np
import unittest
from pathlib import Path
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.superwind_pie import FULL,SUPPORTED,OMITTED,reduced_state,coverage,replay
from chianti_tools.rt.legacy_rates import LegacyElectronRates
from chianti_tools.rt.radial_energy import PreparedRadialEnergy
from chianti_tools.rt.radial_branches import PreparedBranchRadial
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.energy import EnergyGrid,GroupedSED
from chianti_tools.rt.sed import EV_ERG
ROOT=Path(__file__).resolve().parents[1]
def state(T=(2e4,3e4,9e3,5e4)):
    n=len(T);f=np.zeros((n,FULL.nstages));f[:,list(FULL.offsets[:-1])]=1
    return PlasmaState(FULL,T,np.full(n,10.),[1,.1]+[1e-4]*8,f)
class TestSuperwindPIE(unittest.TestCase):
    def test_reduction_exact(self):
        s=state();r=reduced_state(s);assert r.layout==SUPPORTED
        np.testing.assert_array_equal(r.fractions,s.fractions[:,:SUPPORTED.nstages])
        np.testing.assert_array_equal(r.temperature_K,s.temperature_K)
    def test_no_skipping(self):
        w,m=coverage(state(),9);assert w.tolist()==[True,True,False,True];assert m.tolist()==[True,True,False,False]
    def test_cap(self):
        w,m=coverage(state(),1);assert m.tolist()==[True,False,False,False]
    def test_invalid_cap(self):
        for bad in (0,-1,True,2.5):
            with self.subTest(bad=bad),self.assertRaises((ValueError,TypeError)):coverage(state(),bad)
    def test_legacy_coverage(self):
        r=LegacyElectronRates(ROOT/'atomic');assert not any(r.coverage(SUPPORTED).values())
        assert set(z for z,q in r.coverage(FULL)['RR'])==set(OMITTED)
    def test_prefix_and_mask(self):
        s=state((2e6,3e6,9e3,5e4));g=SphericalShellGrid(np.linspace(1e18,1.04e18,5))
        p=PreparedBranchRadial(ROOT/'atomic',PreparedRadialEnergy(ROOT/'atomic',SUPPORTED,EnergyGrid.logarithmic(13.6,100.,8),mode='fs10'),allow_missing_auger_single=True)
        q=np.full(len(p.grid.edges_eV)-1,1e43);edges=p.grid.edges_eV;src=GroupedSED(p.grid,q*np.sqrt(edges[:-1]*edges[1:])*EV_ERG,q)
        row,a=replay(p,src,g,s,LegacyElectronRates(ROOT/'atomic'),4)
        assert row['solved']==2 and not row['full_domain_coupled']
        assert np.isnan(a['pie_fractions'][2:]).all() and np.isnan(a['heat_erg_cm3_s'][2:]).all()
        assert row['prefix_parity']<2e-12 and row['photon_energy_closure']<1e-12
        np.testing.assert_array_equal(a['temperature_K'],s.temperature_K)

if __name__=='__main__':unittest.main()
