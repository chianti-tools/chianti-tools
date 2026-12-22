import numpy as np
import unittest
from pathlib import Path
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.superwind_pie import FULL,SUPPORTED,OMITTED,reduced_state,coverage,replay
from chianti_tools.rt.legacy_rates import LegacyElectronRates
from chianti_tools.rt.radial_energy import PreparedRadialEnergy
from chianti_tools.rt.radial_branches import PreparedBranchRadial,solve_branch_radial
from chianti_tools.rt.radial_branches_f import bounded_ionic_opacity,bounded_opacity,OpacityRoundingAudit,solve_branch_radial_f,QUANTUM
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
        # This integration path verifies the exact original FS10 table hashes.
        # The public archive intentionally does not redistribute those tables.
        # If any tables were staged, let the loader reject partial or invalid data.
        if not any((ROOT/'atomic/sec/x_int_tables').glob('*.dat')):
            self.skipTest("External original FS10 tables not staged in atomic/sec/x_int_tables")
        s=state((2e6,3e6,9e3,5e4));g=SphericalShellGrid(np.linspace(1e18,1.04e18,5))
        p=PreparedBranchRadial(ROOT/'atomic',PreparedRadialEnergy(ROOT/'atomic',SUPPORTED,EnergyGrid.logarithmic(13.6,100.,8),mode='fs10'),allow_missing_auger_single=True)
        q=np.full(len(p.grid.edges_eV)-1,1e43);edges=p.grid.edges_eV;src=GroupedSED(p.grid,q*np.sqrt(edges[:-1]*edges[1:])*EV_ERG,q)
        row,a=replay(p,src,g,s,LegacyElectronRates(ROOT/'atomic'),4)
        assert row['solved']==2 and not row['full_domain_coupled']
        assert np.isnan(a['pie_fractions'][2:]).all() and np.isnan(a['heat_erg_cm3_s'][2:]).all()
        assert row['prefix_parity']<2e-12 and row['photon_energy_closure']<1e-12
        np.testing.assert_array_equal(a['temperature_K'],s.temperature_K)
        assert row['opacity_rounded_terms']==0
        sub=reduced_state(s);t=sub.temperature_K[:2]
        rates=LegacyElectronRates(ROOT/'atomic').prepare_table(SUPPORTED,np.unique(np.r_[1e4,t,1e8]))
        z=solve_branch_radial(p,SphericalShellGrid(g.faces_cm[:3]),src,t,sub.hydrogen_density_cm3[:2],sub.abundance_per_H,rates)
        np.testing.assert_array_equal(a['pie_fractions'][:2],z.fractions)
    def test_opacity_normal(self):
        d=np.array([1.,2.]);sig=np.array([[2.,0.],[1.,3.]])
        k,n,b=bounded_opacity(d,sig)
        np.testing.assert_array_equal(k,[4,6]);assert n==0 and b==-np.inf
    def test_opacity_bounded_underflow(self):
        k,n,b=bounded_opacity([1.,QUANTUM],[[1e-20,0.],[1e-20,0.]])
        np.testing.assert_array_equal(k,[1e-20,0.]);assert n==1 and b<-300
    def test_opacity_only_unrepresented(self):
        with self.assertRaisesRegex(ValueError,'unrepresentable total'):
            bounded_opacity([QUANTUM],[[1e-20]])
    def test_opacity_relative_bound_rejected(self):
        with self.assertRaisesRegex(ValueError,'rounding bound'):
            bounded_opacity([QUANTUM,QUANTUM],[[1.],[.1]])
    def test_opacity_invalid(self):
        for d,s in [([-1.],[[1.]]),([1.],[[np.inf]]),([1e300],[[1e300]])]:
            with self.subTest(d=d,s=s),self.assertRaises(ValueError):bounded_opacity(d,s)
    def test_density_and_product_underflow(self):
        k,pc,pb,dc,db,cb=bounded_ionic_opacity(.1,np.ones(3),np.array([.5,.5,QUANTUM]),np.array([[1e-20],[1e-20],[1e-20]]),[0,3],np.array([0,1,2]))
        np.testing.assert_array_equal(k,[.1*1e-20]);assert dc==1 and pc==0 and max(pb,db,cb)<-300
        k,pc,pb,dc,db,cb=bounded_ionic_opacity(.1,np.ones(4),np.array([.5,.5,QUANTUM,1e-320]),np.array([[1e-20],[1e-20],[1e-20],[1e-20]]),[0,4],np.arange(4))
        assert pc==1 and dc==1 and max(pb,db,cb)<-290
    def test_density_underflow_reject_unrepresented_charge(self):
        with self.assertRaisesRegex(ValueError,'total ionic charge'):
            bounded_ionic_opacity(.1,np.ones(2),np.array([1.,QUANTUM]),np.ones((2,1)),[0,2],np.arange(2))
    def test_density_underflow_reject_unrepresented_group(self):
        with self.assertRaisesRegex(ValueError,'total ionic opacity'):
            bounded_ionic_opacity(.1,np.ones(3),np.array([.5,.5,QUANTUM]),np.array([[0.],[0.],[1e-20]]),[0,3],np.arange(3))
    def test_opacity_audit(self):
        a=OpacityRoundingAudit(2);a.record(0,3,-300.);a.record(0,2,-290.)
        np.testing.assert_array_equal(a.count,[5,0]);assert a.log10_bound[0]==-290.


if __name__=='__main__':unittest.main()
