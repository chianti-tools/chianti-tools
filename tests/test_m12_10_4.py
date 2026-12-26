"""Focused tests: restored ten-element opacity, bounded feedback and ledgers."""
import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt.bhw_bound_free import (PreparedBoundFreeBranches,element_tau,chemistry,packed_indices,prepare_rates,fixed_population)
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.amr_applications import LAYOUT
from chianti_tools.rt.amr_geometry import LeafMesh
from chianti_tools.rt.amr_pie import solve_amr_pie
from chianti_tools.rt.state import PlasmaState
from chianti_tools.rt.electron_rates import ElectronRateTable
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.sed import SED
from chianti_tools.rt.bhw_adaptive_shielding import ion_density
ROOT=Path(__file__).resolve().parents[1];ATOMIC=ROOT/'atomic';LIB=ROOT/'src/chianti_tools/cpp/libctrt.so'
AB=np.array([1.,.10,.03,.02,.03,.02,.01,.01,.01,.02])

def manufactured_rates():
    # Analytic positive adjacent coefficients for numerical stress only;
    # not an astrophysical metal-rate validation.
    t=np.array([1e4,1e6]);c=np.zeros((2,WARM_LAYOUT.nstages));r=np.zeros_like(c)
    for a,b in zip(WARM_LAYOUT.offsets[:-1],WARM_LAYOUT.offsets[1:]):
        c[:,a:b-1]=1e-14;r[:,a+1:b]=1e-12*np.arange(1,b-a)
    return ElectronRateTable(WARM_LAYOUT,t,c,r,np.zeros_like(c),'manufactured metal stress rates')

def fixture(library=LIB,atomic=ATOMIC,comm=None):
    p=PreparedBoundFreeBranches(atomic,WARM_LAYOUT,EnergyGrid.logarithmic(13.6,13600,64),library=library,allow_missing_auger_single=True)
    s=SED(np.array([13.6,100.,13600.]),np.array([1e36,1e36,1e32]));src=p.grid.bin(s)
    mesh=LeafMesh.uniform(np.zeros(3),np.full(3,1e19),[2,2,2]);origin=np.array([0.,0.,0.])
    T=np.full(8,1e5);nh=np.full(8,10.);rt=manufactured_rates()
    fixed=fixed_population(mesh,T,nh,AB,rt,p,src,np.zeros((8,len(src.photon_rate_s))),origin,library=library)
    sol=solve_amr_pie(mesh,fixed,rt,p,src,origin,library=library,comm=comm,max_iterations=512)
    ch,_=chemistry(sol.fixed_state.plasma,sol.electron_density_cm3)
    if np.max(np.abs(sol.fixed_state.plasma.fractions-fixed.plasma.fractions))<=1e-8:raise ValueError('no actual feedback')
    return p,src,mesh,origin,fixed,sol,ch

class BoundFree(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p=PreparedBoundFreeBranches(ATOMIC,WARM_LAYOUT,EnergyGrid.logarithmic(13.6,13600,64),library=LIB,allow_missing_auger_single=True)
    def test_layout(self):
        self.assertEqual(self.p.layout.atomic_numbers,(1,2,6,7,8,10,12,14,16,26))
    def test_thresholds(self):
        from chianti_tools.rt.spectral import PhotoCrossSections
        x=PhotoCrossSections(ATOMIC).thresholds(WARM_LAYOUT,model='subshell')
        self.assertTrue(np.isin(x[(x>13.6)&(x<13600)],self.p.grid.edges_eV).all())
    def test_branch_opacity(self):
        np.testing.assert_array_equal(self.p.energy.opacity.sigma_cm2,self.p.branches.base.sigma_cm2)
    def test_element_sum(self):
        d=np.arange(1.,WARM_LAYOUT.nstages+1)[None,:]*1e18
        t,p=element_tau(d,self.p);np.testing.assert_allclose(t,p.sum(1),rtol=2e-13)
        self.assertTrue(np.all(p.max(2)>0))
    def test_bare_zero(self):
        d=np.zeros((1,WARM_LAYOUT.nstages));d[:,np.array(WARM_LAYOUT.offsets[1:])-1]=1e22
        t,p=element_tau(d,self.p);self.assertEqual(t.max(),0)
    def test_metal_absorption(self):
        d=np.zeros((1,WARM_LAYOUT.nstages));d[:,np.array(WARM_LAYOUT.offsets[:-1])]=1e19*AB
        t,p=element_tau(d,self.p);ix=[WARM_LAYOUT.atomic_numbers.index(z) for z in LAYOUT.atomic_numbers]
        h=p[:,ix].sum(1);self.assertTrue(np.all(t>=h*(1-1e-14)));self.assertGreater(np.max(t-h),0)
        self.assertGreater(float(np.max(np.exp(-h)-np.exp(-t))),0)
    def test_bad_columns(self):
        with self.assertRaises(ValueError):element_tau(-np.ones((1,WARM_LAYOUT.nstages)),self.p)
    def test_chemistry(self):
        f=np.zeros((2,WARM_LAYOUT.nstages));f[:,np.array(WARM_LAYOUT.offsets[:-1])+1]=1
        st=PlasmaState(WARM_LAYOUT,[1e4,1e5],[1.,2.],AB,f)
        r,ne=chemistry(st,np.array([1.,2.])*AB.sum());self.assertLess(r['charge_conservation'],1e-14)
        with self.assertRaises(ValueError):chemistry(st,ne*2)
    def test_rate_policy(self):
        T=np.array([1e3,1e5,2e10]);r,c=prepare_rates(ATOMIC,T,manufactured_rates(),AB)
        self.assertEqual(c.shape,(3,10));self.assertTrue(np.all(c[1]==0))
        self.assertTrue(np.all(c[0,[2,3,5,6,7,8,9]]==1));self.assertTrue(np.all(c[-1,[2,3,5,6,7,8,9]]>0))
        np.testing.assert_array_equal(r.temperature_K,T)
    def test_feedback(self):
        p,s,m,o,f,r,ch=fixture()
        self.assertLessEqual(r.reaction_residual.max(),1e-7);self.assertLessEqual(ch['element_conservation'],2e-10)
        self.assertGreater(len(r.history),1)
        self.assertTrue(np.isfinite(r.optical_depth).all())
    def test_missing_auger_policy(self):
        with self.assertRaises(ValueError):PreparedBoundFreeBranches(ATOMIC,WARM_LAYOUT,self.p.grid,library=LIB)

if __name__=='__main__':unittest.main()
