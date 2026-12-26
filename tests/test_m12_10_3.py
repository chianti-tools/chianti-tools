"""Focused spectral refinement tests using restored Verner and FS10 data."""
import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt.bhw_frequency_refinement import (source_grid,source_check,split_grid,adaptive_grid,
    relative_l1,union_comparison,local_rates)
from chianti_tools.rt.amr_applications import LAYOUT
from chianti_tools.rt.spectral import PhotoCrossSections
from chianti_tools.rt.radial_energy import PreparedRadialEnergy
from chianti_tools.rt.radial_branches import PreparedBranchRadial
from chianti_tools.rt.sed import SED,EV_ERG
from chianti_tools.rt.energy import EnergyGrid
from chianti_tools.rt.state import PlasmaState

ROOT=Path(__file__).resolve().parents[1]
ATOMIC=ROOT/'atomic'
LIB=ROOT/'src/chianti_tools/cpp/libctrt.so'
SED_FIX=SED(np.array([13.6,30.,31.,100.,3000.]),np.array([1.,1.,5.,.1,.01]))
BAND=(13.6,3000.)
COL=np.zeros((3,14));COL[:,0]=[1e17,1e19,1e21];COL[:,2]=COL[:,0]*.1;COL[:,5]=COL[:,0]*.001

def prepared(grid,library=LIB,atomic=ATOMIC):
    return PreparedBranchRadial(atomic,PreparedRadialEnergy(atomic,LAYOUT,grid,mode='fs10',library=library),allow_missing_auger_single=True)

def fixture_state():
    f=np.zeros((3,14));f[:,0]=.8;f[:,1]=.2;f[:,2]=.8;f[:,3]=.2;f[:,5]=.8;f[:,6]=.2
    return PlasmaState(LAYOUT,np.full(3,1e4),np.ones(3),np.array([1.,.1,.001]),f)

def quadrature(data,library=LIB):
    # Integrate continuously, independently of midpoint group transport.
    edges=source_grid(data,LAYOUT,SED_FIX,2048,include_sed_knots=True,band=BAND).edges_eV
    x,w=np.polynomial.legendre.leggauss(16)
    half=np.diff(edges)/2;mid=(edges[:-1]+edges[1:])/2
    e=(mid[:,None]+half[:,None]*x).ravel()
    l=SED_FIX.evaluate(e)*(half[:,None]*w).ravel();q=l/(e*EV_ERG)
    sig=[];heat=[]
    for z in LAYOUT.atomic_numbers:
        for stage in range(z+1):
            a,b=data.evaluate(z,stage,e,model='subshell',library=library);sig.append(a);heat.append(b)
    sig=np.array(sig);heat=np.array(heat);trans=np.exp(-COL@sig)
    return dict(photon=trans@q,energy=trans@l,absorbed=(-np.expm1(-COL@sig))@l,
                photo=(trans*q)@sig.T,primary=(trans*q)@heat.T)

def group_result(data,grid,library=LIB):
    src=grid.bin(SED_FIX);k=data.kernels(LAYOUT,grid,model='subshell',library=library)
    tau=COL@k.sigma_cm2;x=np.exp(-tau);q=x*src.photon_rate_s;l=x*src.luminosity_erg_s
    return dict(photon=q.sum(1),energy=l.sum(1),absorbed=(-np.expm1(-tau))@src.luminosity_erg_s,
                photo=q@k.sigma_cm2.T,primary=q@k.primary_excess_lower_erg_cm2.T+
                np.maximum(l-q*grid.edges_eV[:-1]*EV_ERG,0)@k.sigma_cm2.T)

class Frequency(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=PhotoCrossSections(ATOMIC)
        cls.base=prepared(source_grid(cls.data,LAYOUT,SED_FIX,16,band=BAND))
        cls.grid=cls.base.grid
        cls.fine=source_grid(cls.data,LAYOUT,SED_FIX,512,cls.grid.edges_eV,include_sed_knots=True,band=BAND)
        cls.adapt,cls.hist=adaptive_grid(cls.data,LAYOUT,SED_FIX,cls.grid,COL,extra=64,tolerance=1e-5,library=LIB)
        cls.truth=quadrature(cls.data)
    def test_source_moments(self):
        for g in (self.grid,self.fine,self.adapt):source_check(g.bin(SED_FIX),SED_FIX)
    def test_thresholds(self):
        th=self.data.thresholds(LAYOUT,model='subshell');th=th[(th>BAND[0])&(th<BAND[1])]
        for g in (self.grid,self.fine,self.adapt):self.assertTrue(np.isin(th,g.edges_eV).all())
    def test_knots(self):
        self.assertTrue(np.isin(SED_FIX.energy_eV,self.adapt.edges_eV).all())
    def test_nested(self):
        self.assertTrue(np.isin(self.grid.edges_eV,self.fine.edges_eV).all())
        self.assertTrue(np.isin(self.grid.edges_eV,self.adapt.edges_eV).all())
    def test_budget(self):
        self.assertGreater(sum(x['split'] for x in self.hist),0)
        self.assertLessEqual(sum(x['split'] for x in self.hist),64)
    def test_deterministic(self):
        g,h=adaptive_grid(self.data,LAYOUT,SED_FIX,self.grid,COL,extra=64,tolerance=1e-5,library=LIB)
        np.testing.assert_array_equal(g.edges_eV,self.adapt.edges_eV);self.assertEqual(h,self.hist)
    def test_split_selected(self):
        g=split_grid(self.grid,[1,3]);self.assertEqual(len(g.edges_eV),len(self.grid.edges_eV)+2)
    def test_fixed_thick_convergence(self):
        a=group_result(self.data,self.grid);b=group_result(self.data,self.fine)
        for k,v in self.truth.items():
            self.assertLess(float(relative_l1(b[k],v)),float(relative_l1(a[k],v)),k)
            self.assertLess(float(relative_l1(b[k],v)),.01,k)
    def test_adaptive_thick_convergence(self):
        a=group_result(self.data,self.grid);b=group_result(self.data,self.adapt)
        for k,v in self.truth.items():self.assertLess(float(relative_l1(b[k],v)),float(relative_l1(a[k],v)),k)
    def test_union_constant_depth(self):
        a=np.full((3,len(self.grid.edges_eV)-1),.5);b=np.full((3,len(self.fine.edges_eV)-1),.5)
        r=union_comparison(SED_FIX,self.grid.edges_eV,self.fine.edges_eV,a,b)
        self.assertEqual(r['energy_transmission_max'],0)
        self.assertAlmostEqual(r['photon_absorbed_fraction_a'],-np.expm1(-.5))
    def test_weak_absorption(self):
        a=np.full((1,len(self.grid.edges_eV)-1),1e-9);b=2*a
        r=union_comparison(SED_FIX,self.grid.edges_eV,self.grid.edges_eV,a,b)
        self.assertLess(r['energy_transmission_max'],2e-9);self.assertAlmostEqual(r['energy_absorbed_l1_relative'],.5,places=8)
    def test_clear(self):
        a=np.zeros((2,len(self.grid.edges_eV)-1))
        r=union_comparison(SED_FIX,self.grid.edges_eV,self.grid.edges_eV,a,a)
        self.assertFalse(r['photon_absorbed_supported']);self.assertEqual(r['photon_absorbed_l1_relative'],0)
    def test_local_fs10(self):
        p=self.base;s=p.grid.bin(SED_FIX);st=fixture_state();tau=COL@p.branches.base.sigma_cm2
        c=np.c_[np.arange(1.,4.),np.zeros((3,2))]
        d=local_rates(p,s,st,tau,c,np.zeros(3),library=LIB,batch=1)
        e=local_rates(p,s,st,tau,c,np.zeros(3),library=LIB,batch=3)
        for k in d:np.testing.assert_allclose(d[k],e[k],rtol=1e-12,atol=0)
        self.assertTrue(np.all(d['heat_erg_cm3_s']>0));self.assertTrue(np.all(d['heat_erg_cm3_s']<=d['primary_erg_cm3_s']))
    def test_invalid(self):
        with self.assertRaises(ValueError):source_grid(self.data,LAYOUT,SED_FIX,0)
        with self.assertRaises(ValueError):adaptive_grid(self.data,LAYOUT,SED_FIX,self.grid,-COL)
        with self.assertRaises(ValueError):relative_l1(np.ones(2),np.ones(3))

if __name__=='__main__':unittest.main()
