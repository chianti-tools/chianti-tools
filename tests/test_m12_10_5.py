"""Focused moving-gas direct Voigt integration, independent continuous checks."""
import os
from pathlib import Path
import numpy as np
import unittest
from numpy.testing import assert_allclose
from scipy.special import wofz
from scipy.integrate import quad
from chianti_tools.rt import LeafMesh,LeafIndex,Ray,trace_ray,EnergyGrid
from chianti_tools.rt.amr_spectral import (FixedIonicState,AbsorptionTransition,
    HC_EV_A,C_CM_S,SIGMA_NU,H_EV_S)
from chianti_tools.rt.state import IonLayout,PlasmaState
from chianti_tools.rt.sed import SED
from chianti_tools.rt.moving_absorption import (thermal_width,population_line,
    ground_state_line,refined_grid,direct_voigt_spectrum,formal_path)
ROOT=Path(__file__).resolve().parents[1]
ATOMIC=ROOT/'atomic'
LIB=os.environ.get('CHIANTI_M12105_LIBRARY')
L=1e15
TR=AbsorptionTransition(1215.67,.416,2,6,'manufactured slab fixture',1,0,1,2)

def fixture(N=1e10,vel=(0.,0.),turb=0.,gamma=6.265e8,sign=1,transition=TR,
            mixed=False,frac=(1.,0.),support=None):
    if mixed:
        m=LeafMesh([0,0,0],[L,1,1],[2,1,1],[0]+[1]*8,
            [[0,0,0]]+[[x,y,z] for x in (2,3) for y in (0,1) for z in (0,1)])
        vv=np.r_[vel[0],np.full(8,vel[1])]
    else:
        m=LeafMesh.uniform([0,0,0],[L,1,1],[2,1,1]);vv=np.asarray(vel)
    p=trace_ray(LeafIndex(m),Ray([0 if sign==1 else L,.25,.25],[sign,0,0],L))
    pl=PlasmaState(IonLayout((1,)),np.full(m.nleaf,1e4),np.full(m.nleaf,N/L),
                   [1.],np.tile([1.,0.],(m.nleaf,1)))
    state=FixedIonicState(m,pl,m.ids)
    v=np.c_[vv,np.zeros((m.nleaf,2))]
    line=population_line(state,transition,gamma,'fixture damping',v,*frac,turbulent_b_cm_s=turb,supported=support)
    e0=HC_EV_A/transition.wavelength_A;b=e0*thermal_width(1e4,1.00784,turb)/C_CM_S
    g=EnergyGrid(e0+np.linspace(-300,300,65)*b)
    sed=SED.powerlaw(g.edges_eV[0]*.99,g.edges_eV[-1]*1.01,-1.)
    return p,state,line,g,sed

def solve(f,s=16,atomic=ATOMIC,library=LIB):
    p,state,line,g,sed=f
    return direct_voigt_spectrum(p,state,atomic,sed,refined_grid(p,g,[line],samples_per_width=s),[line],library=library)

def reference(f):
    p,st,v,g,sed=f
    ok,c,b,n=v.line._profile(p)
    e0=HC_EV_A/v.line.transition.wavelength_A;scale=b[0]
    a=H_EV_S*v.damping_s/(4*np.pi*b)
    norm=n*p.length_cm*v.line.transition.f_lu*SIGMA_NU*H_EV_S/(np.sqrt(np.pi)*b)
    def deficit(x):
        tau=np.sum(norm*wofz((e0+x*scale-c)/b+1j*a).real)
        return -np.expm1(-tau)
    lo,hi=(g.edges_eV[[0,-1]]-e0)/scale
    pts=np.unique(np.r_[lo,hi,((c[:,None]-e0)/scale+np.arange(-12,13)).ravel()])
    pts=pts[(pts>=lo)&(pts<=hi)]
    return sum(quad(deficit,x,y,epsabs=1e-12,epsrel=1e-10)[0] for x,y in zip(pts[:-1],pts[1:]))*scale

class MovingAbsorption(unittest.TestCase):
    def test_thermal_turbulence(self):
        assert_allclose(thermal_width(1e4,1.00784,3e6)**2,thermal_width(1e4,1.00784)**2+9e12)
        with self.assertRaises(ValueError):thermal_width(-1,1)
        with self.assertRaises(ValueError):thermal_width(1e4,1,-1)

    def test_thin_integrated_strength(self):
        f=fixture(N=1e9,gamma=0);r=solve(f)
        target=1e9*TR.f_lu*SIGMA_NU*H_EV_S
        assert_allclose(r['known_bb_tau']@np.diff(r['energy_edges_eV']),target,rtol=2e-5)
        assert_allclose(r['ew_eV'],target,rtol=1e-4)

    def test_continuous_curve_of_growth(self):
        for N,vel in [(1e15,(0.,0.)),(1e20,(0.,0.)),(1e17,(-4e6,7e6))]:
            f=fixture(N=N,vel=vel);r=solve(f,32)
            assert_allclose(r['ew_eV'],reference(f),rtol=2e-3)
            assert r['continuum_relative_transmission'].min()<.01
            assert r['ew_A']>0

    def test_moving_reversal(self):
        f=fixture(1e10,(5e6,5e6),gamma=0.);r=solve(f);rev=solve(fixture(1e10,(5e6,5e6),gamma=0.,sign=-1))
        e0=HC_EV_A/TR.wavelength_A
        for result,sign in ((r,1),(rev,-1)):
            e=result['energy_edges_eV'];mid=np.sqrt(e[:-1]*e[1:]);w=result['known_bb_tau']*np.diff(e)
            assert_allclose((w@mid/w.sum()/e0-1)*C_CM_S,sign*5e6,rtol=2e-4)

    def test_amr_split_invariance(self):
        a=solve(fixture(1e16,(-4e6,7e6)),16)
        b=solve(fixture(1e16,(-4e6,7e6),mixed=True),16)
        assert_allclose(a['energy_edges_eV'],b['energy_edges_eV'],rtol=0,atol=0)
        assert_allclose(a['known_bb_tau'],b['known_bb_tau'],rtol=1e-13)

    def test_both_opacity_and_conservation(self):
        t=AbsorptionTransition(200,.2,2,4,'manufactured EUV line',1,0,1,2)
        r=solve(fixture(1e19,(-3e6,4e6),transition=t))
        assert r['known_bf_tau'].min()>0 and r['known_bb_tau'].max()>1
        for name in ('energy','photon'):
            assert_allclose(r['transmitted_'+name],r['incident_'+name]*np.exp(-r['known_bf_tau']-r['known_bb_tau']),rtol=2e-13)
            assert_allclose(r['transmitted_'+name]+r['removed_'+name],r['incident_'+name],rtol=2e-13)
            assert np.max(abs(r[name+'_closure']))<2e-12

    def test_unknown_and_no_silent_zero(self):
        r=solve(fixture(1e16,(0,4e8)))
        assert r['continuum_complete'] and not r['complete']
        assert r['missing_line_length_cm']==L/2 and np.isnan(r['ew_A'])
        assert np.isnan(r['transmitted_energy']).all()

    def test_population_validation(self):
        with self.assertRaises(ValueError):fixture(frac=(.8,.3))
        with self.assertRaises(ValueError):fixture(frac=(0.,.2))
        r=solve(fixture(frac=(.5,.3)))
        a=solve(fixture(frac=(.4,0.)))
        assert_allclose(r['known_bb_tau'],a['known_bb_tau'])

    def test_natural_wings_and_refinement(self):
        f=fixture(1e20);coarse=solve(f,4);fine=solve(f,32);ref=reference(f)
        assert abs(fine['ew_eV']-ref)<abs(coarse['ew_eV']-ref)
        assert abs(fine['ew_eV']/ref-1)<.002
        assert fine['known_bb_tau'][0]>0
        p,_,line,g,_=f
        with self.assertRaises(ValueError):refined_grid(p,g,[line],max_edges=100)

    def test_formal_emission(self):
        t=np.array([[0.,.2,1000.],[.7,.3,.0]])
        i=np.array([2.,3.,4.]);j=np.array([[1.,2.,3.],[4.,5.,6.]])
        r,loss,cl=formal_path(t,i,j)
        expected=i.copy()
        for a,e in zip(t,j):
            expected=expected*np.exp(-a)+e*np.divide(-np.expm1(-a),a,out=np.ones_like(a),where=a>0)
        assert_allclose(r,expected);assert_allclose(r+loss,i+j.sum(0));assert_allclose(cl,0,atol=1e-14)

    def test_duplicate_and_unresolved(self):
        p,state,line,g,sed=fixture()
        with self.assertRaises(ValueError):direct_voigt_spectrum(p,state,ATOMIC,sed,g,[line])
        gg=refined_grid(p,g,[line])
        with self.assertRaisesRegex(ValueError,'duplicate'):direct_voigt_spectrum(p,state,ATOMIC,sed,gg,[line,line])
