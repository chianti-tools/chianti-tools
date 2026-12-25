"""Focused advanced transfer integration; no new atomic-physics campaign."""
import os
from pathlib import Path
import unittest
import numpy as np
from numpy.testing import assert_allclose,assert_array_equal
from scipy.special import expn
from chianti_tools.rt import (LeafMesh,LeafIndex,Ray,trace_ray,CellField,EnergyGrid,
    VoigtLine,prepare_advanced_opacity,direct_beam_force,angular_quadrature,solve_scattering_slab)
from chianti_tools.rt.amr_spectral import (FixedIonicState,DopplerLine,AbsorptionTransition,
    C_CM_S,HC_EV_A,SIGMA_NU,H_EV_S)
from chianti_tools.rt.amr_scattering import SIGMA_T
from chianti_tools.rt.state import IonLayout,PlasmaState
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.native import electron_density
ROOT=Path(__file__).resolve().parents[1]
LIB=os.environ.get("CHIANTI_M1295_LIBRARY")

def fixture(n=4,L=1.,grid=None,sign=1):
    m=LeafMesh.uniform([0,0,0],[L,1,1],[n,1,1])
    p=trace_ray(LeafIndex(m),Ray([0 if sign==1 else L,.5,.5],[sign,0,0],L))
    return m,p,grid or EnergyGrid([1,2,4])

def fld(m,g,k,ok=None):
    return CellField(m,np.broadcast_to(k,(m.nleaf,len(g.edges_eV)-1)),ok)

def boundary(order,ng=2,both=False):
    mu,_,_=angular_quadrature(order,"isotropic")
    left=np.broadcast_to((mu>0)[:,None],(order,ng)).astype(float)
    right=np.broadcast_to((mu<0)[:,None],(order,ng)).astype(float) if both else np.zeros_like(left)
    return left,right

def slab(n=16,absorption=0.,electron=0.,resonance=0.,order=8,both=False,**kwargs):
    m,p,g=fixture(n)
    o=prepare_advanced_opacity(p,g,true_absorption=fld(m,g,absorption),
        supplied_electron=fld(m,g,electron),supplied_resonance=fld(m,g,resonance))
    l,r=boundary(order,both=both)
    return solve_scattering_slab(o,left_intensity=l,right_intensity=r,order=order,**kwargs)

class Advanced(unittest.TestCase):
    def test_phase(self):
        for order in (2,4,8,16,32,64):
            for phase in ("isotropic","dipole"):
                mu,w,p=angular_quadrature(order,phase)
                assert_allclose(w@p/2,1,atol=1e-13)
                assert_allclose((w*mu)@p,0,atol=1e-13)
                assert_allclose(p,p.T)
    def test_direct_absorption_force(self):
        m,p,g=fixture()
        o=prepare_advanced_opacity(p,g,true_absorption=fld(m,g,[.1,3.]))
        r=direct_beam_force(o,[2,5])
        expected=np.array([2,5])*(1-np.exp(-np.array([.1,3.])))
        assert_allclose(r["absorbed_erg_s_cm2"].sum(0),expected)
        assert_allclose((r["force_density_dyn_cm3"][0,:,:,0]*p.length_cm[:,None]).sum(0),expected/C_CM_S)
        assert_allclose(r["closure_erg_s_cm2"],0,atol=1e-15)
    def test_direct_three_process_split(self):
        m,p,g=fixture()
        o=prepare_advanced_opacity(p,g,true_absorption=fld(m,g,1.),supplied_electron=fld(m,g,2.),supplied_resonance=fld(m,g,3.))
        r=direct_beam_force(o,[1,1]);f=r["removed_erg_s_cm2"].sum(axis=(1,2))
        assert_allclose(f/f[0],[1,2,3]);assert_allclose(r["faces_erg_s_cm2"][-1],np.exp(-6))
    def test_reverse_force(self):
        m,p,g=fixture(sign=-1)
        o=prepare_advanced_opacity(p,g,true_absorption=fld(m,g,2.))
        assert (direct_beam_force(o,[1,1])["force_density_dyn_cm3"][0,:,:,0]<0).all()
    def test_thick_direct_force(self):
        m,p,g=fixture()
        r=direct_beam_force(prepare_advanced_opacity(p,g,true_absorption=fld(m,g,1000.)),[1,2])
        assert_allclose(r["removed_erg_s_cm2"].sum(axis=(0,1)),[1,2])
        assert_allclose(r["faces_erg_s_cm2"][-1],0,atol=1e-300)
    def test_unknown_group(self):
        m,p,g=fixture()
        o=prepare_advanced_opacity(p,g,true_absorption=fld(m,g,1.,np.array([[False,True]]*m.nleaf)))
        r=direct_beam_force(o,[1,1]);assert_array_equal(r["complete"],[False,True])
        assert np.isnan(r["faces_erg_s_cm2"][:,0]).all()
        l,r=boundary(4);s=solve_scattering_slab(o,left_intensity=l,right_intensity=r,order=4)
        assert_array_equal(s["complete"],[False,True]);assert np.isnan(s["face_intensity"][...,0]).all()
        assert s["missing_length_cm"][0]==1
    def test_slab_absorption_angular(self):
        tau=.8
        for order in (4,8,16,32):
            s=slab(absorption=tau,order=order)
            mu,w=s["mu"],s["weights"];p=mu>0
            assert_allclose(s["face_intensity"][p,-1,0],np.exp(-tau/mu[p]))
            assert_allclose(s["energy_closure_erg_s_cm2"],0,atol=1e-14)
            assert_allclose(s["local_momentum_closure_dyn_cm2"],0,atol=1e-24)
        assert_allclose(s["outgoing_flux_erg_s_cm2"]/np.pi,2*expn(3,tau),rtol=2e-3)
    def test_transparent_emission(self):
        m,p,g=fixture()
        o=prepare_advanced_opacity(p,g)
        l=np.zeros((8,2));s=solve_scattering_slab(o,left_intensity=l,right_intensity=l,emission_power=fld(m,g,4*np.pi),order=8)
        assert_allclose(s["outgoing_flux_erg_s_cm2"],4*np.pi)
        assert_allclose(s["force_density_dyn_cm3"],0)
    def test_equal_boundaries_scattering(self):
        s=slab(electron=3.,resonance=2.,both=True,tolerance=2e-12)
        assert_allclose(s["face_intensity"],1,atol=4e-10)
        assert_allclose(s["flux_erg_s_cm2"],0,atol=1e-10)
        assert_allclose(s["energy_closure_erg_s_cm2"],0,atol=1e-9)
    def test_scattering_conservation(self):
        for e,r in ((2.,0.),(0.,2.),(1.,1.)):
            s=slab(electron=e,resonance=r,tolerance=1e-12)
            assert_allclose(s["outgoing_flux_erg_s_cm2"],s["incoming_flux_erg_s_cm2"],rtol=3e-11)
            assert_allclose(s["absorption_power_erg_s_cm3"],0)
            assert_allclose(s["local_momentum_closure_dyn_cm2"],0,atol=2e-23)
            assert np.all(s["scattering_event_power_erg_s_cm3"].sum(axis=(0,1))>0)
            assert np.all(s["face_intensity"][s["mu"]<0,0]>0)
    def test_mixed_absorption(self):
        s=slab(absorption=.3,electron=.8,resonance=.9,tolerance=1e-12)
        assert np.all(s["outgoing_flux_erg_s_cm2"]<s["incoming_flux_erg_s_cm2"])
        assert_allclose(s["energy_closure_erg_s_cm2"],0,atol=3e-11)
        force=s["force_density_dyn_cm3"][...,0]
        assert_allclose(force[0],.3*s["flux_erg_s_cm2"]/C_CM_S)
        assert_allclose(force[1],.8*s["flux_erg_s_cm2"]/C_CM_S)
        assert_allclose(force[2],.9*s["flux_erg_s_cm2"]/C_CM_S)
    def test_isotropic_two_stream_refinement(self):
        tau=2.;target=1/(1+tau*np.sqrt(3)/2);errors=[]
        for n in (4,8,16,32,64):
            s=slab(n=n,resonance=tau,order=2,tolerance=1e-12)
            tr=s["face_intensity"][1,-1,0];errors.append(abs(tr-target))
        self.assertTrue(np.all(np.diff(errors)<0))
        self.assertLess(errors[-1],6e-5)
    def test_nonconvergence_fail_closed(self):
        with self.assertRaises(RuntimeError):slab(electron=10.,max_iterations=1)
    def test_memory_and_validation(self):
        with self.assertRaises(ValueError):slab(electron=1.,max_bytes=8)
        with self.assertRaises(ValueError):angular_quadrature(3,"isotropic")
        m,p,g=fixture();o=prepare_advanced_opacity(p,g)
        with self.assertRaises(ValueError):solve_scattering_slab(o,left_intensity=np.ones((4,2)),right_intensity=np.zeros((4,2)),order=4)
    def test_thomson_fixed_state_native_parity(self):
        m,p,g=fixture();layout=IonLayout((1,2))
        f=np.tile([.2,.8,.1,.2,.7],(m.nleaf,1))
        pl=PlasmaState(layout,np.full(m.nleaf,1e5),np.arange(1,m.nleaf+1)*1e10,[1.,.1],f)
        state=FixedIonicState(m,pl,m.ids)
        o=prepare_advanced_opacity(p,g,state=state,include_thomson=True)
        ne=electron_density(pl,library=LIB)
        assert_allclose(o.coefficients_cm1[1],np.broadcast_to(ne[p.rows,None]*SIGMA_T,(m.nleaf,2)),rtol=2e-14)
    def test_thomson_scope(self):
        m,p,g=fixture(grid=EnergyGrid([5000,7000]))
        state=FixedIonicState(m,PlasmaState(IonLayout((1,)),[1e4]*m.nleaf,[1.]*m.nleaf,[1.],[[0.,1.]]*m.nleaf),m.ids)
        with self.assertRaises(ValueError):prepare_advanced_opacity(p,g,state=state,include_thomson=True)
    def test_qualified_verner(self):
        m,p,g=fixture(grid=EnergyGrid([14,20,40,100]))
        pl=PlasmaState(IonLayout((1,)),[1e4]*m.nleaf,[1e12]*m.nleaf,[1.],[[.9,.1]]*m.nleaf)
        state=FixedIonicState(m,pl,m.ids);prep=PreparedIonicOpacity(ROOT/"atomic",pl.layout,g,library=LIB)
        o=prepare_advanced_opacity(p,g,state=state,prepared=prep,include_thomson=True)
        assert_allclose(o.coefficients_cm1[0],prep.opacity(pl,backend="native"),rtol=2e-14)
    def test_voigt_gaussian_limit(self):
        m,p,_=fixture();tr=AbsorptionTransition(1215.67,.416,2,6,"manufactured")
        line=DopplerLine(m,tr,np.ones(m.nleaf),np.zeros(m.nleaf),np.full(m.nleaf,1e6),np.zeros((m.nleaf,3)),m.ids)
        e0=HC_EV_A/tr.wavelength_A;b=e0*1e6/C_CM_S
        g=EnergyGrid(e0+np.linspace(-20,20,801)*b)
        a,ok=VoigtLine(line,0.,0.,"zero damping fixture").opacity(p,g)
        ref,rok=line.opacity(p,g);assert_array_equal(ok,rok)
        assert_allclose(a,ref,rtol=2e-14,atol=1e-100)
        v=VoigtLine(line,6e8,.5,"manufactured damping")
        k,_=v.opacity(p,g)
        self.assertGreater(k[0,0],a[0,0])
        o=prepare_advanced_opacity(p,g,lines=[v]);assert_allclose(o.coefficients_cm1[0],k/2);assert_allclose(o.coefficients_cm1[2],k/2)
    def test_voigt_integrated_strength(self):
        m,p,_=fixture();tr=AbsorptionTransition(1215.67,.416,2,6,"manufactured")
        line=DopplerLine(m,tr,np.ones(m.nleaf),np.zeros(m.nleaf),np.full(m.nleaf,1e6),np.zeros((m.nleaf,3)),m.ids)
        e0=HC_EV_A/tr.wavelength_A;b=e0*1e6/C_CM_S
        x=np.r_[-np.geomspace(20,1000,100)[::-1],np.linspace(-20,20,2001),np.geomspace(20,1000,100)[1:]]
        g=EnergyGrid(e0+np.unique(x)*b)
        k,_=VoigtLine(line,6e8,1.,"manufactured damping").opacity(p,g)
        assert_allclose(k[0]@np.diff(g.edges_eV),tr.f_lu*SIGMA_NU*H_EV_S,rtol=2e-5)
    def test_moving_voigt_reject_angular_approximation(self):
        m,p,_=fixture();tr=AbsorptionTransition(1215.67,.416,2,6,"manufactured")
        line=DopplerLine(m,tr,np.ones(m.nleaf),np.zeros(m.nleaf),np.full(m.nleaf,1e6),np.tile([1e6,0,0],(m.nleaf,1)),m.ids)
        e0=HC_EV_A/tr.wavelength_A;b=e0*1e6/C_CM_S
        g=EnergyGrid(e0+np.linspace(-10,10,401)*b)
        o=prepare_advanced_opacity(p,g,lines=[VoigtLine(line,6e8,1.,"fixture")])
        self.assertFalse(o.static_lines)
        l,r=boundary(4,400)
        with self.assertRaises(ValueError):solve_scattering_slab(o,left_intensity=l,right_intensity=r,order=4)
        self.assertTrue(direct_beam_force(o,np.ones(400))["complete"].all())

    def test_native_leaf_order_and_direct_parity(self):
        m=LeafMesh([0,0,0],[2,1,1],[2,1,1],[0]+[1]*8,
            [[0,0,0]]+[[x,y,z] for x in (2,3) for y in (0,1) for z in (0,1)])
        p=trace_ray(LeafIndex(m),Ray([0,.25,.25],[1,0,0],2))
        g=EnergyGrid([1,2]);a=prepare_advanced_opacity(p,g,true_absorption=CellField(m,np.full(m.nleaf,2.)),supplied_electron=CellField(m,np.full(m.nleaf,.5)))
        self.assertEqual(len(p.rows),3)
        d=direct_beam_force(a,[1.])
        assert_allclose(d["faces_erg_s_cm2"][-1],np.exp(-5))
        l,r=boundary(8,1);s=solve_scattering_slab(a,left_intensity=l,right_intensity=r,tolerance=1e-12)
        assert_allclose(s["energy_closure_erg_s_cm2"],0,atol=1e-11)

    def test_unknown_emission_and_vacuum(self):
        m,p,g=fixture()
        o=prepare_advanced_opacity(p,g)
        l,r=boundary(4)
        s=solve_scattering_slab(o,left_intensity=l,right_intensity=r,order=4,
                emission_power=fld(m,g,1.,np.array([[True,False]]*m.nleaf)))
        assert_array_equal(s["complete"],[True,False])
        q=trace_ray(LeafIndex(m),Ray([0,2,2],[1,0,0],1))
        z=prepare_advanced_opacity(q,g)
        s=solve_scattering_slab(z,left_intensity=l,right_intensity=r,order=4)
        assert_allclose(s["outgoing_flux_erg_s_cm2"],s["incoming_flux_erg_s_cm2"])
        self.assertEqual(s["force_density_dyn_cm3"].shape,(3,0,2,3))
