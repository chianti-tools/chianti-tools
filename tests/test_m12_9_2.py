"""Focused integration only; existing atomic providers are not requalified."""
import os
from pathlib import Path
import tempfile
import unittest
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from chianti_tools.rt.amr_geometry import LeafMesh,LeafIndex
from chianti_tools.rt.amr_rays import Ray,trace_ray
from chianti_tools.rt.amr_spectral import (FixedIonicState,AbsorptionTransition,DopplerLine,
    direct_spectrum,source_to_target,HC_EV_A,H_EV_S,SIGMA_NU,C_CM_S)
from chianti_tools.rt.energy import EnergyGrid,GroupedSED
from chianti_tools.rt.sed import SED,EV_ERG
from chianti_tools.rt.state import IonLayout,PlasmaState
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.radial_transport import SphericalShellGrid,transport_photons
from chianti_tools.rt.spectral import PhotoCrossSections

ROOT=Path(__file__).resolve().parents[1]
LIB=os.environ.get('CHIANTI_M1292_LIBRARY')
ATOMIC=ROOT/'atomic'


def setup(mesh,nh=1.,f0=1.,supported=None):
    n=mesh.nleaf
    nh=np.broadcast_to(nh,(n,))
    f=np.broadcast_to(f0,(n,))
    s=PlasmaState(IonLayout((1,)),np.full(n,1e4),nh,[1.],np.c_[f,1-f])
    return FixedIonicState(mesh,s,mesh.ids,supported)


def meshpath(n=2,L=1e18):
    m=LeafMesh.uniform([0,0,0],[L,1,1],[n,1,1])
    return m,trace_ray(LeafIndex(m),Ray([0,.5,.5],[1,0,0],L))


def prepare(grid=None,layout=None):
    return PreparedIonicOpacity(ATOMIC,layout or IonLayout((1,)),
        grid or EnergyGrid.logarithmic(10,200,40),align_thresholds=True,library=LIB)


def source(p):
    return p.grid.bin(SED.powerlaw(p.grid.edges_eV[0],p.grid.edges_eV[-1],-1.3,luminosity_erg_s=1e38))


class Continuum(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p=prepare()
        cls.src=source(cls.p)

    def test_threshold_align_and_moments(self):
        p=self.p
        for edge in PhotoCrossSections(ATOMIC).thresholds(p.layout):
            if p.grid.edges_eV[0]<edge<p.grid.edges_eV[-1]:
                self.assertIn(edge,p.grid.edges_eV)
        self.assertAlmostEqual(self.src.luminosity_erg_s.sum()/1e38,1,places=12)

    def test_hydrogen_slab(self):
        m,path=meshpath();s=setup(m)
        result=direct_spectrum(path,s,self.p,self.src)
        tau=self.p.sigma_cm2[0]*1e18
        assert_allclose(result.total_tau,tau,rtol=1e-14)
        assert_allclose(result.escaped_photon_s,self.src.photon_rate_s*np.exp(-tau),rtol=2e-14)
        assert_allclose(result.escaped_energy_erg_s,self.src.luminosity_erg_s*np.exp(-tau),rtol=2e-14)

    def test_energy_photon_closure(self):
        m,path=meshpath(n=8);r=direct_spectrum(path,setup(m,nh=np.arange(8)+1),self.p,self.src)
        assert_allclose(r.photon_closure,0,atol=2e-14)
        assert_allclose(r.energy_closure,0,atol=2e-14)
        assert_allclose(r.absorbed_energy_erg_s.sum(axis=0)+r.escaped_energy_erg_s,self.src.luminosity_erg_s,rtol=2e-14)

    def test_bare_charge_and_vacuum(self):
        m,path=meshpath()
        for s in [setup(m,nh=0),setup(m,f0=0)]:
            r=direct_spectrum(path,s,self.p,self.src)
            assert_array_equal(r.total_tau,0)
            assert_array_equal(r.escaped_photon_s,self.src.photon_rate_s)

    def test_zero_ray_hits(self):
        m,path=meshpath()
        path=trace_ray(LeafIndex(m),Ray([0,2,.5],[1,0,0],1e18))
        r=direct_spectrum(path,setup(m,supported=[False,False]),self.p,self.src)
        self.assertEqual(len(r.path.rows),0)
        assert_array_equal(r.escaped_energy_erg_s,self.src.luminosity_erg_s)

    def test_unknown_not_zero(self):
        m,path=meshpath();r=direct_spectrum(path,setup(m,supported=[True,False]),self.p,self.src)
        self.assertTrue(np.isnan(r.total_tau).all())
        self.assertTrue(np.isnan(r.escaped_photon_s).all())
        assert_allclose(r.known_bf_tau,self.p.sigma_cm2[0]*5e17)
        assert_array_equal(r.missing_length_cm,5e17)

    def test_native_numpy_parity_new_path(self):
        m,path=meshpath(n=4);s=setup(m,nh=[.1,1,2,4],f0=[.1,.25,.5,1])
        a=direct_spectrum(path,s,self.p,self.src)
        b=direct_spectrum(path,s,self.p,self.src,backend='native')
        assert_allclose(a.total_tau,b.total_tau,rtol=2e-14)
        assert_allclose(a.escaped_energy_erg_s,b.escaped_energy_erg_s,rtol=2e-14)

    def test_radial_existing_transport_parity(self):
        m,path=meshpath(n=4);s=setup(m,[1,2,3,4])
        result=direct_spectrum(path,s,self.p,self.src)
        k=self.p.opacity(s.plasma,backend='numpy')
        ref=transport_photons(SphericalShellGrid(np.linspace(0,1e18,5)),k,self.src.photon_rate_s)
        assert_allclose(result.face_photon_s,ref.face_photon_rate_s,rtol=2e-14)
        assert_allclose(result.absorbed_photon_s,ref.absorbed_photon_rate_s,rtol=2e-14)

    def test_radial_energy_parity(self):
        m,path=meshpath(n=4);s=setup(m,[1,2,3,4])
        result=direct_spectrum(path,s,self.p,self.src)
        ref=transport_photons(SphericalShellGrid(np.linspace(0,1e18,5)),self.p.opacity(s.plasma,backend='numpy'),self.src.luminosity_erg_s)
        assert_allclose(result.face_energy_erg_s,ref.face_photon_rate_s,rtol=2e-14)

    def test_refinement_invariance(self):
        values=[]
        for n in [1,2,16]:
            m,path=meshpath(n);values.append(direct_spectrum(path,setup(m),self.p,self.src).escaped_energy_erg_s)
        assert_allclose(values,[values[0]]*3,rtol=3e-14)

    def test_adaptive_uniform_invariance(self):
        # root 2x1x1: refine left octant block, keep right coarse.
        L=1e18
        indices=np.array([[i,j,k] for i in range(2) for j in range(2) for k in range(2)]+[[1,0,0]])
        m=LeafMesh([0,0,0],[L,1,1],[2,1,1],[1]*8+[0],indices)
        path=trace_ray(LeafIndex(m),Ray([0,.25,.25],[1,0,0],L))
        r=direct_spectrum(path,setup(m),self.p,self.src)
        u,p=meshpath(4,L)
        assert_allclose(r.escaped_photon_s,direct_spectrum(p,setup(u),self.p,self.src).escaped_photon_s,rtol=2e-14)

    def test_fraction_dilution(self):
        m,path=meshpath();s=setup(m)
        a,q,e=source_to_target(LeafIndex(m),[0,.5,.5],[1e18,.5,.5],s,self.p,self.src)
        b,q2,e2=source_to_target(LeafIndex(m),[0,.5,.5],[1e18,.5,.5],s,self.p,self.src,beam_fraction=.02)
        assert_allclose(q,a.escaped_photon_s/(4*np.pi*1e36),rtol=2e-14)
        assert_allclose(q,q2,rtol=2e-14);assert_allclose(e,e2,rtol=2e-14)
        assert_allclose(b.escaped_photon_s,a.escaped_photon_s*.02,rtol=2e-14)

    def test_mesh_ids_and_grid_mismatch(self):
        m,path=meshpath();s=setup(m)
        with self.assertRaises(ValueError):FixedIonicState(m,s.plasma,m.ids[::-1])
        other=prepare(EnergyGrid.logarithmic(10,200,42))
        with self.assertRaises(ValueError):direct_spectrum(path,s,other,self.src)
        u,_=meshpath()
        with self.assertRaises(ValueError):direct_spectrum(path,setup(u),self.p,self.src)

    def test_invalid_source_geometry(self):
        m,path=meshpath()
        with self.assertRaises(ValueError):source_to_target(LeafIndex(m),[0,0,0],[0,0,0],setup(m),self.p,self.src)
        with self.assertRaises(ValueError):direct_spectrum(path,setup(m),self.p,self.src,beam_fraction=0)

    def test_thick_and_thin(self):
        m,path=meshpath()
        for nh in [1e-10,1e6]:
            r=direct_spectrum(path,setup(m,nh),self.p,self.src)
            self.assertTrue(np.isfinite(r.escaped_energy_erg_s).all())
            assert_allclose(r.energy_closure,0,atol=2e-14)

    def test_multi_element_contraction(self):
        layout=IonLayout((1,2,8,26))
        p=prepare(EnergyGrid.logarithmic(10,10000,60),layout)
        m,path=meshpath()
        f=np.zeros((2,layout.nstages))
        for z in layout.atomic_numbers:
            f[:,layout.stage_index(z,z-1)]=1
        a=np.array([1.,.1,4e-4,3e-5])
        s=FixedIonicState(m,PlasmaState(layout,[1e6,1e6],[1,2],a,f),m.ids)
        r=direct_spectrum(path,s,p,source(p))
        expected=sum(x*p.sigma_cm2[layout.stage_index(z,z-1)] for z,x in zip(layout.atomic_numbers,a))*1.5e18
        assert_allclose(r.total_tau,expected,rtol=2e-14)

    def test_finite_band_convergence(self):
        # Independent pointwise monochromatic quadrature using same accepted atomic provider.
        data=PhotoCrossSections(ATOMIC);e=np.geomspace(14,200,20001)
        sed=SED.powerlaw(14,200,-1.3,luminosity_erg_s=1e38)
        sig,_=data.evaluate(1,0,e,library=LIB)
        ref=np.trapezoid(sed.evaluate(e)*np.exp(-1e18*sig),e)
        errors=[]
        m,path=meshpath()
        for n in [16,64,256]:
            p=prepare(EnergyGrid.logarithmic(14,200,n))
            r=direct_spectrum(path,setup(m),p,p.grid.bin(sed))
            errors.append(abs(r.escaped_energy_erg_s.sum()/ref-1))
        self.assertLess(errors[-1],errors[0]/10)
        self.assertLess(errors[-1],1e-4)

    def test_state_not_mutated(self):
        m,path=meshpath();s=setup(m)
        before=s.plasma.fractions.copy()
        direct_spectrum(path,s,self.p,self.src)
        assert_array_equal(s.plasma.fractions,before)


class Lines(unittest.TestCase):
    def setUp(self):
        self.m,self.path=meshpath(L=1e15)
        self.s=setup(self.m,nh=1.)
        self.t=AbsorptionTransition(1215.67,.4164,2,6,'manufactured Ly-alpha-like fixture')
        self.e0=HC_EV_A/self.t.wavelength_A

    def line(self,n=1e-5,up=0.,v=0.,support=None,b=1e6):
        return DopplerLine(self.m,self.t,np.full(2,n),np.full(2,up),
                           np.full(2,b),np.tile([v,0,0],(2,1)),self.m.ids,support)

    def runline(self,line,samples=8):
        g=line.refine_grid(self.path,EnergyGrid.logarithmic(self.e0*.99,self.e0*1.01,8),samples_per_width=samples)
        p=prepare(g)
        return direct_spectrum(self.path,self.s,p,source(p),lines=[line])

    def test_thin_equivalent_width(self):
        n=1e-5;line=self.line(n)
        r=self.runline(line,32)
        expected=n*1e15*self.t.f_lu*SIGMA_NU*H_EV_S
        self.assertLess(abs(r.continuum_relative_ew_eV/expected-1),.01)
        self.assertGreater(r.continuum_relative_ew_eV,0)

    def test_stimulated_emission(self):
        a=self.runline(self.line(n=1e-5))
        b=self.runline(self.line(n=1e-5,up=1.5e-5))
        assert_allclose(b.known_bb_tau,a.known_bb_tau*.5,rtol=2e-14)

    def test_noninverted_required(self):
        with self.assertRaises(ValueError):self.line(n=1e-5,up=4e-5)

    def test_positive_velocity_blueshift(self):
        v=3e7;r=self.runline(self.line(v=v))
        e=np.sqrt(r.energy_edges_eV[:-1]*r.energy_edges_eV[1:])
        self.assertLess(abs(e[r.known_bb_tau.argmax()]-self.e0*(1+v/C_CM_S)),self.e0*1e6/C_CM_S/4)

    def test_reverse_direction(self):
        line=self.line(v=3e7)
        p=trace_ray(LeafIndex(self.m),Ray([1e15,.5,.5],[-1,0,0],1e15))
        grid=line.refine_grid(p,EnergyGrid.logarithmic(self.e0*.995,self.e0*1.005,10))
        k,_=line.opacity(p,grid)
        e=np.sqrt(grid.edges_eV[:-1]*grid.edges_eV[1:])
        self.assertLess(e[k[0].argmax()],self.e0)

    def test_unknown_line(self):
        r=self.runline(self.line(support=np.array([True,False])))
        self.assertTrue(np.isnan(r.total_tau).all())
        self.assertTrue(np.isnan(r.continuum_relative_ew_eV))
        self.assertTrue(np.any(r.known_bb_tau>0))

    def test_unresolved_core_rejected(self):
        p=prepare(EnergyGrid.logarithmic(self.e0*.99,self.e0*1.01,4))
        with self.assertRaisesRegex(ValueError,'unresolved'):
            direct_spectrum(self.path,self.s,p,source(p),lines=[self.line()])

    def test_line_width_convergence(self):
        # Saturated Gaussian line; compare equivalent width against dense independent quadrature.
        n=.1; line=self.line(n)
        width=self.e0*1e6/C_CM_S
        x=np.linspace(-8.,8.,200001)
        tau=n*1e15*self.t.f_lu*SIGMA_NU*H_EV_S/(np.sqrt(np.pi)*width)*np.exp(-x*x)
        ref=np.trapezoid(-np.expm1(-tau),x)*width
        r=self.runline(line,32)
        self.assertLess(abs(r.continuum_relative_ew_eV/ref-1),2e-4)

    def test_relativistic_line_rejected(self):
        with self.assertRaises(ValueError):self.line(v=.02*C_CM_S)

    def test_duplicate_line(self):
        line=self.line();g=line.refine_grid(self.path,EnergyGrid.logarithmic(self.e0*.99,self.e0*1.01,8))
        p=prepare(g)
        with self.assertRaises(ValueError):direct_spectrum(self.path,self.s,p,source(p),lines=[line,line])

    def test_line_missing_identity(self):
        with tempfile.TemporaryDirectory() as td:
            path=Path(td)/'h/h_1';path.mkdir(parents=True)
            (path/'h_1.elvlc').write_text('invalid')
            (path/'h_1.wgfa').write_text('invalid')
            with self.assertRaisesRegex(ValueError,'unqualified'):
                AbsorptionTransition.from_accepted_chianti(td,1,0,1,2)

    def test_level_budget(self):
        t=AbsorptionTransition(1215.67,.4164,2,6,'fixture',1,0,1,2)
        line=DopplerLine(self.m,t,[2,2],[0,0],[1e6,1e6],np.zeros((2,3)),self.m.ids)
        p=prepare(line.refine_grid(self.path,EnergyGrid.logarithmic(10,11,4)))
        with self.assertRaisesRegex(ValueError,'exceed'):
            direct_spectrum(self.path,self.s,p,source(p),lines=[line])

if __name__=='__main__':
    unittest.main()
