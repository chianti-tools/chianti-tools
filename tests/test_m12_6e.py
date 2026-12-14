"""New radial energy integration tests; no predecessor replay."""
import unittest
import tempfile
from pathlib import Path
from types import MappingProxyType
import numpy as np
from chianti_tools.rt.radial_energy import PreparedRadialEnergy, _prepare_detailed
from chianti_tools.rt.energy import EnergyGrid, GroupedSED
from chianti_tools.rt.state import PlasmaState,IonLayout
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.spectral import PhotoCrossSections
from chianti_tools.rt.sed import EV_ERG, SED
from chianti_tools.rt.auger import AugerProbabilities
from chianti_tools.rt.fluorescence import FluorescenceYields
from chianti_tools.rt.relaxation import IonizationPotentials
from chianti_tools.rt.fs10 import FS10Deposition

ROOT=Path(__file__).resolve().parents[1]
ATOMIC=ROOT/"atomic"

def prepare(z=(1,2),mode="primary",model="subshell",grid=None):
    return PreparedRadialEnergy(ATOMIC,IonLayout(z),grid or EnergyGrid.logarithmic(10,1000,30),mode=mode,model=model)

def source(p,zero=False):
    e=p.grid.edges_eV;q=np.full(len(e)-1,0. if zero else 1e45)
    return GroupedSED(p.grid,q*(.25*e[:-1]+.75*e[1:])*EV_ERG,q)

def state(p,nh,f,a=(1,.1)):
    return PlasmaState(p.opacity.layout,np.full(len(nh),1e4),nh,a,f)

def fixture_detailed(p):
    """Manufactured IP fixture only, never accepted atomic provenance."""
    data=PhotoCrossSections(ATOMIC)
    ip=object.__new__(IonizationPotentials)
    ip.values_eV=MappingProxyType({(z,q):min(v[0] for _,_,v in data._partial[z,q])*.99
                   for z in p.opacity.layout.atomic_numbers for q in range(z)})
    ip.sha256="manufactured-not-qualified"
    p.bands=_prepare_detailed(data,AugerProbabilities(ATOMIC/"auger/table2"),
                      FluorescenceYields(ATOMIC/"auger/table3"),ip,p.opacity,
                      FS10Deposition(ATOMIC/"sec"),None)
    p.mode="detailed";p.provenance+= (("chianti.ip","manufactured-not-qualified"),)
    return p

class TestRadialEnergy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p=prepare();cls.f=prepare(mode="fs10")
        cls.g=SphericalShellGrid([0,1e18,2e18,3e18])
        cls.s=state(cls.p,[0,2,50],[[1,0,1,0,0],[.8,.2,.3,.4,.3],[.3,.7,.1,.2,.7]])
        cls.q=source(cls.p)

    def test_actual_group_energy_not_midpoint(self):
        p=prepare((1,),grid=EnergyGrid([20.,30.]))
        g=SphericalShellGrid([0,1e18]);s=state(p,[1],[[1,0]],(1,))
        q=GroupedSED(p.grid,[27*EV_ERG*1e45],[1e45])
        r=p.evaluate(g,s,q)
        self.assertAlmostEqual(r.absorbed_species_erg_s[0,0]/(r.primary.absorbed_photon_rate_s[0,0]*EV_ERG),27,places=12)

    def test_hydrogen_analytic_threshold(self):
        p=prepare((1,),grid=EnergyGrid([20.,30.]))
        r=p.evaluate(SphericalShellGrid([0,1e18]),state(p,[1],[[1,0]],(1,)),source(p))
        threshold=PhotoCrossSections(ATOMIC)._partial[1,0][0][2][0]
        np.testing.assert_allclose(r.binding_species_erg_s[0,0],r.primary.absorbed_photon_rate_s[0,0]*threshold*EV_ERG,rtol=1e-12)

    def test_energy_species_sum(self):
        r=self.p.evaluate(self.g,self.s,self.q)
        np.testing.assert_allclose(r.absorbed_species_erg_s.sum(axis=1),r.absorbed_group_erg_s.sum(axis=1),rtol=1e-12,atol=0)
        np.testing.assert_allclose(r.primary_kinetic_species_erg_s+r.binding_species_erg_s,r.absorbed_species_erg_s,rtol=1e-12,atol=0)

    def test_vacuum(self):
        r=self.p.evaluate(self.g,self.s,self.q)
        np.testing.assert_array_equal(r.face_energy_erg_s[0],r.face_energy_erg_s[1])
        self.assertFalse(r.absorbed_species_erg_s[0].any())

    def test_dark(self):
        r=self.f.evaluate(self.g,self.s,source(self.f,True))
        for k in ("absorbed_species_erg_s","heat_erg_s","secondary_ionization_erg_s","unresolved_electron_erg_s"):
            self.assertFalse(getattr(r,k).any())

    def test_primary_unresolved(self):
        r=self.p.evaluate(self.g,self.s,self.q)
        np.testing.assert_allclose(r.unresolved_electron_erg_s,r.primary_kinetic_species_erg_s.sum(axis=1))
        np.testing.assert_allclose(r.signed_relaxation_remainder_erg_s,r.binding_species_erg_s.sum(axis=1))
        self.assertFalse(r.heat_erg_s.any())

    def test_fs10_partition(self):
        r=self.f.evaluate(self.g,self.s,source(self.f))
        np.testing.assert_allclose(r.heat_erg_s+r.secondary_ionization_erg_s.sum(axis=1)+r.excitation_erg_s+r.unresolved_electron_erg_s,r.primary_kinetic_species_erg_s.sum(axis=1),rtol=1e-10,atol=0)
        self.assertGreater(r.heat_erg_s.sum(),0)
        self.assertTrue(np.all(r.lya_erg_s<=r.excitation_erg_s*(1+1e-10)))

    def test_fs10_target_suppression(self):
        r=self.f.evaluate(SphericalShellGrid([1e18,2e18]),state(self.f,[1],[[0,1,1,0,0]]),source(self.f))
        self.assertEqual(r.secondary_ionization_erg_s[0,0],0)

    def test_hybrid(self):
        p=prepare(model="hybrid")
        r=p.evaluate(self.g,self.s,source(p))
        self.assertLess(np.max(abs(r.global_energy_relative_closure)),1e-12)

    def test_batch_parity(self):
        q=source(self.f);a=self.f.evaluate(self.g,self.s,q,batch_cells=1);b=self.f.evaluate(self.g,self.s,q,batch_cells=3)
        for k in ("heat_erg_s","secondary_ionization_erg_s","unresolved_electron_erg_s"):
            np.testing.assert_allclose(getattr(a,k),getattr(b,k),rtol=1e-10,atol=0)

    def test_native_numpy(self):
        a=self.p.evaluate(self.g,self.s,self.q);b=self.p.evaluate(self.g,self.s,self.q,backend="numpy")
        np.testing.assert_allclose(a.absorbed_species_erg_s,b.absorbed_species_erg_s,rtol=1e-12,atol=0)

    def test_source_sed_integral(self):
        sed=SED([10.,1000.],[1e38,1e35])
        q=self.p.grid.bin(sed)
        self.assertAlmostEqual(q.luminosity_erg_s.sum()/sed.ionizing_luminosity(10,1000),1.,places=12)
        r=self.p.evaluate(self.g,self.s,q)
        np.testing.assert_array_equal(r.face_energy_erg_s[0],q.luminosity_erg_s)

    def test_thick_uncapped(self):
        p=prepare((1,),grid=EnergyGrid([20.,21.]))
        q=source(p);r=p.evaluate(SphericalShellGrid([0,1e18]),state(p,[1e9],[[1,0]],(1,)),q)
        np.testing.assert_array_equal(r.absorbed_group_erg_s[0],q.luminosity_erg_s)
        self.assertFalse(r.escaped_energy_erg_s.any())

    def test_transparent_below_threshold(self):
        p=prepare((1,),grid=EnergyGrid([1.,10.]))
        q=source(p);r=p.evaluate(SphericalShellGrid([0,1e18]),state(p,[1],[[1,0]],(1,)),q)
        np.testing.assert_array_equal(r.escaped_energy_erg_s,q.luminosity_erg_s)
        self.assertFalse(r.absorbed_species_erg_s.any())

    def test_readonly(self):
        r=self.p.evaluate(self.g,self.s,self.q)
        for k in ("face_energy_erg_s","absorbed_species_erg_s","heat_erg_s","shell_energy_relative_closure","global_energy_relative_closure"):
            self.assertFalse(getattr(r,k).flags.writeable)

    def test_invalid_modes(self):
        with self.assertRaises(ValueError):prepare(mode="bad")
        with self.assertRaises(ValueError):prepare(mode="fs10",model="hybrid")
        with self.assertRaises(ValueError):prepare(mode="detailed")

    def test_batch_validation(self):
        for b in (0,257,True,1.5):
            with self.assertRaises(ValueError):self.p.evaluate(self.g,self.s,self.q,batch_cells=b)

    def test_bad_ip_identity(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);(root/"ip").mkdir();(root/"VERSION").write_text("11.0.2")
            (root/"ip/chianti.ip").write_text("1 1 109678.77\n-1\n")
            with self.assertRaises(ValueError):PreparedRadialEnergy(ATOMIC,IonLayout((1,)),EnergyGrid([20.,21.]),mode="detailed",chianti_root=root)

    def test_detailed_manufactured_adapter(self):
        p=fixture_detailed(prepare((1,2,6),mode="fs10"))
        s=state(p,[1],[[.9,.1,.9,.1,0,1,0,0,0,0,0,0]],(1,.1,1e-3))
        r=p.evaluate(SphericalShellGrid([1e18,2e18]),s,source(p))
        self.assertGreater(r.ionic_potential_erg_s[0],0)
        self.assertLess(np.max(abs(r.shell_energy_relative_closure)),1e-10)

if __name__=="__main__":unittest.main()
