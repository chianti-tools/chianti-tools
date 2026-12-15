"""New coupled branch/secondary tests (manufactured IP where explicitly labeled)."""
import unittest
from pathlib import Path
from types import MappingProxyType
import numpy as np
from chianti_tools.rt.radial_branches import PreparedBranchRadial,solve_branch_radial
from chianti_tools.rt.radial_energy import PreparedRadialEnergy,_prepare_detailed
from chianti_tools.rt.energy import EnergyGrid,GroupedSED
from chianti_tools.rt.state import IonLayout,RadiationField
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.spectral import PhotoCrossSections
from chianti_tools.rt.auger import AugerProbabilities
from chianti_tools.rt.fluorescence import FluorescenceYields
from chianti_tools.rt.relaxation import IonizationPotentials
from chianti_tools.rt.fs10 import FS10Deposition,ION_EV
from chianti_tools.rt.electron_rates import ElectronRateTable
from chianti_tools.rt.legacy_rates import LegacyElectronRates
from chianti_tools.rt.coupled import solve_coupled_equilibrium
from chianti_tools.rt.sed import EV_ERG

ROOT=Path(__file__).resolve().parents[1]; ATOMIC=ROOT/'atomic'
def prepare(z=(1,2,6),mode='fs10',library=None,chianti_root=None):
    layout=IonLayout(z);grid=EnergyGrid.logarithmic(100,2000,10)
    if mode=='detailed' and chianti_root is None:
        # Manufactured IP only; this is a new integration fixture, not a
        # replacement for the frozen qualified CHIANTI data.
        p=PreparedRadialEnergy(ATOMIC,layout,grid,mode='fs10',library=library)
        data=PhotoCrossSections(ATOMIC);ip=object.__new__(IonizationPotentials)
        ip.values_eV=MappingProxyType({(z,q):min(v[0] for _,_,v in data._partial[z,q])*.99
                          for z in layout.atomic_numbers for q in range(z)})
        ip.sha256='manufactured-not-qualified'
        p.bands=_prepare_detailed(data,AugerProbabilities(ATOMIC/'auger/table2'),
                 FluorescenceYields(ATOMIC/'auger/table3'),ip,p.opacity,FS10Deposition(ATOMIC/'sec'),library)
        p.mode='detailed';p.provenance+= (('chianti.ip',ip.sha256),)
    else:p=PreparedRadialEnergy(ATOMIC,layout,grid,mode=mode,library=library,chianti_root=chianti_root)
    return PreparedBranchRadial(ATOMIC,p,allow_missing_auger_single=True)

def fixture(p=None,n=2,density=30.,dark=False,faces=None,luminosity=3e46,legacy=False):
    p=prepare() if p is None else p
    edges=p.grid.edges_eV;Q=np.diff(np.log(edges));Q*=luminosity/Q.sum()
    if dark:Q[:]=0
    source=GroupedSED(p.grid,Q*(.25*edges[:-1]+.75*edges[1:])*EV_ERG,Q)
    layout=p.layout; C=np.zeros(layout.nstages); A=C.copy()
    for lo,hi in zip(layout.offsets[:-1],layout.offsets[1:]):
        C[lo:hi-1]=1e-14/np.arange(1,hi-lo)
        A[lo+1:hi]=2.6e-13*np.arange(1,hi-lo)
    tab=ElectronRateTable(layout,[1e3,1e6],[C,C],[A,A],np.zeros((2,len(C))),'manufactured adjacent rates')
    if legacy:tab=LegacyElectronRates(ATOMIC).prepare_table(layout,np.geomspace(1e4,1e6,33))
    g=SphericalShellGrid(np.linspace(1e18,1.2e18,n+1) if faces is None else faces)
    a=[1. if z==1 else .083 if z==2 else 3e-4 for z in layout.atomic_numbers]
    return p,g,source,np.full(n,1e4),np.broadcast_to(density,(n,)),a,tab

def run(*args,**kw):return solve_branch_radial(*args,**kw)

def independent_local(args,r,library=None):
    p,g,src,T,nh,a,table=args;v=r.valid_plasma
    field=RadiationField(p.grid.edges_eV,r.radiation.photon.mean_flux[v],r.radiation.energy.mean_flux[v])
    eq=solve_coupled_equilibrium(table,T[v],nh[v],a,p.branches,field,
        primary_bands=p.energy.bands,deposition=p.energy.bands.deposition,tolerance=1e-10,
        feedback_maxiter=512,library=library)
    return float(np.max(abs(eq.equilibrium.state.fractions-r.fractions[v])))

class TestBranchRadial(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p=prepare();cls.d=prepare(mode='detailed');cls.args=fixture(cls.p)
        cls.r=run(*cls.args);cls.rd=run(*fixture(cls.d))
    def test_branch_and_secondary_nonzero(self):
        r=self.r
        self.assertGreater(r.multi_events_s.sum(),0)
        self.assertGreater(r.additional_primary_electrons_s.sum(),0)
        self.assertGreater(r.secondary_events_s.sum(),0)
        self.assertGreater(r.energy.heat_erg_s.sum(),0)
        self.assertLess(np.nanmax(r.stationarity_residual),1e-8)
    def test_branch_photon_and_charge_budget(self):
        r=self.r
        np.testing.assert_allclose(r.single_events_s+r.multi_events_s,r.radiation.photon.absorbed.sum(axis=1),rtol=1e-10)
        self.assertLess(np.nanmax(r.charge_event_budget_error),1e-7)
        self.assertLess(np.nanmax(r.relative_charge_error),1e-8)
    def test_feedback_vs_branch_only(self):
        control=run(*self.args,enable_secondary=False)
        np.testing.assert_array_equal(control.secondary_events_s,0)
        self.assertGreater(control.secondary_model_ionization_s.sum(),0)
        self.assertGreater(np.max(abs(control.fractions-self.r.fractions)),1e-6)
        self.assertGreater(self.r.fractions[0,1],control.fractions[0,1])
    def test_energy_moments_and_secondary_cost(self):
        r=self.r
        np.testing.assert_allclose(r.secondary_events_s*ION_EV*EV_ERG,r.energy.secondary_ionization_erg_s,rtol=1e-10)
        self.assertLess(np.max(abs(r.energy.shell_energy_relative_closure)),1e-10)
        self.assertLess(r.native_reference_energy_error,1e-10)
        self.assertLess(r.native_reference_photon_error,1e-10)
        self.assertLess(r.native_deposition_error,1e-10)
    def test_detailed_manufactured_ip(self):
        r=self.rd
        self.assertIn(('chianti.ip','manufactured-not-qualified'),r.energy.provenance)
        self.assertGreater(r.energy.auger_kinetic_erg_s.sum(),0)
        self.assertGreater(r.energy.ionic_potential_erg_s.sum(),0)
        self.assertLess(np.nanmax(r.stationarity_residual),1e-8)
    def test_detailed_reference(self):
        self.assertLess(independent_local(fixture(self.d),self.rd),1e-8)
    def test_fs10_reference(self):
        self.assertLess(independent_local(self.args,self.r),1e-8)
    def test_dark(self):
        r=run(*fixture(self.p,dark=True))
        np.testing.assert_array_equal(r.secondary_events_s,0)
        np.testing.assert_array_equal(r.single_events_s,0)
        np.testing.assert_array_equal(r.energy.heat_erg_s,0)
    def test_vacuum_gap(self):
        r=run(*fixture(self.p,n=3,density=[30,0,30]))
        self.assertTrue(np.isnan(r.fractions[1]).all())
        self.assertTrue(np.isnan(r.stationarity_residual[1]))
        np.testing.assert_array_equal(r.radiation.photon.face[1],r.radiation.photon.face[2])
    def test_all_vacuum(self):
        r=run(*fixture(self.p,density=0))
        self.assertFalse(r.valid_plasma.any())
        np.testing.assert_array_equal(r.energy.heat_erg_s,0)
        np.testing.assert_array_equal(r.radiation.energy.face[0],r.radiation.energy.face[-1])
    def test_h_only(self):
        r=run(*fixture(prepare((1,)),n=1))
        self.assertEqual(len(r.upward_jumps),0)
        np.testing.assert_array_equal(r.secondary_events_s[:,1:],0)
    def test_thin_limit(self):
        args=fixture(self.p,n=1,density=1e-5,faces=[1e18,1e18+1e10]);r=run(*args)
        p,g,src,T,nh,a,table=args
        factor=g.widths_cm[0]/g.volumes_cm3[0]
        field=RadiationField(p.grid.edges_eV,src.photon_rate_s[None,:]*factor,src.luminosity_erg_s[None,:]*factor)
        eq=solve_coupled_equilibrium(table,T,nh,a,p.branches,field,primary_bands=p.energy.bands,
                  deposition=p.energy.bands.deposition,tolerance=1e-10,feedback_maxiter=512)
        np.testing.assert_allclose(r.fractions,eq.equilibrium.state.fractions,rtol=1e-7,atol=1e-13)
    def test_nonconvergence(self):
        with self.assertRaisesRegex(ValueError,'did not converge'):run(*self.args,max_iterations=1)
        with self.assertRaisesRegex(ValueError,'did not converge'):run(*self.args,feedback_maxiter=1)
    def test_scope_opt_in_and_grid(self):
        with self.assertRaisesRegex(ValueError,'acknowledge'):PreparedBranchRadial(ATOMIC,self.p.energy)
        a=list(self.args);src=a[2]
        a[2]=GroupedSED(EnergyGrid(src.grid.edges_eV*1.0001),src.luminosity_erg_s*1.0001,src.photon_rate_s)
        with self.assertRaisesRegex(ValueError,'spectral edges'):run(*a)
    def test_invalid_controls(self):
        for kw in (dict(enable_secondary=1),dict(damping=0),dict(feedback_damping=0),dict(max_output_bytes=1),dict(threads=True)):
            with self.subTest(kw=kw),self.assertRaises(ValueError):run(*self.args,**kw)
    def test_legacy_rates(self):
        args=fixture(self.p,legacy=True)
        r=run(*args)
        self.assertIn('"provider": "legacy"',r.rate_provenance)
        self.assertLess(independent_local(args,r),1e-8)
    def test_missing_branch_reported(self):
        self.assertGreater(self.r.missing_branch_events_s.sum(),0)
        self.assertTrue(np.all(self.r.missing_branch_events_s<=self.r.single_events_s+self.r.multi_events_s))
    def test_causal_prefix(self):
        args=fixture(self.p,n=3,faces=[1e18,1.1e18,1.2e18,1.4e18],density=[30,30,100])
        r=run(*args)
        np.testing.assert_array_equal(r.fractions[:2],self.r.fractions)
        np.testing.assert_array_equal(r.radiation.photon.face[:3],self.r.radiation.photon.face)
    def test_thread_parity(self):
        other=run(*self.args,threads=4)
        for key in ('fractions','electron_density_cm3','opacity_cm1','secondary_ionization_s','multi_events_s'):
            np.testing.assert_array_equal(getattr(self.r,key),getattr(other,key))
        np.testing.assert_array_equal(self.r.radiation.energy.face,other.radiation.energy.face)
if __name__=='__main__':unittest.main()
