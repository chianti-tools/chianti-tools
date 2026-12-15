"""M12.7b-only tests, no historical scientific qualification replay."""
import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt.radial_multielement import solve_multielement_radial, OMITTED_CHANNELS
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.radial_transport import SphericalShellGrid
from chianti_tools.rt.energy import EnergyGrid, GroupedSED
from chianti_tools.rt.sed import EV_ERG
from chianti_tools.rt.state import IonLayout, PlasmaState
from chianti_tools.rt.electron_rates import ElectronRateTable
from chianti_tools.rt.equilibrium import solve_equilibrium
from chianti_tools.rt.legacy_rates import LegacyElectronRates

ROOT=Path(__file__).resolve().parents[1]

def fixture(z=(1,2,8), model="hybrid", n=6, density=100., dark=False,
            faces=None, luminosity=3e47, library=None, cold=False):
    layout=IonLayout(z)
    p=PreparedIonicOpacity(ROOT/'atomic',layout,EnergyGrid.logarithmic(10,3000,24),
                           model=model,align_thresholds=True,library=library)
    edges=p.grid.edges_eV
    Q=np.diff(np.log(edges));Q*=luminosity/Q.sum()
    if dark: Q[:]=0
    src=GroupedSED(p.grid,Q*np.sqrt(edges[:-1]*edges[1:])*EV_ERG,Q)
    C=np.zeros(layout.nstages); A=C.copy()
    for lo,hi in zip(layout.offsets[:-1],layout.offsets[1:]):
        if not cold:C[lo:hi-1]=1e-13/np.arange(1,hi-lo)
        A[lo+1:hi]=2.6e-13*np.arange(1,hi-lo)
    rates=ElectronRateTable(layout,[1e3,1e6],[C,C],[A,A],np.zeros((2,len(C))),
                            "manufactured positive adjacent coefficients")
    g=SphericalShellGrid(np.linspace(1e18,2e18,n+1) if faces is None else faces)
    a=[1. if Z==1 else .1 if Z==2 else 4.9e-4 for Z in z]
    return p,g,src,np.full(n,1e4),np.broadcast_to(density,(n,)),a,rates

def run(*args,library=None,threads=1,**kwargs):
    return solve_multielement_radial(*args,assume_single_ionization=True,library=library,threads=threads,**kwargs)

def compare_local(fixture_args,r,library=None):
    p,g,src,t,nh,a,table=fixture_args
    v=r.valid_plasma; c,alpha=table.evaluate_balance(t[v])
    eq=solve_equilibrium(p.layout,t[v],nh[v],a,c,alpha,photoionization_s=r.photoionization_s[v],
                         library=library,tolerance=1e-12)
    return float(np.max(np.abs(eq.state.fractions-r.fractions[v])))

def legacy_fixture(library=None):
    args=list(fixture(n=8,density=np.geomspace(1.,200.,8),luminosity=1e48,library=library))
    args[3]=np.geomspace(1e4,1e6,8)
    args[-1]=LegacyElectronRates(ROOT/'atomic').prepare_table(args[0].layout,np.geomspace(1e4,1e6,33))
    return args

class TestMultiElement(unittest.TestCase):
    def test_legacy_rate_integration(self):
        args=legacy_fixture();r=run(*args)
        self.assertIn('"provider": "legacy"',r.rate_provenance)
        self.assertLess(compare_local(args,r),1e-8)
        self.assertLess(np.nanmax(np.abs(r.relative_balance_residual)),1e-8)
    def test_missing_legacy_rr_rejected(self):
        with self.assertRaisesRegex(ValueError,'missing legacy RR'):
            LegacyElectronRates(ROOT/'atomic').prepare_table(IonLayout((1,2,26)),[1e4,1e6])

    def test_hhe(self):
        args=fixture(z=(1,2)); r=run(*args)
        self.assertEqual(r.layout.nstages,5)
        self.assertGreater(r.fractions[0,3],0)
        self.assertGreater(r.fractions[0,4],0)
        self.assertLess(compare_local(args,r),1e-8)
    def test_hheo(self):
        args=fixture();r=run(*args)
        self.assertEqual(r.layout.nstages,14)
        self.assertLess(compare_local(args,r),1e-8)
        for lo,hi in zip(r.layout.offsets[:-1],r.layout.offsets[1:]):
            np.testing.assert_allclose(r.fractions[:,lo:hi].sum(axis=1),1.,atol=1e-14,rtol=0)
        self.assertLess(np.nanmax(np.abs(r.relative_balance_residual)),1e-8)
        self.assertLess(np.nanmax(r.relative_charge_error),1e-8)
        np.testing.assert_array_equal(r.temperature_K,args[3])
    def test_partition_and_native_opacity(self):
        args=fixture();p,g,s,t,nh,a,_=args;r=run(*args)
        state=PlasmaState(p.layout,t,nh,a,r.fractions)
        np.testing.assert_allclose(r.opacity_cm1,p.opacity(state),rtol=2e-14,atol=0)
        np.testing.assert_allclose(r.primary_absorbed_photons_s.sum(axis=1),r.radiation.photon.absorbed.sum(axis=1),rtol=1e-10)
        for m in (r.radiation.photon,r.radiation.energy):
            self.assertLess(np.max(np.abs(m.closure)),1e-12)
    def test_dark(self):
        args=fixture(dark=True);r=run(*args)
        c,a=args[-1].evaluate_balance(args[3])
        for lo,hi in zip(r.layout.offsets[:-1],r.layout.offsets[1:]):
            w=np.r_[1.,np.cumprod(c[0,lo:hi-1]/a[0,lo+1:hi])]
            np.testing.assert_allclose(r.fractions[:,lo:hi],np.tile(w/w.sum(),(len(r.fractions),1)),rtol=1e-13,atol=0)
        np.testing.assert_array_equal(r.radiation.photon.absorbed,0)
    def test_dark_neutral(self):
        r=run(*fixture(dark=True,cold=True))
        np.testing.assert_array_equal(r.electron_density_cm3,0)
        for lo in r.layout.offsets[:-1]:np.testing.assert_array_equal(r.fractions[:,lo],1)
    def test_vacuum_gap(self):
        r=run(*fixture(n=3,density=[100.,0.,200.]))
        self.assertTrue(np.isnan(r.fractions[1]).all())
        self.assertTrue(np.isnan(r.relative_balance_residual[1]).all())
        self.assertEqual(r.electron_density_cm3[1],0)
        np.testing.assert_array_equal(r.radiation.photon.face[1],r.radiation.photon.face[2])
    def test_all_vacuum(self):
        r=run(*fixture(density=0.))
        self.assertFalse(r.valid_plasma.any())
        self.assertTrue(np.isnan(r.fractions).all())
        np.testing.assert_array_equal(r.radiation.photon.escaped,r.radiation.photon.face[0])
    def test_thin_limit(self):
        args=fixture(n=1,density=1e-5,faces=[1e18,1e18+1e10]);p,g,s,t,nh,a,table=args
        r=run(*args)
        gamma=p.sigma_cm2@(s.photon_rate_s*g.widths_cm[0]/g.volumes_cm3[0])
        c,alpha=table.evaluate_balance(t)
        eq=solve_equilibrium(p.layout,t,nh,a,c,alpha,photoionization_s=gamma)
        np.testing.assert_allclose(r.fractions,eq.state.fractions,rtol=2e-8,atol=1e-14)
    def test_subshell(self):
        args=fixture(model='subshell');r=run(*args)
        self.assertEqual(r.opacity_model,'subshell')
        self.assertLess(compare_local(args,r),1e-8)
    def test_causal_prefix(self):
        a=run(*fixture(n=2,faces=[1e18,1.5e18,2e18]))
        b=run(*fixture(n=3,faces=[1e18,1.5e18,2e18,3e18],density=[100,100,1e4]))
        np.testing.assert_array_equal(a.fractions,b.fractions[:2])
        np.testing.assert_array_equal(a.radiation.photon.face,b.radiation.photon.face[:3])
    def test_explicit_scope(self):
        args=fixture()
        with self.assertRaisesRegex(ValueError,'opt in'):solve_multielement_radial(*args)
        r=run(*args)
        self.assertEqual(r.omitted_channels,OMITTED_CHANNELS)
        self.assertEqual(r.rate_provenance,args[-1].provenance)
        self.assertFalse(r.fractions.flags.writeable)
    def test_wrong_spectral_grid(self):
        args=list(fixture());src=args[2]; args[2]=GroupedSED(EnergyGrid(src.grid.edges_eV*1.000001),src.luminosity_erg_s*1.000001,src.photon_rate_s)
        with self.assertRaisesRegex(ValueError,'spectral edges'):run(*args)
    def test_wrong_rate_layout(self):
        args=list(fixture());args[-1]=fixture(z=(1,2))[-1]
        with self.assertRaisesRegex(ValueError,'layout'):run(*args)
    def test_invalid_inputs(self):
        for kwargs in (dict(damping=0),dict(tolerance=np.nan),dict(max_iterations=True),dict(threads=True),dict(max_output_bytes=1)):
            with self.subTest(kwargs=kwargs),self.assertRaises(ValueError):run(*fixture(),**kwargs)
        for i,v in [(3,[1e8]*6),(4,[-1]*6),(5,[1,.1,0])]:
            args=list(fixture());args[i]=v
            with self.assertRaises(ValueError):run(*args)
    def test_nonconvergence(self):
        with self.assertRaisesRegex(ValueError,'did not converge'):run(*fixture(),max_iterations=1)
    def test_thread_parity(self):
        args=fixture();a=run(*args);b=run(*args,threads=4)
        for k in ('fractions','photoionization_s','opacity_cm1','primary_absorbed_photons_s'):
            np.testing.assert_array_equal(getattr(a,k),getattr(b,k))
        np.testing.assert_array_equal(a.radiation.energy.face,b.radiation.energy.face)
if __name__=='__main__':unittest.main()
