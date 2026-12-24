"""Focused AMR PIE integration fixtures; no previous campaign replay."""
import os
from pathlib import Path
import tempfile
import unittest
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from chianti_tools.rt.amr_geometry import LeafMesh,LeafIndex
from chianti_tools.rt.amr_spectral import FixedIonicState,source_to_target
from chianti_tools.rt.amr_pie import solve_amr_pie,PIEConvergenceError,audit_angular_escape
from chianti_tools.rt.state import PlasmaState,IonLayout
from chianti_tools.rt.energy import EnergyGrid,GroupedSED
from chianti_tools.rt.sed import SED
from chianti_tools.rt.radial_opacity import PreparedIonicOpacity
from chianti_tools.rt.radial_energy import PreparedRadialEnergy
from chianti_tools.rt.radial_branches import PreparedBranchRadial
from chianti_tools.rt.legacy_rates import LegacyElectronRates
from chianti_tools.rt.equilibrium import solve_equilibrium
from chianti_tools.rt.charge_exchange import ChargeExchangeFits
ROOT=Path(__file__).resolve().parents[1]
LIB=os.environ.get('CHIANTI_M1293_LIBRARY')
ATOMIC=ROOT/'atomic'
ORIGIN=np.array([0.,0.,0.])
L=1e18


def fixture(mesh=None,*,density=3.,luminosity=1e35,atomic=(1,),neutral=True,branched=False,emax=300.):
    if mesh is None:mesh=LeafMesh.uniform([-L]*3,[L]*3,[2,2,2])
    layout=IonLayout(atomic)
    table=LegacyElectronRates(ATOMIC).prepare_table(layout,[8000.,10000.,20000.],missing_dr='historical_zero')
    a=[1.]+[.1 if z==2 else 5e-4 for z in atomic[1:]]
    n=mesh.nleaf;f=np.zeros((n,layout.nstages))
    for lo,hi in zip(layout.offsets[:-1],layout.offsets[1:]):f[:,lo if neutral else hi-1]=1
    state=FixedIonicState(mesh,PlasmaState(layout,np.full(n,1e4),np.broadcast_to(density,(n,)),a,f),mesh.ids)
    grid=EnergyGrid.logarithmic(13.6,emax,32)
    if branched:
        e=PreparedRadialEnergy(ATOMIC,layout,grid,mode='fs10',model='subshell',library=LIB)
        prep=PreparedBranchRadial(ATOMIC,e,allow_missing_auger_single=True)
    else:prep=PreparedIonicOpacity(ATOMIC,layout,grid,align_thresholds=True,library=LIB)
    sed=SED.powerlaw(13.6,emax,-1.4,luminosity_erg_s=luminosity)
    return mesh,state,table,prep,prep.grid.bin(sed),ORIGIN


def solve(args,**kwargs):
    return solve_amr_pie(*args,library=LIB,**kwargs)


class PIE(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.args=fixture();cls.result=solve(cls.args)

    def test_converges_and_self_consistent(self):
        r=self.result
        self.assertGreater(len(r.history),1)
        self.assertLessEqual(r.history[-1].max_fraction_change,1e-7)
        self.assertLessEqual(r.reaction_residual.max(),1e-7)
        self.assertGreater(r.fixed_state.plasma.fractions[:,1].min(),0)

    def test_symmetry(self):
        f=self.result.fixed_state.plasma.fractions
        assert_allclose(f,np.broadcast_to(f[0],f.shape),rtol=1e-13)
        assert_allclose(self.result.optical_depth,np.broadcast_to(self.result.optical_depth[0],self.result.optical_depth.shape),rtol=1e-13)

    def test_fixed_temperature_and_charge(self):
        r=self.result;s=r.fixed_state.plasma
        assert_array_equal(s.temperature_K,self.args[1].plasma.temperature_K)
        assert_array_equal(self.args[1].plasma.fractions[:,0],1)
        assert_allclose(r.electron_density_cm3,s.hydrogen_density_cm3*s.fractions[:,1],rtol=1e-14)
        assert_allclose(s.fractions.sum(axis=1),1,rtol=1e-13)

    def test_final_field_matches_independent_m1292(self):
        m,_,_,p,source,o=self.args;r=self.result
        idx=LeafIndex(m)
        for i in range(m.nleaf):
            direct,q,e=source_to_target(idx,o,m.centers_cm[i],r.fixed_state,p,source)
            assert_allclose(r.optical_depth[i],direct.total_tau,rtol=1e-13)
            assert_allclose(r.field.photon_intensity_cm2_s[i],q,rtol=1e-13)
            assert_allclose(r.field.energy_intensity_erg_cm2_s[i],e,rtol=1e-13)

    def test_photon_energy_closure(self):
        self.assertLess(max(v.max_ray_energy_closure for v in self.result.history),2e-12)
        self.assertLess(max(v.max_ray_photon_closure for v in self.result.history),2e-12)

    def test_thin_limit_against_existing_local_equilibrium(self):
        args=fixture(density=1e-6);r=solve(args)
        m,s,table,p,source,o=args
        flux=source.photon_rate_s[None,:]/(4*np.pi*np.sum((m.centers_cm-o)**2,axis=1)[:,None])
        photo=flux@p.sigma_cm2.T
        c,a=table.evaluate_balance(s.plasma.temperature_K)
        eq=solve_equilibrium(s.plasma.layout,s.plasma.temperature_K,s.plasma.hydrogen_density_cm3,s.plasma.abundance_per_H,c,a,photoionization_s=photo,library=LIB)
        assert_allclose(r.fixed_state.plasma.fractions,eq.state.fractions,rtol=1e-5,atol=1e-13)

    def test_dark_conventional_cie(self):
        m,s,t,p,src,o=self.args
        dark=GroupedSED(src.grid,np.zeros_like(src.luminosity_erg_s),np.zeros_like(src.photon_rate_s))
        r=solve((m,s,t,p,dark,o));c,a=t.evaluate_balance(s.plasma.temperature_K)
        eq=solve_equilibrium(s.plasma.layout,s.plasma.temperature_K,s.plasma.hydrogen_density_cm3,s.plasma.abundance_per_H,c,a,photoionization_s=np.zeros_like(c),library=LIB)
        assert_allclose(r.fixed_state.plasma.fractions,eq.state.fractions,rtol=2e-7)

    def test_initial_state_independence(self):
        other=solve(fixture(neutral=False))
        assert_allclose(other.fixed_state.plasma.fractions,self.result.fixed_state.plasma.fractions,rtol=2e-7)

    def test_vacuum(self):
        args=fixture(density=np.r_[0.,np.full(7,3.)]);r=solve(args)
        self.assertEqual(r.electron_density_cm3[0],0.)
        assert_array_equal(r.fixed_state.plasma.fractions[0],args[1].plasma.fractions[0])
        assert_array_equal(r.optical_depth[0],0.)

    def test_checkpoint_restart(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'cp.npz'
            with self.assertRaises(PIEConvergenceError):solve(self.args,checkpoint=p,max_iterations=3)
            r=solve(self.args,checkpoint=p,resume=True)
            assert_array_equal(r.fixed_state.plasma.fractions,self.result.fixed_state.plasma.fractions)
            self.assertEqual(r.history,self.result.history)
            with self.assertRaisesRegex(RuntimeError,'identity mismatch'):
                solve(self.args,checkpoint=p,resume=True,damping=.5)

    def test_invalid_input_support(self):
        m,s,t,p,src,o=self.args
        bad=FixedIonicState(m,s.plasma,m.ids,np.r_[False,np.ones(7,bool)])
        with self.assertRaisesRegex(RuntimeError,'unsupported material'):solve((m,bad,t,p,src,o))

    def test_invalid_rate_temperature(self):
        m,s,t,p,src,o=self.args;z=s.plasma
        bad=FixedIonicState(m,PlasmaState(z.layout,z.temperature_K*100,z.hydrogen_density_cm3,z.abundance_per_H,z.fractions),m.ids)
        with self.assertRaisesRegex(RuntimeError,'temperature'):solve((m,bad,t,p,src,o))

    def test_source_center_rejected(self):
        m,s,t,p,src,o=self.args
        with self.assertRaisesRegex(RuntimeError,'coincides'):solve((m,s,t,p,src,m.centers_cm[0]))

    def test_budget_guards(self):
        with self.assertRaisesRegex(RuntimeError,'array budget'):solve(self.args,max_field_bytes=100)
        with self.assertRaisesRegex(RuntimeError,'segment budget'):solve(self.args,max_ray_segments=1)

    def test_nonconvergence_not_silent(self):
        with self.assertRaises(PIEConvergenceError):solve(self.args,max_iterations=1)

    def test_adaptive(self):
        # Refine one corner leaf; others remain coarse. Origin remains a face.
        inds=np.array([[i,j,k] for i in range(2) for j in range(2) for k in range(2)])
        m=LeafMesh([-L]*3,[L]*3,[2,2,2],[1]*8+[0]*7,np.r_[inds,inds[1:]])
        r=solve(fixture(m))
        self.assertEqual(m.nleaf,15);self.assertLessEqual(r.reaction_residual.max(),1e-7)

    def test_h_he_branch_secondary(self):
        args=fixture(atomic=(1,2),branched=True,luminosity=1e36,density=.2)
        r=solve(args,enable_secondary=True)
        self.assertTrue(r.physics['secondary'])
        self.assertLessEqual(r.reaction_residual.max(),1e-7)
        s=r.fixed_state.plasma
        assert_allclose(r.electron_density_cm3,s.hydrogen_density_cm3*(s.fractions[:,1]+.1*(s.fractions[:,3]+2*s.fractions[:,4])),rtol=1e-13)

    def test_multi_element_explicit_policy(self):
        args=fixture(atomic=(1,2),density=.2)
        with self.assertRaisesRegex(RuntimeError,'explicit approximation'):solve(args)
        r=solve(args,assume_single_ionization=True)
        self.assertTrue(r.physics['approximate_multi_element'])

    def test_real_auger_secondary_cx(self):
        args=fixture(atomic=(1,2,8),branched=True,luminosity=1e36,density=.2,emax=3000.)
        r=solve(args,enable_secondary=True,charge_exchange=ChargeExchangeFits(ATOMIC/'cx/CHXDAT.txt'),cx_outside='zero',cx_invalid='zero')
        self.assertTrue(r.physics['secondary'])
        self.assertTrue(r.physics['cx_sha256'])
        self.assertGreater(len(args[3].branches.upward_jumps),0)
        self.assertLessEqual(r.reaction_residual.max(),1e-7)

    def test_angular_escape_budget(self):
        m,_,_,p,src,o=self.args
        d=np.r_[np.eye(3),-np.eye(3)]
        a=audit_angular_escape(m,self.result.fixed_state,p,src,o,d,np.full(6,1/6))
        assert_allclose(a.escaped_photon_s+a.absorbed_photon_s,src.photon_rate_s,rtol=2e-14)
        assert_allclose(a.escaped_energy_erg_s+a.absorbed_energy_erg_s,src.luminosity_erg_s,rtol=2e-14)
        with self.assertRaisesRegex(RuntimeError,'weights'):
            audit_angular_escape(m,self.result.fixed_state,p,src,o,d,np.ones(6))

    def test_thread_parity(self):
        r=solve(self.args,threads=2)
        assert_allclose(r.fixed_state.plasma.fractions,self.result.fixed_state.plasma.fractions,rtol=1e-13)

if __name__=='__main__':unittest.main()
