import unittest,os,sys
from pathlib import Path
import numpy as np
from chianti_tools.rt.production_integration import refine_radial_faces,restrict_shells,shell_volume,finite_field_error,paired_moment_error
from chianti_tools.rt.application_integration import classify_superwind,WORKSTATION_PAIR,ARCHIVE_PAIR,COMMON_INPUTS
from chianti_tools.rt.radial_transport import SphericalShellGrid,transport_photons

class Integration(unittest.TestCase):
    def test_nested_faces(self):
        a=np.array([1.,2.,4.,9.]);b,k=refine_radial_faces(a)
        np.testing.assert_array_equal(b[::2],a);np.testing.assert_array_equal(k,[0,0,1,1,2,2])
        np.testing.assert_allclose(shell_volume(b).reshape(-1,2).sum(1),shell_volume(a),rtol=2e-12)
    def test_constant_hydro(self):
        a=np.array([1.,2.,4.]);b,k=refine_radial_faces(a)
        x=np.array([[5.,11.],[2.,3.]])
        np.testing.assert_allclose(restrict_shells(a,b,x[k]),x,rtol=2e-12)
    def test_volume_weighting(self):
        a=np.array([1.,3.]);b,k=refine_radial_faces(a)
        np.testing.assert_allclose(restrict_shells(a,b,np.array([1.,3.])),[(7+3*19)/26])
    def test_bad_refinement(self):
        for a in ([1,1,3],[2,1],[-1,3],[1,np.nan]):
            with self.assertRaises(ValueError):refine_radial_faces(a)
        with self.assertRaises(ValueError):restrict_shells([1,3],[1,2,3.1],[5,6])
    def test_fixed_state_transport(self):
        a=np.array([1.,2.,4.,9.]);b,k=refine_radial_faces(a)
        op=np.array([[.1,3],[2,.1],[1,4.]])
        src=np.array([2.,3.]);x=transport_photons(SphericalShellGrid(a),op,src);y=transport_photons(SphericalShellGrid(b),op[k],src)
        np.testing.assert_allclose(y.face_photon_rate_s[::2],x.face_photon_rate_s,rtol=2e-12)
    def test_mask_and_relative_l1(self):
        self.assertEqual(finite_field_error([1.,np.nan],[1.,np.nan]),0.)
        self.assertEqual(finite_field_error([2.,0],[1.,0]),1.)
        for a,b in [([1,np.nan],[1,0]),([1],[0]),([np.inf],[np.inf])]:
            with self.assertRaises(ValueError):finite_field_error(a,b)
    def test_weighted_moments(self):
        b=np.zeros((5,2));b[0]=[1,3];a=b.copy();a[1]=[4,0];a[4]=[0,4]
        self.assertEqual(paired_moment_error(a,b),dict(power_l1=0.,centroid_weighted_abs_kms=1.,dispersion_weighted_abs_kms=3.))
        a[0,0]=0
        with self.assertRaises(ValueError):paired_moment_error(a,b)
    def test_pair_identity(self):
        for name,p in [('workstation',WORKSTATION_PAIR),('archive',ARCHIVE_PAIR)]:
            self.assertEqual(classify_superwind(dict(COMMON_INPUTS,prim=p[0],uov=p[1]),name),name)
        with self.assertRaises(ValueError):classify_superwind(dict(COMMON_INPUTS,prim=WORKSTATION_PAIR[0],uov=ARCHIVE_PAIR[1]),'workstation')
    @unittest.skipUnless(os.environ.get('CHIANTI_M12116_LIBRARY'),'explicit library needed')
    def test_new_batched_solver_fixed_field(self):
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/amr'))
        from qualify_m12_11_3 import fixture_table,AB,JUMPS
        from chianti_tools.rt.amr_batched_equilibrium import BatchedEquilibrium
        from chianti_tools.rt.amr_fused import PreparedBalance
        from chianti_tools.rt.equilibrium import solve_equilibrium
        from chianti_tools.rt.cooling_table import WARM_LAYOUT
        lib=os.environ['CHIANTI_M12116_LIBRARY'];table=fixture_table()
        t=np.array([1e4,1.123e4,1.234e6,1e8]);nh=np.array([.001,1.,100.,1e6]);adj=np.zeros((4,WARM_LAYOUT.nstages));j=np.zeros((4,len(JUMPS)))
        # Nonzero branch rates on non-bare stages within physical stage identities.
        for lo,hi in zip(WARM_LAYOUT.offsets[:-1],WARM_LAYOUT.offsets[1:]):adj[:,lo:hi-1]=1e-13
        if len(JUMPS):j[:]=1e-14
        c,r=PreparedBalance(table,library=lib).evaluate_balance(t)
        old=solve_equilibrium(WARM_LAYOUT,t,nh,AB,c,r,photoionization_s=adj,upward_jumps=JUMPS,jump_rates_s=j,library=lib)
        new=BatchedEquilibrium(table,AB,JUMPS,library=lib,batch_rows=4).solve(np.arange(4),t,nh,adj,j,np.ones(4,bool))
        np.testing.assert_allclose(new['fractions'],old.state.fractions,rtol=2e-7,atol=1e-14);np.testing.assert_allclose(new['electron_density_cm3'],old.electron_density_cm3,rtol=2e-7)
        self.assertFalse(new['reason'].any())

if __name__=='__main__':unittest.main()
