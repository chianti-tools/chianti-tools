"""Only M12.8h factorization, fixed-T scope, native solver and sparse persistence."""
import tempfile, unittest
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from chianti_tools.rt.bhw_pie import *
from chianti_tools.rt.state import IonLayout
from chianti_tools.rt.electron_rates import ElectronRateTable
from chianti_tools.rt.fs10 import FS10Deposition,FS10PreparedRates,FS10PrimaryKernels
from chianti_tools.rt.coupled import reaction_residual
from chianti_tools.rt.native import native_rt_status
from chianti_tools.rt.bhw_prepare import digest
ROOT=Path(__file__).resolve().parents[1]
LAY=IonLayout((1,2))
DEP=FS10Deposition(ROOT/'atomic/sec')
AB=np.array([1.,.1])
def radiation(channels=None):
    if channels is None:channels=np.zeros((len(DEP.ionized_fraction),5,3))
    return FactorizedRadiation(LAY,np.array([1e-5,0,2e-5,1e-5,0]),(),np.empty(0),channels,DEP,
                               np.zeros(5),np.array([1e-5,0,2e-5,1e-5,0]),{})
def table():
    t=np.array([1e4,1e6]);c=np.array([[1e-11,0,1e-12,2e-13,0],[2e-10,0,3e-10,4e-11,0]])
    rr=np.array([[0,2e-12,0,2e-12,3e-12],[0,1e-13,0,1e-13,2e-13]])
    return ElectronRateTable(LAY,t,c,rr,np.zeros_like(rr),'manufactured')
class TestPIE(unittest.TestCase):
    def test_scope(self):
        f=np.array([0,0,0,1,8,13],np.uint8);T=np.array([1e4,1e5,1e6,100,1e5,1.])
        np.testing.assert_array_equal(scope_flags(f,T,1e4,1e5),[0,0,16,1,8,13])
        np.testing.assert_array_equal(f,[0,0,0,1,8,13])
        with self.assertRaises(ValueError):scope_flags([16],[1e4],1e4,1e5)
    def test_unit_rates(self):
        r=radiation();d=np.array([1e-15,1e-8,1e1]);g,j=r.rates(d)
        np.testing.assert_allclose(g,d[:,None]*r.adjacent,rtol=0,atol=0)
        self.assertEqual(j.shape,(3,0))
        with self.assertRaises(ValueError):r.rates([0.])
    def test_factorized_secondary_matches_existing_fs10(self):
        # Synthetic positive channel powers with ample unresolved budget;
        # numerical equality with the already accepted target correction.
        rng=np.random.default_rng(123);channels=rng.uniform(0,1e-20,(len(DEP.ionized_fraction),5,3))
        rad=radiation(channels)
        st=PlasmaState(LAY,[1e4,1e5,5e5],[.01,1e3,1e-8],AB,
                      [[.9,.1,.2,.3,.5],[.01,.99,.001,.009,.99],[1e-12,1-1e-12,0,1e-13,1-1e-13]])
        d=np.array([1e-10,1e5,1e-1])
        power=np.zeros((3,len(DEP.ionized_fraction),5,6));power[:,:,:,:3]=d[:,None,None,None]*channels
        primary=1e-17*d[:,None]*np.ones((3,5))
        mock=SimpleNamespace(base=SimpleNamespace(layout=LAY),deposition=DEP)
        ref=FS10PrimaryKernels.feedback(mock,st,FS10PreparedRates(primary,power))
        np.testing.assert_allclose(rad.secondary(st,d),ref.frequencies_s,rtol=3e-14,atol=0)
    def test_rate_domain_absent_tr(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(rate_domain(d,LAY),(1e4,1e8,[]))
            p=Path(d)/'h/h_2';p.mkdir(parents=True)
            (p/'h_2.trparams').write_text('2\n 2e4 1e-12\n 1e7 1e-13\n-1\n')
            lo,hi,limits=rate_domain(d,LAY);self.assertEqual((lo,hi),(2e4,1e7));self.assertEqual(len(limits),1)
    def test_native_hydro_direct_and_high_ionization(self):
        T=np.array([1e4,1.2e5,1e6]);nh=np.array([1e4,1.,1e-10]);D=np.array([1e-4,1.,1e3])
        a=solve_batch(table(),T,nh,AB,D,radiation(),None)
        self.assertLessEqual(a.stationarity.max(),TOL);self.assertLessEqual(a.charge_error.max(),2e-10)
        self.assertGreater(a.fractions[-1,1],.999999999);self.assertGreater(a.fractions[-1,-1],.999999999)
        C,R=table().evaluate_balance(T);g,j=radiation().rates(D)
        ref=solve_equilibrium(LAY,T,nh,AB,C,R,photoionization_s=g)
        np.testing.assert_allclose(a.fractions,ref.state.fractions,rtol=1e-12,atol=0)
        self.assertEqual(compare_populations(a,a,LAY),{'max_element_TV':0.,'max_relative_ne':0.})
    def test_serial_openmp_batch_partition(self):
        T=np.geomspace(1e4,1e6,7);nh=np.geomspace(1e-8,1e4,7);D=np.geomspace(1e-5,1e3,7)
        a=solve_batch(table(),T,nh,AB,D,radiation(),None,threads=1)
        if native_rt_status().get('openmp'):
            b=solve_batch(table(),T,nh,AB,D,radiation(),None,threads=4)
            np.testing.assert_array_equal(a.fractions,b.fractions)
            np.testing.assert_array_equal(a.electron_density,b.electron_density)
        parts=[solve_batch(table(),T[i:i+2],nh[i:i+2],AB,D[i:i+2],radiation(),None) for i in range(0,len(T),2)]
        np.testing.assert_array_equal(a.fractions,np.concatenate([x.fractions for x in parts]))
    def test_nonzero_feedback_and_native_cx(self):
        ch=np.zeros((len(DEP.ionized_fraction),5,3))
        ch[:,0,0]=1e-18;ch[:,2,1]=1e-18
        class CX:
            def evaluate(self,l,t,**kw):
                n=len(t);v=np.ones((n,1),bool);return ((2,1,1,0),),np.full((n,1),1e-13),v,dict(within_fit_range=v,invalid_fit=~v)
        rad=radiation(ch)
        a=solve_batch(table(),[1e4,1e5],[1e2,1.],AB,[1e-3,1e-4],rad,CX())
        self.assertGreater(a.steps.max(),1);self.assertLessEqual(a.stationarity.max(),TOL)
        with self.assertRaisesRegex(ValueError,'did not converge'):
            solve_batch(table(),[1e4],[1e2],AB,[1e-3],rad,CX(),maxiter=1)
    def test_actual_agn_supported_branch_factorization(self):
        from chianti_tools.rt.auger import AugerProbabilities
        from chianti_tools.rt.cooling_table import WARM_LAYOUT
        from chianti_tools.rt.bhw_illumination import BAND
        from chianti_tools.rt.sed import SED
        s=SED.from_shape(ROOT/'qualification/private/sed_reference/pg1211_spectrum.dat',
                         format='nu_nuFnu',ionizing_luminosity_erg_s=1.567e45,emin_eV=BAND[0],emax_eV=BAND[1])
        data=PhotoCrossSections(ROOT/'atomic')
        th=data.thresholds(WARM_LAYOUT,model='subshell')
        grid=EnergyGrid.logarithmic(float(th.min()),MAX_ENERGY_EV,2048,thresholds_eV=np.r_[th,BAND])
        g=grid.bin(s)
        b=AugerProbabilities(ROOT/'atomic/auger/table2').kernels(data,WARM_LAYOUT,grid,missing='single')
        field=RadiationField(grid.edges_eV,g.photon_rate_s[None,:],g.luminosity_erg_s[None,:])
        a,j=b.rates(field)
        d=np.array([1e-48,1e-40])
        x,y=b.rates(RadiationField(grid.edges_eV,d[:,None]*g.photon_rate_s,d[:,None]*g.luminosity_erg_s))
        np.testing.assert_allclose(x,d[:,None]*a,rtol=1e-12,atol=0)
        np.testing.assert_allclose(y,d[:,None]*j,rtol=1e-12,atol=0)
        self.assertGreater(s.ionizing_luminosity(MAX_ENERGY_EV),0.)
        self.assertEqual(grid.edges_eV[-1],MAX_ENERGY_EV)
    def test_no_extrapolation(self):
        with self.assertRaisesRegex(ValueError,'outside rate table'):
            solve_batch(table(),[1.],[1.],AB,[1.],radiation(),None)
    def test_sparse_output_identity(self):
        T=np.array([1e4,50.,1e6]);nh=np.array([1.,1.,2.]);ix=np.array([0,2]);flags=np.array([0,1,0],np.uint8)
        a=solve_batch(table(),T[ix],nh[ix],AB,[1.,1.],radiation(),None)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'chunk.npz';h=write_population_chunk(p,20,flags,T,nh,a,ix)
            self.assertEqual(h,digest(p))
            with np.load(p,allow_pickle=False) as x:
                np.testing.assert_array_equal(x['row'],[20,22]);np.testing.assert_array_equal(x['flags'],flags)
                np.testing.assert_array_equal(x['temperature_K'],T[ix]);np.testing.assert_array_equal(x['fractions'],a.fractions)
            with self.assertRaises(ValueError):write_population_chunk(p,20,flags,T,nh,a,np.array([0,1]))
            empty=empty_population(LAY);self.assertEqual(empty.fractions.shape,(0,5))
if __name__=='__main__':unittest.main()
