"""Independent native ABI and thermal integrator regressions; unittest/pytest."""
from pathlib import Path
import ctypes as C
import sys
import tempfile
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/rt'))
import qualify_m12_5k9 as q


class TestNativeThermal(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:cls.lib=q.bind(q.ROOT/'src/chianti_tools/cpp/libctrt.so')
        except (OSError,AttributeError):raise unittest.SkipTest('build libctrt with thermal support')
        cls.a=np.array([1.,0.,0.,0.,0.,0.,0.,0.,0.,0.])
        cls.f=np.zeros((1,112));i=0
        for z in (1,2,6,7,8,10,12,14,16,26):
            cls.f[0,i+(i==0)]=1.;i+=z+1
    def setUp(self):
        self.p=q.synthetic(self.lib);self.o=q.Options(1e4,1e-5,0.,.1,100000)
    def tearDown(self):self.lib.ct_rt_thermal_destroy(self.p)
    def step(self,t=2e4,nh=1.,cv=1.,heat=0.,dt=1000.,o=None,f=None):
        return q.steps(self.lib,self.p,self.a,self.f if f is None else f,[q.Cell(t,nh,cv,heat,dt)],o or self.o,1)[0]
    def test_abi_and_extents(self):
        self.assertEqual(self.lib.ct_rt_thermal_version(),1);self.assertFalse(self.lib.ct_rt_thermal_is_accepted(self.p))
        lo,hi=C.c_double(),C.c_double();self.assertEqual(self.lib.ct_rt_thermal_bounds(self.p,C.byref(lo),C.byref(hi)),0)
        self.assertEqual((lo.value,hi.value),(1e4,1e8));self.assertGreater(self.lib.ct_rt_thermal_owned_bytes(self.p),0)
    def test_constant_cooling(self):
        r=self.step();self.assertEqual(r['status'],0);self.assertAlmostEqual(r['temperature_K'],19000.,places=8)
        self.assertLess(q.check_ledger([r],[q.Cell(2e4,1.,1.,0.,1000.)]),1e-12)
    def test_heating(self):
        r=self.step(heat=2);self.assertEqual(r['status'],0);self.assertAlmostEqual(r['temperature_K'],21000.,places=8)
    def test_floor_ledger(self):
        r=self.step(t=10500);self.assertEqual(r['status'],0);self.assertEqual(r['temperature_K'],1e4)
        self.assertAlmostEqual(r['floor_energy_erg_cm3'],500,places=7)
    def test_equilibrium_stiff(self):
        r=self.step(heat=1.,dt=1e10);self.assertEqual(r['status'],0);self.assertEqual(r['temperature_K'],2e4)
    def test_zero_dt(self):
        r=self.step(dt=0);self.assertEqual(r['status'],0);self.assertEqual(r['accepted_steps'],0);self.assertEqual(r['thermal_delta_erg_cm3'],0.)
    def test_zero_density(self):
        r=self.step(nh=0,heat=1);self.assertEqual(r['status'],0);self.assertEqual(r['cooling_energy_erg_cm3'],0.)
    def test_outside(self):
        for t in (9999.,1e8+1):
            with self.subTest(t=t):
                r=self.step(t=t);self.assertEqual(r['status'],2);self.assertTrue(np.isnan(r['temperature_K']))
    def test_bad_cell(self):
        for kw in ({'cv':0},{'heat':-1},{'dt':-1},{'nh':-1},{'t':float('nan')},{'f':np.zeros_like(self.f)}):
            with self.subTest(kw=kw):
                r=self.step(**kw);self.assertEqual(r['status'],1);self.assertTrue(np.isnan(r['thermal_delta_erg_cm3']))
    def test_bad_options(self):
        for o in (q.Options(9999,1e-5,0,.1,100),q.Options(1e4,0,0,.1,100),q.Options(1e4,1e-5,0,.5,100),q.Options(1e4,1e-5,0,.1,0)):
            with self.subTest(o=o),self.assertRaises(ValueError):self.step(o=o)
    def test_step_limit(self):
        r=self.step(t=1e6,dt=1e10,o=q.Options(1e4,1e-5,0,.1,1));self.assertEqual(r['status'],3);self.assertTrue(np.isnan(r['temperature_K']))
    def test_batch_isolation(self):
        f=np.repeat(self.f,3,axis=0)
        ne,c,status=q.rates(self.lib,self.p,[2e4,9999.,2e4],[1.,1.,-1.],self.a,f,1)
        np.testing.assert_array_equal(status,[0,2,1]);self.assertTrue(np.isnan(c[1:]).all());self.assertEqual(c[0],1.)
    def test_corrupt_loader(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'bad';p.write_bytes(b'invalid');h=q.P()
            self.assertEqual(self.lib.ct_rt_thermal_load_accepted(str(p).encode(),C.byref(h)),3);self.assertIsNone(h.value)
    def test_invalid_upper_crossing(self):
        r=self.step(t=1e8,heat=2);self.assertEqual(r['status'],2);self.assertTrue(np.isnan(r['temperature_K']))

if __name__=='__main__':unittest.main()
