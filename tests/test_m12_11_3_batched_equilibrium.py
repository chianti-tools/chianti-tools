"""New integration gates; manufactured rates only, no atomic campaigns."""
import os
import sys
from pathlib import Path
import tempfile
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"qualification/amr"))
from qualify_m12_11_3 import fixture_table,AB,JUMPS,fixture_provider
from chianti_tools.rt.amr_batched_equilibrium import BatchedEquilibrium,compare_shards,RATE_OUTSIDE,RADIATION_UNKNOWN
from chianti_tools.rt.cooling_table import WARM_LAYOUT
from chianti_tools.rt.electron_rates import ElectronRateTable

LIB=os.environ.get("CHIANTI_M12113_LIBRARY")
@unittest.skipUnless(LIB and Path(LIB).is_file(),"explicit built M12.11.3 library required")
class TestBatchedEquilibrium(unittest.TestCase):
    def setUp(self):
        self.table=fixture_table()
        self.s=BatchedEquilibrium(self.table,AB,JUMPS,library=LIB,batch_rows=8)
        self.T=np.array([1e4,1.123e4,1.234e6,1e8])
        self.ids=np.arange(4)
        self.nh=np.array([1e-4,1,100,1e6])
        self.photo=np.zeros((4,WARM_LAYOUT.nstages));self.jump=np.zeros((4,len(JUMPS)))

    def solve(self,solver=None,**kwargs):
        args=dict(ids=self.ids,T=self.T,nh=self.nh,photo=self.photo,jump=self.jump,radiation_supported=np.ones(4,bool))
        args.update(kwargs)
        return (solver or self.s).solve(**args)

    def test_all_ten_and_dark_analytic(self):
        x=self.solve()
        self.assertEqual(x["fractions"].shape,(4,112))
        c,r=self.table.evaluate_balance(self.T)
        for a,b in zip(WARM_LAYOUT.offsets[:-1],WARM_LAYOUT.offsets[1:]):
            w=np.c_[np.ones(4),np.cumprod(c[:,a:b-1]/r[:,a+1:b],axis=1)]
            w/=w.sum(1)[:,None]
            np.testing.assert_allclose(x["fractions"][:,a:b],w,rtol=2e-12,atol=1e-300)
        self.assertLess(x["stationarity_residual"].max(),1e-9)

    def test_nonzero_photo_jumps_stationarity(self):
        g=self.photo.copy()
        for z in WARM_LAYOUT.atomic_numbers:
            a=WARM_LAYOUT.stage_index(z,0);g[:,a:a+z]=1e-10
        j=np.full_like(self.jump,1e-11)
        x=self.solve(photo=g,jump=j)
        self.assertTrue(np.all(x["reason"]==0))
        self.assertLess(x["relative_charge_error"].max(),2e-10)
        self.assertLess(x["stationarity_residual"].max(),1e-9)
        self.assertLess(x["normalization_error"].max(),2e-12)

    def test_prepared_interpolation_override(self):
        x=self.solve()
        self.assertLess(x["prepared_rate_error"],3e-12)
        c,r=self.s.balance.evaluate_balance(self.T)
        _,rr,dr=self.table.evaluate(self.T)
        i=WARM_LAYOUT.stage_index(6,1)
        self.assertTrue(np.all(r[:,i]>rr[:,i]+dr[:,i]))
        self.assertEqual(c[0,WARM_LAYOUT.stage_index(8,0)],0.)

    def test_no_temperature_clipping_and_unknown_radiation(self):
        t=np.array([1e3,1e6,1e9,1e8])
        ok=np.array([True,False,False,True])
        g=self.photo.copy();g[~ok]=np.nan
        x=self.solve(T=t,radiation_supported=ok,photo=g)
        np.testing.assert_array_equal(x["reason"],[RATE_OUTSIDE,RADIATION_UNKNOWN,RATE_OUTSIDE|RADIATION_UNKNOWN,0])
        np.testing.assert_array_equal(x["temperature_K"],t)
        self.assertTrue(np.isnan(x["fractions"][:3]).all())
        self.assertTrue(np.all(x["rate_code"][:3]==255))
        self.assertTrue(np.isfinite(x["fractions"][3]).all())

    def test_explicit_extension_support(self):
        def extension(t):
            # Manufactured distinct extension evaluated at actual T, not
            # endpoint promotion. Test contract only, no physical claim.
            c,r=self.table.evaluate_balance(np.full(len(t),1e6))
            return c*(t[:,None]/1e6)**.1,r,np.full((len(t),10),4,np.uint8)
        s=BatchedEquilibrium(self.table,AB,JUMPS,library=LIB,batch_rows=8,
                             extension=extension,extension_identity="manufactured extension")
        x=self.solve(s,T=np.array([1e3,1e6,1e9,1e8]))
        self.assertTrue(np.all(x["reason"]==0))
        self.assertTrue(np.all(x["rate_code"][[0,2]]==4))
        self.assertTrue(np.all(x["rate_code"][[1,3]]==0))

    def test_invalid_extension_code_rejected(self):
        def extension(t):
            c,r=self.table.evaluate_balance(np.full(len(t),1e6))
            return c,r,np.zeros((len(t),10),np.uint8)
        s=BatchedEquilibrium(self.table,AB,JUMPS,library=LIB,batch_rows=8,
                             extension=extension,extension_identity="bad")
        with self.assertRaisesRegex(ValueError,"support contract"):
            self.solve(s,T=np.array([1e3,1e6,1e9,1e8]))

    def test_thread_parity(self):
        o=BatchedEquilibrium(self.table,AB,JUMPS,library=LIB,batch_rows=8,threads=2)
        a,b=self.solve(),self.solve(o)
        np.testing.assert_array_equal(a["fractions"],b["fractions"])
        np.testing.assert_array_equal(a["electron_density_cm3"],b["electron_density_cm3"])

    def test_memory_and_batch_guards(self):
        with self.assertRaises(MemoryError):BatchedEquilibrium(self.table,AB,JUMPS,library=LIB,max_work_bytes=1)
        s=BatchedEquilibrium(self.table,AB,JUMPS,library=LIB,batch_rows=2)
        with self.assertRaisesRegex(ValueError,"dimensions"):self.solve(s)

    def test_bad_ids_and_radiation_rejected(self):
        with self.assertRaisesRegex(ValueError,"identity"):self.solve(ids=[1,1,2,3])
        g=self.photo.copy();g[1,0]=-1
        with self.assertRaisesRegex(ValueError,"radiation"):self.solve(photo=g)

    def test_no_extension_without_provenance(self):
        with self.assertRaisesRegex(ValueError,"provenance"):
            BatchedEquilibrium(self.table,AB,JUMPS,library=LIB,extension=lambda t:None)

if __name__=="__main__":unittest.main()
