"""New H3-only portable guard; no accepted qualification repeated."""
import copy
from unittest.mock import patch
import unittest
import numpy as np
from test_m12_8g import src,chunk
from chianti_tools.rt import bhw_illumination as b
from chianti_tools.rt import bhw_illumination_portable as p

class Portable(unittest.TestCase):
    def setUp(self):
        self.s=src();self.p=chunk([[0,0,0],[5,3,2],[8,2,4]],1,[1,2,3],[4,0,1])
        q=b.illuminate(self.p,self.s);rec=b.record(q)
        old=copy.deepcopy(rec);old['bins']={str(int(k)&7):v for k,v in rec['bins'].items()}
        self.f=dict(records=[old],geometry=dict(cells=3,mass_g=sum(self.p.cells.mass_density*self.p.cells.cell_volume),volume_cm3=sum(self.p.cells.cell_volume)),snapshot_sha256='a'*64,flags={})
        self.g=b.build_illumination(iter([self.p]),self.f,self.s,prepared_catalog_sha256=b.catalog_digest(self.f))
    def run_stream(self,g,allowed=False):
        a={}
        with patch.object(p,'iter_prepared_cells',return_value=iter([self.p])):
            list(p.iter_portable_illumination(None,self.f,g,a,allow_portable=allowed))
        return a
    def test_exact(self):
        a=self.run_stream(self.g)
        self.assertTrue(a['complete']);self.assertEqual(a['exact_record_count'],1)
    def test_portable_explicit(self):
        g=copy.deepcopy(self.g);g['records'][0]['field_sha256']='0'*64
        with self.assertRaisesRegex(ValueError,'replay identity'):self.run_stream(g)
        a=self.run_stream(g,True)
        self.assertTrue(a['complete']);self.assertEqual(a['field_hash_mismatch_count'],1)
        self.assertFalse(a['all_original_hashes_equal'])
    def test_one_ulp_field_drift(self):
        q=b.illuminate(self.p,self.s)
        q.U_band[q.source_defined]=np.nextafter(q.U_band[q.source_defined],np.inf)
        with patch.object(p,'illuminate',return_value=q):
            a=self.run_stream(self.g,True)
        self.assertEqual(a['field_hash_mismatch_count'],1)
        self.assertTrue(a['complete'])
        self.assertLess(a['max_analytic_relative_error']['U_band'],p.RTOL)
    def test_flag_count_reject(self):
        g=copy.deepcopy(self.g);g['records'][0]['bins']['0']['cells']+=1
        with self.assertRaisesRegex(ValueError,'exact flag count'):self.run_stream(g,True)
    def test_partition_change_reject(self):
        g=copy.deepcopy(self.g);g['records'][0]['bins']['0']['mass_g']*=1.01
        with self.assertRaisesRegex(ValueError,'numerical mismatch'):self.run_stream(g,True)
    def test_range_change_reject(self):
        g=copy.deepcopy(self.g);g['ranges']['provisional_candidate']['U_band'][1]*=1.01
        with self.assertRaisesRegex(ValueError,'numerical mismatch'):self.run_stream(g,True)
    def test_bad_field_reject(self):
        q=b.illuminate(self.p,self.s);q.U_band[q.source_defined]*=1.01
        with self.assertRaisesRegex(ValueError,'U_band'):p.independent_analytic(q,self.s,self.s.moments(),reject_ambiguous=True)
    def test_mask_reject(self):
        q=b.illuminate(self.p,self.s);q.flags[1]|=8
        with self.assertRaisesRegex(ValueError,'mask mismatch'):p.independent_analytic(q,self.s,self.s.moments(),reject_ambiguous=True)
    def test_boundary_reject(self):
        pp=chunk([[1.5,0,0]],1,[1]);q=b.illuminate(pp,self.s)
        with self.assertRaisesRegex(ValueError,'ambiguous'):p.independent_analytic(q,self.s,self.s.moments(),reject_ambiguous=True)
if __name__=='__main__':unittest.main()
