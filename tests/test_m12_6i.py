"""M12.6i focused benchmark infrastructure only; no old science replay."""
import importlib.util
import tempfile
import unittest
from unittest.mock import patch
import sys
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
SPEC=importlib.util.spec_from_file_location('m126i_driver',ROOT/'qualification/rt/qualify_m12_6i.py')
I=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(I)

sys.path.insert(0, str(ROOT/'qualification/rt'))
from qualify_m12_7h import historical_j_view

class TestBenchmark(unittest.TestCase):
    def test_accepted_manifest(self):
        # Verify exact accepted H bytes in the reconstructed immutable J view.
        with historical_j_view(ROOT) as view:
            with patch.object(I, 'ROOT', view), patch.object(I, 'REF', view/'qualification/private/m12_6h/accepted'):
                r=I.verify_sources()
        self.assertEqual(r['entries'],1142)
        self.assertEqual(r['immutable_verified'],1141)

    def test_reject_wrong_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'bad.tar.gz';p.write_bytes(b'not the archive')
            with self.assertRaisesRegex(ValueError,'H archive identity'):I.verify_h(p)
            with self.assertRaisesRegex(ValueError,'raw archive identity'):I.extract_raw(p,Path(tmp),{})

    def test_rotation(self):
        calls=[]
        funcs={k:lambda k=k:calls.append(k) for k in 'abc'}
        samples=I.rotated_calls(funcs,2,5)
        self.assertEqual(calls,
                         list('abcabc'+'abc'+'bca'+'cab'+'abc'+'bca'))
        self.assertTrue(all(len(v)==5 and min(v)>=0 for v in samples.values()))

    def test_statistics(self):
        s=I.stats([1,2,3,4,9])
        self.assertEqual(s['median_s'],3);self.assertEqual(s['min_s'],1);self.assertEqual(s['max_s'],9)
        self.assertEqual(s['samples_s'],[1,2,3,4,9])

    def test_manufactured_is_reproducible(self):
        g,k,q,l=I.make_case(8,16);gg,kk,qq,ll=I.make_case(8,16)
        for a,b in zip((g.faces_cm,k,q,l),(gg.faces_cm,kk,qq,ll)):
            np.testing.assert_array_equal(a,b)
        self.assertEqual(k.shape,(8,16));self.assertEqual(q[0],0);self.assertEqual(l[0],0)

    def test_numpy_full_and_reduced(self):
        g,k,q,l=I.make_case(8,16)
        full=I.numpy_march(g,k,q,l,True);reduced=I.numpy_march(g,k,q,l,False)
        self.assertEqual(I.output_bytes(reduced),48*16)
        self.assertEqual(I.output_bytes(full),8*(6*16+2*8+8*16+2*(9*16+2*8*16)))
        self.assertTrue(all(v==0 for v in I.compare(reduced,I.summary(full),q,l).values()))

    def test_compare_rejects_missing_and_invalid(self):
        g,k,q,l=I.make_case(2,3);x=I.numpy_march(g,k,q,l,False)
        with self.assertRaisesRegex(ValueError,'matched output keys'):I.compare({},x,q,l)
        y=dict(x);y['Q_escaped']=np.full(3,np.nan)
        with self.assertRaisesRegex(ValueError,'invalid output'):I.compare(y,x,q,l)

    def test_compare_independent_moments(self):
        g,k,q,l=I.make_case(2,3);x=I.numpy_march(g,k,q,l,False)
        y=dict(x);y['L_escaped']=x['L_escaped']+l*.01
        self.assertAlmostEqual(I.compare(y,x,q,l)['L_escaped'],.01)

    def test_backend_matrix(self):
        self.assertEqual([I.name(b) for b in I.backends([1,2,4],'s','o')],
            ['numpy_1','serial_1','openmp_1','openmp_2','openmp_4'])

    def test_rss_positive(self):
        r=I.rss()
        self.assertGreater(r['peak_rss_bytes'],0)
        if Path('/proc/self/status').is_file():
            self.assertEqual(r['peak_source'],'proc_VmHWM')
            self.assertGreaterEqual(r['peak_rss_bytes'],r['current_rss_bytes'])

    def test_native_matched_outputs(self):
        self.assertTrue(I.native_radial_status()['available'],'build radial library first')
        g,k,q,l=I.make_case(16,24)
        x=I.direct(('openmp',1,None),g,k,q,l,True)
        y=I.direct(('openmp',1,None),g,k,q,l,False)
        ref=I.numpy_march(g,k,q,l,True)
        self.assertLessEqual(max(I.compare(x,ref,q,l).values()),I.TARGET)
        self.assertTrue(all(np.array_equal(v,I.summary(x)[n]) for n,v in I.unpack(y).items()))
        self.assertEqual(I.output_bytes(x),x.output_bytes)

    def test_memory_worker(self):
        with tempfile.TemporaryDirectory() as tmp:
            g,k,q,l=I.make_case(8,16);p=Path(tmp)/'input.npz'
            np.savez(p,faces=g.faces_cm,k=k,q=q,l=l)
            z=I.isolated_memory(p,('numpy',1,None),False)
            self.assertEqual(z['output_bytes'],48*16)
            self.assertGreaterEqual(z['after']['peak_rss_bytes'],z['before']['peak_rss_bytes'])
            if Path('/proc/self/status').is_file():
                self.assertEqual(z['after']['peak_source'],'proc_VmHWM')
                self.assertGreaterEqual(z['after']['peak_rss_bytes'],z['after']['current_rss_bytes'])

if __name__=='__main__':unittest.main()
