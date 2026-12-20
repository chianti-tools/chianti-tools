import hashlib
import json
import os
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'qualification/rt'))
from m12_8e3_geometry import audit_zones,read_native_probe
from chianti_tools.rt.reference_models import ReferenceCase
from qualify_m12_8e import compare_refinement

class TestAllFaces(unittest.TestCase):
    def setUp(self):
        self.r=json.loads((ROOT/'qualification/private/m12_8e2/diagnostic/receipt.json').read_text())
        self.c=ReferenceCase.from_descriptor(self.r['canonical'])
    def fixture(self,tag):
        r=self.r['runs'][tag]
        return {k:{f:np.array(v) for f,v in t.items()} for k,t in r['tables'].items()},r['params']
    def test_actual_nominal_and_refined(self):
        zones=[]
        for tag in ('nominal','refined'):
            t,p=self.fixture(tag)
            z,d=audit_zones(t,self.c,p)
            self.assertEqual(d['geometry'],self.r['runs'][tag]['geometry'])
            self.assertEqual(len(d['all_sample_diagnostics']),d['geometry']['finite_cell']+1)
            zones.append(z)
        compare_refinement(*zones)
    def test_multiple_finite_and_negative_width_rejected(self):
        for width in (1.,-1.):
            t,p=self.fixture('refined')
            for a in t.values():a['delta_r'][1]=width
            with self.assertRaisesRegex(ValueError,'one finite'):audit_zones(t,self.c,p)
    def test_nonzero_padding_rejected(self):
        t,p=self.fixture('refined');t['COOLING']['total'][-1]=1e-20
        with self.assertRaisesRegex(ValueError,'nonzero trailing'):audit_zones(t,self.c,p)
    def test_inconsistent_face_geometry_rejected(self):
        t,p=self.fixture('refined');t['HEATING']['radius'][1]*=1.001
        with self.assertRaisesRegex(ValueError,'geometry mismatch'):audit_zones(t,self.c,p)
        t,p=self.fixture('refined')
        for a in t.values():a['n_p'][1]*=.9
        with self.assertRaisesRegex(ValueError,'physical mismatch'):audit_zones(t,self.c,p)
    def test_inconsistent_face_physics_rejected(self):
        t,p=self.fixture('refined')
        t['HEATING']['total'][1]*=2
        with self.assertRaisesRegex(ValueError,'face/finite-cell disagreement'):audit_zones(t,self.c,p)
    @unittest.skipUnless(os.environ.get('M12_8E2_PROBE_EVIDENCE'),'set M12_8E2_PROBE_EVIDENCE to replay original FITS with astropy')
    def test_original_archive_replay(self):
        path=Path(os.environ['M12_8E2_PROBE_EVIDENCE'])
        sha=lambda b:hashlib.sha256(b).hexdigest()
        self.assertEqual(sha(path.read_bytes()),self.r['archive_sha256'])
        prefix='m12_8e2-xstar-probe/'
        with tempfile.TemporaryDirectory() as tmp, tarfile.open(path,'r:gz') as archive:
            blobs={}
            for m in archive:
                if m.isdir():continue
                self.assertTrue(m.isfile() and m.name.startswith(prefix))
                k=m.name[len(prefix):]
                self.assertNotIn('..',Path(k).parts);self.assertFalse(Path(k).is_absolute());self.assertNotIn(k,blobs)
                blobs[k]=archive.extractfile(m).read()
            raw=json.loads(blobs.pop('raw-sha256.json'))
            self.assertEqual(raw,self.r['raw_members'])
            self.assertEqual({k:sha(v) for k,v in blobs.items()},raw)
            zones=[]
            for tag in ('nominal','refined'):
                base='xstar/sw_inner_warm_domain/'+tag+'/'
                root=Path(tmp)/tag;root.mkdir()
                for k in ('xout_abund1.fits','xout_cont1.fits','xout_step.log'):(root/k).write_bytes(blobs[base+k])
                p=json.loads(blobs[base+'parameters.json'])
                self.assertEqual(p,self.r['runs'][tag]['params'])
                z,d,cont=read_native_probe(self.c,root,p)
                self.assertEqual(d['geometry'],self.r['runs'][tag]['geometry'])
                self.assertLessEqual(max(cont['moment_errors'].values()),.001)
                zones.append(z)
            compare_refinement(*zones)
if __name__=='__main__':unittest.main()
