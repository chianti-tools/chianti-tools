"""Final evidence-only gates; no atomic/simulation replay."""
import sys, tempfile, unittest, json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'qualification/amr'))
from verify_m12_11_8 import transcript,manifest,sha

class Freeze(unittest.TestCase):
    def test_manifest_rejects_gap_and_bad_hash(self):
        m=dict(schema='test',rows=2,shards=[dict(range=[0,2],file='chunk-00000000.npz',sha256='a'*64,bytes=2)])
        m['sha256']=sha(m);manifest(m,'test')
        m['shards'][0]['range']=[1,2]
        with self.assertRaises(ValueError):manifest(m,'test')
        m['sha256']=sha({k:v for k,v in m.items() if k!='sha256'})
        with self.assertRaises(ValueError):manifest(m,'test')
    def test_reported_transcript(self):
        p=ROOT/'frozen-references/v0.6.11-M12.11.7/workstation-transcript.txt'
        if not p.exists():self.skipTest('private original transcript not distributed')
        r=transcript(p);self.assertEqual(r['status'],'PASS_REPORTED_WORKSTATION_GATES')
        self.assertEqual([x['rows'] for x in r['weak']],[512,1024,2048,4096])
        with tempfile.TemporaryDirectory() as d:
            q=Path(d)/'bad.txt';q.write_text(p.read_text().replace('M12.11.7 PAUSED 512 2 1','M12.11.7 CONVERGED 512 2 1'))
            with self.assertRaises(ValueError):transcript(q)
if __name__=='__main__':unittest.main()
