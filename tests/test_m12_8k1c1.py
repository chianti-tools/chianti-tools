"""Manufactured fixtures, runnable under unittest or pytest, no external data."""
import tempfile
import unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt import hydrogenic_data as h

class TestHydrogenicData(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path=Path(self.tmp.name)/"fixture.dat"

    def put(self,text):
        self.path.write_text(text)
        return self.path

    def test_hlike_index(self):
        self.assertEqual([h.hydrogenic_nl(i) for i in range(6)],[(1,0),(2,0),(2,1),(3,0),(3,1),(3,2)])
        self.assertEqual(h.hydrogenic_nl(819),(40,39))
        with self.assertRaises(ValueError):h.hydrogenic_nl(-1)

    def test_shell_tpn(self):
        p=self.put("# fake\n201809260\n3\n1 2 8\n1 3 2\n2 3 1\n")
        self.assertEqual(list(h.iter_tpn(p)),[((1,2),8.),((1,3),2.),((2,3),1.)])

    def test_tpn_bad(self):
        for bad in ["1 2 -1","2 1 8","1 2 nan","1 2 1 extra",""]:
            with self.subTest(bad=bad):
                p=self.put("201809260\n2\n"+bad+"\n")
                with self.assertRaises(ValueError):list(h.iter_tpn(p))

    def test_tpn_resolved(self):
        p=self.put("201809271\n3\n2\n1 0 2 1 10\n1 0 3 1 1\n2 1 3 0 2\n2 0 3 1 3\n2 1 3 2 4\n")
        self.assertEqual(len(list(h.iter_tpn(p,True))),5)

    def test_pcs(self):
        p=self.put("201810020\n1\n2\n1 0 0 -40\n1 0 .5 -41\n")
        k,a=list(h.iter_pcs(p))[0];self.assertEqual(k,(1,0))
        np.testing.assert_array_equal(a,[[0,-40],[.5,-41]])

    def test_pcs_reject(self):
        for row in ["1 0 0 -41","1 1 .5 -41","1 0 .5 inf"]:
            with self.subTest(row=row):
                p=self.put("201810020\n1\n2\n1 0 0 -40\n"+row+"\n")
                with self.assertRaises(ValueError):list(h.iter_pcs(p))

    def test_sh95(self):
        p=self.put("2 2\n10 1 500 A 1 2\n1e-20\n100 1 500 A 2 2\n2e-20\n10 1 1000 A 3 2\n3e-20\n100 1 1000 A 4 2\n4e-20\n1 2 3 4\n")
        t,n,k,a,tr=h.read_sh95(p,1,"A");self.assertEqual(k,[(2,1)])
        np.testing.assert_array_equal(t,[500,1000]);np.testing.assert_array_equal(n,[10,100]);self.assertEqual(a.shape,(2,2,1))
        np.testing.assert_array_equal(tr,[[1,2],[3,4]])
        with self.assertRaises(ValueError):h.read_sh95(p,1,"B")

    def test_collisions(self):
        p=self.put("20061204\n2 0 1 0 "+"1 "*8+"\n-1\n")
        t,a=h.read_collisions(p);self.assertEqual(len(a),1);self.assertEqual(t[-1],25)
        p.write_text(p.read_text()+"3\n")
        with self.assertRaises(ValueError):h.read_collisions(p)

    def test_2s(self):
        p=self.put("20231106\n2\n1 0.75\n2 3\n")
        np.testing.assert_array_equal(h.read_2s(p),[.75,3])

    def test_same_shell(self):
        p=self.put("201809281\n1\n2\n1\n2 0 1 .5 1.5\n")
        self.assertEqual(list(h.iter_same_shell(p)),[((1,2,0,1),.5,1.5)])

    def test_raw_fit(self):
        p=self.put("20061204\n"+"1 2 3 4 5 6 7 8 9\n"*401)
        self.assertEqual(h.read_fit(p).shape,(401,9))
        p.write_text(p.read_text()+"0\n")
        with self.assertRaises(ValueError):h.read_fit(p)

    def test_energies(self):
        p=self.put("20190102\n"+"1 -1 -1 -1 0\n-1 -1 -1 -1 1\n"*30)
        self.assertEqual(len(h.read_energies(p)),30)
        p.write_text(p.read_text().replace("-1 -1 -1 -1 1","-1 -1 -1 -1 0",1))
        with self.assertRaises(ValueError):h.read_energies(p)

    def test_rr(self):
        p=self.path;header="130216 820 820 41 fixture\n"
        with p.open("w") as f:
            f.write(header)
            for z in range(30):
                n=820 if z<2 else 210
                for i in range(n):f.write(f"{z} {i}"+(" -15"*41)+"\n")
                f.write(f"{z} {n}"+(f" {np.log10(2*n*1e-15):.10f}"*41)+"\n")
            f.write(header)
        t,b=h.read_rr(p);self.assertEqual(len(b),30);self.assertEqual(t[-1],10+float(np.float32(.01)))
        np.testing.assert_allclose(np.power(10,b[1][0]-b[1][1]).sum(axis=0),.5,rtol=1e-9)
        p.write_text(header+"0 1 "+"-15 "*41+"\n")
        with self.assertRaises(ValueError):h.read_rr(p)

if __name__=="__main__":unittest.main()
