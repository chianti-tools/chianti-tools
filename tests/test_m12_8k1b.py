import tempfile, unittest
from pathlib import Path
import numpy as np
from chianti_tools.rt.bhw_hot_cie import HotCIE,CIEContinuum
from chianti_tools.rt.bhw_hot_ff import HotContinuum
from chianti_tools.rt.state import IonLayout
from chianti_tools.rt.bhw_pie_maps import project
ROOT=Path(__file__).resolve().parents[1]
class TestCIE(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory();cls.path=Path(cls.tmp.name)/"chianti.ioneq"
        cls.layout=IonLayout((1,2,6))
        cls.ab=[1,.08,.0003]
        cls.write()
    @classmethod
    def tearDownClass(cls):cls.tmp.cleanup()
    @classmethod
    def write(cls,omit=None,bad=None):
        text=["3 6","7.0 8.5 9.0"]
        for z in (1,2,6):
            for q in range(z+1):
                if (z,q)==omit:continue
                v=([.1,.01,0] if q==z-1 else [.9,.99,1] if q==z else [0,0,0])
                if (z,q)==bad:v=[.5,.5,.5]
                text.append(f"{z:3d}{q+1:3d}"+"".join(f"{x:10.3e}" for x in v))
        cls.path.write_text("\n".join(text+[" -1","reference"]))
    def setUp(self):self.write()
    def model(self):return HotCIE(self.path,self.layout,self.ab)
    def test_masks(self):
        c=self.model()
        np.testing.assert_array_equal(c.support([1e8,1.01e8,1e9,1.01e9,1e10,np.nan]),[0,1,1,0,0,0])
        with self.assertRaises(ValueError):c.evaluate([1e10],[1])
    def test_charge_and_nodes(self):
        c=self.model(); f,ne=c.evaluate([10**8.5,1e9],[1,2])
        np.testing.assert_allclose(f[:,1],[.99,1])
        np.testing.assert_allclose(ne,[.99+.08*1.99+.0003*5.99,2*(1+.08*2+.0003*6)])
        for a,b in zip(c.layout.offsets[:-1],c.layout.offsets[1:]):np.testing.assert_allclose(f[:,a:b].sum(1),1)
    def test_interpolation(self):
        c=self.model();f,_=c.evaluate([10**8.75],[1]);np.testing.assert_allclose(f[:,1],[.995])
    def test_missing_stage(self):
        self.write(omit=(6,2))
        with self.assertRaises(ValueError):self.model()
    def test_bad_normalization(self):
        self.write(bad=(2,1))
        with self.assertRaises(ValueError):self.model()
    def test_short_row(self):
        s=self.path.read_text().splitlines();s[2]=s[2][:-10];self.path.write_text("\n".join(s))
        with self.assertRaises(ValueError):self.model()
    def test_continuum(self):
        c=self.model();h=HotContinuum(ROOT/"qualification/private/m12_8k1a/reference",.08)
        ff=CIEContinuum(h,c);t=np.array([1e9]);nh=np.array([3.])
        f,ne=c.evaluate(t,nh);x=ff.evaluate(t,nh,f,ne)
        expected=h.emissivity(t,nh)*ne[:,None]/(nh[:,None]*(1+2*h.he))
        np.testing.assert_allclose(x,expected,rtol=2e-14)
    def test_projection(self):
        edges=[np.arange(3,dtype=float)]*3;v=np.array([1,.5,0,1,1,0,1,1])
        p=np.array([1,2,0,4,5,0,7,8],float)
        s=np.where(v>0,np.where(v<1,4,1),0)
        x=np.divide(p,v,out=np.full(8,np.nan),where=v>0)
        maps,power=project(x,s,v,edges,1)
        self.assertEqual(power,p.sum())
        for m in maps.values():self.assertAlmostEqual(np.nansum(m["pixel_known_power"]),power)
if __name__=="__main__":unittest.main()
