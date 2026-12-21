import numpy as np
import unittest
from pathlib import Path
from chianti_tools.rt.bhw_differential_spectrum import Moments,ion_em,differential,integrate,wavelength_product,FF_CONSTANT,K_EV
class Constant:
    bounds=(1e-4,1e4,1e-4,1e4)
    def fn(self,coords):return np.ones(len(coords))
class TestDifferential(unittest.TestCase):
    def test_deposition(self):
        m=Moments([4,5,6],[1,2]);m.add([1e4,10**4.5,1e6],[[3,4],[2,4],[7,8]])
        m.verify();np.testing.assert_allclose(m.em,[[4,1,7],[6,2,8]])
    def test_outside(self):
        with self.assertRaises(ValueError):Moments([4,5],[1]).add([1e6],[[1]])
    def test_analytic(self):
        m=Moments([4,5],[1]);m.add([1e4],[[3.]])
        kt=K_EV*1e4;e=np.array([1.,2.,3.])
        p,s=differential(m,e,Constant(),False)
        np.testing.assert_allclose(p,FF_CONSTANT*100*3/kt*np.exp(-e/kt));assert np.all(s==1)
        bins,_=integrate(m,e,Constant(),False,8)
        np.testing.assert_allclose(bins,FF_CONSTANT*100*3*(np.exp(-e[:-1]/kt)-np.exp(-e[1:]/kt)))
    def test_support(self):
        m=Moments([4,5],[1]);m.add([1e4],[[3.]])
        p,s=differential(m,[1.,1e8],Constant(),False)
        assert p[0]>0 and p[1]==0 and s.tolist()==[1,0]
    def test_ion_em(self):
        a=ion_em([1e5],[2.],[3.],[[0,1,0,0,1]],[5.],(1,2),[1.,.25])
        np.testing.assert_allclose(a,[[30,7.5]])
        with self.assertRaises(ValueError):ion_em([1e5],[2.],[2.],[[0,1,0,0,1]],[5.],(1,2),[1.,.25])
    def test_wavelength(self):
        x=wavelength_product([1,2,4],[8,np.nan],[1.5,3,5],[2,3,4],[1,0,0])
        assert np.isnan(x['known_combined_bin_power_erg_s'][0])
        assert x['known_combined_bin_power_erg_s'][1]==10
        assert x['baseline_line_outside_erg_s']==4
        assert np.nansum(x['continuum_density_erg_s_A']*np.diff(x['wavelength_edges_A']))==8

    def test_actual_warm_gaunt_band(self):
        from chianti_tools.rt.bhw_pie_emission import FreeFreeBands
        root=Path(__file__).resolve().parents[1]
        model=FreeFreeBands(root/'qualification/private/m12_5/m12_5g/continuum_reference/chianti/continuum/gffgu.dat')
        t=1e6
        m=Moments([5,6,7],[1,2]);m.add([t],[[1.,.3]])
        e=np.geomspace(1.5,3.1,257)
        p,s=integrate(m,e,model,False,8)
        b,status=model.evaluate(np.array([t]),np.array([1.]),np.array([[0.,1.,.3]]))
        assert status[0,0]==1 and np.all(s>1-1e-12)
        np.testing.assert_allclose(p.sum(),b[0,0],rtol=1e-3)
if __name__=='__main__':unittest.main()
