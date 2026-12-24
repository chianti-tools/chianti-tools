"""Manufactured recovery tests; no physical atomic-database claims."""
from pathlib import Path
import importlib.util
import unittest
from types import SimpleNamespace
import numpy as np

p=Path(__file__).resolve().parents[1]/"examples/bhw_uniform64/extended_coverage.py"
spec=importlib.util.spec_from_file_location("bhw_extended_coverage",p)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)


class ExtendedCoverageTests(unittest.TestCase):
    def test_temperature_continuation_low_interior_high(self):
        t=np.array([1.,100.,200.,1e4,1e15])
        np.testing.assert_array_equal(m.nearest_nodes(t,[100.,200.,1e4],[2.,np.nan,8.]),[2.,2.,2.,8.,8.])

    def test_missing_atomic_data_not_zero(self):
        self.assertTrue(np.isnan(m.nearest_nodes([1.,1e15],[100.],[np.nan])).all())
        self.assertTrue(np.isnan(m.nearest_nodes([1.,1e15],[100.],[0.])).all())
        with self.assertRaises(ValueError):m.nearest_nodes([0.],[100.],[2.])

    def test_cie_endpoint_charge_conservation(self):
        cie=SimpleNamespace(logt=np.array([4.,9.]),frac=np.array([[.9,.1],[.1,.9]]),
                            weights=np.array([0.,1.]),layout=SimpleNamespace(offsets=[0,2]))
        t=np.array([1e3,1e6,1e12]); orig=t.copy()
        f,ne=m.conditional_cie(cie,t,np.ones(3)*2)
        np.testing.assert_allclose(f.sum(1),1)
        np.testing.assert_allclose(ne,[.2,.84,1.8])
        np.testing.assert_array_equal(t,orig)

    def test_disjoint_strict_and_increment(self):
        known=np.array([[True,False],[False,False]])
        p,q=m.missing_only(known,np.array([[42.,3.],[np.nan,0.]]),np.ones((2,2),bool))
        np.testing.assert_array_equal(p,[[0.,3.],[0.,0.]])
        np.testing.assert_array_equal(q,[[False,True],[False,True]])
        a=np.zeros((2,2));v=a.copy()
        m.accumulate(a,v,np.array([0,0]),np.array([2.,5.]),p,q)
        np.testing.assert_array_equal(a,[[0.,3.],[0.,0.]])
        np.testing.assert_array_equal(v,[[0.,7.],[0.,0.]])

    def test_recovery_all_positive_temperatures_and_density_mask(self):
        from chianti_tools.rt.bhw_hydrogenic_emission import LINES
        from chianti_tools.rt.state import IonLayout
        layout=IonLayout((1,2,16))
        series={f"Z{z}/A/RR/{u}-{l}":SimpleNamespace(
            temperature=np.array([1e4,1e8]),coefficient=np.array([3.,1.]),
            status=np.array([1,2])) for _,z,u,l in LINES}
        refresh=SimpleNamespace(ions=[(6,2,16,15,None)],
            tables=[SimpleNamespace(label="SXVI",bounds=None)],rr={})
        model=SimpleNamespace(b=SimpleNamespace(lay=layout,ab=np.array([1.,.1,.01])),
            names=list(range(33)),groups=[],table=SimpleNamespace(series=series),ext={},refresh=refresh)
        r=m.Recovery(model,(np.array([1e5,1e8]),np.array([[2.,1.],[4.,2.]])))
        f=np.zeros((3,layout.nstages))
        for z,q in [(1,1),(2,2),(16,15)]:f[:,layout.stage_index(z,q)]=1.
        known=np.zeros((3,33),bool);known[0,21]=True
        p,ok=r.evaluate(np.array([1e2,1e12,1e12]),np.ones(3),
                        np.array([1.,1.,101.]),f,np.ones(3),known)
        self.assertTrue(ok[:2,9:15].all())
        self.assertFalse(ok[2].any())
        self.assertFalse(ok[0,21])
        self.assertTrue(ok[:2,22].all())
        self.assertAlmostEqual(p[1,21],.04)

    def test_approximate_mapped_coverage(self):
        from chianti_tools.rt.bhw_hybrid_emission import maps
        spatial=np.tile(np.arange(3,dtype=float),(3,1))
        strict=np.array([1.,0.,0.,0.,0.,0.,0.,0.])
        sv=np.array([1.,0.,0.,0.,0.,0.,0.,0.])
        extra=np.array([0.,2.,0.,0.,0.,0.,0.,0.])
        ev=np.array([0.,1.,0.,0.,0.,0.,0.,0.])
        z=maps(strict+extra,sv+ev,spatial,0)
        self.assertAlmostEqual(np.nansum(z['x']['pixel_known_power']),3.)
        self.assertAlmostEqual(np.sum(z['x']['known_geometric_fraction']),1.)
        self.assertTrue(np.isnan(z['x']['intrinsic_intensity']).any())

if __name__=="__main__":unittest.main()
