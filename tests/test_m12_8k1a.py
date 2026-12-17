"""Numerical hot-continuum controls use the original registered tables, not fake Gaunt data."""
import hashlib
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
from chianti_tools.rt.bhw_hot_ff import HotContinuum, MergedGaunt, TMIN,TMAX,EXPECTED,BANDS
from chianti_tools.rt.bhw_pie_maps import geometry
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"qualification/rt"))
import qualify_m12_8k1a as k
REF=ROOT/"qualification/private/m12_8k1a/reference"

class Hot(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.model=HotContinuum(REF,.08203515443298177)
    def test_reference_and_quadrature(self):
        self.assertLess(self.model.gates["max_bolometric_reference_relative"],.015)
        self.assertLess(self.model.gates["max_offnode_quadrature_interpolation_relative"],2e-4)
        for n,h in EXPECTED.items():self.assertEqual(hashlib.sha256((REF/n).read_bytes()).hexdigest(),h)
    def test_density_squared(self):
        t=np.array([2e8,4e9]);x=self.model.emissivity(t,np.ones(2))
        self.assertTrue(np.all(x>0));np.testing.assert_allclose(self.model.emissivity(t,np.array([3.,4.])),x*np.array([[9],[16]]),rtol=1e-14)
    def test_domain(self):
        for t in (TMIN-1,TMAX+1):
            with self.assertRaises(ValueError):self.model.emissivity(np.array([t]),np.ones(1))
    def test_partition(self):
        t=np.array([9999,1e4,1e8,1e8+1,1e10,1e10+1,1e9])
        np.testing.assert_array_equal(k.phase_ids(t,np.array([0,0,0,0,0,0,1],bool)),[1,0,0,2,2,3,4])
    def test_combination_and_unknown(self):
        n=2;ids=np.arange(8);ijk=np.array(list(np.ndindex(n,n,n)));edges=geometry(ids,ijk+.5,np.ones(3),n)
        v1=np.array([.1,0.,.4,0.,0.,0.,0.,0.]);v2=np.array([.2,.3,0.,0.,0.,0.,0.,0.])
        w=v1*5;h=v2*7
        maps,p=k.combine(w,v1,h,v2,edges,0)
        self.assertAlmostEqual(p,w.sum()+h.sum())
        for m in maps.values():
            self.assertAlmostEqual(np.nansum(m["pixel_known_power"]),p)
            self.assertAlmostEqual(np.nansum(m["intrinsic_intensity"])*4*np.pi,p)
        self.assertTrue(np.isnan(maps["x"]["slice_value"][1,1]))
    def test_plot(self):
        ids=np.arange(8);xyz=np.array(list(np.ndindex(2,2,2)))+.5
        e=geometry(ids,xyz,np.ones(3),2)
        v=np.array([.2,0,.4,0,0,0,0,0]);h=np.array([.2,.3,0,0,0,0,0,0]);z=np.zeros(8)
        w,_=k.combine(v*5,v,z,z,e,0);hot,_=k.combine(z,z,h*7,h,e,0);c,_=k.combine(v*5,v,h*7,h,e,0)
        with tempfile.TemporaryDirectory() as tmp:
            tmp=Path(tmp)
            k.map_plot(w,hot,c,e,"fixture",tmp/"map",["png"])
            k.slice_plot(w,hot,c,"fixture",tmp/"slice",["png"])
            with patch.object(k,"N",2):
                k.phase_plot(np.column_stack((v,z,h,z,z)),np.ones(8),e,0,tmp/"phase",["png"])
            for name in ("map","slice","phase"):self.assertGreater((tmp/(name+".png")).stat().st_size,1000)
    def test_native_fixture(self):
        n=2;ids=np.arange(8);xyz=np.array(list(np.ndindex(2,2,2)))+.5
        t=np.array([1e7,2e8,2e10,9999,1e8,3e9,1e7,1e7])
        # source outside domain so this test checks disjoint native phases.
        m=np.ones(8);v=np.ones(8);valid=(t>=1e4)&(t<=1e8)
        g={"ids":ids,"coarse_flags":np.where(valid,0,1),"total_moments":np.column_stack((v,m,m*t)),
            "eligible_moments":np.column_stack((v*valid,m*valid,m*t*valid)),
            "eligible_count":valid.astype(int),"native_count":np.ones(8,int)}
        p=SimpleNamespace(start=0,flags=np.where(t<1e4,1,np.where(t>1e8,2,0)).astype(np.uint8),
            cells=SimpleNamespace(temperature=t,cell_volume=v,mass_density=m,members={"source_center_cm":xyz,"source_width_cm":np.ones((8,3))}),
            hydrogen_density_adopted=np.ones(8))
        f={"geometry":{"domain_left_cm":[0]*3,"domain_right_cm":[2]*3,"cells":8},"composition":{"mass_per_hydrogen_g":1.},
            "metadata":{"assumptions":{"gamma":5/3}}}
        bins={str(b):dict(cells=int((p.flags==b).sum()),mass_g=float(m[p.flags==b].sum()),volume_cm3=float(v[p.flags==b].sum())) for b in np.unique(p.flags)}
        gc={"source":{"position_pc":[100.,100.,100.],"inner_radius_pc":.1},"records":[{"start":0,"stop":8,"bins":bins}]}
        edges=geometry(ids,xyz,np.ones(3),n)
        with patch.multiple(k,N=2,iter_prepared_cells=lambda s,f:iter([p])):
            count,vol,mass,power,*_=k.accumulate(None,g,edges,f,gc,self.model)
        np.testing.assert_array_equal(count.sum(0),[4,1,2,1,0])
        np.testing.assert_allclose(power[[1,5]],self.model.emissivity(t[[1,5]],np.ones(2)))
        self.assertTrue(np.all(power[[0,2,3,4,6,7]]==0))

if __name__=="__main__":unittest.main()
