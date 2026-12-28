"""New native batch integration gates, independent manufactured fixtures."""
import os,unittest
import numpy as np
from numpy.testing import assert_allclose,assert_array_equal
from chianti_tools.rt import (LeafMesh,LeafIndex,CellField,ObserverSources,
    ObserverExtinction,observer_map,spectral_observer_map,stream_observer_map,line_ppv,field_spectrum)
from test_m12_12_4_observer_products import fixture,prepare,WAVE
from chianti_tools.rt.energy import EnergyGrid
LIB=os.environ.get("CHIANTI_M12126_LIBRARY")

@unittest.skipUnless(LIB,"native M12.12.6 library required")
class StreamTest(unittest.TestCase):
    def setup_case(self,partial=False):
        m=LeafMesh([0,0,0],[2,1,1],[2,1,1],[0]+[1]*8,
                    [[0,0,0]]+[[x,y,z] for x in (2,3) for y in (0,1) for z in (0,1)])
        s=np.arange(1,19,dtype=float).reshape(9,2);ok=np.ones_like(s,bool)
        if partial:ok[0,0]=False
        src=ObserverSources(m,("A","B"),s,ok,"manufactured")
        mask=np.ones_like(ok)
        if partial:mask[1,1]=False
        ext=ObserverExtinction(CellField(m,s/13,mask),CellField(m,s/31),
            CellField(m,s/17),("prescribed BF","prescribed BB","scatter-out"))
        return LeafIndex(m),src,ext

    def test_adaptive_map_and_batch_parity(self):
        for partial in (False,True):
            idx,s,x=self.setup_case(partial)
            for sign in (-1,1):
                kw=dict(axis=0,sign=sign,incident=[1.,3.])
                h=[-.1,.32,1.1];v=[.02,.61,1.1]
                ref=observer_map(idx,s,x,h,v,**kw)
                for b in (1,3,30):
                    q=stream_observer_map(idx,s,x,h,v,library=LIB,ray_batch=b,threads=2,**kw)
                    for k in ("intrinsic_known","known_emergent","internal_removed","emergent","complete","intrinsic_complete"):
                        assert_allclose(q[k].squeeze(-2),ref[k],rtol=2e-12,atol=0,equal_nan=True,err_msg=k)
                    assert_allclose(q["material_volume_cm3"],ref["material_volume_cm3"])
                f=stream_observer_map(idx,s,x,h,v,library=LIB,ray_batch=2,retain_maps=False,**kw)
                for k in ("intrinsic_known","known_emergent"):
                    assert_allclose(f[k],q[k].sum((0,1)),rtol=2e-12)
                assert_array_equal(f["complete"],q["complete"].all((0,1)))

    def test_spectral_common_opacity_and_identity(self):
        m,l,u,T=fixture();g=EnergyGrid(np.linspace(9.95,10.05,129))
        s,x=prepare(m,l,u,T,[1,0,0],g,.5);idx=LeafIndex(m)
        h=[0,.4,2];v=[0,1,2];inc=np.linspace(0,1,128)
        p=spectral_observer_map(idx,s,x,h,v,axis=0,incident=inc)
        q=stream_observer_map(idx,s,x,h,v,axis=0,incident=inc,library=LIB,ray_batch=2)
        for k in ("intrinsic_known","known_emergent","internal_removed","complete"):
            assert_allclose(p[k],q[k],rtol=2e-12,atol=0,err_msg=k)
        self.assertEqual(q["components"],s.components)
        assert_allclose(line_ppv(q,"A",WAVE)["known_ppv"],line_ppv(p,"A",WAVE)["known_ppv"])
        assert_allclose(field_spectrum(q)["known"],field_spectrum(p)["known"])
        self.assertEqual(np.count_nonzero(q["intrinsic_known"][:,:,0,:-1]),0)

    def test_thin_thick_analytic_ledger(self):
        m=LeafMesh.uniform([0,0,0],[2,1,1],[2,1,1])
        idx=LeafIndex(m);s=ObserverSources(m,("A",),np.full((2,1),12*np.pi),np.ones((2,1),bool),"slab")
        zero=ObserverExtinction.transparent(m,1)
        for tau in (0.,1e-12,.01,1.,30.,1000.):
            x=ObserverExtinction(CellField(m,np.full((2,1),tau/2)),zero.bound_bound,zero.scattering_out,("prescribed","zero","zero"))
            q=stream_observer_map(idx,s,x,[0,1],[0,1],axis=0,incident=[2.],library=LIB,retain_maps=False)
            expected=6 if tau==0 else 6*(-np.expm1(-tau)/tau)
            assert_allclose(q["known_emergent"][:,0,0],[2*np.exp(-tau),expected],rtol=2e-12,atol=0)
            assert_allclose(q["known_emergent"]+q["internal_removed"].sum(1),q["intrinsic_known"],rtol=2e-12)

    def test_limits_and_vacuum(self):
        m=LeafMesh([0,0,0],[2,1,1],[2,1,1],[0],[[0,0,0]],allow_holes=True)
        idx=LeafIndex(m);s=ObserverSources(m,("A",),[[4*np.pi]],[[True]],"fixture");x=ObserverExtinction.transparent(m,1)
        q=stream_observer_map(idx,s,x,[0,1],[0,1],axis=0,library=LIB)
        assert_allclose(q["known_emergent"][0,0,1],1.)
        with self.assertRaises(ValueError):stream_observer_map(idx,s,x,[0,1],[0,1],library=LIB,max_bytes=1024)
        with self.assertRaises(ValueError):stream_observer_map(idx,s,x,[0,.5,1],[0,1],axis=0,library=LIB,max_subrays=1)

if __name__=="__main__":unittest.main()
