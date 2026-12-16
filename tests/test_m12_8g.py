"""New illumination tests only; no earlier qualification execution."""
import copy
import math
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import numpy as np
from chianti_tools.rt import bhw_illumination as b
from chianti_tools.rt.sed import SED, RYD_EV, C_CM_S, EV_ERG
from chianti_tools.synth.readers._common import PC

def src(pos=(0.,0.,0.), radius=1., L=1e45):
    return b.CentralAGN(SED.powerlaw(RYD_EV,1000*RYD_EV,-1,luminosity_erg_s=L),pos,radius,"test")

def chunk(centres, widths, n, flags=None, start=0):
    c=np.asarray(centres,float)*PC; w=np.broadcast_to(np.asarray(widths,float),c.shape)*PC
    cells=SimpleNamespace(members={"source_center_cm":c,"source_width_cm":w},
                          mass_density=np.ones(len(c))*1e-24,cell_volume=np.prod(w,axis=1))
    return SimpleNamespace(cells=cells, hydrogen_density_adopted=np.array(n,float),
                           flags=np.array(flags if flags is not None else [0]*len(c),dtype=np.uint8),start=start)

class Illumination(unittest.TestCase):
    def test_analytic_moments(self):
        s=src();m=s.moments()
        q=1e45/math.log(1000)*(1/RYD_EV-1/(1000*RYD_EV))/EV_ERG
        self.assertAlmostEqual(m["Q_band_s"]/q,1.,places=12)
        self.assertAlmostEqual(m["L_band_erg_s"]/1e45,1.,places=12)
    def test_inverse_square_and_density(self):
        s=src();p=chunk([[5,0,0],[10,0,0],[0,10,0]],1,[2,2,4])
        a=b.illuminate(p,s)
        np.testing.assert_allclose(a.F_band_erg_cm2_s,1e45/(4*np.pi*(np.array([5,10,10])*PC)**2),rtol=1e-13)
        self.assertAlmostEqual(a.U_band[0]/a.U_band[1],4.)
        self.assertAlmostEqual(a.U_band[1]/a.U_band[2],2.)
        np.testing.assert_allclose(a.xi_band_erg_cm_s,4*np.pi*C_CM_S*s.moments()["mean_band_energy_eV"]*EV_ERG*a.U_band,rtol=1e-13)
    def test_aabb_boundary_and_preserved_flags(self):
        p=chunk([[0,0,0],[2,0,0],[2.01,0,0],[2,2,0],[8,0,0]],2,[1]*5,[4,0,0,0,2])
        a=b.illuminate(p,src())
        np.testing.assert_array_equal(a.flags,[12,8,0,0,2])
        self.assertTrue(np.isnan(a.U_band[:2]).all())
        self.assertTrue(np.isfinite(a.U_band[2:]).all())
        np.testing.assert_array_equal(p.flags,[4,0,0,0,2])
        np.testing.assert_array_equal(a.provisional_candidate,[False,False,True,True,False])
    def test_offset_non_cubic(self):
        a=b.illuminate(chunk([[3,0,0],[0,1,0]],[[2,1,4],[2,1,4]],[1,1]),src((1,0,0),0.5))
        np.testing.assert_allclose(a.nearest_cm/PC,[1,.5],atol=1e-14)
        np.testing.assert_array_equal(a.flags,[0,8])
    def test_source_descriptor_and_full_support(self):
        s=b.CentralAGN(SED.powerlaw(1,1e5,-1,luminosity_erg_s=1e45),(0,0,0),1,"tail")
        d=s.descriptor();self.assertEqual(b.CentralAGN.from_descriptor(d).descriptor(),d)
        self.assertGreater(d["moments"]["L_above_1000ryd_erg_s"],0)
        g=s.grouped(64);self.assertEqual(g.grid.edges_eV[-1],1e5)
        self.assertIn(RYD_EV,g.grid.edges_eV)
        self.assertIn(1000*RYD_EV,g.grid.edges_eV)
        bad=copy.deepcopy(d);bad["moments"]["Q_band_s"]*=2
        with self.assertRaisesRegex(ValueError,"descriptor"):b.CentralAGN.from_descriptor(bad)
    def test_rejections(self):
        for r in [0,-1,float("nan")]:
            with self.assertRaises(ValueError):src(radius=r)
        with self.assertRaises(ValueError):b.CentralAGN(SED.powerlaw(100,1000,-1),(0,0,0),1,"truncated")
        with self.assertRaises(ValueError):b.illuminate(chunk([[5,0,0]],1,[0]),src())
    def test_chunk_budgets_and_identity(self):
        p=chunk([[0,0,0],[5,0,0],[8,0,0]],1,[1,2,3],[4,0,1])
        old=b.record(b.illuminate(p,src(radius=.1)))
        # Independently reconstruct original flag bins, stripping new bit from records.
        old["bins"]={str(int(k)&7):v for k,v in old["bins"].items()}
        g=dict(cells=3,mass_g=float(np.sum(p.cells.mass_density*p.cells.cell_volume)),
               volume_cm3=float(np.sum(p.cells.cell_volume)))
        c=dict(records=[old],geometry=g,snapshot_sha256="a"*64,flags={"0":"warm","1":"cold","4":"sink"})
        out=b.build_illumination(iter([p]),c,src(),prepared_catalog_sha256=b.catalog_digest(c))
        self.assertEqual(sum(x["cells"] for x in out["flag_bins"].values()),3)
        self.assertEqual(set(out["flag_bins"]),{"0","1","12"})
        self.assertLess(out["U_xi_relative_residual"],1e-12)
        with patch.object(b,"iter_prepared_cells",return_value=iter([p])):
            self.assertEqual(len(list(b.iter_illuminated_cells(None,c,out))),1)
        changed=copy.deepcopy(c);changed["flags"]["4"]="changed"
        with self.assertRaisesRegex(ValueError,"catalog identity"):
            list(b.iter_illuminated_cells(None,changed,out))
        changed=copy.deepcopy(out);changed["records"][0]["field_sha256"]="0"*64
        with patch.object(b,"iter_prepared_cells",return_value=iter([p])):
            with self.assertRaisesRegex(ValueError,"replay identity"):
                list(b.iter_illuminated_cells(None,c,changed))
        with self.assertRaises(ValueError):b.build_illumination(iter([]),c,src(),prepared_catalog_sha256=b.catalog_digest(c))
    def test_amplitude_linear(self):
        p=chunk([[10,0,0]],1,[1])
        x,y=b.illuminate(p,src(L=1e44)),b.illuminate(p,src(L=1e46))
        np.testing.assert_allclose(y.xi_band_erg_cm_s/x.xi_band_erg_cm_s,100.,rtol=1e-12)

if __name__=="__main__":unittest.main()
