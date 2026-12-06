"""Reader regression tests; no simulation archive required."""
import numpy as np
import unittest
import tempfile
from pathlib import Path
from unittest.mock import patch
from chianti_tools.synth import read_snapshot
from chianti_tools.synth.readers import CodeUnits
from chianti_tools.synth.readers import athena

def _test_vtk(tmp_path):
    f=tmp_path/"test.vtk"
    f.write_text("# vtk DataFile Version 2.0\n# time=0.1\nASCII\nDATASET STRUCTURED_POINTS\nDIMENSIONS 3 2 2\nORIGIN 0 0 0\nSPACING 1 2 3\nCELL_DATA 2\n"+"".join(f"SCALARS {k} float\nLOOKUP_TABLE default\n{v}\n" for k,v in {"dens":"1 2","velx":"4 5","vely":"0 0","velz":"0 0","eint":"3 6"}.items()))
    s=read_snapshot(f,units=CodeUnits(1,1,1))
    np.testing.assert_array_equal(s.refinement_level,[0,0])
    np.testing.assert_array_equal(s.grid_id,[0,0])
    np.testing.assert_array_equal(s.local_cell_id,[0,1])
    assert "original refinement unknown" in s.mesh.provenance
    np.testing.assert_allclose(s.position_cm[0],[.5,1.5])
    np.testing.assert_allclose(s.cell_volume,[6,6])
    np.testing.assert_allclose(s.velocity_cm_s[0],[4,5])
    np.testing.assert_allclose(s.pressure,[2,4])
    assert s.temperature[0]==s.temperature[1]
    inputs=s.model_inputs(hydrogen_mass_fraction=.76,electron_per_hydrogen=1.2)
    np.testing.assert_allclose(inputs["electron_density"],1.2*inputs["hydrogen_density"])
    with unittest.TestCase().assertRaises(ValueError):
        s.model_inputs(hydrogen_mass_fraction=1.1,electron_per_hydrogen=1.2)

def _test_yt_adapter_mock(suffix,names):
    class A:
        def __init__(self,a): self.a=np.asarray(a)
        def __array__(self,dtype=None,copy=None): return np.asarray(self.a,dtype=dtype)
        def to_value(self,unit): return self.a
    class DS:
        geometry="cartesian"
        current_time=A(.1)
        field_list=[("native",k) for k in names]
        domain_left_edge=A([0,0,0])
        domain_right_edge=A([2,1,1])
        domain_dimensions=np.array([2,1,1])
        from types import SimpleNamespace
        index=SimpleNamespace(grid_dimensions=np.array([[2,1,1]]),
                              grid_left_edge=A([[0,0,0]]),
                              grid_right_edge=A([[2,1,1]]),
                              grids=[SimpleNamespace(Level=0)])
        def all_data(self):
            d={("native",k):A(a) for k,a in zip(names,([1,2],[2,4],[3,4],[0,0],[0,0]))}
            d.update({("index",a):A([.5,1.5] if a=="x" else [.5,.5]) for a in "xyz"})
            d[("index","grid_level")]=A([0,0])
            d[("index","grid_indices")]=A([0,0])
            d.update({("index","d"+a):A([1,1]) for a in "xyz"})
            return d
    with patch.object(athena,"_load",lambda f,u:DS()):
        s=read_snapshot("dummy."+suffix,units=CodeUnits(1,1,1))
    np.testing.assert_allclose(s.pressure,[2,4])
    np.testing.assert_allclose(s.mass_density,[1,2])
    np.testing.assert_allclose(s.velocity_cm_s[0],[3,4])
    np.testing.assert_allclose(s.cell_volume,[1,1])

def _test_unknown_format():
    with unittest.TestCase().assertRaises(ValueError): read_snapshot("unknown.txt")

class ReaderTests(unittest.TestCase):
    def test_vtk(self):
        with tempfile.TemporaryDirectory() as d:
            _test_vtk(Path(d))
    def test_athdf_mock(self):
        _test_yt_adapter_mock("athdf",["rho","press","vel1","vel2","vel3"])
    def test_phdf_mock(self):
        _test_yt_adapter_mock("phdf",["prim_density","prim_pressure","prim_velocity_1","prim_velocity_2","prim_velocity_3"])
    def test_unknown_format(self):
        _test_unknown_format()

if __name__ == "__main__":
    unittest.main()
