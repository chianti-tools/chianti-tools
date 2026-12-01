"""M10.3 emission tests using actual parsers and a small atomic-data fixture."""
import tempfile
import unittest
from pathlib import Path
from dataclasses import replace
import numpy as np
from chianti_tools import synth, solver, io, emissivity
from test_readers import make_scups_tree
from test_synth_model import cells

WAVE=883563.94

def make_model(path, hydro=None, oxygen=4.9e-4, neutral=False):
    root=make_scups_tree(path)
    eq=path/"test.ioneq"
    rows=[(1,1,[1,1,1] if neutral else [0,0,0]),
          (1,2,[0,0,0] if neutral else [1,1,1]),
          (8,1,[1,1,1] if neutral else [0,0,1]),
          (8,3,[0,0,0] if neutral else [1,1,0])]
    eq.write_text("3 8\n4.0 5.0 6.0\n"+"\n".join(
        f"{z:3d}{s:3d}"+"".join(f"{x:10.3e}" for x in a) for z,s,a in rows)+"\n -1\n")
    if hydro is None: hydro=cells([1e4,2e4,4e4,1e5,3e5,1e6])
    p=synth.plasma_state(hydro,synth.Composition({"H":1,"O":oxygen}),ioneq_path=eq)
    return synth.cie_model(p,root=root,pop_solver="numpy")

class EmissionTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.path=Path(self.tmp.name)
        self.model=make_model(self.path)
    def tearDown(self): self.tmp.cleanup()
    def test_direct_photon_rate_and_units(self):
        m=self.model
        line=m.line_emissivity("O III",WAVE,nlevels=2,method="direct")
        self.assertEqual(line.unit,"erg cm^-3 s^-1")
        self.assertEqual((line.lower_level,line.upper_level),(1,2))
        self.assertEqual(line.matched_wavelength,WAVE)
        self.assertIs(line.plasma,m.plasma)
        ni=m.plasma.ion_density("O III")
        expected=[]
        for t,ne,n in zip(m.plasma.temperature,m.plasma.electron_density,ni):
            pop=solver.calc_populations("o_3",temperature=t,density=ne,nlevels=2,root=m.root,pop_solver="numpy")
            expected.append(n*pop[1]*2.5969e-5*solver.HC_ERG_A/WAVE)
        np.testing.assert_allclose(line.emissivity,expected,rtol=1e-13,atol=0)
        self.assertEqual(line.emissivity[-1],0.)
        self.assertGreater(line.emissivity[0],0.)

    def test_grid_direct_accuracy_and_chunk_order(self):
        m=self.model
        exact=m.line_emissivity("O III",WAVE,nlevels=2,method="direct")
        grid=m.line_emissivity("O III",WAVE,nlevels=2,chunk_size=2)
        np.testing.assert_allclose(grid.emissivity,exact.emissivity,rtol=.003,atol=0)
        self.assertEqual(grid.active_cells,5)
        self.assertGreater(grid.grid_shape[0],1)

    def test_single_grid_node(self):
        with tempfile.TemporaryDirectory() as d:
            m=make_model(Path(d),cells([1e5,1e5]))
            a=m.line_emissivity("O III",WAVE,nlevels=2)
            b=m.line_emissivity("O III",WAVE,nlevels=2,method="direct")
            self.assertEqual(a.grid_shape,(1,1))
            np.testing.assert_allclose(a.emissivity,b.emissivity,rtol=1e-13,atol=0)

    def test_zero_abundance(self):
        with tempfile.TemporaryDirectory() as d:
            m=make_model(Path(d),oxygen=0.)
            a=m.line_emissivity("O III",WAVE,nlevels=2)
            np.testing.assert_array_equal(a.emissivity,0)
            self.assertEqual(a.active_cells,0)
            self.assertEqual(a.grid_shape,(0,0))

    def test_zero_charge(self):
        with tempfile.TemporaryDirectory() as d:
            m=make_model(Path(d),neutral=True)
            a=m.line_emissivity("O III",WAVE,nlevels=2)
            np.testing.assert_array_equal(a.emissivity,0)

    def test_line_tolerance_and_grid_limit(self):
        with self.assertRaises(ValueError):
            self.model.line_emissivity("O III",WAVE+2,nlevels=2)
        with self.assertRaises(ValueError):
            self.model.line_emissivity("O III",WAVE,nlevels=2,max_grid_points=1)
        with self.assertRaises(ValueError):
            self.model.line_emissivity("O III",WAVE,nlevels=2,logt_step=0)

    def test_fixed_state_rejected(self):
        p=synth.plasma_state(cells([1e5]),synth.Composition({"H":1}),ionization="fully_ionized")
        with self.assertRaises(ValueError): synth.cie_model(p,root=self.model.root)

    def test_density_grid(self):
        with tempfile.TemporaryDirectory() as d:
            c=cells([1e5]*5)
            factor=np.array([.01,.2,1,20,100])
            c=replace(c,mass_density=c.mass_density*factor,pressure=c.pressure*factor)
            m=make_model(Path(d),c)
            a=m.line_emissivity("O III",WAVE,nlevels=2,logne_step=.05)
            b=m.line_emissivity("O III",WAVE,nlevels=2,method="direct")
            self.assertEqual(a.grid_shape[0],1)
            np.testing.assert_allclose(a.emissivity,b.emissivity,rtol=.003,atol=0)

if __name__=="__main__":
    unittest.main()
