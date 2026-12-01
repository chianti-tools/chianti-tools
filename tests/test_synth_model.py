"""Analytical and fixture tests that require no external CHIANTI installation."""
import tempfile
import unittest
from pathlib import Path
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import HydroCells, MH, KB

def cells(temperatures):
    t = np.asarray(temperatures,dtype=float)
    rho = np.full(t.shape, 3*MH)
    p = rho*KB*t/(.61*MH)
    a = np.zeros_like(t)
    b = np.ones_like(t)
    return HydroCells((a,a,a),(b,b,b),(a,a,a),rho,p,t,b,.1,"fixture",.61)

def table(path, incomplete=False):
    # Actual fixed-width CHIANTI syntax. H neutral to ionized; helium
    # transitions from neutral to singly and doubly ionized.
    rows = [(1,1,[1,.5,0]),(1,2,[0,.5,1]),
            (2,1,[1,0,0]),(2,2,[0,1,0]),(2,3,[0,0,.7 if incomplete else 1])]
    path.write_text("3 2\n4.0 5.0 6.0\n"+"\n".join(
        f"{z:3d}{s:3d}"+"".join(f"{x:10.3e}" for x in vals)
        for z,s,vals in rows)+"\n -1\n")
    return path

class PlasmaTests(unittest.TestCase):
    def test_pure_hydrogen(self):
        c=cells([1e4,1e6])
        p=synth.plasma_state(c,synth.Composition({"H":1}),ionization="fully_ionized")
        np.testing.assert_allclose(p.hydrogen_density,3)
        np.testing.assert_allclose(p.electron_density,3)
        np.testing.assert_allclose(p.mean_molecular_weight,.5)
        np.testing.assert_allclose(p.eos_pressure_ratio,.61/.5)
        self.assertIs(p.temperature,c.temperature)
        self.assertEqual(p.hydro_mu,.61)

    def test_h_helium_fully_ionized(self):
        p=synth.plasma_state(cells([1e5]),synth.Composition.hydrogen_helium(),
                            ionization="fully_ionized")
        np.testing.assert_allclose(p.electron_per_hydrogen,1.2)
        np.testing.assert_allclose(p.nuclei_density/p.hydrogen_density,1.1)
        np.testing.assert_allclose(p.mean_molecular_weight,(1+.1*4.002602/1.008)/2.3)
        np.testing.assert_allclose(p.hydrogen_density*p.composition.mass_per_hydrogen,p.cells.mass_density)

    def test_fixed_array(self):
        p=synth.plasma_state(cells([1e4,1e5]),synth.Composition.hydrogen_helium(),
                            ionization="fixed",electron_per_hydrogen=[0,.9])
        np.testing.assert_allclose(p.electron_density/p.hydrogen_density,[0,.9])
        with self.assertRaises(ValueError): p.ion_fraction("H II")

    def test_cie_charge_and_ions(self):
        with tempfile.TemporaryDirectory() as d:
            path=table(Path(d)/"fixture.ioneq")
            c=cells([1e4,10**4.5,1e5,1e6])
            p=synth.plasma_state(c,synth.Composition.hydrogen_helium(),ioneq_path=path)
            np.testing.assert_allclose(p.electron_per_hydrogen,[0,.3,.6,1.2])
            np.testing.assert_allclose(p.ion_fraction("H II"),[0,.25,.5,1])
            np.testing.assert_allclose(p.ion_density("He III"),p.hydrogen_density*[0,0,0,.1])
            np.testing.assert_allclose(p.electron_density,p.ion_density("H II")+
                                       p.ion_density("He II")+2*p.ion_density("He III"))
            self.assertEqual(p.clipped_cells,0)
            self.assertEqual(p.ioneq_source,str(path.resolve()))

    def test_bounds(self):
        with tempfile.TemporaryDirectory() as d:
            path=table(Path(d)/"fixture.ioneq")
            c=cells([1e3,1e7])
            comp=synth.Composition.hydrogen_helium()
            with self.assertRaises(ValueError): synth.plasma_state(c,comp,ioneq_path=path)
            p=synth.plasma_state(c,comp,ioneq_path=path,bounds="clip")
            self.assertEqual(p.clipped_cells,2)
            np.testing.assert_allclose(p.electron_per_hydrogen,[0,1.2])
            np.testing.assert_allclose(p.ion_fraction("H II"),[0,1])

    def test_bad_table(self):
        with tempfile.TemporaryDirectory() as d:
            path=table(Path(d)/"fixture.ioneq",incomplete=True)
            with self.assertRaises(ValueError):
                synth.plasma_state(cells([1e5]),synth.Composition.hydrogen_helium(),ioneq_path=path)

    def test_abundance_file(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"test.abund"
            path.write_text(" 1 12.00 H\n 2 11.00 He\n 8 8.00 O\n 26 -99 Fe\n -1\n% references\n")
            comp=synth.Composition.from_chianti(path)
            np.testing.assert_allclose(comp.abundance("O"),1e-4)
            np.testing.assert_allclose(comp.abundance(2),.1)
            self.assertEqual(comp.abundance("Fe"),0)
            self.assertEqual(comp.abundance("C"),0)
            self.assertEqual(comp.source,str(path.resolve()))

    def test_invalid_inputs(self):
        for a in ({"He":.1},{"H":2},{"H":1,"O":-1},{"H":1,1:1},{"H":1,"Xx":1},{"H":1,"O":float("nan")}):
            with self.assertRaises(ValueError): synth.Composition(a)
        comp=synth.Composition.hydrogen_helium()
        for ratio in (-1,1.21,float("nan"),None):
            with self.assertRaises(ValueError):
                synth.plasma_state(cells([1e5]),comp,ionization="fixed",electron_per_hydrogen=ratio)
        with self.assertRaises(ValueError):
            synth.plasma_state(cells([0]),comp,ionization="fully_ionized")
        with self.assertRaises(ValueError):
            synth.plasma_state(cells([1e5]),comp,ionization="cie",electron_per_hydrogen=1)

    def test_normalized_rounding_and_missing_zero_stage(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"round.ioneq"
            rows=[(1,2,[.999,1.001])]
            path.write_text("2 1\n4.0 5.0\n"+"\n".join(
                f"{z:3d}{s:3d}"+"".join(f"{x:10.3e}" for x in vals)
                for z,s,vals in rows)+"\n -1\n")
            p=synth.plasma_state(cells([1e4,1e5]),synth.Composition({"H":1}),ioneq_path=path)
            np.testing.assert_allclose(p.electron_per_hydrogen,1)
            np.testing.assert_allclose(p.ion_fraction("H I"),0)

if __name__ == "__main__":
    unittest.main()
