"""Spatial geometry, fractional overlap and region-aware synthesis."""
import unittest
from dataclasses import replace
from pathlib import Path
import tempfile
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
from test_synth_projection import fixture
from test_synth_emission import make_model, WAVE

class RegionTests(unittest.TestCase):
    def setUp(self):
        self.line=fixture()
        self.cells=self.line.plasma.cells

    def test_shapes_and_units(self):
        points=np.array([[0,0,0],[0,0,2],[0,0,-2],[2,0,0],[1,0,1],[0,0,4]])
        cases=[
            (synth.box(xlim=(-1,1),ylim=(-1,1),zlim=(-3,3)),[1,1,1,0,1,0]),
            (synth.sphere(radius=2),[1,1,1,1,1,0]),
            (synth.shell(inner_radius=1,outer_radius=2),[0,1,1,1,1,0]),
            (synth.cylinder(axis=(0,0,2),radius=1,height=6),[1,1,1,0,1,0]),
            (synth.cone(half_opening_angle=40,outer_radius=3),[1,1,0,0,0,0]),
            (synth.bicone(half_opening_angle=40,outer_radius=3),[1,1,1,0,0,0]),
            (synth.slab(axis=(1,0,0),thickness=2),[1,1,1,0,1,1])]
        for region,expected in cases:
            np.testing.assert_array_equal(region.contains(points),expected)
            np.testing.assert_array_equal(region.contains(points*PC,unit="cm"),expected)
        np.testing.assert_array_equal(synth.cylinder(axis=(1,0,0),radius=1,height=6).contains(points),[1,0,0,1,1,0])

    def test_center_selection_and_empty(self):
        r=synth.box(xlim=(9,11),ylim=(18.5,21.5),zlim=(27.5,32.5),unit="cm")
        s=synth.select_region(self.cells,r)
        self.assertEqual(s.selected_cells,1); self.assertEqual(s.partial_cells,0)
        self.assertEqual(s.effective_volume_cm3,30.)
        self.assertIs(s.cells,self.cells)
        self.assertFalse(s.weights.flags.writeable)
        np.testing.assert_array_equal(s.weights,np.arange(24)==0)
        empty=synth.select_region(self.cells,synth.sphere(radius=1,unit="cm"))
        self.assertEqual(empty.selected_cells,0)
        self.assertEqual(synth.luminosity(empty.apply(self.line)),0.)

    def test_fractional_box_exact_and_boolean(self):
        a=synth.box(xlim=(9.5,12.2),ylim=(18.5,22.5),zlim=(27.5,37.5),unit="cm")
        b=synth.box(xlim=(11.8,15),ylim=(18.5,22.5),zlim=(27.5,37.5),unit="cm")
        def s(r): return synth.select_region(self.cells,r,method="fractional",subdivisions=1)
        A,B,I,U,D,C=map(s,(a,b,a&b,a|b,a-b,~a))
        self.assertAlmostEqual(A.effective_volume_cm3,2.7*4*10)
        self.assertAlmostEqual(I.effective_volume_cm3,.4*4*10)
        np.testing.assert_allclose(U.weights,A.weights+B.weights-I.weights,atol=1e-14)
        np.testing.assert_allclose(D.weights,A.weights-I.weights,atol=1e-14)
        np.testing.assert_allclose(A.weights+C.weights,1.,atol=1e-14)
        self.assertAlmostEqual(A.weights[0],.75)
        self.assertGreater(A.partial_cells,0)

    def test_curved_sampling_reference_and_complement(self):
        r=synth.shell(center=(13,23,32.5),inner_radius=2,outer_radius=5,unit="cm")
        r=r & synth.slab(center=(13,23,32.5),axis=(1,1,1),thickness=5,unit="cm")
        s=synth.select_region(self.cells,r,method="fractional",subdivisions=5,chunk_size=3)
        p=np.column_stack(self.cells.position_cm); w=np.column_stack(self.cells.width_cm)
        offsets=(np.indices((5,5,5)).reshape(3,-1).T+.5)/5-.5
        expected=r.contains(p[:,None,:]+w[:,None,:]*offsets,unit="cm").mean(axis=1)
        np.testing.assert_array_equal(s.weights,expected)
        c=synth.select_region(self.cells,~r,method="fractional",subdivisions=5)
        np.testing.assert_allclose(s.weights+c.weights,1,atol=1e-15)
        s2=synth.select_region(self.cells,r,method="fractional",subdivisions=5)
        np.testing.assert_array_equal(s.weights,s2.weights)

    def test_curved_analytic_volume(self):
        c=fixture(shape=(12,12,12)).plasma.cells
        xyz=np.indices((12,12,12),dtype=float)[::-1].reshape(3,-1)-5.5
        c=replace(c,position_cm=tuple(xyz),width_cm=tuple(np.ones(1728) for _ in range(3)),cell_volume=np.ones(1728))
        cases=[(synth.sphere(radius=4,unit="cm"),4*np.pi*4**3/3),
               (synth.shell(inner_radius=2,outer_radius=4,unit="cm"),4*np.pi*(4**3-2**3)/3),
               (synth.cylinder(radius=3,height=6,unit="cm"),np.pi*9*6),
               (synth.cone(half_opening_angle=40,outer_radius=4,unit="cm"),2*np.pi*(1-np.cos(np.deg2rad(40)))*4**3/3)]
        for r,v in cases:
            s=synth.select_region(c,r,method="fractional",subdivisions=8)
            self.assertLess(abs(s.effective_volume_cm3/v-1),.015)

    def test_projection_and_ppv_conserve_selection(self):
        r=synth.sphere(center=(13,23,32.5),radius=4,unit="cm")
        s=synth.select_region(self.cells,r,method="fractional")
        line=s.apply(self.line)
        expected=self.line.emissivity*self.cells.cell_volume*s.weights
        np.testing.assert_array_equal(line.emissivity,self.line.emissivity)
        self.assertIs(line.plasma.cells,self.cells)
        self.assertAlmostEqual(synth.luminosity(line),expected.sum())
        for axis,k in zip("xyz",(2,1,0)):
            m=synth.project(line,axis=axis)
            q=synth.ppv(line,[-100,0,100],axis=axis)
            np.testing.assert_allclose(m.luminosity_map,expected.reshape(2,3,4).sum(axis=k))
            np.testing.assert_allclose(q.luminosity_map,m.luminosity_map)
            self.assertAlmostEqual(q.input_luminosity,expected.sum())
        q=synth.view_ppv(line,[-100,100],viewing=synth.ViewingGeometry(45,30,0))
        self.assertAlmostEqual(q.total_luminosity,expected.sum())

    def test_broadened_oblique_partition_and_instrument(self):
        r=synth.sphere(center=(13,23,32.5),radius=4,unit="cm")
        a=synth.select_region(self.cells,r,method="fractional")
        b=synth.select_region(self.cells,~r,method="fractional")
        edges=np.linspace(-30,30,9)
        kwargs=dict(viewing=synth.ViewingGeometry(45,30,0),thermal=True,
                    instrumental_fwhm_kms=5)
        full=synth.view_ppv(self.line,edges,**kwargs)
        qa=synth.view_ppv(a.apply(self.line),edges,**kwargs)
        qb=synth.view_ppv(b.apply(self.line),edges,**kwargs)
        np.testing.assert_allclose(qa.luminosity_cube+qb.luminosity_cube,
            full.luminosity_cube,rtol=1e-13,atol=1e-14)
        np.testing.assert_allclose(qa.spectral_lost_luminosity+qb.spectral_lost_luminosity,
            full.spectral_lost_luminosity,rtol=1e-8,atol=1e-12)
        obs=synth.observe(qa)
        np.testing.assert_allclose(obs.cube.luminosity_cube,qa.luminosity_cube,rtol=1e-13)

    def test_real_atomic_fixture_same_intrinsic_emissivity(self):
        with tempfile.TemporaryDirectory() as tmp:
            model=make_model(Path(tmp),self.cells)
            a=model.line_emissivity("O III",WAVE,nlevels=2)
            selection=synth.select_region(self.cells,synth.box(xlim=(9,12),ylim=(18,28),zlim=(27,38),unit="cm"),method="fractional")
            p=synth.plasma_state(selection,model.plasma.composition,ioneq_path=model.plasma.ioneq_source)
            b=synth.cie_model(p,root=model.root,pop_solver="numpy").line_emissivity("O III",WAVE,nlevels=2)
            np.testing.assert_array_equal(a.emissivity,b.emissivity)
            self.assertIs(p.selection,selection)
            self.assertEqual(synth.luminosity(b),synth.luminosity(selection.apply(a)))

    def test_reject_invalid(self):
        with self.assertRaises(ValueError): synth.sphere(radius=0)
        with self.assertRaises(ValueError): synth.shell(inner_radius=2,outer_radius=1)
        with self.assertRaises(ValueError): synth.cylinder(radius=1,height=1,axis=(0,0,0))
        with self.assertRaises(ValueError): synth.cone(half_opening_angle=90,outer_radius=1)
        with self.assertRaises(ValueError): synth.box(xlim=(1,0),ylim=(0,1),zlim=(0,1))
        with self.assertRaises(ValueError): synth.slab(thickness=1,unit="km")
        r=synth.sphere(radius=1)
        for args in (dict(method="bad"),dict(subdivisions=0),dict(subdivisions=True),dict(chunk_size=0)):
            with self.assertRaises(ValueError): synth.select_region(self.cells,r,**args)
        s=synth.select_region(self.cells,r)
        with self.assertRaises(ValueError): s.apply(fixture())
        with self.assertRaises(ValueError): s.apply(s.apply(self.line))
        with self.assertRaises(ValueError): synth.select_region(replace(self.cells,cell_volume=np.ones(24)),r)

    def test_shuffled_nonuniform_weights(self):
        order=np.random.default_rng(42).permutation(24)
        other=fixture(order=order)
        r=synth.bicone(center=(13,23,32.5),axis=(1,2,3),half_opening_angle=60,outer_radius=5,unit="cm")
        a=synth.select_region(self.cells,r,method="fractional")
        b=synth.select_region(other.plasma.cells,r,method="fractional")
        np.testing.assert_array_equal(a.weights[order],b.weights)
        np.testing.assert_allclose(synth.project(a.apply(self.line)).luminosity_map,synth.project(b.apply(other)).luminosity_map)

    def test_fits_weight_extension(self):
        try:
            from astropy.io import fits
        except ImportError:
            self.skipTest("Astropy unavailable")
        s=synth.select_region(self.cells,synth.sphere(center=(13,23,32.5),radius=4,unit="cm"),method="fractional")
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"line.fits"
            synth.write_fits(s.apply(self.line),path)
            with fits.open(path,checksum=True) as f:
                self.assertEqual(f[0].header["REGMETH"],"fractional")
                np.testing.assert_array_equal(f["SCI"].data.ravel(),self.line.emissivity)
                np.testing.assert_array_equal(f["REGWEIGHT"].data.ravel(),s.weights)
                np.testing.assert_allclose(f["EFFEMIS"].data.sum()*30,synth.luminosity(s.apply(self.line)))
                self.assertTrue(all(h.verify_checksum()==1 for h in f))
            q=synth.ppv(s.apply(self.line),[-100,100])
            synth.write_fits(q,path,overwrite=True)
            with fits.open(path,checksum=True) as f:
                np.testing.assert_array_equal(f["LUMINOSITY"].data,q.luminosity_cube)
                np.testing.assert_allclose(f["LUMINOSITY"].data.sum(),synth.luminosity(s.apply(self.line)))

