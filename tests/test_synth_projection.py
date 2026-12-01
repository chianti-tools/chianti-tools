"""Analytical projection tests with an anisotropic, noncubic lattice."""
import unittest
from dataclasses import replace
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import HydroCells, MH, KB, PC

def fixture(values=None, order=None, shape=(2,3,4)):
    nz,ny,nx=shape
    z,y,x=np.indices(shape,dtype=float)
    n=x.size
    pos=(10+2*x.ravel(),20+3*y.ravel(),30+5*z.ravel())
    widths=tuple(np.full(n,w) for w in (2.,3.,5.))
    rho=np.full(n,MH)
    temp=np.full(n,1e4)
    p=rho*KB*temp/(.61*MH)
    v=tuple(np.zeros(n) for _ in range(3))
    vol=np.full(n,30.)
    eps=np.arange(1,n+1,dtype=float) if values is None else np.asarray(values,dtype=float).reshape(-1)
    if order is None: order=np.arange(n)
    c=HydroCells(tuple(a[order] for a in pos),tuple(a[order] for a in widths),
                 tuple(a[order] for a in v),rho[order],p[order],temp[order],vol[order],.1,"fixture",.61)
    plasma=synth.plasma_state(c,synth.Composition({"H":1}),ionization="fully_ionized")
    return synth.LineEmission(plasma,"o_3",5008.24,5008.239,3,4,5,eps[order],
                              "fixture",(0,0),n,"fixture","numpy")

class ProjectionTests(unittest.TestCase):
    def test_uniform_analytic(self):
        line=fixture(np.full(24,2.))
        for axis,shape,area,depth in (("x",(2,3),15,8),("y",(2,4),10,9),("z",(3,4),6,10)):
            m=synth.project(line,axis=axis)
            self.assertEqual(m.surface_brightness.shape,shape)
            self.assertEqual(m.pixel_area_cm2,area)
            np.testing.assert_allclose(m.column_emissivity,2*depth)
            np.testing.assert_allclose(m.surface_brightness,2*depth/(4*np.pi))
            np.testing.assert_allclose(m.luminosity_map,2*depth*area)
            self.assertAlmostEqual(m.total_luminosity,1440.)
            self.assertAlmostEqual(synth.luminosity(line),1440.)

    def test_nonuniform_emission_and_random_cell_order(self):
        order=np.random.default_rng(42).permutation(24)
        line=fixture(order=order)
        a=np.arange(1,25).reshape(2,3,4)*30.
        for axis,k in (("x",2),("y",1),("z",0)):
            m=synth.project(line,axis=axis)
            np.testing.assert_array_equal(m.luminosity_map,a.sum(axis=k))
            self.assertEqual(m.total_luminosity,float(a.sum()))

    def test_coordinates_and_orientation(self):
        line=fixture()
        m=synth.project(line,axis="y")
        self.assertEqual((m.horizontal_axis,m.vertical_axis,m.los_axis),("x","z","y"))
        np.testing.assert_array_equal(m.horizontal_edges_cm,[9,11,13,15,17])
        np.testing.assert_array_equal(m.vertical_edges_cm,[27.5,32.5,37.5])
        np.testing.assert_allclose(m.horizontal_edges_pc,m.horizontal_edges_cm/PC)

    def test_flux_and_arcsec_conversion(self):
        m=synth.project(fixture())
        np.testing.assert_allclose(m.surface_brightness_arcsec2,
                                   m.surface_brightness/(180*3600/np.pi)**2)
        self.assertAlmostEqual(m.flux(2)*4*np.pi*(2*PC)**2,m.total_luminosity)
        for invalid in (0,-1,np.nan):
            with self.assertRaises(ValueError): m.flux(invalid)

    def test_single_cell_and_zero(self):
        line=fixture([0],shape=(1,1,1))
        for axis in "xyz":
            m=synth.project(line,axis=axis)
            self.assertEqual(m.luminosity_map.shape,(1,1))
            self.assertEqual(m.total_luminosity,0.)
            self.assertEqual(m.surface_brightness[0,0],0.)

    def test_duplicate_or_missing_cells(self):
        order=np.arange(24)
        order[-1]=order[-2]
        with self.assertRaises(ValueError): synth.project(fixture(order=order))
        line=fixture()
        c=line.plasma.cells
        c.position_cm=(c.position_cm[0]+100*(np.arange(24)==23),*c.position_cm[1:])
        with self.assertRaises(ValueError): synth.project(line)

    def test_geometry_rejection(self):
        line=fixture()
        c=line.plasma.cells
        c.width_cm[0][0]=3.
        with self.assertRaises(ValueError): synth.project(line)
        line=fixture()
        line.plasma.cells.cell_volume[0]=25.
        with self.assertRaises(ValueError): synth.project(line)
        line=fixture()
        line.plasma.cells.position_cm[1][0]+=.1
        with self.assertRaises(ValueError): synth.project(line)

    def test_invalid_emission_and_axis(self):
        line=fixture()
        with self.assertRaises(ValueError): synth.project(line,axis="q")
        for value in (-1,np.nan,np.inf):
            e=line.emissivity.copy()
            e[0]=value
            bad=replace(line,emissivity=e)
            with self.assertRaises(ValueError): synth.luminosity(bad)
            with self.assertRaises(ValueError): synth.project(bad)
        with self.assertRaises(ValueError): synth.luminosity(replace(line,emissivity=np.ones(2)))

if __name__=="__main__":
    unittest.main()
