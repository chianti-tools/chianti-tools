"""Physical predicate, state integration and passive-field qualification."""
import tempfile
from pathlib import Path
from dataclasses import replace
import numpy as np
import pytest
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC, CodeUnits
from test_synth_projection import fixture
from test_synth_emission import make_model, WAVE
from unittest.mock import patch

def varied():
    line=fixture()
    n=len(line.emissivity); i=np.arange(n,dtype=float)
    c=replace(line.plasma.cells,temperature=1e4*(i+1),mass_density=1e-24*(i+1),
              pressure=1e-12*(i+1),velocity_cm_s=(1e5*(i-10),np.full(n,3e5),np.full(n,-4e5)),
              passive_scalars={"wind":i/23})
    p=synth.plasma_state(c,synth.Composition({"H":1}),ionization="fully_ionized")
    return replace(line,plasma=p)

def test_closed_unbounded_and_boolean():
    l=varied(); c=l.plasma.cells
    a=synth.field_range("temperature",6e4,11e4); b=synth.field_range("pressure",upper=9e-12)
    x=(c.temperature>=6e4)&(c.temperature<=11e4); y=c.pressure<=9e-12
    for f,m in ((a,x),(a&b,x&y),(a|b,x|y),(a-b,x&~y),(~a,~x)):
        np.testing.assert_array_equal(f.evaluate(c),m)
    np.testing.assert_array_equal(synth.field_range("mass_density",lower=1e-23).evaluate(c),c.mass_density>=1e-23)

def test_velocity_and_radial():
    l=varied(); c=l.plasma.cells; v=np.array(c.velocity_cm_s)/1e5
    for k,a in zip(("vx_kms","vy_kms","vz_kms"),v):
        np.testing.assert_array_equal(synth.field_range(k,-5,5).evaluate(c),(a>=-5)&(a<=5))
    speed=np.linalg.norm(v,axis=0)
    np.testing.assert_array_equal(synth.field_range("speed_kms",7).evaluate(c),speed>=7)
    a=(v[0]+v[2])/np.sqrt(2)
    np.testing.assert_array_equal(synth.field_range("los_velocity_kms",-2,3,axis=(1,0,1)).evaluate(c),(a>=-2)&(a<=3))
    center=np.array(c.position_cm)[:,0]/PC; r=np.array(c.position_cm)/PC-center[:,None]
    radius=np.linalg.norm(r,axis=0); radial=np.divide(np.sum(v*r,axis=0),radius,out=np.zeros(len(radius)),where=radius>0)
    np.testing.assert_array_equal(synth.field_range("radial_velocity_kms",0,center_pc=center).evaluate(c),radial>=0)

def test_plasma_and_passive_fields():
    p=varied().plasma
    for field in ("hydrogen_density","electron_density","nuclei_density","electron_per_hydrogen","mean_molecular_weight"):
        a=getattr(p,field); lo=float(np.median(a))
        np.testing.assert_array_equal(synth.field_range(field,lo).evaluate(p),a>=lo)
    s=synth.field_range("passive_scalar",.5,scalar="wind")
    np.testing.assert_array_equal(s.evaluate(p),p.cells.passive_scalars["wind"]>=.5)
    assert not p.cells.passive_scalars["wind"].flags.writeable
    with pytest.raises(ValueError): synth.field_range("passive_scalar",0,scalar="missing").evaluate(p)

def test_geometry_and_complement_conservation():
    l=varied(); p=l.plasma; c=p.cells
    g=synth.select_region(c,synth.box(xlim=(9.3,14.2),ylim=(18.5,27.5),zlim=(27.5,37.5),unit="cm"),method="fractional")
    f=synth.field_range("temperature",lower=12e4)
    a=synth.filter_plasma(p,f,geometry=g); b=synth.filter_plasma(p,~f,geometry=g)
    np.testing.assert_array_equal(a.weights,g.weights*(c.temperature>=12e4))
    np.testing.assert_array_equal(a.weights+b.weights,g.weights)
    np.testing.assert_allclose(a.effective_volume_cm3+b.effective_volume_cm3,g.effective_volume_cm3)
    assert not a.mask.flags.writeable and not a.weights.flags.writeable
    x=a.apply(l); y=b.apply(l)
    assert x.emissivity is l.emissivity and x.plasma.cells is c
    np.testing.assert_allclose(synth.luminosity(x)+synth.luminosity(y),synth.luminosity(g.apply(l)))
    np.testing.assert_allclose(synth.project(x).luminosity_map+synth.project(y).luminosity_map,synth.project(g.apply(l)).luminosity_map)
    q=synth.ppv(x,[-100,0,100]); np.testing.assert_allclose(q.total_luminosity,synth.luminosity(x))

def test_filter_existing_geometry_and_state():
    l=varied(); c=l.plasma.cells
    g=synth.select_region(c,synth.sphere(center=(13,23,32.5),radius=4,unit="cm"),method="fractional")
    line=g.apply(l); f=synth.field_range("temperature",1e5)
    s=synth.filter_plasma(line.plasma,f); assert s.geometry is g
    assert s.state().selection is s
    assert s.apply(line).plasma.selection is s
    with pytest.raises(ValueError): s.apply(l)
    with pytest.raises(ValueError): synth.filter_plasma(s.state(),f)
    with pytest.raises(ValueError): synth.plasma_state(s,line.plasma.composition,ionization="fully_ionized")

def test_hydro_before_plasma_and_empty():
    l=varied(); c=l.plasma.cells
    s=synth.filter_cells(c,synth.field_range("temperature",1e9))
    p=synth.plasma_state(s,l.plasma.composition,ionization="fully_ionized")
    assert p.selection is s and s.selected_cells==0 and synth.luminosity(s.apply(l))==0
    with pytest.raises(ValueError): synth.filter_cells(c,synth.field_range("electron_density",1))

def test_atomic_ion_fields_and_reuse(tmp_path):
    m=make_model(tmp_path); p=m.plasma
    f=synth.field_range("ion_fraction",.4,ion="O III")
    g=synth.field_range("ion_density",0,ion="O III")
    s=synth.filter_plasma(p,f&g)
    np.testing.assert_array_equal(s.mask,p.ion_fraction("O III")>=.4)
    line=m.line_emissivity("O III",WAVE,nlevels=2)
    x=s.apply(line); y=synth.cie_model(s.state(),root=m.root,pop_solver="numpy").line_emissivity("O III",WAVE,nlevels=2)
    np.testing.assert_array_equal(x.emissivity,y.emissivity)
    assert synth.luminosity(x)==synth.luminosity(y)
    with pytest.raises(ValueError): synth.filter_plasma(varied().plasma,f)

def test_bad_inputs_and_alignment():
    p=varied().plasma
    for kw in (dict(field="unknown",lower=1),dict(field="temperature"),dict(field="temperature",lower=2,upper=1),dict(field="temperature",lower=np.nan),dict(field="ion_fraction",lower=.1),dict(field="los_velocity_kms",lower=1),dict(field="radial_velocity_kms",lower=1),dict(field="speed_kms",lower=1,axis=(1,0,0))):
        with pytest.raises(ValueError): synth.field_range(**kw)
    f=synth.field_range("temperature",1)
    with pytest.raises(ValueError): f.evaluate(replace(p.cells,temperature=np.array([np.nan])))
    with pytest.raises(ValueError): replace(p.cells,passive_scalars={"bad":[1,2]})
    s=synth.filter_plasma(p,f)
    with pytest.raises(ValueError): s.apply(varied())
    g=synth.select_region(varied().plasma.cells,synth.sphere(radius=1))
    with pytest.raises(ValueError): synth.filter_plasma(p,f,geometry=g)

def test_fits_filtered_weights(tmp_path):
    fits=pytest.importorskip("astropy.io.fits")
    l=varied(); c=l.plasma.cells
    g=synth.select_region(c,synth.box(xlim=(9.2,14.2),ylim=(18,29),zlim=(27,39),unit="cm"),method="fractional")
    s=synth.filter_plasma(l.plasma,synth.field_range("temperature",1e5),geometry=g)
    path=tmp_path/"filter.fits"; synth.write_fits(s.apply(l),path)
    with fits.open(path,checksum=True) as h:
        assert h[0].header["PHYFILT"]
        np.testing.assert_array_equal(h["FILTMASK"].data.ravel(),s.mask)
        np.testing.assert_array_equal(h["GEOWEIGHT"].data.ravel(),g.weights)
        np.testing.assert_array_equal(h["REGWEIGHT"].data,h["FILTMASK"].data*h["GEOWEIGHT"].data)
        np.testing.assert_array_equal(h["EFFEMIS"].data,h["SCI"].data*h["REGWEIGHT"].data)
        assert all(a.verify_checksum()==1 for a in h)

def test_vtk_scalar_reader(tmp_path):
    path=tmp_path/"test.vtk"
    path.write_text("# vtk DataFile Version 2.0\n# time=0.1\nASCII\nDATASET STRUCTURED_POINTS\nDIMENSIONS 3 2 2\nORIGIN 0 0 0\nSPACING 1 1 1\nCELL_DATA 2\n"+"".join(f"SCALARS {k} float\nLOOKUP_TABLE default\n{v}\n" for k,v in {"dens":"1 2","velx":"0 0","vely":"0 0","velz":"0 0","eint":"3 6","tracer":"0.25 0.75"}.items()))
    c=synth.read_snapshot(path,units=CodeUnits(1,1,1),scalars={"wind":"tracer"})
    np.testing.assert_array_equal(c.passive_scalars["wind"],[.25,.75])
    with pytest.raises(KeyError): synth.read_snapshot(path,scalars={"wind":"missing"})

@pytest.mark.parametrize("suffix,names",[("athdf",["rho","press","vel1","vel2","vel3"]),("phdf",["prim_density","prim_pressure","prim_velocity_1","prim_velocity_2","prim_velocity_3"])])
def test_yt_scalar_adapter(suffix,names):
    from chianti_tools.synth.readers import athena
    class A:
        def __init__(self,v): self.v=np.asarray(v)
        def __array__(self,dtype=None,copy=None): return np.asarray(self.v,dtype=dtype)
        def to_value(self,unit): return self.v
    class DS:
        geometry="cartesian"; current_time=A(.1)
        field_list=[("native",n) for n in names+["tracer"]]
        domain_left_edge=A([0,0,0])
        domain_right_edge=A([2,1,1])
        domain_dimensions=np.array([2,1,1])
        from types import SimpleNamespace
        index=SimpleNamespace(grid_dimensions=np.array([[2,1,1]]),
                              grid_left_edge=A([[0,0,0]]),
                              grid_right_edge=A([[2,1,1]]),
                              grids=[SimpleNamespace(Level=0)])
        def all_data(self):
            d={("native",n):A(v) for n,v in zip(names+["tracer"],([1,2],[2,4],[0,0],[0,0],[0,0],[.2,.8]))}
            d.update({("index",a):A([.5,1.5] if a=="x" else [.5,.5]) for a in "xyz"})
            d[("index","grid_level")]=A([0,0])
            d[("index","grid_indices")]=A([0,0])
            d.update({("index","d"+a):A([1,1]) for a in "xyz"})
            return d
    with patch.object(athena,"_load",lambda f,u:DS()):
        c=synth.read_snapshot("dummy."+suffix,units=CodeUnits(1,1,1),scalars={"wind":"tracer"})
        np.testing.assert_array_equal(c.passive_scalars["wind"],[.2,.8])
        with pytest.raises(KeyError): synth.read_snapshot("dummy."+suffix,scalars={"wind":"missing"})
