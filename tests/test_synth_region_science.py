"""M10.11 independent reference and end-to-end regression gates."""
from dataclasses import replace
from pathlib import Path
import sys

import numpy as np
import pytest
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
from test_synth_projection import fixture

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"qualification"/"synth"))
from qualify_region_science import geometry, line_checks, error
sys.path.pop(0)


def sample():
    line=fixture(shape=(16,16,16))
    c=line.plasma.cells
    z,y,x=np.indices((16,16,16),dtype=float)
    n=x.size
    temp=1e4+1e4*x.ravel()
    c=replace(c,position_cm=tuple((a.ravel()-7.5)*PC for a in (x,y,z)),
              width_cm=tuple(np.full(n,PC) for _ in range(3)),
              cell_volume=np.full(n,PC**3), temperature=temp,
              velocity_cm_s=tuple((a.ravel()-7.5)*1e6 for a in (x,y,z)))
    p=synth.plasma_state(c,synth.Composition({"H":1}),ionization="fully_ionized")
    return replace(line,plasma=p,emissivity=(1+x.ravel()+y.ravel())*1e-23)


def test_endpoint_count_without_weight_modification():
    line=fixture()
    w=np.zeros(line.emissivity.size)
    w[:5]=[1e-15,1-1e-15,.25,1.,0.]
    s=synth.RegionSelection(line.plasma.cells,synth.sphere(radius=1),w,"fractional",4)
    assert s.partial_cells==1
    assert s.selected_cells==4
    np.testing.assert_array_equal(s.weights,w)


def test_independent_geometry():
    g,_,_=geometry(sample().plasma.cells)
    assert g["box_partial_cells"]>0
    assert g["sphere_convergence"][-1]["relative_error"]<.01


def test_region_pipeline(tmp_path):
    pytest.importorskip("astropy")
    pytest.importorskip("scipy")
    line=sample()
    g,a,b=geometry(line.plasma.cells)
    f=synth.field_range("temperature",8e4)
    result=line_checks(line,a,b,f,line.plasma.cells.temperature>=8e4,tmp_path)
    assert result["selected_luminosity"]>0
    assert result["rejected_luminosity"]>0
    assert set(result["ifu_fits"])=={"velocity","wavelength","energy"}
    assert max(result["errors"].values())<1e-10


def test_empty_filter(tmp_path):
    pytest.importorskip("astropy")
    pytest.importorskip("scipy")
    line=sample()
    _,a,b=geometry(line.plasma.cells)
    f=synth.field_range("temperature",1e9)
    result=line_checks(line,a,b,f,np.zeros(line.emissivity.shape,dtype=bool),tmp_path)
    assert result["selected_luminosity"]==0
    assert result["ifu_export"]=="physical_complement"


def test_error_gate_rejects_bad_partition():
    with pytest.raises(AssertionError):
        error([1.,1.],[1.,2.])
