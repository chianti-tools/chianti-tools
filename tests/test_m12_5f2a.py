"""Independent reference tests; no external CHIANTI database required."""
import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/rt'))
from stationary_reference_f2a import reference_stationary


def test_unreachable_and_transient():
    a=np.array([[0,2,0,0],[0,0,3,0],[0,4,0,0],[0,0,0,0]],float);audit={}
    p=reference_stationary(a,audit=audit)
    np.testing.assert_allclose(p,[0,4/7,3/7,0],rtol=1e-13)
    assert audit['unreachable_indices']==[3] and audit['transient_indices']==[0] and audit['zero_departure_indices']==[3]


def test_absorbing_and_ambiguous():
    assert np.array_equal(reference_stationary([[0,1],[0,0]]),[0,1])
    with pytest.raises(ValueError,match='nonunique'):reference_stationary([[0,1,1],[0,0,0],[0,0,0]])


def test_log_cycle():
    a=np.array([[0.,1e-200,0.],[0.,0.,1e-200],[1.,0.,0.]])
    audit={};p=reference_stationary(a,audit=audit,force_log=True)
    np.testing.assert_allclose(p,[.5,.5,5e-201],rtol=1e-12,atol=0)
    assert audit['method']=='log_gth'


def test_underflow_in_reduction():
    # Elimination of original level 0 creates an edge 1 -> 2 of 1e-400.
    # Its equilibrium occupation is still representable (all fluxes tiny).
    a=np.array([[0.,1.,1e-200],[1e-200,0.,0.],[0.,1e-200,0.]])
    audit={};p=reference_stationary(a,audit=audit)
    np.testing.assert_allclose(p,[1e-200,1.,1e-200],rtol=1e-12,atol=0)
    # Permute to exercise the zero-departure failure explicitly.
    assert audit['method']=='log_gth' and audit['linear_failed_original_index']==1


def test_reference_invalid():
    with pytest.raises(ValueError,match='invalid'):reference_stationary([[0,-1],[1,0]])
    with pytest.raises(ValueError,match='invalid'):reference_stationary([[0,np.inf],[1,0]])
