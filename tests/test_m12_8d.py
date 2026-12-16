import numpy as np
import pytest
from chianti_tools.rt.thermal_reference import scan_roots,root_agreement,thermal_powers,ThermalPoint

def test_multiple_and_direction():
    f=lambda t:(10+(np.log10(t)-4.4)*(np.log10(t)-5.4),10)
    a=scan_roots(f,np.geomspace(1e4,1e6,17))
    b=scan_roots(f,np.geomspace(1e4,1e6,33))
    assert root_agreement(a,b)
    assert [r['crossing'] for r in b['roots']]==['stable','unstable']
    assert [r['temperature_K'] for r in b['roots']]==pytest.approx([10**4.4,10**5.4],rel=.001)

def test_no_root_and_degenerate():
    a=scan_roots(lambda t:(2,1),[1,2,3])
    assert not root_agreement(a,a)
    with pytest.raises(ValueError):scan_roots(lambda t:(0,0),[1,2,3])
    with pytest.raises(ValueError):scan_roots(lambda t:(1,1),[1,2,3])

def test_power_partition():
    assert thermal_powers(1,2,3,[1,2,3,4,5,6],4)==(6,25)
    with pytest.raises(ValueError):thermal_powers(1,-1,0,[1]*6,0)
    with pytest.raises(ValueError): thermal_powers(1,1,1,[1]*5,0)

def test_failures_propagate():
    with pytest.raises(ValueError):scan_roots(lambda t:(float('nan'),1),[1,2,3])
    with pytest.raises(ValueError):scan_roots(lambda t:(1,1),[1,3,2])
    assert ThermalPoint(1,2,1).residual==pytest.approx(1/3)
