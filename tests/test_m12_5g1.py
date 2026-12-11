"""Independent high-precision moment reference regression."""
import sys
from pathlib import Path
import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.thermal_losses import _K
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qualification/rt'))
from recombination_reference_g1 import reference

@pytest.mark.parametrize('kind',[1,2,3])
def test_rr_reference(tmp_path,kind):
    p=tmp_path/'rr';row={1:'1 2 0 1e-10 .6 100 1e6',2:'1 2 0 1e-10 .6 100 1e6 .2 2e5',3:'1 2 1e-12 .7'}[kind];p.write_text(f'{kind}\n{row}\n-1\n');t=np.geomspace(2e4,5e7,19);r,m=rt.rr_kinetic_moment(p,1,1,t);_,a=reference(p,1,1,'RR',t);np.testing.assert_allclose(a[:,0],r,rtol=1e-13);np.testing.assert_allclose(a[:,1],m,rtol=1e-13);assert a[:,2].max()<1e-12

@pytest.mark.parametrize('kind',[1,2])
def test_dr_reference(tmp_path,kind):
    p=tmp_path/'dr';p.write_text('1\n2 2 1e4 2e4\n2 2 1e-3 3e-3\n-1\n' if kind==1 else '2\n2 2 1e-3 3 1e4 1e4\n-1\n');t=np.geomspace(2e4,5e7,19);r,m=rt.dr_kinetic_moment(p,2,1,t);_,a=reference(p,2,1,'DR',t);np.testing.assert_allclose(a[:,0],r,rtol=1e-13);np.testing.assert_allclose(a[:,1],m,rtol=1e-13);assert a[:,2:].max()<1e-12

def test_stiff_resonance(tmp_path):
    from chianti_tools.rt.electron_rates import _dr
    p=tmp_path/'dr';p.write_text('1\n2 2 1.2e7\n2 2 1e-3\n-1\n');t=np.array([2e4]);r,m=rt.dr_kinetic_moment(p,2,1,t);_,a=reference(p,2,1,'DR',t);h=1e-4;f=lambda x:np.exp(1.5*x)*_dr(p,2,1,t*np.exp(x));old=_K*t*(f(-2*h)-8*f(-h)+8*f(h)-f(2*h))/(12*h);assert (abs(old-m)/(_K*t*r))[0]>1e-6;assert (abs(a[:,1]-m)/(_K*t*r))[0]<1e-8


def test_audit_localizes_and_requires_coverage(tmp_path):
    from recombination_reference_g1 import audit
    from test_m12_5f import raw_hydrogen
    raw_hydrogen(tmp_path);l=rt.IonLayout((1,));p=rt.RecombinationThermalLosses(tmp_path)
    result=audit(p,l,[2e4,1e6]);assert result['passed'];assert result['actual_rows']==result['expected_rows']==2
    assert result['worst_legacy']['Z']==1 and result['worst_legacy']['process']=='RR'
    assert len(result['rows'][0]['step_errors'])==4
    (tmp_path/'h/h_2/h_2.rrparams').unlink();result=audit(rt.RecombinationThermalLosses(tmp_path),l,[2e4,1e6]);assert not result['passed'] and result['excluded'] and result['actual_rows']==0
