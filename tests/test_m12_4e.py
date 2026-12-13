import numpy as np
import pytest
from chianti_tools import rt
from chianti_tools.rt.electron_rates import _tr,_NonnegativeDISpline,_di_cross
from scipy.interpolate import CubicSpline

def test_TR_exact_interpolation(tmp_path):
    p=tmp_path/'x.trparams';p.write_text('3\n100 1e-10\n10000 1e-12\n1000000 1e-14\n-1\n%total recombination\n')
    x,b=_tr(p,np.array([100.,1000.,10000.]));assert b==(100.,1e6)
    assert x[0]==1e-10 and x[2]==1e-12 and x[1]==pytest.approx(1e-11)
    with pytest.raises(ValueError,match='outside'): _tr(p,np.array([10.]))

@pytest.mark.parametrize('text',['3\n100 1e-10\n200 1e-11\n-1\n','2\n100 1e-10\n100 1e-11\n-1\n','2\n100 -1e-10\n200 1e-11\n-1\n'])
def test_invalid_TR(tmp_path,text):
    p=tmp_path/'x.trparams';p.write_text(text)
    with pytest.raises(ValueError): _tr(p,np.array([100.]))

def test_local_pchip():
    x=np.array([0.,.05,.1,.2,.4,.6,.8,1.]);y=np.array([0.,.6813,3.007,7.196,10.59,13.22,14.27,6.103]);s=_NonnegativeDISpline(x,y);c=CubicSpline(x,y)
    assert s.repaired_intervals.tolist()==[0]
    t=np.linspace(0,1,10001);assert np.all(s(t)>=0);assert np.allclose(s(x),y,rtol=1e-14,atol=1e-14)
    assert np.allclose(s(t[t>=.05]),c(t[t>=.05]),rtol=1e-14,atol=1e-14)
    assert s(2.)==pytest.approx(y[-1]);sigma=_di_cross(np.array([10.,20.,1e4]),[(2.5,10.,s)],negative='error');assert sigma[0]==0 and np.all(sigma>=0)

def _table(total):
    return rt.ElectronRateTable(rt.IonLayout((1,2)),[1e4,1e6],[[1e-13,0,1e-13,1e-13,0]]*2,[[0,1e-12,0,1e-12,1e-12]]*2,[[0,0,0,2e-12,0]]*2,'test',total)

def test_TR_override_native():
    tr=np.zeros((2,5));tr[:,3]=[1e-11,1e-13];tab=_table(tr);c,r=tab.evaluate_balance([1e5]);_,rr,dr=tab.evaluate([1e5]);assert r[0,3]==pytest.approx(1e-12);assert rr[0,3]+dr[0,3]==pytest.approx(3e-12);assert np.array_equal(r[:,[0,1,2,4]],(rr+dr)[:,[0,1,2,4]])
    sol=rt.solve_equilibrium(tab.layout,[1e5],[10],[1,.1],c,r,photoionization_s=np.zeros(5));f=sol.state.fractions[0];assert f[3]/f[2]==pytest.approx(.1,rel=1e-10)

@pytest.mark.parametrize('col,values',[(0,[1e-12,1e-12]),(3,[0,1e-12]),(3,[-1e-12,-1e-12])])
def test_bad_override(col,values):
    tr=np.zeros((2,5));tr[:,col]=values
    with pytest.raises(ValueError): _table(tr)

def test_radiation_wrapper_uses_TR():
    from types import SimpleNamespace
    tr=np.zeros((2,5));tr[:,3]=1e-11;tab=_table(tr)
    kernel=SimpleNamespace(layout=tab.layout,rates=lambda field,**kw:(np.zeros(5),None))
    sol=rt.equilibrium_from_radiation(tab,[1e5],[10],[1,.1],kernel,None,assume_single_ionization=True)
    assert sol.state.fractions[0,3]/sol.state.fractions[0,2]==pytest.approx(.01,rel=1e-10)
